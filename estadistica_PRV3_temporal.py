#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""PRV-3 análisis temporal de genes y S1 frente a semana 0.
Carlos Loncoman | Universidad Austral de Chile | VirionLab
Ejecutar con F5 en Spyder o python estadistica_PRV3_temporal.py
Python >=3.9. Los Excel de entrada se abren solo para lectura.
Adaptado de Vendramin 2019 (10.1186/s13567-019-0632-4) y
Sorensen 2023 (10.3389/fvets.2023.1112466); no reproduce sus diseños.
"""
import sys
import importlib.util
import importlib.metadata
import subprocess

def _ensure_dependencies():
    if sys.version_info < (3, 9):
        raise SystemExit('Se requiere Python 3.9 o posterior.')
    packages = {'numpy': 'numpy>=1.23', 'pandas': 'pandas>=1.5',
                'scipy': 'scipy>=1.11', 'openpyxl': 'openpyxl>=3.1', 'docx': 'python-docx>=1.1'}
    missing = [v for k,v in packages.items() if importlib.util.find_spec(k) is None]
    if importlib.util.find_spec('scipy') is not None:
        if tuple(int(x) for x in importlib.metadata.version('scipy').split('.')[:2]) < (1,11):
            missing.append('scipy>=1.11')
    if missing:
        print('Paquetes necesarios: '+', '.join(missing))
        if __name__=='__main__' and input('¿Instalarlos en este Python? [S/n]: ').strip().lower() not in ('n','no'):
            subprocess.check_call([sys.executable,'-m','pip','install']+missing)
            raise SystemExit('Instalación terminada. Reinicie el kernel de Spyder y ejecute de nuevo el script para cargar las versiones instaladas.')
        else:
            raise SystemExit('Instale: python -m pip install '+' '.join(missing))

_ensure_dependencies()


"""Read-only XLSX parsers for PRV-3 viral and host-expression records.

Supports the original wide workbook and one-row-per-sample/gene tidy tables.
Only stored XML cell values are used; formulas without caches are flagged.
"""
from pathlib import Path
from collections import defaultdict
import math
import re
import unicodedata
import zipfile
import posixpath
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd


_IO_NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
_IO_RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
_IO_GENES = ["ACTB", "RIG-I", "IFN-alpha", "Mx", "IL-1beta", "IL-10", "SOD", "CAT"]
_IO_META = {
    "experiment": {"experimento", "experiment", "experimentid", "exp"},
    "tank": {"estanque", "tank", "tankid", "idtanque", "tanque"},
    "week": {"semana", "week", "weeks", "wpi", "semanas"},
    "condition": {"condicion", "condition", "group", "grupo", "treatment", "tratamiento"},
    "fish_id": {"idsalmon", "idpez", "fishid", "idfish", "salmonid", "sampleid", "fish", "pez"},
    "tissue": {"tejido", "tissue", "organ", "organo"},
}


class TableSelectionError(ValueError):
    def __init__(self, sheets, kind):
        self.sheets = list(sheets)
        self.kind = kind
        super().__init__("Hay varias hojas compatibles para {}: {}. Seleccione una hoja.".format(kind, ", ".join(sheets)))


def io_norm(value):
    text = str(value if value is not None else "").strip().lower()
    text = text.replace("β", "beta").replace("α", "alpha").replace("µ", "u").replace("μ", "u")
    text = unicodedata.normalize("NFKD", text)
    text = "".join(c for c in text if not unicodedata.combining(c))
    return re.sub(r"[^a-z0-9]", "", text)


def io_number(value):
    if value is None or isinstance(value, (bool, np.bool_)):
        return float("nan")
    try:
        number = float(str(value).strip().replace(",", "."))
        return number if math.isfinite(number) else float("nan")
    except (ValueError, TypeError):
        return float("nan")


def io_ct(value):
    number = io_number(value)
    if math.isfinite(number):
        return (number, "numeric") if number > 0 else (np.nan, "invalid")
    token = io_norm(value)
    if token in {"undetermined", "nd", "noct", "nodetectado", "notdetected", "undetected", "nondetect"}:
        return np.nan, "undetermined"
    if token in {"", "na", "nan", "none", "null", "missing"}:
        return np.nan, "missing"
    return np.nan, "invalid"


def io_identifier(value, field, context):
    token = io_norm(value)
    if token in {"", "na", "nan", "none", "null"}:
        raise ValueError("Falta {} en {}.".format(field, context))
    number = io_number(value)
    if math.isfinite(number) and number.is_integer():
        return str(int(number))
    return str(value).strip()


def io_condition(value):
    token = io_norm(value)
    aliases = {
        "MOCK": {"mock", "control", "mockinoculated", "mockinoculado", "negativo", "negative"},
        "MOCK_COH": {"mockcoh", "cohmock", "cohabitantemock", "cohabitantesmock", "mockcohabitants", "cohabitantmock", "controlcohabitants"},
        "IP": {"infectadopvr3", "infectadoprv3", "inoculadoprv3", "prv3inoculated", "prv3infected", "infectedprv3", "infectado", "infected", "inoculado", "inoculated", "ip", "positive", "positivo"},
        "COH": {"coh", "cohabitanteprv3", "cohabitantesprv3", "cohabitantepvr3", "prv3cohabitants", "exposedcohabitants", "cohabitanteexpuesto", "cohabitantesexpuestos"},
    }
    for canonical, known in aliases.items():
        if token in known or token == io_norm(canonical):
            return canonical
    raise ValueError("Condición no reconocida: {!r}. Defina su correspondencia antes de analizar.".format(value))


def io_tissue(value):
    aliases = {"sangre": "Blood", "blood": "Blood", "corazon": "Heart", "heart": "Heart", "bazo": "Spleen", "spleen": "Spleen"}
    token = io_norm(value)
    if token not in aliases:
        raise ValueError("Tejido no reconocido: {!r}.".format(value))
    return aliases[token]


def io_gene(value, header=False):
    token = io_norm(value)
    if header:
        if not token.startswith(("ct", "cq")):
            return None
        if any(x in token for x in ("promedio", "average", "mean", "std", "desviacion", "media")):
            return None
    if any(x in token for x in ("bactina", "betaactina", "actb", "betaactin", "bactin")):
        return "ACTB"
    if any(x in token for x in ("rig1", "rigi", "ddx58")):
        return "RIG-I"
    if "ifn" in token or "interferon" in token:
        return "IFN-alpha"
    if "mx" in token:
        return "Mx"
    if any(x in token for x in ("il1beta", "il1b", "interleukin1beta")):
        return "IL-1beta"
    if "il10" in token or "interleukin10" in token:
        return "IL-10"
    if "sod" in token:
        return "SOD"
    if "cat" in token:
        return "CAT"
    if "prv" in token or "pvr" in token or token == "s1" or (header and "s1" in token):
        return "S1"
    return None


def _io_read_xlsx(path):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(str(path))
    book = {}
    with zipfile.ZipFile(path) as archive:
        shared = []
        if "xl/sharedStrings.xml" in archive.namelist():
            root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            shared = ["".join(n.text or "" for n in item.findall(".//m:t", _IO_NS)) for item in root]
        relationships = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        paths = {}
        for relation in relationships:
            target = relation.attrib.get("Target", "")
            paths[relation.attrib["Id"]] = target.lstrip("/") if target.startswith("/") else posixpath.normpath(posixpath.join("xl", target))
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        for sheet in workbook.find("m:sheets", _IO_NS):
            source = paths[sheet.attrib[_IO_RID]]
            if source not in archive.namelist() or "worksheets/" not in source:
                continue
            rows = {}
            with archive.open(source) as handle:
                for _, row in ET.iterparse(handle, events=("end",)):
                    if row.tag != "{" + _IO_NS["m"] + "}row":
                        continue
                    values = {}
                    for cell in row.findall("m:c", _IO_NS):
                        address = cell.attrib.get("r", "")
                        col = re.sub(r"[0-9]", "", address)
                        kind = cell.attrib.get("t")
                        node = cell.find("m:v", _IO_NS)
                        if kind == "inlineStr":
                            value = "".join(n.text or "" for n in cell.findall(".//m:t", _IO_NS))
                        elif node is not None and node.text is not None:
                            if kind == "s":
                                value = shared[int(node.text)]
                            elif kind == "b":
                                value = node.text == "1"
                            else:
                                value = node.text
                        elif cell.find("m:f", _IO_NS) is not None:
                            value = "FORMULA_WITHOUT_CACHE"
                        else:
                            continue
                        if str(value).strip() != "":
                            values[col] = value
                    if values:
                        rows[int(row.attrib["r"])] = values
                    row.clear()
            book[sheet.attrib["name"]] = rows
    return book


def _io_ct_columns(headers):
    return [c for c, raw in headers.items()
            if re.match(r"^(ct|cq)", io_norm(raw))
            and not any(x in io_norm(raw) for x in ("mean", "media", "promedio", "average", "std", "sd", "range", "rango"))]


def _io_mapping(headers, kind):
    normalized = {c: io_norm(v) for c, v in headers.items()}
    if kind == "standard":
        nominal = [c for c, h in normalized.items() if h in {"nominal", "cantidadnominal", "copies", "copias", "copiesperreaction", "copiesperul", "copiasul", "copiasreaccion"}
                   or (("copies" in h or "copias" in h) and "log" not in h)]
        ct = _io_ct_columns(headers)
        return {"nominal": nominal[0], "ct": ct} if len(nominal) == 1 and ct else None
    meta = {field: next((c for c, n in normalized.items() if n in aliases), None) for field, aliases in _IO_META.items()}
    if not all(meta[k] for k in ("experiment", "week", "condition", "fish_id", "tissue")):
        return None
    gene_col = next((c for c, h in normalized.items() if h in {"gene", "gen", "target", "diana"}), None)
    ct = _io_ct_columns(headers)
    quantity = next((c for c, h in normalized.items() if h in {"quantity", "cantidad", "copies", "copias", "viralquantity", "viralload", "s1equivalents", "s1copies", "cargaviral"}), None)
    units = next((c for c, h in normalized.items() if h in {"unit", "units", "unidad", "unidades", "quantityunit"}), None)
    if gene_col and ct:
        assays = {"__tidy__": ct}
    elif kind == "expression":
        assays = defaultdict(list)
        for c in ct:
            gene = io_gene(headers[c], header=True)
            if gene in _IO_GENES:
                assays[gene].append(c)
        assays = dict(assays)
        if not assays:
            return None
    else:
        assays = {"S1": [c for c in ct if io_gene(headers[c], header=True) in (None, "S1")]}
        if not assays["S1"] and not quantity:
            return None
    if any(len(columns) > 3 for columns in assays.values()):
        raise ValueError("Se encontraron más de tres columnas Ct por ensayo; seleccione/mapee las réplicas explícitamente.")
    return {"meta": meta, "assays": assays, "gene": gene_col, "quantity": quantity, "units": units}


def _io_select_table(path, sheet, kind):
    book = _io_read_xlsx(path)
    if sheet is not None and sheet not in book:
        raise ValueError("No existe la hoja {!r}. Hojas: {}".format(sheet, ", ".join(book)))
    found = []
    for name, rows in book.items():
        if sheet is not None and name != sheet:
            continue
        for row, cells in rows.items():
            mapping = _io_mapping(cells, kind)
            if mapping:
                found.append((name, row, mapping))
                break
    if not found:
        raise ValueError("No se encontró una tabla compatible de {} con metadatos y Ct crudos. Hojas: {}".format(kind, ", ".join(book)))
    if len(found) > 1:
        raise TableSelectionError([x[0] for x in found], kind)
    name, header, mapping = found[0]
    return book[name], name, header, mapping


def _io_samples(path, sheet, kind):
    rows, name, header, mapping = _io_select_table(path, sheet, kind)
    records = []
    meta = mapping["meta"]
    for row, cells in rows.items():
        if row <= header:
            continue
        relevant = set(c for c in meta.values() if c)
        relevant.update(c for cols in mapping["assays"].values() for c in cols)
        if mapping["quantity"]:
            relevant.add(mapping["quantity"])
        if not any(c in cells for c in relevant):
            continue
        if _io_mapping(cells, kind):
            continue  # Repeated headers do not represent samples.
        context = "{}!{}".format(name, row)
        values = {k: cells.get(c) if c else None for k, c in meta.items()}
        experiment, week = io_number(values["experiment"]), io_number(values["week"])
        if not math.isfinite(experiment) or experiment < 1 or not experiment.is_integer():
            raise ValueError("Experimento inválido en {}.".format(context))
        if not math.isfinite(week) or week < 0:
            raise ValueError("Semana inválida en {}.".format(context))
        missing_tank = io_norm(values["tank"]) in {"", "na", "nan", "none", "null", "unknown", "desconocido"}
        base = {"experiment": int(experiment), "tank": "UNKNOWN" if missing_tank else io_identifier(values["tank"], "tanque", context),
                "week": int(week) if week.is_integer() else week,
                "condition": io_condition(values["condition"]),
                "fish_id": io_identifier(values["fish_id"], "identificador de pez", context),
                "tissue": io_tissue(values["tissue"]), "tank_missing": bool(missing_tank),
                "condition_original": values["condition"], "tissue_original": values["tissue"],
                "source": "{}|{}".format(Path(path).name, context),
                "source_file": str(Path(path).resolve()), "source_sheet": name, "source_row": row}
        for mapped_gene, columns in mapping["assays"].items():
            gene = io_gene(cells.get(mapping["gene"])) if mapped_gene == "__tidy__" else mapped_gene
            if gene is None:
                raise ValueError("Gen no reconocido en {}: {!r}.".format(context, cells.get(mapping["gene"])))
            if kind == "viral" and gene != "S1":
                continue
            if kind == "expression" and gene == "S1":
                continue
            raw = [cells.get(c) for c in columns]
            raw += [None] * (3 - len(raw))
            parsed = [io_ct(x) for x in raw]
            states = [x[1] for x in parsed]
            finite = [x[0] for x in parsed if x[1] == "numeric"]
            r = dict(base, gene=gene, raw_ct=raw, ct_states=states,
                     ct_mean=float(np.mean(finite)) if finite else np.nan,
                     ct_sd=float(np.std(finite, ddof=1)) if len(finite) >= 2 else np.nan,
                     ct_range=float(np.ptp(finite)) if finite else np.nan,
                     n_ct=len(finite), n_undetermined=states.count("undetermined"),
                     n_missing=states.count("missing"), invalid_ct=states.count("invalid"),
                     complete_ct=all(s == "numeric" for s in states),
                     n_ct_expected=3, ct_columns=list(columns),
                     source_cells=["{}{}".format(c, row) for c in columns])
            for index, (ct, _) in enumerate(parsed, 1):
                r["ct{}".format(index)] = ct
            r["quantity"] = io_number(cells.get(mapping["quantity"])) if mapping["quantity"] else np.nan
            r["quantity_unit"] = str(cells.get(mapping["units"], "")).strip() if mapping["units"] else ""
            records.append(r)
    if not records:
        raise ValueError("No hay registros analizables en {}.".format(name))
    df = pd.DataFrame(records)
    keys = ["experiment", "tank", "week", "condition", "fish_id", "tissue", "gene"]
    duplicate = df.duplicated(keys, keep=False)
    if duplicate.any():
        raise ValueError("Claves de muestra/gen duplicadas: {}".format("; ".join(df.loc[duplicate, "source"].head(8))))
    info = {"sheet": name, "header_row": header, "mapping": mapping,
            "n_records": len(df), "n_samples": len(df[keys[:-1]].drop_duplicates()),
            "genes": sorted(df.gene.unique().tolist()), "weeks": sorted(df.week.unique().tolist()),
            "n_tank_missing": int(df.tank_missing.sum()),
            "n_incomplete_ct": int((~df.complete_ct).sum()),
            "ct_states": {state: int(df.ct_states.map(lambda ss: ss.count(state)).sum())
                          for state in ("numeric", "missing", "undetermined", "invalid")},
            "warnings": ["Hay muestras sin identificador de tanque; UNKNOWN no representa una réplica independiente."] if df.tank_missing.any() else []}
    return df, info


def load_expression(path, sheet=None):
    return _io_samples(path, sheet, "expression")


def load_viral(path, sheet=None):
    return _io_samples(path, sheet, "viral")


def load_standard(path, sheet=None):
    rows, name, header, mapping = _io_select_table(path, sheet, "standard")
    records = []
    nominal_header = io_norm(rows[header][mapping["nominal"]])
    unit = "copies_per_ul" if "ul" in nominal_header else ("copies_per_reaction" if "reaction" in nominal_header or "reaccion" in nominal_header else "unknown")
    for row, cells in rows.items():
        if row <= header or mapping["nominal"] not in cells:
            continue
        if _io_mapping(cells, "standard"):
            continue
        nominal = io_number(cells.get(mapping["nominal"]))
        if not math.isfinite(nominal) or nominal <= 0:
            raise ValueError("Concentración estándar inválida en {}!{}.".format(name, row))
        for replica, col in enumerate(mapping["ct"], 1):
            raw = cells.get(col)
            ct, state = io_ct(raw)
            records.append({"nominal": nominal, "ct": ct, "ct_raw": raw, "ct_status": state,
                            "replicate": replica, "source": "{}|{}!{}{}".format(Path(path).name, name, col, row),
                            "source_sheet": name, "source_row": row, "standard_unit": unit})
    if not records:
        raise ValueError("No se encontraron mediciones de curva estándar.")
    df = pd.DataFrame(records)
    df.attrs.update(sheet=name, header_row=header, standard_unit=unit)
    return df


"""Temporal inference and descriptive AUC for independent destructive samples.

Input is ONE row per biological fish/tissue/gene/time (never technical wells).
Duplicate fish keys raise an error; aggregation must be explicit upstream.
All tests use ``value``; AUC uses ``linear_value``. No calibration is performed.
"""

import hashlib
import inspect
import json
import math
import warnings

import numpy as np
import pandas as pd
from scipy import stats


EXPECTED_WEEKS = (0, 1, 2, 4, 6, 8, 10, 12)
CONDITIONS = ("IP", "COH", "MOCK", "MOCK_COH")
BASE_KEYS = ["experiment", "tissue", "gene"]
COHORT_KEYS = BASE_KEYS + ["condition", "week"]
FISH_KEYS = COHORT_KEYS + ["tank", "fish_id"]


def holm_adjust(pvalues):
    """Holm step-down, including unestimable planned tests as internal p=1.

    The returned array includes those placeholders. Callers keep NE output p
    values missing and expose the placeholder in ``p_for_adjustment``.
    """
    p = np.asarray(list(pvalues), dtype=float)
    if not len(p):
        return p
    p = np.where(np.isfinite(p), p, 1.0)
    if ((p < 0) | (p > 1)).any():
        raise ValueError("p values must be between zero and one.")
    order = np.argsort(p, kind="mergesort")
    adjusted = np.minimum(1.0, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    out = np.empty_like(adjusted)
    out[order] = adjusted
    return out


def _validate_options(unit, expected_weeks, baseline=None, alpha=.05):
    if unit not in ("tank", "fish_exploratory"):
        raise ValueError("unit must be 'tank' or 'fish_exploratory'.")
    grid = sorted(set(float(w) for w in expected_weeks))
    if len(grid) < 2 or not np.isfinite(grid).all():
        raise ValueError("Expected weeks must contain at least two distinct finite times.")
    if baseline is not None and float(baseline) not in grid:
        raise ValueError("Baseline must be present in expected_weeks.")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between zero and one.")
    return grid


def _truth(value):
    if pd.isna(value):
        return False
    if isinstance(value, str):
        return value.strip().lower() in ("true", "yes", "si", "sí", "1")
    return bool(value)


def _prepare(df):
    required = set(FISH_KEYS + ["value", "linear_value", "eligible"])
    absent = required.difference(df.columns)
    if absent:
        raise ValueError("Missing input columns: " + ", ".join(sorted(absent)))
    source = df.copy()
    if source.empty:
        return source.assign(n_source_rows=pd.Series(dtype=int),
                             n_duplicate_rows=pd.Series(dtype=int),
                             eligible_stats=pd.Series(dtype=bool),
                             eligible_linear=pd.Series(dtype=bool))
    for c in ("week", "value", "linear_value"):
        source[c] = pd.to_numeric(source[c], errors="coerce")
    if source.week.isna().any():
        raise ValueError("Every source row needs a numeric sampling week.")
    if source[BASE_KEYS + ["condition"]].isna().any().any():
        raise ValueError("experiment, tissue, gene and condition must be recorded.")
    unexpected = set(source.condition).difference(CONDITIONS)
    if unexpected:
        raise ValueError("Unknown condition labels: " + ", ".join(map(str, sorted(unexpected))))
    duplicates = source.duplicated(FISH_KEYS, keep=False)
    if duplicates.any():
        raise ValueError("Duplicate biological fish keys: {} source rows. Resolve duplicate records or "
                         "average technical replicates explicitly upstream before inference.".format(int(duplicates.sum())))
    source["eligible"] = source.eligible.map(_truth)
    # These conditions are independent: gene/viral tests need a finite value;
    # AUC needs a finite nonnegative quantity on its stated linear scale.
    source["_v"] = source.value.where(source.eligible & np.isfinite(source.value))
    source["_l"] = source.linear_value.where(source.eligible & np.isfinite(source.linear_value)
                                             & (source.linear_value >= 0))
    rows = []
    for keys, group in source.groupby(FISH_KEYS, dropna=False, sort=False):
        row = dict(zip(FISH_KEYS, keys))
        row.update(value=float(group._v.mean()), linear_value=float(group._l.mean()),
                   eligible=bool(group.eligible.any()), n_source_rows=len(group),
                   n_duplicate_rows=len(group) - 1)
        known_fish = pd.notna(row["fish_id"]) and str(row["fish_id"]).strip() != ""
        row["eligible_stats"] = bool(known_fish and np.isfinite(row["value"]))
        row["eligible_linear"] = bool(known_fish and np.isfinite(row["linear_value"]))
        rows.append(row)
    return pd.DataFrame(rows)


def _known_tank(series):
    tokens = series.astype(str).str.strip().str.casefold()
    return series.notna() & ~tokens.isin(["", "unknown", "na", "nan", "none", "null", "n/a", "<na>"])


def _units(fish, unit, metric="value"):
    flag = "eligible_stats" if metric == "value" else "eligible_linear"
    valid = fish[fish[flag]].copy()
    if unit == "tank":
        valid = valid[_known_tank(valid.tank)]
        if valid.empty:
            return pd.DataFrame(columns=COHORT_KEYS + ["tank", "estimate", "linear_estimate", "n_fish"])
        return valid.groupby(COHORT_KEYS + ["tank"], dropna=False, sort=False).agg(
            estimate=(metric, "mean"), linear_estimate=("linear_value", "mean"),
            n_fish=("fish_id", "size")).reset_index()
    if valid.empty:
        return pd.DataFrame(columns=COHORT_KEYS + ["tank", "fish_id", "estimate", "linear_estimate", "n_fish"])
    valid = valid.rename(columns={metric: "estimate"})
    # Do not duplicate a renamed linear_value column.
    valid["linear_estimate"] = valid.estimate if metric == "linear_value" else valid.linear_value
    valid["n_fish"] = 1
    return valid


def _family_id(base, condition):
    return "|".join(str(base[k]) for k in BASE_KEYS) + "|" + str(condition)


def _context(base, condition, unit):
    row = dict(base)
    row.update(condition=condition, unit=unit,
               scope="tank_level" if unit == "tank" else "exploratory_fish_conditional_on_sampled_tanks",
               family_id=_family_id(base, condition))
    return row


def _reason_join(items):
    return "; ".join(dict.fromkeys(x for x in items if x))


def _reuse_tanks(groups):
    appearances = {}
    for label, group in groups.items():
        for tank in group.loc[_known_tank(group.tank), "tank"].astype(str).unique():
            appearances.setdefault(tank, set()).add(label)
    return sorted(tank for tank, labels in appearances.items() if len(labels) > 1)


def _diagnostic_warnings(groups, unit, rank_test=False):
    notes = []
    sizes = [len(group) for group in groups.values() if len(group)]
    if sizes and min(sizes) < 5:
        notes.append("small_n_per_group" + ("; Kruskal-Wallis asymptotic approximation may be inaccurate" if rank_test else ""))
    reused = _reuse_tanks(groups)
    if unit == "fish_exploratory":
        notes.append("exploratory only: fish within tanks are not independent treatment replicates")
        if reused:
            notes.append("sampled tanks reused across weeks")
        if any(group.loc[_known_tank(group.tank), "tank"].nunique() < 2 for group in groups.values() if len(group)):
            notes.append("one or unknown tank in at least one time group; tank and time/treatment inference limited")
    return _reason_join(notes)


def _independence_reason(groups, unit):
    reused = _reuse_tanks(groups)
    if unit == "tank" and reused:
        return "nonindependent_tanks_reused_across_groups: " + ",".join(reused)
    return ""


def _base_sets(fish):
    if fish.empty:
        return []
    return [(dict(zip(BASE_KEYS, keys)), group) for keys, group in
            fish.groupby(BASE_KEYS, dropna=False, sort=True)]


def _filter_base(frame, base):
    if frame.empty:
        return frame.copy()
    mask = np.ones(len(frame), dtype=bool)
    for key, value in base.items():
        mask &= frame[key].eq(value).to_numpy()
    return frame.loc[mask]


def _summary(fish, units, unit, grid, metric="value"):
    rows = []
    flag = "eligible_stats" if metric == "value" else "eligible_linear"
    for base, raw in _base_sets(fish):
        ub = _filter_base(units, base)
        all_weeks = sorted(set(grid).union(raw.week.tolist()))
        for condition in CONDITIONS:
            for week in all_weeks:
                f = raw[(raw.condition == condition) & (raw.week == week)]
                g = ub[(ub.condition == condition) & (ub.week == week)]
                selected = f[f[flag]]
                if unit == "tank":
                    selected = selected[_known_tank(selected.tank)]
                values = g.estimate.to_numpy(float)
                finite_linear = g.linear_estimate.dropna().to_numpy(float)
                row = _context(base, condition, unit)
                row.update(week=week, planned=week in grid, n_fish_total=len(f),
                           n_fish_eligible=len(selected), n_units=len(g),
                           n_tanks_total=int(f.loc[_known_tank(f.tank), "tank"].nunique()),
                           n_tanks_eligible=int(selected.loc[_known_tank(selected.tank), "tank"].nunique()),
                           n_duplicate_rows_collapsed=int(f.n_duplicate_rows.sum()),
                           n_records_total=int(f.n_source_rows.sum()),
                           n_units_linear=len(finite_linear),
                           mean=float(np.mean(values)) if len(values) else np.nan,
                           sd=float(np.std(values, ddof=1)) if len(values) > 1 else np.nan,
                           sem=float(stats.sem(values)) if len(values) > 1 else np.nan,
                           median=float(np.median(values)) if len(values) else np.nan,
                           mean_linear=float(np.mean(finite_linear)) if len(finite_linear) else np.nan,
                           sd_linear=float(np.std(finite_linear, ddof=1)) if len(finite_linear) > 1 else np.nan,
                           partial=bool(len(selected) < len(f)),
                           status="ok" if len(g) else "NE",
                           reason="" if len(g) else "no_eligible_data" if len(f) else "missing_group_time",
                           warning="")
                rows.append(row)
    return pd.DataFrame(rows)


def _empty_test(base, condition, unit, method):
    row = _context(base, condition, unit)
    row.update(method=method, status="NE", reason="", warning="", statistic=np.nan,
               p_raw=np.nan, p_adjusted=np.nan, n_groups=0, n_total=0)
    return row


def _contrast(base, condition, unit, week, baseline, control, sample, method):
    row = _empty_test(base, condition, unit, method)
    x, y = sample.estimate.to_numpy(float), control.estimate.to_numpy(float)
    row.update(week=week, baseline=baseline, n_comparison=len(x), n_baseline=len(y),
               n_groups=int(bool(len(x))) + int(bool(len(y))), n_total=len(x) + len(y),
               mean_comparison=float(np.mean(x)) if len(x) else np.nan,
               mean_baseline=float(np.mean(y)) if len(y) else np.nan,
               mean_diff=float(np.mean(x) - np.mean(y)) if len(x) and len(y) else np.nan,
               log2fold=np.nan, fold_change=np.nan, rank_biserial=np.nan,
               p_dunnett_numerical=np.nan,
               ci_low=np.nan, ci_high=np.nan, ci_method="", ci_confidence_level=np.nan,
               df_residual=np.nan,
               n_tanks_comparison=int(sample.loc[_known_tank(sample.tank), "tank"].nunique()),
               n_tanks_baseline=int(control.loc[_known_tank(control.tank), "tank"].nunique()))
    reasons = []
    if len(y) < 2:
        reasons.append("baseline_n_lt_2")
    if len(x) < 2:
        reasons.append("comparison_missing" if not len(x) else "comparison_n_lt_2")
    row["reason"] = _reason_join(reasons)
    return row


def _normality_and_variance(samples, alpha):
    residuals = np.concatenate([x - np.mean(x) for x in samples])
    result = {"shapiro_w": np.nan, "shapiro_p": np.nan, "levene_statistic": np.nan,
              "levene_p": np.nan, "normality_flag": False, "variance_flag": False,
              "diagnostic_note": ""}
    notes = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if len(residuals) >= 3 and np.ptp(residuals) > 0:
            sh = stats.shapiro(residuals)
            result.update(shapiro_w=float(sh.statistic), shapiro_p=float(sh.pvalue),
                          normality_flag=bool(sh.pvalue < alpha))
            if len(residuals) > 5000:
                notes.append("Shapiro p approximate for n>5000")
        else:
            notes.append("Shapiro not estimable")
        if len(samples) > 1:
            lev = stats.levene(*samples, center="median")
            if np.isfinite(lev.statistic) and np.isfinite(lev.pvalue):
                result.update(levene_statistic=float(lev.statistic), levene_p=float(lev.pvalue),
                              variance_flag=bool(lev.pvalue < alpha))
            else:
                notes.append("Levene not estimable")
    result["diagnostic_note"] = _reason_join(notes)
    return result


def _stable_seed(seed, family_id):
    offset = int.from_bytes(hashlib.sha256(family_id.encode("utf-8")).digest()[:4], "little")
    return (int(seed) + offset) % (2 ** 32)


def _dunnett_call(samples, control, seed):
    if not hasattr(stats, "dunnett"):
        raise RuntimeError("scipy.stats.dunnett requires scipy>=1.11")
    keyword = "rng" if "rng" in inspect.signature(stats.dunnett).parameters else "random_state"
    return stats.dunnett(*samples, control=control, alternative="two-sided", **{keyword: seed})


def analyze_genes(df, design="temporal", unit="tank", baseline=0, alpha=.05,
                  seed=20261120, expected_weeks=EXPECTED_WEEKS):
    """One-way time ANOVA and Dunnett comparisons to baseline on log2 scale.

    All seven planned comparisons remain in the output. Dunnett adjusts only
    estimable contrasts; planned and estimable family sizes are explicit.
    Omnibus ANOVA uses baseline and the same estimable comparison groups.
    Normality and variance diagnostics never silently change the chosen test.
    """
    if design != "temporal":
        raise ValueError("This implementation supports the requested temporal design only.")
    grid = _validate_options(unit, expected_weeks, baseline, alpha)
    comparisons = [w for w in grid if w != float(baseline)]
    fish = _prepare(df)
    units = _units(fish, unit)
    summary = _summary(fish, units, unit, grid)
    omnibus, contrasts = [], []
    for base, raw in _base_sets(fish):
        ub = _filter_base(units, base)
        for condition in CONDITIONS:
            family = ub[ub.condition == condition]
            byweek = {w: family[family.week == w] for w in grid}
            control = byweek[float(baseline)]
            rows = [_contrast(base, condition, unit, w, baseline, control, byweek[w], "Dunnett two-sided")
                    for w in comparisons]
            eligible_weeks = [w for w in comparisons if len(byweek[w]) >= 2]
            tested = {float(baseline): control}
            tested.update({w: byweek[w] for w in eligible_weeks})
            row = _empty_test(base, condition, unit, "one-way ANOVA time")
            row.update(baseline=baseline, n_groups_planned=len(grid), n_groups=len(tested),
                       groups_tested=json.dumps(list(tested)), n_total=sum(len(g) for g in tested.values()),
                       family_size_planned=len(comparisons), family_size_estimable=len(eligible_weeks) if len(control) >= 2 else 0,
                       df_between=np.nan, df_residual=np.nan, shapiro_w=np.nan, shapiro_p=np.nan,
                       levene_statistic=np.nan, levene_p=np.nan, normality_flag=False,
                       variance_flag=False, diagnostic_note="")
            reasons = []
            if len(control) < 2:
                reasons.append("baseline_n_lt_2")
            if not eligible_weeks:
                reasons.append("no_comparison_with_n_ge_2")
            independence = _independence_reason(tested, unit)
            if independence:
                reasons.append(independence)
            row["warning"] = _diagnostic_warnings(tested, unit)
            if len(eligible_weeks) != len(comparisons):
                row["warning"] = _reason_join([row["warning"], "partial family: only estimable comparisons included in ANOVA/Dunnett"])
            for contrast in rows:
                contrast.update(family_size_planned=len(comparisons),
                                family_size_estimable=len(eligible_weeks) if len(control) >= 2 else 0,
                                adjustment="Dunnett across estimable comparisons to baseline",
                                warning=row["warning"], significant=False)
                contrast["log2fold"] = contrast["mean_diff"]
                with np.errstate(over="ignore", invalid="ignore"):
                    contrast["fold_change"] = float(np.exp2(contrast["mean_diff"]))
            arrays = [g.estimate.to_numpy(float) for g in tested.values()]
            if not reasons:
                within_sse = sum(float(np.sum((x - np.mean(x)) ** 2)) for x in arrays)
                if within_sse == 0:
                    reasons.append("zero_within_group_variance")
            if not reasons:
                row.update(_normality_and_variance(arrays, alpha))
                result = stats.f_oneway(*arrays)
                if np.isfinite(result.statistic) and np.isfinite(result.pvalue):
                    row.update(statistic=float(result.statistic), p_raw=float(result.pvalue),
                               status="ok" if len(eligible_weeks) == len(comparisons) else "ok_partial_family",
                               df_between=len(arrays) - 1, df_residual=sum(map(len, arrays)) - len(arrays))
                else:
                    reasons.append("ANOVA_not_finite")
            if reasons:
                row["reason"] = _reason_join(reasons)
                for contrast in rows:
                    contrast["reason"] = _reason_join([contrast["reason"], row["reason"]])
            else:
                usable = [c for c in rows if c["week"] in eligible_weeks]
                sample_arrays = [byweek[c["week"]].estimate.to_numpy(float) for c in usable]
                control_array = control.estimate.to_numpy(float)
                try:
                    if len(usable) == 1:
                        result = stats.ttest_ind(sample_arrays[0], control_array, equal_var=True,
                                                 alternative="two-sided")
                        statistics = [float(result.statistic)]
                        p_adjusted = [float(result.pvalue)]
                        sem = math.sqrt((sum(np.sum((x - np.mean(x)) ** 2) for x in arrays) /
                                         row["df_residual"]) * (1 / len(sample_arrays[0]) + 1 / len(control_array)))
                        margin = float(stats.t.ppf(1 - alpha / 2, row["df_residual"])) * sem
                        lows = [usable[0]["mean_diff"] - margin]
                        highs = [usable[0]["mean_diff"] + margin]
                        usable[0]["method"] = "Dunnett one contrast (equivalent to pooled two-sample t)"
                    else:
                        result = _dunnett_call(sample_arrays, control_array,
                                              _stable_seed(seed, row["family_id"]))
                        statistics = np.atleast_1d(result.statistic)
                        p_adjusted = np.atleast_1d(result.pvalue)
                        interval = result.confidence_interval(confidence_level=1 - alpha)
                        lows, highs = np.atleast_1d(interval.low), np.atleast_1d(interval.high)
                    for c, stat, adjusted, low, high in zip(usable, statistics, p_adjusted, lows, highs):
                        raw_p = 2 * stats.t.sf(abs(stat), row["df_residual"])
                        c["p_dunnett_numerical"] = float(adjusted)
                        c["ci_method"] = ("Pooled t; one contrast" if len(usable) == 1
                                          else "Dunnett simultaneous confidence interval")
                        # Numerical multivariate-t integration may return zero
                        # or less than the unadjusted p in extreme tails. Use a
                        # conservative familywise-valid bound in that case,
                        # and identify the fallback rather than mislabel it.
                        if adjusted < raw_p:
                            adjusted = min(1., len(usable) * float(raw_p))
                            c["adjustment"] = "Bonferroni conservative fallback for unstable Dunnett numerical tail"
                            c["method"] = "Conservative Bonferroni fallback after unstable Dunnett integration"
                            c["warning"] = _reason_join([c["warning"], "Dunnett numerical p was below unadjusted p; conservative bound reported"])
                            mse = within_sse / row["df_residual"]
                            se = math.sqrt(mse * (1 / c["n_comparison"] + 1 / c["n_baseline"]))
                            margin = float(stats.t.ppf(1 - alpha / (2 * len(usable)),
                                                       row["df_residual"])) * se
                            low, high = c["mean_diff"] - margin, c["mean_diff"] + margin
                            c["ci_method"] = "Bonferroni simultaneous confidence interval; numerical fallback"
                        c.update(statistic=float(stat), p_raw=float(raw_p), p_adjusted=float(adjusted),
                                 df_residual=row["df_residual"], ci_low=float(low), ci_high=float(high),
                                 ci_confidence_level=1 - alpha,
                                 status="ok" if len(eligible_weeks) == len(comparisons) else "ok_partial_family",
                                 reason="", significant=bool(adjusted < alpha))
                except (ValueError, RuntimeError, AttributeError, FloatingPointError) as exc:
                    for c in usable:
                        c["reason"] = "Dunnett_not_estimable: " + str(exc)
            omnibus.append(row)
            contrasts.extend(rows)
    return {"anova": pd.DataFrame(omnibus), "dunnett": pd.DataFrame(contrasts), "resumen": summary}


def analyze_viral(df, design="temporal", unit="tank", baseline=0, alpha=.05,
                  seed=20261120, expected_weeks=EXPECTED_WEEKS):
    """Temporal Kruskal-Wallis and planned two-sided MW comparisons to baseline.

    ``value`` may be Ct or log10 quantity. Positive rank-biserial means the
    comparison week has larger *input value* than baseline, not necessarily
    larger viral load. Caller must label Ct direction correctly.
    """
    if design != "temporal":
        raise ValueError("This implementation supports the requested temporal design only.")
    grid = _validate_options(unit, expected_weeks, baseline, alpha)
    comparisons = [w for w in grid if w != float(baseline)]
    fish = _prepare(df)
    units = _units(fish, unit)
    summary = _summary(fish, units, unit, grid)
    omnibus, contrasts = [], []
    for base, raw in _base_sets(fish):
        ub = _filter_base(units, base)
        for condition in CONDITIONS:
            family = ub[ub.condition == condition]
            byweek = {w: family[family.week == w] for w in grid}
            control = byweek[float(baseline)]
            tested = {w: g for w, g in byweek.items() if len(g) >= 2}
            row = _empty_test(base, condition, unit, "Kruskal-Wallis time")
            row.update(baseline=baseline, n_groups_planned=len(grid), n_groups=len(tested),
                       groups_tested=json.dumps(list(tested)), n_total=sum(len(g) for g in tested.values()),
                       df_between=max(0, len(tested) - 1))
            reasons = []
            if len(control) < 2:
                reasons.append("baseline_n_lt_2")
            if len(tested) < 2:
                reasons.append("fewer_than_two_groups_with_n_ge_2")
            independence = _independence_reason(tested, unit)
            if independence:
                reasons.append(independence)
            row["warning"] = _diagnostic_warnings(tested, unit, rank_test=True)
            if len(tested) != len(grid):
                row["warning"] = _reason_join([row["warning"], "partial omnibus: groups with n<2 excluded and listed separately"])
            if not reasons:
                arrays = [g.estimate.to_numpy(float) for g in tested.values()]
                combined = np.concatenate(arrays)
                if np.ptp(combined) == 0:
                    row.update(statistic=0., p_raw=1., status="ok", warning=_reason_join([
                        row["warning"], "all values identical; H=0 and p=1 by convention"]))
                else:
                    result = stats.kruskal(*arrays, nan_policy="raise")
                    row.update(statistic=float(result.statistic), p_raw=float(result.pvalue),
                               status="ok" if len(tested) == len(grid) else "ok_partial_family")
            else:
                row["reason"] = _reason_join(reasons)
            omnibus.append(row)
            family_rows = []
            for week in comparisons:
                sample = byweek[week]
                c = _contrast(base, condition, unit, week, baseline, control, sample,
                              "Mann-Whitney U two-sided")
                pair = {float(baseline): control, week: sample}
                c["reason"] = _reason_join([c["reason"], _independence_reason(pair, unit)])
                c.update(warning=_diagnostic_warnings(pair, unit),
                         adjustment="Holm across all planned comparisons to baseline",
                         family_size_planned=len(comparisons), p_for_adjustment=1.,
                         significant=False, mw_method="not_run", ties_present=False)
                if not c["reason"]:
                    x, y = sample.estimate.to_numpy(float), control.estimate.to_numpy(float)
                    together = np.concatenate([x, y])
                    ties = len(np.unique(together)) < len(together)
                    method = "exact" if not ties and min(len(x), len(y)) <= 8 else "asymptotic"
                    result = stats.mannwhitneyu(x, y, alternative="two-sided", method=method,
                                               use_continuity=True)
                    c.update(statistic=float(result.statistic), p_raw=float(result.pvalue),
                             rank_biserial=float(2 * result.statistic / (len(x) * len(y)) - 1),
                             status="ok", mw_method=method, ties_present=ties,
                             p_for_adjustment=float(result.pvalue))
                family_rows.append(c)
            adjusted = holm_adjust([c["p_for_adjustment"] for c in family_rows])
            estimable = sum(c["status"] == "ok" for c in family_rows)
            for c, p_adj in zip(family_rows, adjusted):
                c["family_size_estimable"] = estimable
                if c["status"] == "ok":
                    c["p_adjusted"] = float(p_adj)
                    c["significant"] = bool(p_adj < alpha)
            contrasts.extend(family_rows)
    return {"kruskal": pd.DataFrame(omnibus), "mannwhitney": pd.DataFrame(contrasts), "resumen": summary}


def compute_auc(df, expected_weeks=EXPECTED_WEEKS, unit="tank", baseline=0,
                alpha=.05, seed=20261120, **kwargs):
    """Descriptive AUC of group trajectories on the supplied linear scale.

    At each time, tank means receive equal weight for unit='tank'; exploratory
    fish mode weights fish equally. Destructive samples are NOT connected as
    individual fish trajectories and no AUC p value is computed. Missing time
    points are never bridged; the complete-window AUC is NE unless every point
    on the requested common grid is observed. Covered adjacent intervals are
    reported separately as observed_covered_auc and coverage_duration.
    """
    grid = _validate_options(unit, expected_weeks, baseline, alpha)
    fish = _prepare(df)
    units = _units(fish, unit, metric="linear_value")
    trajectories = _summary(fish, units, unit, grid, metric="linear_value")
    rows = []
    for base, raw in _base_sets(fish):
        tb = _filter_base(trajectories, base)
        for condition in CONDITIONS:
            tr = tb[(tb.condition == condition) & tb.week.isin(grid)].set_index("week").reindex(grid)
            y = tr["mean"].to_numpy(float)
            known = np.isfinite(y)
            adjacent = known[:-1] & known[1:]
            durations = np.diff(np.asarray(grid, dtype=float))
            areas = (y[:-1] + y[1:]) * durations / 2
            area_covered = float(np.sum(areas[adjacent])) if adjacent.any() else np.nan
            duration_covered = float(np.sum(durations[adjacent]))
            complete = bool(known.all())
            row = _context(base, condition, unit)
            row.update(method="trapezoidal group trajectory, linear scale; descriptive only",
                       status="ok" if complete else "NE",
                       reason="" if complete else "incomplete_common_time_grid",
                       warning="Destructive samples: no individual-fish longitudinal AUC or AUC inference",
                       auc=area_covered if complete else np.nan,
                       observed_covered_auc=area_covered, coverage_duration=duration_covered,
                       expected_duration=float(grid[-1] - grid[0]),
                       coverage_fraction=duration_covered / (grid[-1] - grid[0]),
                       window_start=grid[0], window_end=grid[-1],
                       expected_weeks=json.dumps(grid),
                       observed_weeks=json.dumps([w for w, present in zip(grid, known) if present]),
                       missing_weeks=json.dumps([w for w, present in zip(grid, known) if not present]),
                       observed_segments=json.dumps([[grid[i], grid[i + 1]] for i in range(len(adjacent)) if adjacent[i]]),
                       n_points_expected=len(grid), n_points_observed=int(known.sum()),
                       n_fish_total=int(tr.n_fish_total.sum()), n_fish_eligible=int(tr.n_fish_eligible.sum()),
                       n_partial_timepoints=int(tr.partial.fillna(False).sum()),
                       n_units_min=int(tr.n_units.min()), n_units_max=int(tr.n_units.max()),
                       time_averaged_value=area_covered / (grid[-1] - grid[0]) if complete else np.nan,
                       p_raw=np.nan, p_adjusted=np.nan)
            if unit == "fish_exploratory":
                row["warning"] += "; fish-weighted exploratory trajectory conditional on sampled tanks"
            if row["n_partial_timepoints"]:
                row["warning"] += "; one or more time means use only eligible fish; effective counts are reported"
            rows.append(row)
    if not trajectories.empty:
        trajectories = trajectories.rename(columns={"mean": "trajectory_value"})
        trajectories["mean_linear"] = trajectories.trajectory_value
        trajectories["auc_inference"] = "none; destructive samples"
    return {"auc": pd.DataFrame(rows), "trayectorias": trajectories}


def export_results(outdir, tables, metadata):
    """Export complete numeric tables and compact editable English Word matrices.

    This function formats existing results. It never performs tests, fills in
    unavailable p values, or replaces an incomplete AUC with a partial AUC.
    All dependencies are imported locally for standalone-script integration.
    """
    import json
    import math
    import re
    from pathlib import Path
    import pandas as pd
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter
    from docx import Document
    from docx.enum.section import WD_ORIENT
    from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Inches, Pt, RGBColor

    target = Path(outdir).expanduser()
    target.mkdir(parents=True, exist_ok=True)
    csv_dir = target / 'tablas_csv'
    csv_dir.mkdir(exist_ok=True)
    outputs = []
    frames = {str(name): frame.copy() for name, frame in tables.items()}
    if any(not isinstance(frame, pd.DataFrame) for frame in frames.values()):
        raise TypeError('Every exported table must be a pandas DataFrame.')

    def finite(value):
        try:
            return math.isfinite(float(value))
        except (TypeError, ValueError):
            return False

    def text(value, missing='—'):
        if value is None:
            return missing
        result = str(value).strip()
        return missing if result.lower() in ('', 'nan', 'none', '<na>') else result

    def identifier(value):
        if finite(value):
            return '{:g}'.format(float(value))
        return text(value, '')

    def fmt(value, missing='NE'):
        if not finite(value):
            return missing
        value = float(value)
        if value == 0:
            return '0'
        return '{:.3g}'.format(value) if .001 <= abs(value) < 10000 else '{:.2e}'.format(value)

    def fp(value):
        if not finite(value):
            return 'NE'
        value = float(value)
        if not 0 <= value <= 1:
            raise ValueError('A p value outside [0, 1] cannot be reported.')
        if value == 0:
            return '0'
        return '{:.2e}'.format(value) if value < .0001 else '{:.4f}'.format(value)

    def frame(name):
        return frames.get(name, pd.DataFrame())

    def records(name):
        return frame(name).to_dict('records')

    stat_names = ['genes_anova', 'genes_dunnett', 'viral_kruskal', 'viral_mannwhitney']
    # Exact reasons are preserved in a separate audit, including every family
    # and comparison with an unavailable numerical p value.
    audit = []
    for name in stat_names:
        p_column = 'p_adjusted' if name in ('genes_dunnett', 'viral_mannwhitney') else 'p_raw'
        for row in records(name):
            if not finite(row.get(p_column)):
                entry = dict(row)
                entry['source_table'] = name
                audit.append(entry)
    for row in records('auc'):
        if not finite(row.get('auc')):
            entry = dict(row)
            entry['source_table'] = 'auc'
            audit.append(entry)
    frames['auditoria_no_estimables'] = pd.DataFrame(audit) if audit else pd.DataFrame(
        columns=['source_table', 'experiment', 'tissue', 'gene', 'condition', 'week', 'status', 'reason'])

    def safe_name(name, used, max_length):
        base = re.sub(r'[^A-Za-z0-9_\-]+', '_', str(name)).strip('_') or 'table'
        candidate, counter = base[:max_length], 2
        while candidate.lower() in used:
            suffix = '_' + str(counter)
            candidate = base[:max_length - len(suffix)] + suffix
            counter += 1
        used.add(candidate.lower())
        return candidate

    names, used = {}, set()
    for name, data in frames.items():
        filename = safe_name(name, used, 90) + '.csv'
        path = csv_dir / filename
        # Do not format or round p values in machine-readable outputs.
        data.to_csv(path, index=False, encoding='utf-8-sig')
        outputs.append(path)
        names[name] = filename

    metadata_path = target / 'Metadatos_analisis.json'
    metadata_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2, default=str), encoding='utf-8')
    outputs.append(metadata_path)
    workbook_path = target / 'Resultados_estadisticos_PRV3.xlsx'
    sheet_names, used = {}, set()
    with pd.ExcelWriter(workbook_path, engine='openpyxl') as writer:
        intro = [
            ('Purpose', 'Complete numerical tables underlying the Word matrices'),
            ('Analysis unit', str(metadata.get('unit', 'not specified'))),
            ('Baseline', str(metadata.get('baseline', 0))),
            ('P values', 'Numeric values are preserved; blank cells are unavailable results, not non-significant results.'),
            ('Gene comparisons', 'Dunnett-adjusted p values versus baseline; explicitly tagged conservative Bonferroni bounds replace unstable numerical tails when needed.'),
            ('Viral comparisons', 'Mann-Whitney p values adjusted by Holm within each family'),
            ('AUC', 'Full-window AUC and observed-covered AUC are separate endpoints; missing intervals are not filled.'),
        ]
        intro += [('Metadata ' + str(key), json.dumps(value, ensure_ascii=False, default=str)) for key, value in metadata.items()]
        pd.DataFrame(intro, columns=['Field', 'Value']).to_excel(writer, sheet_name='Readme', index=False)
        used.add('readme')
        for name, data in frames.items():
            sheet = safe_name(name, used, 31)
            sheet_names[name] = sheet
            data.to_excel(writer, sheet_name=sheet, index=False)
        pd.DataFrame([{'table': name, 'sheet': sheet_names[name], 'csv': names[name],
                       'rows': len(frames[name]), 'columns': len(frames[name].columns)} for name in frames]).to_excel(
                           writer, sheet_name=safe_name('Table_index', used, 31), index=False)
        thin = Side(style='thin', color='D9D9D9')
        for ws in writer.book.worksheets:
            ws.freeze_panes = 'A2'
            if ws.max_column and ws.max_row:
                ws.auto_filter.ref = ws.dimensions
            for cell in ws[1]:
                cell.font = Font(name='Arial', bold=True, color='000000', size=10)
                cell.fill = PatternFill('solid', fgColor='E8EEF6')
                cell.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
                cell.border = Border(left=thin, right=thin, top=thin, bottom=thin)
            ws.row_dimensions[1].height = 30
            for column in ws.columns:
                header = str(column[0].value or '')
                lengths = [len(str(cell.value)) for cell in column if cell.value is not None]
                width = max(10, min(44, max(lengths or [8]) + 2))
                if ws.title == 'Readme' and column[0].column == 2:
                    width = 95
                ws.column_dimensions[get_column_letter(column[0].column)].width = width
                is_p = bool(re.match(r'^p(?:_|$)|(?:_p)$', header.lower()))
                for cell in column[1:]:
                    cell.font = Font(name='Arial', size=10, color='000000')
                    cell.alignment = Alignment(vertical='top', wrap_text=header in ('reason', 'warning', 'Value'))
                    if is_p and isinstance(cell.value, (int, float)):
                        cell.number_format = '0.0000E+00'
    outputs.append(workbook_path)

    doc = Document()
    section = doc.sections[0]
    section.orientation = WD_ORIENT.LANDSCAPE
    section.page_width, section.page_height = Inches(11), Inches(8.5)
    section.left_margin = section.right_margin = Inches(.6)
    section.top_margin = section.bottom_margin = Inches(.55)
    section.footer_distance = Inches(.2)
    for style_name, size in [('Normal', 10), ('Title', 18), ('Heading 1', 13), ('Heading 2', 11)]:
        style = doc.styles[style_name]
        style.font.name = 'Arial'
        style.font.size = Pt(size)
        style.font.color.rgb = RGBColor(0, 0, 0)
        style.font.bold = style_name in ('Heading 1', 'Heading 2')
        style.paragraph_format.space_after = Pt(5)
        style.paragraph_format.space_before = Pt(0)
        style.paragraph_format.line_spacing = 1.0
        if style_name != 'Normal':
            style.paragraph_format.keep_with_next = True
        for color in style.element.xpath('.//w:color'):
            for attribute in ('themeColor', 'themeTint', 'themeShade'):
                color.attrib.pop(qn('w:' + attribute), None)
        for border in style.element.xpath('.//w:pBdr'):
            border.getparent().remove(border)
    doc.core_properties.title = 'PRV3 statistical results'
    doc.core_properties.author = 'Carlos Loncoman'
    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    field = OxmlElement('w:fldSimple')
    field.set(qn('w:instr'), 'PAGE')
    footer._p.append(field)

    def paragraph(value, size=9.5, before=0):
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(before)
        p.paragraph_format.space_after = Pt(5)
        p.add_run(str(value)).font.size = Pt(size)
        return p

    def word_table(headers, rows, widths, left_cols=(), size=9, vertical_padding=32):
        table = doc.add_table(rows=1, cols=len(headers))
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        table.autofit = False
        for column, width in zip(table.columns, widths):
            column.width = Inches(width)
        borders = OxmlElement('w:tblBorders')
        for side in ('top', 'left', 'bottom', 'right', 'insideH', 'insideV'):
            border = OxmlElement('w:' + side)
            for key, value in [('val', 'single'), ('sz', '4'), ('color', 'D9D9D9')]:
                border.set(qn('w:' + key), value)
            borders.append(border)
        table._tbl.tblPr.append(borders)
        margins = OxmlElement('w:tblCellMar')
        for side, width in [('top', vertical_padding), ('bottom', vertical_padding), ('left', 55), ('right', 55)]:
            margin = OxmlElement('w:' + side)
            margin.set(qn('w:w'), str(width))
            margin.set(qn('w:type'), 'dxa')
            margins.append(margin)
        table._tbl.tblPr.append(margins)

        def row_values(row, values, header=False):
            properties = row._tr.get_or_add_trPr()
            properties.append(OxmlElement('w:cantSplit'))
            if header:
                properties.append(OxmlElement('w:tblHeader'))
            for index, (cell, value, width) in enumerate(zip(row.cells, values, widths)):
                cell.width = Inches(width)
                cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
                cell.text = str(value)
                if header:
                    shade = OxmlElement('w:shd')
                    shade.set(qn('w:fill'), 'E8EEF6')
                    cell._tc.get_or_add_tcPr().append(shade)
                for p in cell.paragraphs:
                    p.alignment = WD_ALIGN_PARAGRAPH.LEFT if index in left_cols else WD_ALIGN_PARAGRAPH.CENTER
                    p.paragraph_format.space_before = Pt(0)
                    p.paragraph_format.space_after = Pt(0)
                    p.paragraph_format.line_spacing = 1.0
                    p.paragraph_format.keep_with_next = header
                    for run in p.runs:
                        run.font.name = 'Arial'
                        run.font.size = Pt(size)
                        run.font.bold = header
                        run.font.color.rgb = RGBColor(0, 0, 0)
        row_values(table.rows[0], headers, True)
        for values in rows:
            row_values(table.add_row(), values)
        return table

    group_names = []
    for data in frames.values():
        if 'condition' in data:
            for value in data['condition'].dropna().astype(str):
                if value not in group_names:
                    group_names.append(value)
    codes = {'IP': 'I', 'COH': 'IC', 'MOCK': 'M', 'MOCK_COH': 'MC',
             'PRV-3 inoculated': 'I', 'PRV-3 cohabitants': 'IC', 'Mock': 'M', 'Mock cohabitants': 'MC'}
    english_groups = {'IP': 'PRV-3 inoculated', 'COH': 'PRV-3 cohabitants',
                      'MOCK': 'mock inoculated', 'MOCK_COH': 'mock cohabitants'}
    unused_code = 1
    for name in group_names:
        if name not in codes:
            codes[name] = 'G' + str(unused_code)
            unused_code += 1
    group_key = 'Groups: ' + '; '.join(dict.fromkeys(
        codes[name] + ', ' + english_groups.get(name, name) for name in group_names)) + '.'
    weeks = sorted({float(value) for value in metadata.get('weeks', [0, 1, 2, 4, 6, 8, 10, 12])
                    if finite(value) and float(value) != float(metadata.get('baseline', 0))})
    baseline = metadata.get('baseline', 0)
    unit = str(metadata.get('unit', 'not specified'))
    is_fish = unit == 'fish_exploratory'
    unit_note = ('Exploratory fish-level analysis. Fish sharing a tank are not independent treatment replicates. '
                 'These p values must not be interpreted as a confirmatory tank-level treatment effect.' if is_fish else
                 'Declared analysis unit: tank. Tank identities and independence across sampling times must be consistent with the experimental design.')
    estimable_counts = {}
    for name in stat_names:
        column = 'p_adjusted' if name in ('genes_dunnett', 'viral_mannwhitney') else 'p_raw'
        estimable_counts[name] = sum(finite(row.get(column)) for row in records(name))
    doc.add_paragraph('PRV3 statistical results', style='Title')
    paragraph('Carlos Loncoman | VirionLab | Universidad Austral de Chile', size=9)
    paragraph('Compact matrices summarize the supplied statistical results for gene expression, viral measurements and area under the curve. '
              'All numerical results, effect estimates, sample counts, warnings and reasons are retained in the accompanying Excel workbook and CSV files.')
    paragraph(unit_note, size=10)
    paragraph('Baseline: week {}. Comparison weeks: {}. Significance level: {}. Minimum technical replicates per assay: {}. '
              'Statistical comparisons require at least 2 analysis units per group; this is a computational eligibility criterion, not a guarantee of adequate power.'.format(
        identifier(baseline), ', '.join(identifier(value) for value in weeks), fmt(metadata.get('alpha', .05)), identifier(metadata.get('min_reps'))))
    paragraph('Gene scale: {}. Reference gene: {}. Viral scale: {}. AUC scale: {}.'.format(
        text(metadata.get('gene_scale')), text(metadata.get('reference_gene')), text(metadata.get('viral_scale')), text(metadata.get('auc_scale'))))
    fallback_count = sum(finite(row.get('p_adjusted')) and 'bonf' in text(row.get('adjustment'), '').lower()
                         for row in records('genes_dunnett'))
    paragraph('Configured methods are one-way ANOVA and Dunnett comparisons for genes, and Kruskal–Wallis and Mann–Whitney comparisons with Holm adjustment for viral measurements. '
              'An explicitly marked conservative Bonferroni bound is used when the Dunnett numerical tail is unstable. '
              'A configured method is not a claim that a test was estimable or performed for every family.')
    paragraph('Estimable numerical results: ANOVA {}, adjusted gene comparisons {}, Kruskal–Wallis {}, and adjusted Mann–Whitney {}. '
              'Of the adjusted gene comparisons, {} use the marked Bonferroni fallback.'.format(
        estimable_counts['genes_anova'], estimable_counts['genes_dunnett'], estimable_counts['viral_kruskal'], estimable_counts['viral_mannwhitney'], fallback_count))
    paragraph('NE means not estimable or not available under the configured analysis; it does not mean p > 0.05. '
              'Global columns show unadjusted omnibus p values. Week columns show adjusted comparisons with week {}. '
              'No global correction across genes, tissues, conditions or experiments is implied by these per-family matrices.'.format(identifier(baseline)))
    paragraph(group_key, size=9)
    for warning in metadata.get('limitations', []) or []:
        paragraph(str(warning), size=9)

    def key(row, gene=True):
        fields = ['experiment', 'tissue'] + (['gene'] if gene else []) + ['condition']
        return tuple(identifier(row.get(field)) for field in fields)

    def n_range(rows):
        values = [float(row.get(column)) for row in rows for column in ('n_baseline', 'n_comparison')
                  if finite(row.get(column))]
        if not values:
            return '—'
        low, high = min(values), max(values)
        return identifier(low) if low == high else '{}–{}'.format(identifier(low), identifier(high))

    def matrix(global_name, comparison_name, gene=True):
        globals_by_key, comparisons_by_key = {}, {}
        for row in records(global_name):
            k = key(row, gene)
            if k in globals_by_key:
                raise ValueError('Duplicate omnibus family in ' + global_name + ': ' + repr(k))
            globals_by_key[k] = row
        for row in records(comparison_name):
            comparisons_by_key.setdefault(key(row, gene), []).append(row)
        keys = sorted(set(globals_by_key) | set(comparisons_by_key))
        pages = {}
        for k in keys:
            page = k[:2] if gene else k[:1]
            pages.setdefault(page, []).append(k)
        for page, families in pages.items():
            doc.add_page_break()
            if gene:
                title = 'Gene expression Experiment {} {}'.format(page[0], page[1])
                p_label, method = 'ANOVA p', 'Adjusted gene comparison'
            else:
                title = 'Viral measurements Experiment {}'.format(page[0])
                p_label, method = 'KW p', 'Holm-adjusted Mann–Whitney'
            doc.add_paragraph(title, style='Heading 1')
            paragraph('{} p values versus week {}. n range is the range of available analysis-unit counts across baseline and comparison weeks.'.format(
                method, identifier(baseline)), size=9)
            if is_fish:
                paragraph('Exploratory fish-level results; fish are not independent treatment replicates.', size=9)
            rows = []
            for k in families:
                contrasts = comparisons_by_key.get(k, [])
                by_week = {}
                for row in contrasts:
                    week = float(row['week']) if finite(row.get('week')) else None
                    if week in by_week:
                        raise ValueError('Duplicate comparison week in ' + comparison_name + ': ' + repr(k))
                    by_week[week] = row
                first = k[2] if gene else k[1]
                condition = k[-1]
                values = [first, codes.get(condition, condition), n_range(contrasts), fp(globals_by_key.get(k, {}).get('p_raw'))]
                for week in weeks:
                    comparison = by_week.get(week, {})
                    value = fp(comparison.get('p_adjusted'))
                    if gene and finite(comparison.get('p_adjusted')) and 'bonf' in text(comparison.get('adjustment'), '').lower():
                        value += '*'
                    values.append(value)
                rows.append(values)
            headers = ['Gene' if gene else 'Tissue', 'Group', 'n range', p_label] + ['Week ' + identifier(week) for week in weeks]
            width_time = max(.62, (9.65 - 3.15) / max(len(weeks), 1))
            word_table(headers, rows, [.95, .65, .7, .85] + [width_time] * len(weeks), left_cols=(0,), size=9)
            paragraph('NE denotes an unavailable test, not a non-significant result. Exact reasons and effect estimates are in {} and auditoria_no_estimables. {}'.format(
                comparison_name, group_key), size=8.5, before=5)
            if gene:
                paragraph('Unmarked values use Dunnett adjustment. * Conservative Bonferroni bound used because the Dunnett numerical tail was unstable; '
                          'a starred value is not a pure Dunnett p value. The original numerical output and adjustment method remain in the full tables.', size=8.5)
    matrix('genes_anova', 'genes_dunnett', gene=True)
    matrix('viral_kruskal', 'viral_mannwhitney', gene=False)

    auc_records = records('auc')
    if auc_records:
        doc.add_page_break()
        doc.add_paragraph('Area under the curve', style='Heading 1')
        paragraph('AUC is descriptive and follows the scale {}. A full-window AUC is shown only when supplied as estimable. '
                  'Observed-covered AUC integrates only the available covered intervals and is not a substitute for full-window AUC.'.format(text(metadata.get('auc_scale'))))
        if metadata.get('viral_mode') == 'ct':
            paragraph('Ct-based AUC is an integrated Ct measure, not integrated viral copy burden. Its direction must be interpreted on the Ct scale.', size=9)
        rows = []
        for row in sorted(auc_records, key=lambda r: (identifier(r.get('experiment')), identifier(r.get('tissue')), identifier(r.get('condition')))):
            rows.append([identifier(row.get('experiment')), text(row.get('tissue')), codes.get(str(row.get('condition')), text(row.get('condition'))),
                         '{}–{}'.format(identifier(row.get('window_start')), identifier(row.get('window_end'))),
                         fmt(row.get('auc'), 'NQ'), fmt(row.get('observed_covered_auc'), 'NQ'),
                         '{}/{}'.format(identifier(row.get('n_points_observed')), identifier(row.get('n_points_expected'))),
                         fmt(row.get('coverage_duration'), '—'),
                         '{}/{}'.format(identifier(row.get('n_fish_eligible')), identifier(row.get('n_fish_total'))),
                         text(row.get('status'))])
        word_table(['Exp', 'Tissue', 'Group', 'Window', 'Full AUC', 'Covered\nAUC', 'Points\nobs/exp',
                    'Covered\nweeks', 'Fish\neligible/total', 'Status'], rows,
                   [.45, .8, .6, .65, .9, .9, .8, .85, .95, 2.7], left_cols=(1, 9), size=8.4, vertical_padding=18)
        paragraph('NQ means that the specified AUC was not quantifiable under the analysis rules; it is not zero. '
                  'Eligible/total fish counts follow the supplied trajectory summaries. AUC windows and coverage must match before numerical comparison. '
                  'No uncertainty interval or hypothesis test for AUC is implied. Exact reasons remain in the AUC table and audit.', size=9, before=5)

    audit_heading = doc.add_paragraph('Unavailable analyses and audit', style='Heading 1')
    audit_heading.paragraph_format.page_break_before = True
    if audit:
        grouped = {}
        for row in audit:
            label = (text(row.get('source_table')), text(row.get('status')), text(row.get('reason'), 'No reason supplied'))
            grouped[label] = grouped.get(label, 0) + 1
        rows = [[source, status, count, reason] for (source, status, reason), count in sorted(grouped.items())]
        word_table(['Source table', 'Status', 'Rows', 'Reason'], rows, [1.65, 1.45, .6, 5.95], left_cols=(0, 1, 3), size=9)
        paragraph('Each count is a number of result rows, not a number of fish, tanks or independent experiments. '
                  'The audit CSV and workbook retain every unavailable result with its identifiers and warnings.', size=9, before=5)
    else:
        paragraph('No missing numerical p values or full-window AUC values were found in the supplied result tables.')
    if any(finite(row.get(column)) and float(row[column]) == 0 for name in stat_names
           for row in records(name) for column in ('p_raw', 'p_adjusted')):
        paragraph('A displayed 0 is the supplied numerical output and may reflect numerical underflow; it is not a claim of an exactly zero probability. '
                  'An asterisk marks a Bonferroni fallback only.', size=9)
    doc.add_paragraph('Method references', style='Heading 1')
    references = [
        'Dunnett CW (1955). A multiple comparison procedure for comparing several treatments with a control. DOI: 10.1080/01621459.1955.10501294.',
        'Kruskal WH and Wallis WA (1952). Use of ranks in one-criterion variance analysis. DOI: 10.1080/01621459.1952.10483441.',
        'Mann HB and Whitney DR (1947). On a test of whether one of two random variables is stochastically larger than the other. DOI: 10.1214/aoms/1177730491.',
        'Holm S (1979). A simple sequentially rejective multiple test procedure. DOI: 10.2307/4615733.',
    ]
    references += [str(value) for value in metadata.get('references', []) or []]
    for reference in dict.fromkeys(references):
        paragraph(reference, size=9)
    document_path = target / 'Tablas_estadisticas_PRV3.docx'
    doc.save(str(document_path))
    outputs.append(document_path)

    readme = target / 'LEEME_resultados.txt'
    readme.write_text(
        'PRV-3 statistical outputs\n\n'
        'Resultados_estadisticos_PRV3.xlsx contains every supplied table, numeric p values, filters and frozen headers.\n'
        'tablas_csv contains full-precision UTF-8 CSV exports.\n'
        'Tablas_estadisticas_PRV3.docx contains editable matrices and AUC summaries.\n'
        'NE means an unavailable test, not p > 0.05. NQ means an unavailable AUC, not zero.\n'
        + unit_note + '\n'
        'Global p values are unadjusted; week columns use the supplied within-family gene adjustment or Holm-adjusted values.\n'
        'Gene p values marked * use a conservative Bonferroni fallback after unstable Dunnett tail integration; the adjustment column identifies every such result.\n'
        'Full-window AUC and covered-interval AUC must not be interchanged.\n'
        'No tests are calculated by this export function.\n', encoding='utf-8')
    outputs.append(readme)
    return outputs


import os
import sys
import json
import math
import hashlib
import shlex
import traceback
from pathlib import Path
from datetime import datetime
import numpy as np
import pandas as pd
import scipy
from scipy import stats

SCRIPT_VERSION = '2.0.0'
ANALYSIS_WEEKS = [0,1,2,4,6,8,10,12]
SAMPLE_KEYS = ['experiment','tank','condition','tissue','week','fish_id']
REFERENCES = ['Vendramin N et al. (2019). Veterinary Research 50:14. https://doi.org/10.1186/s13567-019-0632-4',
 'Sorensen J et al. (2023). Frontiers in Veterinary Science 10:1112466. https://doi.org/10.3389/fvets.2023.1112466',
 'Dunnett CW (1955). JASA 50:1096-1121. https://doi.org/10.1080/01621459.1955.10501294',
 'Holm S (1979). Scandinavian Journal of Statistics 6:65-70.']

def cli_choice(prompt, options, default):
    print('\n'+prompt)
    for key,label in options.items(): print('  {}. {}'.format(key,label))
    while True:
        a=input('Opción [{}]: '.format(default)).strip() or str(default)
        if a in options: return a
        print('Elija una de las opciones indicadas.')

def cli_number(prompt, default=None, minimum=None, optional=False):
    while True:
        s=input(prompt+(' [{}]'.format(default) if default is not None else '')+': ').strip()
        if not s:
            if default is not None: return float(default)
            if optional: return None
        try:
            v=float(s.replace(',','.'))
            if math.isfinite(v) and (minimum is None or v>=minimum): return v
        except ValueError: pass
        print('Ingrese un número válido'+(' >= {}'.format(minimum) if minimum is not None else '')+'.')

def cli_yes(prompt, default=False):
    s=input(prompt+(' [S/n]: ' if default else ' [s/N]: ')).strip().lower()
    return default if not s else s in ('s','si','sí','y','yes')

def cli_path(prompt, directory=False, default=None):
    while True:
        s=input('\n'+prompt+('\n[{}]'.format(default) if default else '')+
                '\nPegue la ruta o pulse Enter para el selector: ').strip()
        if not s and default: return Path(default).expanduser()
        if not s:
            try:
                import tkinter as tk
                from tkinter import filedialog
                root=tk.Tk(); root.withdraw()
                s=filedialog.askdirectory(title=prompt) if directory else filedialog.askopenfilename(title=prompt,filetypes=[('Excel','*.xlsx')])
                root.destroy()
            except Exception: print('Selector no disponible. Pegue la ruta en la consola.')
        p=Path(str(s).strip().strip('\"\'')).expanduser()
        if not p.exists():
            try:
                parts=shlex.split(s)
                if len(parts)==1: p=Path(parts[0]).expanduser()
            except ValueError: pass
        if directory and str(s).strip(): return p
        if p.is_file() and p.suffix.lower()=='.xlsx': return p.resolve()
        print('No se encontró un Excel .xlsx válido.')

def cli_load(loader, path):
    try: return loader(path)
    except TableSelectionError as exc:
        choices={str(i+1):name for i,name in enumerate(exc.sheets)}
        answer=cli_choice('Seleccione la hoja con datos crudos',choices,'1')
        return loader(path,sheet=choices[answer])

def sha256_file(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()

def finite_json(obj):
    if isinstance(obj,dict): return {str(k):finite_json(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)): return [finite_json(v) for v in obj]
    if isinstance(obj,Path): return str(obj)
    if isinstance(obj,np.generic): return finite_json(obj.item())
    if isinstance(obj,float) and not math.isfinite(obj): return None
    return obj

def apply_technical_qc(df,min_reps=3,sd_limit=.5,exclude_high_sd=False,ct_max=None):
    d=df.copy()
    d['qc_high_sd']=d.ct_sd.gt(sd_limit)
    d['eligible']=d.n_ct.ge(min_reps)&d.invalid_ct.eq(0)&np.isfinite(d.ct_mean)&d.n_undetermined.eq(0)
    d['qc_reason']=''
    def add(mask,message):
        d.loc[mask,'qc_reason']=d.loc[mask,'qc_reason'].apply(lambda s:(s+'; ' if s else '')+message)
    add(d.n_ct.lt(min_reps),'insufficient_technical_replicates')
    add(d.invalid_ct.gt(0),'invalid_ct')
    add(d.n_undetermined.gt(0),'undetermined_replicate')
    if ct_max is not None:
        beyond=d[['ct1','ct2','ct3']].gt(ct_max).any(axis=1)
        d.loc[beyond,'eligible']=False; add(beyond,'above_user_ct_cutoff')
    if exclude_high_sd:
        d.loc[d.qc_high_sd,'eligible']=False; add(d.qc_high_sd,'technical_sd_above_threshold')
    return d

def prepare_gene_data(raw,min_reps=3,sd_limit=.5,exclude_high_sd=False,efficiencies=None):
    d=apply_technical_qc(raw,min_reps,sd_limit,exclude_high_sd)
    efficiencies=efficiencies or {}
    for gene,factor in efficiencies.items():
        if not 1<factor<=2.2: raise ValueError('Factor de amplificación fuera de (1,2.2]: '+gene)
    columns=['ct_mean','ct_sd','n_ct','eligible','qc_high_sd','qc_reason']
    ref=d[d.gene.eq('ACTB')][SAMPLE_KEYS+columns].rename(columns={c:'ref_'+c for c in columns})
    t=d[~d.gene.eq('ACTB')].merge(ref,on=SAMPLE_KEYS,how='left',validate='many_to_one')
    if t.empty: raise ValueError('No se encontraron genes diana.')
    t['delta_ct']=t.ct_mean-t.ref_ct_mean
    t['target_efficiency_factor']=t.gene.map(lambda g:efficiencies.get(g,2.))
    t['reference_efficiency_factor']=efficiencies.get('ACTB',2.)
    t['value']=-t.ct_mean*np.log2(t.target_efficiency_factor)+t.ref_ct_mean*math.log2(efficiencies.get('ACTB',2.))
    t['linear_value']=np.exp2(t.value)
    t['eligible']=t.eligible&t.ref_eligible.fillna(False).astype(bool)&np.isfinite(t.value)
    t['qc_high_sd']=t.qc_high_sd|t.ref_qc_high_sd.fillna(False).astype(bool)
    t.loc[t.ref_ct_mean.isna(),'qc_reason']='missing_reference_gene'
    t.loc[t.ref_eligible.eq(False),'qc_reason']+='; reference_qc_failed'
    t['gene_category']=t.gene.map({'RIG-I':'Antiviral','IFN-alpha':'Antiviral','Mx':'Antiviral',
        'IL-1beta':'Inflamatoria','IL-10':'Inflamatoria','SOD':'Antioxidante','CAT':'Antioxidante'}).fillna('Otro')
    t['endpoint']='log2 normalized relative quantity'
    return t

def fit_standard_data(standard,lower=100.,upper=1e8,unit='equivalentes de copias/uL del estándar'):
    if not 0<lower<upper: raise ValueError('Intervalo de calibración inválido.')
    d=standard.copy(); d['used']=d.nominal.between(lower,upper)&d.ct.notna()&d.ct.gt(0)
    usable=d[d.used]
    if usable.nominal.nunique()<3: raise ValueError('Se requieren al menos tres diluciones distintas.')
    f=stats.linregress(np.log10(usable.nominal),usable.ct)
    if not math.isfinite(f.slope) or f.slope>=0: raise ValueError('Pendiente de calibración no negativa o inválida.')
    summary={'slope':float(f.slope),'intercept':float(f.intercept),'r_squared':float(f.rvalue**2),
        'efficiency_percent':float((10**(-1/f.slope)-1)*100),'lower':float(usable.nominal.min()),'upper':float(usable.nominal.max()),
        'requested_lower':lower,'requested_upper':upper,'unit':unit,'n_dilutions':int(usable.nominal.nunique()),'n_wells':len(usable)}
    d['predicted_ct']=f.intercept+f.slope*np.log10(d.nominal.where(d.nominal.gt(0)))
    d['residual_ct']=d.ct-d.predicted_ct
    return d,summary

def prepare_viral_data(raw,mode='ct',min_reps=3,sd_limit=.5,exclude_high_sd=False,
                       ct_max=None,calibration=None,quantity_unit='copies',multiplier=1.,ct_reference=30.,amplification_factor=2.):
    if multiplier<=0: raise ValueError('Factor de conversión inválido.')
    d=apply_technical_qc(raw,min_reps,sd_limit,exclude_high_sd,ct_max)
    d['gene']='S1'; d['outside_calibration']=False
    if mode=='ct':
        d['value']=d.ct_mean; d['linear_value']=d.ct_mean
        scale='Ct de S1; Ct menor indica mayor señal'
        auc_scale='Ct × semana (perfil Ct; sentido inverso a abundancia)'
    elif mode=='relative_ct':
        if not 1<amplification_factor<=2.2: raise ValueError('Factor de amplificación fuera de (1,2.2].')
        d['value']=(ct_reference-d.ct_mean)*math.log2(amplification_factor)
        d['linear_value']=np.exp2(d.value)
        scale='log2 del índice relativo E^(Ct_referencia-Ct)'
        auc_scale='unidades del índice relativo × semana; sin normalización por RNA ni ACTB'
    elif mode=='standard':
        if not calibration: raise ValueError('Falta la curva estándar.')
        d['log10_standard_estimate']=(d.ct_mean-calibration['intercept'])/calibration['slope']
        d['standard_estimate']=np.power(10.,d.log10_standard_estimate)
        d['outside_calibration']=~d.standard_estimate.between(calibration['lower'],calibration['upper'])&d.ct_mean.notna()
        d['value']=d.log10_standard_estimate+math.log10(multiplier)
        d['linear_value']=d.standard_estimate*multiplier
        d.loc[d.outside_calibration,'eligible']=False
        d.loc[d.outside_calibration,'qc_reason']+='; outside_calibration_interval'
        scale='log10 '+quantity_unit; auc_scale=quantity_unit+' × semana'
    elif mode=='quantity':
        if 'quantity' not in d or not d.quantity.notna().any(): raise ValueError('No hay columna de cantidades S1.')
        if 'quantity_unit' in d:
            units=d.quantity_unit.dropna().astype(str).str.strip()
            units=units[~units.str.lower().isin(['','nan','none','na'])]
            if units.str.casefold().nunique()>1:
                raise ValueError('La planilla mezcla unidades de cantidades: '+', '.join(units.unique())+'. Conviértalas a una misma unidad documentada antes del análisis.')
        d['value']=np.log10(d.quantity.where(d.quantity.gt(0))); d['linear_value']=d.quantity
        no_ct=d.n_ct.eq(0)&d.n_undetermined.eq(0)&d.invalid_ct.eq(0)
        d.loc[no_ct,'eligible']=True
        d.loc[no_ct,'qc_reason']='prequantified_technical_qc_not_available'
        d['eligible'] &= d.quantity.gt(0)&np.isfinite(d.quantity)
        d.loc[~d.quantity.gt(0),'qc_reason']+='; missing_or_nonpositive_quantity'
        scale='log10 '+quantity_unit; auc_scale=quantity_unit+' × semana'
    else: raise ValueError('Modo viral desconocido.')
    d['eligible'] &= np.isfinite(d.value)&np.isfinite(d.linear_value)
    d['endpoint']=scale
    return d,scale,auc_scale

def audit_design(df):
    return df.groupby(['experiment','tissue','condition','week'],dropna=False).agg(
        n_fish=('fish_id','nunique'),n_tanks=('tank','nunique'),tank_ids=('tank',lambda x:', '.join(sorted(set(map(str,x)))))).reset_index()

def run_integrated(expression_raw,viral_raw,outdir,config,expression_info=None,viral_info=None,standard=None):
    out=Path(outdir); out.mkdir(parents=True,exist_ok=False)
    calibration=None; standard_out=pd.DataFrame()
    if config['viral_mode']=='standard':
        standard_out,calibration=fit_standard_data(standard,config.get('lower',100.),config.get('upper',1e8),
            config.get('standard_unit','equivalentes de copias/uL del estándar'))
    common={'min_reps':config.get('min_reps',3),'sd_limit':config.get('qc_sd',.5),
            'exclude_high_sd':config.get('exclude_high_sd',False)}
    genes=prepare_gene_data(expression_raw,efficiencies=config.get('efficiencies'),**common)
    viral,viral_scale,auc_scale=prepare_viral_data(viral_raw,mode=config['viral_mode'],ct_max=config.get('ct_max'),
        calibration=calibration,quantity_unit=config.get('quantity_unit','copies'),multiplier=config.get('multiplier',1.),
        ct_reference=config.get('ct_reference',30.),amplification_factor=config.get('amplification_factor',2.),**common)
    unit=config.get('unit','tank')
    meta=dict(config,version=SCRIPT_VERSION,created=datetime.now().isoformat(timespec='seconds'),baseline=0,
        weeks=ANALYSIS_WEEKS,reference_gene='ACTB',gene_scale='log2 normalized RQ before baseline calibration',
        viral_scale=viral_scale,auc_scale=auc_scale,auc_unit='tank',calibration=calibration,references=REFERENCES,
        python_version=sys.version.split()[0],scipy_version=scipy.__version__,pandas_version=pd.__version__,numpy_version=np.__version__,
        expression_info=expression_info,viral_info=viral_info,limitations=[
        'Contrastes temporales frente a semana 0; no comparaciones frente a mock contemporáneo.',
        'Dunnett ajusta los contrastes estimables por familia; no controla todos los genes, tejidos y experimentos en conjunto.',
        'Holm considera siete comparaciones previstas por familia viral; las no estimables no reciben p.',
        'No se imputan no detectados ni faltantes. Si se excluyen muestras, la inferencia se limita a las evaluables.',
        'AUC descriptiva del perfil compuesto; peces distintos entre semanas, sin AUC individual longitudinal.',
        'AUC: media de peces en cada tanque y luego media de tanques con igual peso, incluso en modo inferencial exploratorio.',
        'AUC completa requiere las ocho semanas; trapecios en semanas reales, sin extrapolar ni unir huecos.',
        'Estándares de ADN no calibran retrotranscripción ni infectividad.',
        'Si cambia el tanque entre semanas, el contraste confunde tanque, cohorte y tiempo.',
        ('Modo peces: inferencia exploratoria condicional; independencia residual como supuesto, no réplicas independientes del desafío.'
         if unit=='fish_exploratory' else 'Modo tanque: no se ejecutan pruebas independientes con tanques repetidos entre tiempos o sin replicación.')])
    print('Calculando ANOVA y Dunnett por experimento, tejido, gen y condición…',flush=True)
    g=analyze_genes(genes,unit=unit,baseline=0,alpha=config.get('alpha',.05),seed=config.get('seed',20261120))
    print('Calculando Kruskal-Wallis y Mann-Whitney con Holm…',flush=True)
    v=analyze_viral(viral,unit=unit,baseline=0,alpha=config.get('alpha',.05),seed=config.get('seed',20261120))
    a=compute_auc(viral,expected_weeks=ANALYSIS_WEEKS,unit='tank')
    tables={'genes_anova':g['anova'],'genes_dunnett':g['dunnett'],'genes_resumen':g['resumen'],
        'viral_kruskal':v['kruskal'],'viral_mannwhitney':v['mannwhitney'],'viral_resumen':v['resumen'],
        'auc':a['auc'],'trayectorias':a['trayectorias'],'genes_individuales':genes,'viral_individuales':viral,
        'Ct_expresion_crudos':expression_raw,'Ct_viral_crudos':viral_raw,
        'diseno_genes':audit_design(genes),'diseno_viral':audit_design(viral)}
    if len(standard_out): tables['curva_estandar']=standard_out
    for name,frame in [('gene',g['dunnett']),('viral',v['mannwhitney'])]:
        meta['n_'+name+'_tests']=int(pd.to_numeric(frame.p_adjusted,errors='coerce').notna().sum())
    print('Escribiendo Excel, Word y trazabilidad…',flush=True)
    paths=export_results(out,tables,meta)
    (out/'configuracion_y_trazabilidad.json').write_text(json.dumps(finite_json(meta),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    return {'tables':tables,'metadata':meta,'paths':paths,'outdir':out}

def main():
    print('\nVIRIONLAB · Carlos Loncoman · Universidad Austral de Chile')
    print('PRV-3 | ANOVA-Dunnett, Kruskal-Wallis, Mann-Whitney y AUC')
    print('Semanas 1, 2, 4, 6, 8, 10 y 12 frente a semana 0; experimentos separados.\n')
    ep=cli_path('1. Excel de expresión génica con Ct de dianas y beta-actina')
    er,ei=cli_load(load_expression,ep)
    print('Expresión: {} muestras-gen; genes: {}.'.format(len(er),', '.join(er.gene.unique())))
    vp=cli_path('2. Excel de carga viral S1 con Ct o cantidades cuantificadas')
    vr,vi=cli_load(load_viral,vp)
    print('S1: {} muestras.'.format(len(vr)))
    design=audit_design(vr)
    print('\nTanques por condición/tejido/semana dentro de cada experimento:')
    print(design.groupby('experiment').n_tanks.agg(['min','max']).to_string())
    print('Se promedian triplicados técnicos. Los peces del mismo tanque no son réplicas independientes del desafío.')
    if design.n_tanks.eq(1).any():
        print('Hay grupos con un tanque: en modo tanque esos P serán NE (no estimables).')
    choice=cli_choice('Unidad para las pruebas',{
        '1':'Tanques independientes: detecta falta de replicación y dependencia entre semanas.',
        '2':'Peces: EXPLORATORIO condicionado a las cohortes muestreadas; no inferencia replicada del desafío.'},'1')
    cfg={'unit':'tank' if choice=='1' else 'fish_exploratory','alpha':.05,'seed':20261120}
    cfg['min_reps']=int(cli_choice('Mínimo de réplicas técnicas por muestra y ensayo',{
        '3':'Tres (triplicado completo)','2':'Dos (triplicados incompletos quedan identificados)'},'3'))
    cfg['qc_sd']=cli_number('Umbral de SD técnica para marcar muestras',.5,minimum=0)
    cfg['exclude_high_sd']=cli_yes('¿Excluir también las muestras por encima de ese umbral? (por defecto solo se marcan)',False)
    cfg['efficiencies']={}
    if cli_yes('¿Ingresar eficiencias medidas de los ensayos de expresión?',False):
        print('Eficiencia 100% equivale a factor de amplificación 2.0.')
        for gene in sorted(er.gene.unique()):
            e=cli_number('Eficiencia '+gene+' (%)',100,minimum=.01)
            if e>120: raise ValueError('Eficiencia >120%; revise el ensayo.')
            cfg['efficiencies'][gene]=1+e/100
    else:
        print('Se asume eficiencia 100%: log2 RQ = −(Ct diana − Ct ACTB).')
    vc=cli_choice('Escala de S1 y área bajo la curva',{
        '1':'Ct: pruebas sobre Ct y AUC del perfil Ct (Ct × semana; sentido inverso a abundancia).',
        '2':'Curva estándar: cantidades y AUC de cantidades; se solicitará el Excel de la curva.',
        '3':'Cantidades ya calculadas en el segundo Excel (columna Quantity/copias/cantidad).',
        '4':'Índice relativo E^(Ct referencia − Ct): AUC de señal relativa, sin unidades de copias.'},'1')
    cfg['viral_mode']={'1':'ct','2':'standard','3':'quantity','4':'relative_ct'}[vc]
    cfg['ct_max']=cli_number('Ct máximo validado para incluir S1 (Enter = no imponer uno)',optional=True,minimum=.01)
    standard=None
    if vc=='2':
        sp=cli_path('3. Curva estándar correspondiente a las corridas de las muestras')
        standard=cli_load(load_standard,sp)
        cfg['lower']=cli_number('Cantidad nominal mínima a incluir en la calibración',100,minimum=1e-300)
        cfg['upper']=cli_number('Cantidad nominal máxima',1e8,minimum=cfg['lower'])
        cfg['standard_unit']=input('Unidad nominal [copias/uL del estándar]: ').strip() or 'copias/uL del estándar'
        print('Sin conversión documentada, el resultado conserva unidades equivalentes del estándar.')
        cfg['multiplier']=cli_number('Factor de conversión constante (1 conserva esas unidades)',1,minimum=1e-300)
        cfg['quantity_unit']=input('Unidad final [equivalentes de '+cfg['standard_unit']+']: ').strip() or 'equivalentes de '+cfg['standard_unit']
        _,summ=fit_standard_data(standard,cfg['lower'],cfg['upper'],cfg['standard_unit'])
        print('Pendiente {slope:.4f}; R² {r_squared:.4f}; eficiencia {efficiency_percent:.1f}%.'.format(**summ))
        if not cli_yes('¿Esta calibración es aplicable a TODAS las corridas del Excel viral?',False):
            print('Se usará Ct para evitar aplicar una calibración no confirmada.')
            cfg['viral_mode']='ct'; standard=None
        cfg['standard_file']={'name':str(sp),'sha256':sha256_file(sp)}
    elif vc=='3':
        cfg['quantity_unit']=input('Unidad de las cantidades del Excel: ').strip() or 'unidades suministradas'
    elif vc=='4':
        cfg['ct_reference']=cli_number('Ct de referencia común (escala arbitraria; no LOD)',30)
        cfg['amplification_factor']=1+cli_number('Eficiencia S1 (%)',100,minimum=.01)/100
    desktop=Path.home()/'Desktop'
    if not desktop.exists() and (Path.home()/'Escritorio').exists(): desktop=Path.home()/'Escritorio'
    base=cli_path('Carpeta de salida',directory=True,default=desktop/'resultados carga viral')
    out=base/('estadistica_temporal_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    cfg['files']={'expression':{'name':str(ep),'sha256':sha256_file(ep)},'viral':{'name':str(vp),'sha256':sha256_file(vp)}}
    result=run_integrated(er,vr,out,cfg,ei,vi,standard)
    print('\nAnálisis terminado. Resultados en:\n'+str(result['outdir']))
    print('Contrastes con P: genes {} / viral {}.'.format(result['metadata']['n_gene_tests'],result['metadata']['n_viral_tests']))
    print('NE significa no estimable, no ausencia de diferencias. Revise QC y motivos.')

if __name__=='__main__':
    try: main()
    except (KeyboardInterrupt,EOFError): print('\nAnálisis cancelado. No se modificaron archivos de entrada.')
    except Exception as exc:
        print('\nNo se pudo completar el análisis: '+str(exc)); traceback.print_exc()
