#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VirionLab: expression relative analysis and compact figures for PRV-3.

Python 3.9+. Dependencies: numpy, pandas, matplotlib, openpyxl.
Run without arguments to select the workbook, or:
  python virionlab_expresion_3_experimentos.py "datos.xlsx"
  python virionlab_expresion_3_experimentos.py "datos.xlsx" --alternativas

The source Excel is read-only. CSV calculations and publication figures are
written to a new results directory. No technical outlier is removed automatically.
"""
import argparse
import datetime as dt
import importlib.util
import json
import math
import platform
import sys
from pathlib import Path

_required = ['numpy', 'pandas', 'matplotlib', 'openpyxl']
_missing = [m for m in _required if importlib.util.find_spec(m) is None]
if _missing:
    raise SystemExit('Faltan paquetes: ' + ', '.join(_missing) + '\nInstala con:\n'
                     'python -m pip install numpy pandas matplotlib openpyxl')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D



"""Read-only, auditable RT-qPCR calculations for the PRV-3 workbook.

No inference or data exclusion is performed. Fish are first summarized within
tanks; tanks receive equal weight within an experiment, and experiments receive
equal weight in the overall summary. Quality-control marks are descriptive.
"""
from pathlib import Path
from typing import Optional
import hashlib
import math
import numbers
import posixpath
import re
import unicodedata
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import openpyxl
from openpyxl.utils import get_column_letter

GENES_ORDER = ["RIG-I", "IFN-alpha", "Mx", "IL-1beta", "IL-10", "SOD", "CAT"]
GROUPS_ORDER = ["Mock", "Cohabitante mock", "Infectado PRV-3", "Cohabitante PRV-3"]
TISSUES_ORDER = ["Sangre", "Corazón", "Bazo"]
CONTROL_GROUP = {
    "Mock": "Mock", "Cohabitante mock": "Cohabitante mock",
    "Infectado PRV-3": "Mock", "Cohabitante PRV-3": "Cohabitante mock",
}
_NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
_RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
_META_ALIASES = {
    "experiment": {"experimento", "experiment", "experimentid", "exp"},
    "tank": {"estanque", "tank", "tankid", "idtanque", "tanque"},
    "week": {"semana", "week", "weeks", "wpi", "semanas"},
    "group": {"condicion", "condition", "group", "grupo", "treatment", "tratamiento"},
    "fish_id": {"idsalmon", "idpez", "fishid", "idfish", "salmonid"},
    "tissue": {"tejido", "tissue", "organ", "organo"},
}


def _normal_text(value):
    text = str(value or "").strip().lower().replace("β", "beta").replace("α", "alpha")
    text = "".join(c for c in unicodedata.normalize("NFKD", text) if not unicodedata.combining(c))
    return re.sub(r"[^a-z0-9]", "", text)


def _raw_ct_gene(label):
    value = _normal_text(label)
    if not (value.startswith("ct") or value.startswith("cq")):
        return None
    if any(token in value for token in ("promedio", "average", "mean", "std", "desviacion")):
        return None
    if any(token in value for token in ("bactina", "betaactina", "actb", "betaactin", "bactin")):
        return "ACTB"
    if any(token in value for token in ("rig1", "rigi", "ddx58")):
        return "RIG-I"
    if "ifn" in value or "interferon" in value:
        return "IFN-alpha"
    if "mx" in value:
        return "Mx"
    if any(token in value for token in ("il1beta", "il1b", "interleukin1beta")):
        return "IL-1beta"
    if "il10" in value or "interleukin10" in value:
        return "IL-10"
    if "sod" in value:
        return "SOD"
    if "cat" in value:
        return "CAT"
    return None


def _header_mapping(cells):
    metadata = {}
    assays = {gene: [] for gene in ["ACTB"] + GENES_ORDER}
    for column, value in cells.items():
        normalized = _normal_text(value)
        for key, aliases in _META_ALIASES.items():
            if normalized in aliases:
                metadata[key] = column
        assay = _raw_ct_gene(value)
        if assay is not None:
            assays[assay].append(column)
    if set(metadata) != set(_META_ALIASES):
        return None
    if not all(len(columns) == 3 for columns in assays.values()):
        return None
    return {"metadata": metadata, "assays": {g: sorted(c) for g, c in assays.items()}}


def _xml_cell_value(cell, shared_strings):
    kind = cell.attrib.get("t")
    if kind == "inlineStr":
        return "".join(node.text or "" for node in cell.findall(".//s:t", _NS))
    node = cell.find("s:v", _NS)
    if node is None or node.text is None:
        return "__UNCACHED_FORMULA__" if cell.find("s:f", _NS) is not None else None
    if kind == "s":
        return shared_strings[int(node.text)]
    return node.text


def _sheet_table_bound(source, requested_sheet=None):
    """Find the table and true nonempty bound without trusting inflated dimensions.

    Only public XLSX XML structures are inspected. Formatting-only cells/rows do
    not extend the bound. Rows containing partial metadata or raw Ct data are
    included so that missing identifiers cannot be silently dropped.
    """
    with zipfile.ZipFile(source) as archive:
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        relationships = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        paths = {}
        for relation in relationships:
            target = relation.attrib.get("Target", "")
            paths[relation.attrib["Id"]] = target.lstrip("/") if target.startswith("/") else posixpath.normpath(posixpath.join("xl", target))
        sheets = [(sheet.attrib["name"], paths[sheet.attrib[_RID]]) for sheet in workbook.find("s:sheets", _NS)]
        if requested_sheet is not None:
            sheets = [item for item in sheets if item[0] == requested_sheet]
            if not sheets:
                raise ValueError("No existe la hoja solicitada: %s" % requested_sheet)
        shared = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            shared = ["".join(node.text or "" for node in item.findall(".//s:t", _NS)) for item in strings]
        for name, xml_path in sheets:
            mapping = None
            header_row = None
            last_data_row = None
            with archive.open(xml_path) as handle:
                for _, row in ET.iterparse(handle, events=("end",)):
                    if row.tag != "{%s}row" % _NS["s"]:
                        continue
                    row_number = int(row.attrib["r"])
                    cells = {}
                    for cell in row.findall("s:c", _NS):
                        match = re.match(r"([A-Z]+)", cell.attrib.get("r", ""))
                        if match:
                            col = openpyxl.utils.column_index_from_string(match.group(1))
                            value = _xml_cell_value(cell, shared)
                            if value is not None and str(value).strip() != "":
                                cells[col] = value
                    candidate = _header_mapping(cells)
                    if mapping is None and candidate is not None:
                        mapping = candidate
                        header_row = row_number
                    elif mapping is not None and candidate is None:
                        important = set(mapping["metadata"].values())
                        important.update(col for columns in mapping["assays"].values() for col in columns)
                        if any(column in cells for column in important):
                            last_data_row = row_number
                    row.clear()
            if mapping is not None and last_data_row is not None:
                return name, header_row, last_data_row, mapping
    raise ValueError("No se encontró una tabla con experimento, estanque, semana, grupo, pez, tejido y tres Ct por ensayo.")


def _number(value):
    if isinstance(value, numbers.Real) and not isinstance(value, (bool, np.bool_)):
        result = float(value)
        if math.isfinite(result) and result > 0:
            return result
    return np.nan


def _ct_stats(raw, min_replicates):
    values = [_number(value) for value in raw]
    usable = np.array([value for value in values if math.isfinite(value)], dtype=float)
    count = int(len(usable))
    return {
        "values": values, "n": count,
        "mean": float(usable.mean()) if count >= min_replicates else np.nan,
        "sd": float(usable.std(ddof=1)) if count >= 2 else np.nan,
        "range": float(np.ptp(usable)) if count else np.nan,
        "invalid": any(value is not None and str(value).strip() != "" and not math.isfinite(parsed) for value, parsed in zip(raw, values)),
    }


def _identifier(value, name, source_row, integer=False):
    if value is None or str(value).strip() == "":
        raise ValueError("Fila %s: falta %s." % (source_row, name))
    if isinstance(value, numbers.Real) and not isinstance(value, (bool, np.bool_)):
        if not math.isfinite(float(value)):
            raise ValueError("Fila %s: %s no es finito." % (source_row, name))
        if float(value).is_integer():
            if integer and int(value) < 1:
                raise ValueError("Fila %s: %s debe ser un entero positivo." % (source_row, name))
            return int(value)
    text = str(value).strip()
    if integer:
        try:
            result = float(text)
        except ValueError:
            raise ValueError("Fila %s: %s debe ser un entero positivo." % (source_row, name))
        if not math.isfinite(result) or not result.is_integer() or result < 1:
            raise ValueError("Fila %s: %s debe ser un entero positivo." % (source_row, name))
        return int(result)
    return text


def _canonical_group(value, source_row):
    aliases = {
        "mock": "Mock", "control": "Mock",
        "cohabitantemock": "Cohabitante mock", "cohabitantmock": "Cohabitante mock",
        "infectadoprv3": "Infectado PRV-3", "infectadopvr3": "Infectado PRV-3", "infectedprv3": "Infectado PRV-3",
        "cohabitanteprv3": "Cohabitante PRV-3", "cohabitantprv3": "Cohabitante PRV-3",
    }
    key = _normal_text(value)
    if key not in aliases:
        raise ValueError("Fila %s: condición no reconocida: %r." % (source_row, value))
    return aliases[key]


def _canonical_tissue(value, source_row):
    aliases = {"sangre": "Sangre", "blood": "Sangre", "corazon": "Corazón", "heart": "Corazón", "bazo": "Bazo", "spleen": "Bazo"}
    key = _normal_text(value)
    if key not in aliases:
        raise ValueError("Fila %s: tejido no reconocido: %r." % (source_row, value))
    return aliases[key]


def _finite_mean(values):
    numbers_ = np.asarray(values, dtype=float)
    numbers_ = numbers_[np.isfinite(numbers_)]
    return float(numbers_.mean()) if len(numbers_) else np.nan


def _finite_sd(values):
    numbers_ = np.asarray(values, dtype=float)
    numbers_ = numbers_[np.isfinite(numbers_)]
    return float(numbers_.std(ddof=1)) if len(numbers_) >= 2 else np.nan


def _exp2(value):
    if not math.isfinite(float(value)):
        return np.nan
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        return float(np.exp2(value))


def analyze_workbook(source, sheet_name=None, min_replicates=2, qc_range=1.0,
                     high_ct=35.0, efficiency_factors=None):
    """Calculate individual, tank, experiment and overall descriptive results.

    ``efficiency_factors`` uses amplification factors, not percentages: factor 2
    means 100% efficiency. When omitted, all factors are 2 and the efficiency-
    corrected quantities equal the classical 2**(-delta_delta_ct) quantities.
    Controls are matched within experiment, week, tissue and gene, with equal
    weighting of the available control tanks. No values are excluded for QC.
    """
    source = Path(source).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError("No existe el archivo de entrada: %s" % source.name)
    if isinstance(min_replicates, bool) or min_replicates not in (1, 2, 3):
        raise ValueError("min_replicates debe ser 1, 2 o 3; se recomienda al menos 2.")
    if not isinstance(qc_range, numbers.Real) or not math.isfinite(float(qc_range)) or qc_range < 0:
        raise ValueError("qc_range debe ser un número finito no negativo.")
    if not isinstance(high_ct, numbers.Real) or not math.isfinite(float(high_ct)) or high_ct <= 0:
        raise ValueError("high_ct debe ser un Ct positivo y finito.")
    warnings = []
    assumed_efficiencies = efficiency_factors is None
    required_factors = ["ACTB"] + GENES_ORDER
    if efficiency_factors is None:
        factors = {gene: 2.0 for gene in required_factors}
        warnings.append("Se asumió factor de amplificación 2 para todos los ensayos; las eficiencias no se validan con este archivo.")
    else:
        if not isinstance(efficiency_factors, dict):
            raise ValueError("efficiency_factors debe ser un diccionario de factores de amplificación.")
        missing_factors = [gene for gene in required_factors if gene not in efficiency_factors]
        if missing_factors:
            raise ValueError("Faltan factores de amplificación para: %s." % ", ".join(missing_factors))
        extra_factors = sorted(set(efficiency_factors) - set(required_factors))
        if extra_factors:
            raise ValueError("Factores con nombres no reconocidos: %s." % ", ".join(extra_factors))
        factors = {}
        for gene in required_factors:
            value = efficiency_factors[gene]
            if isinstance(value, bool) or not isinstance(value, numbers.Real) or not math.isfinite(float(value)) or value <= 1:
                raise ValueError("El factor de %s debe ser numérico, finito y mayor que 1; 2 equivale a 100%%." % gene)
            factors[gene] = float(value)
        if any(value > 2 for value in factors.values()):
            warnings.append("Hay factores de amplificación superiores a 2 (eficiencia aparente >100%); revisar su validación experimental.")
    selected_sheet, header_row, last_data_row, mapping = _sheet_table_bound(source, sheet_name)
    meta_cols = mapping["metadata"]
    assay_cols = mapping["assays"]
    max_col = max(list(meta_cols.values()) + [col for cols in assay_cols.values() for col in cols])
    records = []
    samples = []
    seen_samples = set()
    workbook = openpyxl.load_workbook(source, read_only=True, data_only=True)
    try:
        sheet = workbook[selected_sheet]
        for source_row, row in enumerate(sheet.iter_rows(min_row=header_row + 1,
                max_row=last_data_row, max_col=max_col, values_only=True), header_row + 1):
            raw_meta = {name: row[column - 1] for name, column in meta_cols.items()}
            raw_ct_values = [row[col - 1] for cols in assay_cols.values() for col in cols]
            if all(value is None or str(value).strip() == "" for value in list(raw_meta.values()) + raw_ct_values):
                continue
            if _header_mapping({column: value for column, value in enumerate(row, 1) if value is not None}) is not None:
                continue  # Repeated table headers are not samples.
            experiment = _identifier(raw_meta["experiment"], "experimento", source_row, integer=True)
            tank = _identifier(raw_meta["tank"], "estanque", source_row)
            fish = _identifier(raw_meta["fish_id"], "ID del pez", source_row)
            try:
                week = float(raw_meta["week"])
            except (ValueError, TypeError):
                raise ValueError("Fila %s: semana no numérica." % source_row)
            if not math.isfinite(week) or week < 0:
                raise ValueError("Fila %s: semana inválida." % source_row)
            week = int(week) if week.is_integer() else week
            group = _canonical_group(raw_meta["group"], source_row)
            tissue = _canonical_tissue(raw_meta["tissue"], source_row)
            sample_key = (experiment, tank, week, group, fish, tissue)
            if sample_key in seen_samples:
                raise ValueError("Clave de muestra duplicada en fila %s: %s." % (source_row, sample_key))
            seen_samples.add(sample_key)
            base = {"experiment": experiment, "tank": tank, "week": week, "group": group,
                    "fish_id": fish, "tissue": tissue, "source_row": source_row,
                    "source_sheet": selected_sheet}
            ref_raw = [row[col - 1] for col in assay_cols["ACTB"]]
            ref = _ct_stats(ref_raw, min_replicates)
            ref_cells = ",".join("%s%s" % (get_column_letter(col), source_row) for col in assay_cols["ACTB"])
            sample = dict(base, reference_mean=ref["mean"], reference_n=ref["n"],
                          reference_sd=ref["sd"], reference_range=ref["range"], reference_cells=ref_cells)
            for index, value in enumerate(ref_raw, 1):
                sample["raw_reference_ct%s" % index] = value
                sample["reference_ct%s" % index] = ref["values"][index - 1]
            samples.append(sample)
            for gene in GENES_ORDER:
                target_raw = [row[col - 1] for col in assay_cols[gene]]
                target = _ct_stats(target_raw, min_replicates)
                flags = []
                if target["n"] < 3:
                    flags.append("target_replicates_incomplete")
                if ref["n"] < 3:
                    flags.append("reference_replicates_incomplete")
                if target["invalid"]:
                    flags.append("target_invalid_ct")
                if ref["invalid"]:
                    flags.append("reference_invalid_ct")
                if target["range"] > qc_range:
                    flags.append("target_range_gt_threshold")
                if ref["range"] > qc_range:
                    flags.append("reference_range_gt_threshold")
                if target["mean"] >= high_ct:
                    flags.append("target_mean_high_ct")
                usable = target["n"] >= min_replicates and ref["n"] >= min_replicates
                if not usable:
                    flags.append("insufficient_numeric_ct")
                delta_ct = target["mean"] - ref["mean"] if usable else np.nan
                log2_norm = (-target["mean"] * math.log2(factors[gene]) +
                             ref["mean"] * math.log2(factors["ACTB"])) if usable else np.nan
                record = dict(base, gene=gene, target_mean=target["mean"], reference_mean=ref["mean"],
                    target_n=target["n"], reference_n=ref["n"], target_sd=target["sd"], reference_sd=ref["sd"],
                    target_range=target["range"], reference_range=ref["range"], delta_ct=delta_ct,
                    control_group=CONTROL_GROUP[group], log2_normalized_efficiency=log2_norm,
                    target_factor=factors[gene], reference_factor=factors["ACTB"],
                    reference_cells=ref_cells,
                    target_cells=",".join("%s%s" % (get_column_letter(col), source_row) for col in assay_cols[gene]),
                    measurement_usable=bool(usable), repeated_triplicate=False, qc_flag=";".join(flags))
                for index in range(1, 4):
                    record["target_ct%s" % index] = target["values"][index - 1]
                    record["reference_ct%s" % index] = ref["values"][index - 1]
                    record["raw_target_ct%s" % index] = target_raw[index - 1]
                    record["raw_reference_ct%s" % index] = ref_raw[index - 1]
                records.append(record)
    finally:
        workbook.close()
    if not records:
        raise ValueError("No se encontraron muestras analizables en la tabla seleccionada.")
    records = pd.DataFrame.from_records(records)
    samples = pd.DataFrame.from_records(samples)
    # Exact ordered triplicates are flags only: limited precision can also yield
    # coincidences. Never assume provenance or exclude measurements automatically.
    signature_cols = ["gene", "target_ct1", "target_ct2", "target_ct3"]
    complete = records["target_n"].eq(3)
    repeated_mask = pd.Series(False, index=records.index)
    repeated_mask.loc[complete] = records.loc[complete].groupby(signature_cols, sort=False)["experiment"].transform("nunique").gt(1)
    records.loc[repeated_mask, "repeated_triplicate"] = True
    records.loc[repeated_mask, "qc_flag"] = records.loc[repeated_mask, "qc_flag"].map(
        lambda value: (value + ";" if value else "") + "repeated_target_triplicate")
    repeated = records.loc[repeated_mask, ["experiment", "tank", "week", "group", "fish_id", "tissue", "gene",
        "source_row", "target_cells", "target_ct1", "target_ct2", "target_ct3"]].copy()
    if len(repeated):
        for duplicate_id, (_, matching) in enumerate(repeated.groupby(signature_cols, sort=False), 1):
            repeated.loc[matching.index, "duplicate_signature_id"] = duplicate_id
            repeated.loc[matching.index, "matching_source_rows"] = ",".join(str(int(value)) for value in matching["source_row"])
            repeated.loc[matching.index, "matching_specimens"] = len(matching)
        repeated["duplicate_signature_id"] = repeated["duplicate_signature_id"].astype(int)
        repeated["matching_specimens"] = repeated["matching_specimens"].astype(int)
        warnings.append("Se detectaron %s registros con triplicados diana exactamente repetidos entre experimentos (%s firmas); revisar la fuente. Se conservaron todos los valores." %
                        (len(repeated), repeated["duplicate_signature_id"].nunique()))
    else:
        repeated = repeated.assign(duplicate_signature_id=pd.Series(dtype=int),
                                   matching_source_rows=pd.Series(dtype=str), matching_specimens=pd.Series(dtype=int))
    # Calculate control calibrators from raw usable fish, first averaging within
    # tanks and then giving each represented control tank equal weight.
    tank_keys = ["experiment", "tank", "week", "group", "tissue", "gene"]
    control_keys = ["experiment", "week", "tissue", "gene", "group"]
    preliminary_tanks = records.groupby(tank_keys, sort=False, dropna=False).agg(
        mean_delta_ct=("delta_ct", "mean"), mean_log2_norm_eff=("log2_normalized_efficiency", "mean"))
    preliminary_tanks = preliminary_tanks.reset_index()
    calibrators = preliminary_tanks.groupby(control_keys, sort=False, dropna=False).agg(
        control_delta_ct=("mean_delta_ct", "mean"),
        control_log2_normalized_efficiency=("mean_log2_norm_eff", "mean"),
        n_control_tanks=("mean_delta_ct", "count")).reset_index().rename(columns={"group": "control_group"})
    records = records.merge(calibrators, how="left", on=["experiment", "week", "tissue", "gene", "control_group"],
                            validate="many_to_one", sort=False)
    records["n_control_tanks"] = records["n_control_tanks"].fillna(0).astype(int)
    records["delta_delta_ct"] = records["delta_ct"] - records["control_delta_ct"]
    records["log2_fc"] = -records["delta_delta_ct"]
    records["log2_fc_efficiency"] = records["log2_normalized_efficiency"] - records["control_log2_normalized_efficiency"]
    records["fold_change"] = records["log2_fc"].map(_exp2)
    records["fold_change_efficiency"] = records["log2_fc_efficiency"].map(_exp2)
    records["analyzable"] = records["measurement_usable"] & records["control_delta_ct"].notna()
    missing_control = records["measurement_usable"] & records["control_delta_ct"].isna()
    records.loc[missing_control, "qc_flag"] = records.loc[missing_control, "qc_flag"].map(
        lambda value: (value + ";" if value else "") + "missing_matched_control")
    if missing_control.any():
        warnings.append("%s registros carecen de un control compatible con Ct válidos; se conservan con ΔΔCt y expresión relativa no disponibles." % int(missing_control.sum()))

    tank_rows = []
    for values, group_records in records.groupby(tank_keys, sort=False, dropna=False):
        usable = group_records.loc[group_records["analyzable"]]
        result = dict(zip(tank_keys, values))
        result.update(n_fish=int(len(usable)), n_fish_total=int(len(group_records)),
            mean_delta_ct=_finite_mean(usable["delta_ct"]),
            mean_log2_fc=_finite_mean(usable["log2_fc"]),
            mean_log2_fc_efficiency=_finite_mean(usable["log2_fc_efficiency"]),
            sd_fish_log2_fc=_finite_sd(usable["log2_fc"]),
            sd_fish_log2_fc_efficiency=_finite_sd(usable["log2_fc_efficiency"]),
            n_control_tanks=int(group_records["n_control_tanks"].max()),
            qc_count=int(group_records["qc_flag"].ne("").sum()),
            repeat_count=int(group_records["repeated_triplicate"].sum()))
        result["geometric_fold"] = _exp2(result["mean_log2_fc"])
        result["geometric_fold_efficiency"] = _exp2(result["mean_log2_fc_efficiency"])
        tank_rows.append(result)
    tanks = pd.DataFrame(tank_rows)
    experiment_keys = ["experiment", "week", "group", "tissue", "gene"]
    experiment_rows = []
    fish_groups = records.groupby(experiment_keys, sort=False, dropna=False)
    for values, group_tanks in tanks.groupby(experiment_keys, sort=False, dropna=False):
        fish = fish_groups.get_group(values)
        usable = fish.loc[fish["analyzable"]]
        result = dict(zip(experiment_keys, values))
        result.update(mean_log2_fc=_finite_mean(group_tanks["mean_log2_fc"]),
            sd_fish_log2_fc=_finite_sd(usable["log2_fc"]),
            mean_log2_fc_efficiency=_finite_mean(group_tanks["mean_log2_fc_efficiency"]),
            sd_fish_log2_fc_efficiency=_finite_sd(usable["log2_fc_efficiency"]),
            n_fish=int(group_tanks["n_fish"].sum()), n_fish_total=int(group_tanks["n_fish_total"].sum()),
            n_tanks=int(group_tanks["mean_log2_fc"].notna().sum()),
            n_control_tanks=int(group_tanks["n_control_tanks"].max()),
            qc_count=int(group_tanks["qc_count"].sum()), repeat_count=int(group_tanks["repeat_count"].sum()))
        result["geometric_fold"] = _exp2(result["mean_log2_fc"])
        result["geometric_fold_efficiency"] = _exp2(result["mean_log2_fc_efficiency"])
        experiment_rows.append(result)
    experiments = pd.DataFrame(experiment_rows)
    overall_keys = ["week", "group", "tissue", "gene"]
    overall_rows = []
    for values, group_experiments in experiments.groupby(overall_keys, sort=False, dropna=False):
        usable = group_experiments.loc[group_experiments["mean_log2_fc"].notna()]
        result = dict(zip(overall_keys, values))
        result.update(n_experiments=int(len(usable)),
            mean_log2_fc=_finite_mean(usable["mean_log2_fc"]), sd_log2_fc=_finite_sd(usable["mean_log2_fc"]),
            mean_log2_fc_efficiency=_finite_mean(usable["mean_log2_fc_efficiency"]),
            sd_log2_fc_efficiency=_finite_sd(usable["mean_log2_fc_efficiency"]),
            min_log2_fc=float(usable["mean_log2_fc"].min()) if len(usable) else np.nan,
            max_log2_fc=float(usable["mean_log2_fc"].max()) if len(usable) else np.nan,
            n_fish=int(group_experiments["n_fish"].sum()), n_tanks=int(group_experiments["n_tanks"].sum()),
            qc_count=int(group_experiments["qc_count"].sum()), repeat_count=int(group_experiments["repeat_count"].sum()))
        result["geometric_fold"] = _exp2(result["mean_log2_fc"])
        result["geometric_fold_efficiency"] = _exp2(result["mean_log2_fc_efficiency"])
        overall_rows.append(result)
    overall = pd.DataFrame(overall_rows)
    experiments_order = sorted(int(value) for value in samples["experiment"].unique())
    weeks = sorted(samples["week"].unique().tolist())
    qc_counts = {name: int(records["qc_flag"].str.split(";").map(lambda flags: name in flags).sum())
        for name in sorted({flag for value in records["qc_flag"] for flag in value.split(";") if flag})}
    if (~records["measurement_usable"]).any():
        warnings.append("%s registros no alcanzan el mínimo de Ct válidos para diana y referencia; se conservaron sin calcular expresión relativa." % int((~records["measurement_usable"]).sum()))
    range_count = int((records["target_range"].gt(qc_range) | records["reference_range"].gt(qc_range)).sum())
    if range_count:
        warnings.append("%s registros tienen un rango técnico superior a %.3g Ct en diana o referencia; revisar las réplicas. Esta marca no excluye datos." % (range_count, qc_range))
    high_count = int(records["target_mean"].ge(high_ct).sum())
    if high_count:
        warnings.append("%s registros tienen Ct medio de diana ≥ %.3g; la cuantificación puede ser incierta cerca del límite del ensayo. No se aplicó exclusión automática." % (high_count, high_ct))
    if experiments["n_tanks"].le(1).any():
        warnings.append("Hay un solo estanque por grupo y semana en al menos una comparación. Los peces son submuestras; los triplicados técnicos y los peces no equivalen a estanques independientes.")
    tank_schedule = samples[["experiment", "week", "group", "tank"]].drop_duplicates()
    tank_changes = tank_schedule.groupby(["experiment", "group"], sort=False)["tank"].nunique().gt(1).any()
    if tank_changes:
        warnings.append("Los identificadores de estanque cambian entre bloques de semanas; el tiempo y el bloque de estanque no pueden separarse con este diseño.")
    warnings.extend([
        "La estabilidad de β-actina y las eficiencias de amplificación deben validarse antes de interpretar la expresión relativa; este archivo no permite confirmarlas.",
        "El control emparejado se estima dentro de experimento, semana, tejido y gen; su incertidumbre compartida no se elimina al aumentar el número de peces.",
        "Los resúmenes son descriptivos y no incluyen pruebas de hipótesis ni valores p. Los experimentos tienen el mismo peso en el promedio global.",
        "La expresión de SOD y CAT no mide directamente actividad enzimática ni capacidad antioxidante; IL-10 debe interpretarse en su contexto regulador.",
    ])
    metadata = {
        "source_filename": source.name,
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "source_sheet": selected_sheet, "header_row": int(header_row), "last_data_row": int(last_data_row),
        "column_mapping": {
            "metadata": {key: get_column_letter(col) for key, col in meta_cols.items()},
            "assays": {key: [get_column_letter(col) for col in cols] for key, cols in assay_cols.items()},
        },
        "n_samples": int(len(samples)), "n_records": int(len(records)),
        "n_analyzable_records": int(records["analyzable"].sum()), "n_experiments": len(experiments_order),
        "experiments_order": experiments_order, "weeks": weeks,
        "genes_order": GENES_ORDER.copy(), "tissues_order": TISSUES_ORDER.copy(), "groups_order": GROUPS_ORDER.copy(),
        "normalization": {
            "reference": "ACTB", "target_ct": "arithmetic mean of valid positive technical Ct values",
            "delta_ct": "target_mean - reference_mean",
            "control_delta_ct": "mean of control tank means within the same experiment, week, tissue and gene",
            "delta_delta_ct": "delta_ct - control_delta_ct", "log2_fc": "-delta_delta_ct",
            "fold_change": "2 ** (-delta_delta_ct)", "control_groups": CONTROL_GROUP.copy(),
            "efficiency_factors": factors, "efficiencies_assumed": assumed_efficiencies,
            "efficiency_log2_normalization": "-target_mean * log2(E_target) + reference_mean * log2(E_ACTB)",
            "log2_fc_efficiency": "efficiency-normalized log2 expression minus its matched control-tank mean",
            "hierarchy": "technical Ct means within fish; fish means within tank; equal-weight tank means within experiment; equal-weight experiment means overall",
            "geometric_fold": "2 ** mean_log2_fc; not arithmetic mean of individual fold changes",
            "minimum_valid_replicates": int(min_replicates),
        },
        "qc": {"range_threshold_ct": float(qc_range), "high_target_mean_ct_threshold": float(high_ct),
            "flag_counts": qc_counts, "flags_exclude_data": False,
            "repeated_triplicate_records": int(len(repeated)),
            "repeated_triplicate_signatures": int(repeated["duplicate_signature_id"].nunique()),
            "rule": "Retain all rows; calculate expression only with sufficient valid target/reference Ct and a matched valid control."},
        "tank_schedule": tank_schedule.to_dict("records"),
        "inference": "No p values, confidence intervals or formal hypothesis tests. Fish SD and experiment SD are descriptive.",
        "biological_interpretation": "Transcript abundance does not directly establish pathway function, protein abundance, enzyme activity or viral replication.",
    }
    return {"records": records, "tanks": tanks, "experiments": experiments,
        "overall": overall, "repeated_triplicates": repeated, "samples": samples,
        "warnings": warnings, "metadata": metadata, "experiments_order": experiments_order,
        "weeks": weeks, "genes_order": GENES_ORDER.copy(), "tissues_order": TISSUES_ORDER.copy()}



GENE_LABELS = {'RIG-I': 'RIG-I', 'IFN-alpha': 'IFN-α', 'Mx': 'Mx',
               'IL-1beta': 'IL-1β', 'IL-10': 'IL-10', 'SOD': 'SOD', 'CAT': 'CAT'}
TISSUE_LABELS = {'Sangre': 'Blood', 'Corazón': 'Heart', 'Bazo': 'Spleen'}
EXPOSED_GROUPS = ['Infectado PRV-3', 'Cohabitante PRV-3']
CONTRAST_LABELS = ['Infected vs mock', 'Exposed cohabitants vs mock cohabitants']


def scientific_style():
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 7,
        'axes.labelsize': 7, 'axes.titlesize': 8,
        'xtick.labelsize': 6.7, 'ytick.labelsize': 7,
        'axes.linewidth': 0.45, 'xtick.major.width': 0.45,
        'ytick.major.width': 0.45, 'text.color': 'black',
        'axes.labelcolor': 'black', 'savefig.facecolor': 'white',
        'figure.facecolor': 'white', 'pdf.fonttype': 42,
        'ps.fonttype': 42, 'svg.fonttype': 'none',
    })


def save_figure(fig, stem, dpi=400, tiff=False):
    stem = Path(stem)
    for extension in ['png', 'pdf', 'svg']:
        fig.savefig(str(stem) + '.' + extension, dpi=dpi,
                    facecolor='white', edgecolor='white')
    if tiff:
        fig.savefig(str(stem) + '.tif', dpi=600, facecolor='white',
                    pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)


def heatmap_figure(data, output_stem, color_limit, striped=True, dpi=400,
                   tiff=False, annotate=False):
    """Main: each week contains E1/E2/E3 strips. Alternative: mean of experiments."""
    scientific_style()
    exps = data['experiments_order']
    weeks = data['weeks']
    genes = data['genes_order']
    tissues = data['tissues_order']
    effects = data['experiments']
    overall = data['overall']
    n_exp = len(exps)
    multiplier = n_exp if striped else 1
    height_mm = 110 if striped else 100
    fig, axes = plt.subplots(2, 3, figsize=(180 / 25.4, height_mm / 25.4))
    fig.subplots_adjust(left=.108, right=.985, top=.88, bottom=.255,
                        hspace=.55, wspace=.16)
    cmap = plt.get_cmap('RdBu_r').copy()
    cmap.set_bad('#D9D9D9')
    norm = TwoSlopeNorm(vmin=-color_limit, vcenter=0, vmax=color_limit)
    lookup = effects.set_index(['experiment', 'week', 'group', 'tissue', 'gene'])
    mean_lookup = overall.set_index(['week', 'group', 'tissue', 'gene'])
    for r, group in enumerate(EXPOSED_GROUPS):
        for c, tissue in enumerate(tissues):
            ax = axes[r, c]
            mat = np.full((len(genes), len(weeks) * multiplier), np.nan)
            for i, gene in enumerate(genes):
                for j, week in enumerate(weeks):
                    if striped:
                        for k, experiment in enumerate(exps):
                            key = (experiment, week, group, tissue, gene)
                            if key in lookup.index:
                                mat[i, j * n_exp + k] = lookup.loc[key, 'mean_log2_fc_efficiency']
                    else:
                        key = (week, group, tissue, gene)
                        if key in mean_lookup.index:
                            row = mean_lookup.loc[key]
                            if row['n_experiments'] == n_exp:
                                mat[i, j] = row['mean_log2_fc_efficiency']
            im = ax.imshow(np.ma.masked_invalid(mat), aspect='auto', interpolation='nearest',
                           norm=norm, cmap=cmap)
            centers = np.arange(len(weeks)) * multiplier + (multiplier - 1) / 2
            ax.set_xticks(centers)
            ax.set_xticklabels([f'{float(w):g}' for w in weeks])
            ax.set_yticks(np.arange(len(genes)))
            ax.set_yticklabels([GENE_LABELS.get(g, g) for g in genes] if c == 0 else [])
            ax.tick_params(axis='both', length=0, pad=3)
            if r == 0:
                ax.set_title(TISSUE_LABELS[tissue], pad=8)
                ax.set_xticklabels([])
            for boundary in [2.5, 4.5]:
                if boundary < len(genes) - .5:
                    ax.axhline(boundary, color='white', lw=.85)
            for j in range(1, len(weeks)):
                ax.axvline(j * multiplier - .5, color='white', lw=.7)
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.text(-.07, 1.105, 'ABCDEF'[r * 3 + c], transform=ax.transAxes,
                    ha='left', va='bottom', fontsize=9, weight='bold')
            if annotate and not striped:
                for i in range(len(genes)):
                    for j in range(len(weeks)):
                        value = mat[i, j]
                        if np.isfinite(value):
                            ax.text(j, i, f'{value:.1f}', ha='center', va='center', fontsize=5.3,
                                    color='white' if abs(value) > color_limit * .58 else 'black')
    fig.text(.108, .975, CONTRAST_LABELS[0], ha='left', va='top', fontsize=8)
    fig.text(.108, .574, CONTRAST_LABELS[1], ha='left', va='center', fontsize=8)
    fig.text(.55, .194, 'Week', ha='center', va='center', fontsize=7)
    if striped:
        exp_key = ', '.join('E' + str(e) for e in exps)
        detail = 'Within each week: ' + exp_key + ' (left to right)'
    else:
        detail = 'Equal-weight mean of ' + str(n_exp) + ' experiment effects'
    fig.text(.55, .148, detail, ha='center', va='center', fontsize=6.7)
    cax = fig.add_axes([.30, .075, .55, .026])
    tick_values = np.linspace(-color_limit, color_limit, 7)
    cb = fig.colorbar(im, cax=cax, orientation='horizontal', ticks=tick_values)
    cb.ax.tick_params(length=2, width=.45, labelsize=6.5, pad=2)
    cb.set_label('log₂ fold change', labelpad=3, fontsize=7)
    cb.outline.set_linewidth(.4)
    save_figure(fig, output_stem, dpi=dpi, tiff=tiff)


def temporal_figure(data, selected_genes, output_stem, dpi=400):
    """Optional detail: experiment means as points; equal-weight mean and SD."""
    scientific_style()
    effects = data['experiments']
    overall = data['overall']
    weeks = data['weeks']
    exps = data['experiments_order']
    nr = len(selected_genes)
    fig, axes = plt.subplots(nr, 3, figsize=(180 / 25.4, (42 * nr + 25) / 25.4), squeeze=False)
    fig.subplots_adjust(left=.11, right=.985, top=.84, bottom=.14, wspace=.20, hspace=.34)
    colors = ['#D55E00', '#0072B2']
    markers = ['o', 's', '^', 'D', 'v', 'P']
    for i, gene in enumerate(selected_genes):
        subset = effects[(effects.gene == gene) & effects.group.isin(EXPOSED_GROUPS)]
        values = subset.mean_log2_fc_efficiency.dropna()
        overall_gene = overall[(overall.gene == gene) & overall.group.isin(EXPOSED_GROUPS)]
        bounds = pd.concat([values,
                            overall_gene.mean_log2_fc_efficiency - overall_gene.sd_log2_fc_efficiency,
                            overall_gene.mean_log2_fc_efficiency + overall_gene.sd_log2_fc_efficiency]).dropna()
        low = min(-1, bounds.min() - .7) if len(bounds) else -1
        high = max(1, bounds.max() + .7) if len(bounds) else 1
        for j, tissue in enumerate(data['tissues_order']):
            ax = axes[i, j]
            ax.axhline(0, color='.55', lw=.55, ls='--')
            for k, group in enumerate(EXPOSED_GROUPS):
                s = overall[(overall.gene == gene) & (overall.tissue == tissue) &
                            (overall.group == group)].sort_values('week')
                s = s[s.n_experiments == len(exps)]
                ax.errorbar(s.week, s.mean_log2_fc_efficiency,
                            yerr=s.sd_log2_fc_efficiency, color=colors[k], lw=1,
                            capsize=2, marker=None, zorder=2)
                for m, exp in enumerate(exps):
                    q = subset[(subset.tissue == tissue) & (subset.group == group) &
                               (subset.experiment == exp)].sort_values('week')
                    offset = (m - (len(exps) - 1) / 2) * .055 + (k - .5) * .07
                    ax.scatter(q.week + offset, q.mean_log2_fc_efficiency,
                               s=14, marker=markers[m % len(markers)],
                               facecolors='white', edgecolors=colors[k], linewidths=.7, zorder=3)
            ax.set_xticks(weeks)
            ax.set_xlim(min(weeks) - .35, max(weeks) + .35)
            ax.set_ylim(low, high)
            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)
            if j == 0:
                ax.set_ylabel(GENE_LABELS[gene] + '\nlog₂ fold change')
            if i == 0:
                ax.set_title(TISSUE_LABELS[tissue], pad=7)
            if i == nr - 1:
                ax.set_xlabel('Week')
    handles = [Line2D([0], [0], color=colors[k], lw=1.2, label=CONTRAST_LABELS[k]) for k in range(2)]
    handles += [Line2D([0], [0], marker=markers[m % len(markers)], color='black',
                       markerfacecolor='white', linestyle='none', markersize=4,
                       label='E' + str(e)) for m, e in enumerate(exps)]
    fig.legend(handles=handles[:2], loc='upper left', bbox_to_anchor=(.11, .995),
               frameon=False, ncol=1, fontsize=6.2, borderaxespad=0)
    fig.legend(handles=handles[2:], loc='upper right', bbox_to_anchor=(.985, .995),
               frameon=False, ncol=len(exps), fontsize=6.2, borderaxespad=0,
               columnspacing=.8, handletextpad=.4)
    fig.text(.11, .035, 'Points: experiment means. Lines and bars: mean ± SD between experiments.', fontsize=6.5)
    save_figure(fig, output_stem, dpi=dpi)


def read_efficiencies(path):
    """Amplification factor: 2.0 = 100% efficiency; never estimate from these Ct."""
    factors = {gene: 2.0 for gene in ['ACTB'] + GENES_ORDER}
    if path is None:
        return factors
    table = pd.read_csv(path)
    if not {'gene', 'factor'}.issubset(table.columns):
        raise ValueError('El CSV de eficiencias debe contener las columnas gene,factor.')
    table['gene'] = table['gene'].astype(str).str.strip()
    if table.gene.duplicated().any():
        raise ValueError('Hay genes repetidos en el CSV de eficiencias.')
    for _, row in table.iterrows():
        gene = str(row['gene']).strip()
        if gene not in factors:
            raise ValueError('Gen desconocido en eficiencias: ' + gene)
        value = float(row['factor'])
        if not math.isfinite(value) or not 1 < value <= 2.2:
            raise ValueError('El factor de amplificación debe estar entre 1 y 2.2 (mayor que 1).')
        factors[gene] = value
    missing = sorted(set(factors) - set(table['gene']))
    if missing:
        print('REVISAR: ensayos sin factor suministrado; se usa 2.0 para:', ', '.join(missing))
    return factors


def choose_input():
    try:
        import tkinter as tk
        from tkinter import filedialog
        root = tk.Tk()
        root.withdraw()
        selected = filedialog.askopenfilename(title='Selecciona el Excel con los Ct',
                                              filetypes=[('Excel', '*.xlsx')])
        root.destroy()
        if selected:
            return Path(selected)
        raise SystemExit('Selección cancelada.')
    except (ImportError, RuntimeError):
        pass
    except Exception as exc:
        # Headless Linux commonly raises TclError; console fallback remains usable.
        print('No se pudo abrir el selector de archivos:', exc)
    selected = input('Ruta al Excel (.xlsx): ').strip().strip('"').strip("'")
    if not selected:
        raise SystemExit('No se indicó un archivo.')
    return Path(selected).expanduser()


def make_output_folder(source, requested, overwrite):
    if requested:
        output = Path(requested).expanduser().resolve()
        if output.exists() and any(output.iterdir()) and not overwrite:
            raise ValueError('La carpeta de salida ya contiene archivos. Elige otra o usa --sobrescribir.')
    else:
        name = 'Resultados_expresion_' + dt.datetime.now().strftime('%Y%m%d_%H%M%S')
        output = source.parent / name
        counter = 1
        while output.exists():
            output = source.parent / (name + '_' + str(counter))
            counter += 1
    output.mkdir(parents=True, exist_ok=True)
    return output


def write_results(data, output, source, args, factors, color_limit):
    tables = {
        'datos_delta_delta_ct.csv': data['records'],
        'resumen_por_estanque.csv': data['tanks'],
        'resumen_por_experimento.csv': data['experiments'],
        'resumen_entre_experimentos.csv': data['overall'],
        'muestras_y_beta_actina.csv': data['samples'],
        'triplicados_repetidos_revisar.csv': data['repeated_triplicates'],
    }
    records = data['records']
    tables['alertas_qc.csv'] = records[records['qc_flag'].fillna('').ne('')].copy()
    for filename, table in tables.items():
        table.to_csv(output / filename, index=False, encoding='utf-8-sig', float_format='%.12g')
    n_analyzable = int(records['analyzable'].sum())
    manifest = {
        'created_at': dt.datetime.now().astimezone().isoformat(),
        'input_filename': source.name,
        'input_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
        'input_sheet': data['metadata'],
        'n_samples': len(data['samples']), 'n_sample_gene_records': len(records),
        'n_analyzable_sample_gene_records': n_analyzable,
        'n_experiments': len(data['experiments_order']),
        'experiment_order': data['experiments_order'], 'weeks': data['weeks'],
        'technical_range_review_threshold_ct': args.rango_qc,
        'high_mean_ct_review_threshold': args.ct_alto,
        'minimum_usable_technical_replicates': args.min_replicas,
        'amplification_factors': factors,
        'color_scale_log2_fc': [-color_limit, color_limit],
        'normalization': 'Within experiment, tissue, gene and week, using the matched mock group. Equal weight for tanks, then experiments.',
        'statistical_testing': 'None; descriptive results. Fish in a tank and technical replicates are not independent treatment replicates.',
        'automatic_qc_exclusions': False,
        'python_version': platform.python_version(),
        'packages': {m: importlib.import_module(m).__version__ for m in _required},
        'warnings': data['warnings'],
    }
    (output / 'manifest_analisis.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False,
                  default=lambda x: x.item() if isinstance(x, np.generic) else str(x)), encoding='utf-8')
    qc_counts = records.assign(has_qc=records.qc_flag.fillna('').ne('')).groupby('experiment').agg(
        registros=('gene', 'size'), alertas=('has_qc', 'sum'),
        triplicados_repetidos=('repeated_triplicate', 'sum')).to_string()
    corrected = any(abs(v - 2.0) > 1e-10 for v in factors.values())
    text = f'''ANÁLISIS DE EXPRESIÓN RELATIVA — VIRIONLAB

Archivo de entrada: {source.name}
Muestras/tejidos: {len(data['samples'])}; registros muestra-gen: {len(records)}.
Registros con cálculo disponible: {n_analyzable}.
Experimentos: {', '.join(map(str, data['experiments_order']))}.

CÁLCULOS
1. Promedio aritmético de los Ct técnicos válidos de cada gen y de beta-actina.
   Se necesitan al menos {args.min_replicas} réplicas válidas. Los valores vacíos, no numéricos,
   no finitos o no positivos se conservan en las columnas raw y se marcan; no se sustituyen por Ct=40.
2. delta_ct = target_mean - reference_mean.
3. Calibrador: media de delta_ct del control del MISMO experimento, tejido, gen y semana.
   Infectado PRV-3 / Mock; Cohabitante PRV-3 / Cohabitante mock.
   Primero se promedian peces dentro de cada estanque y luego los estanques con igual peso.
4. delta_delta_ct = delta_ct - control_delta_ct.
   log2_fc = -delta_delta_ct; fold_change = 2**(-delta_delta_ct).
5. Para resumir cada tratamiento se promedian los peces dentro de cada estanque,
   los estanques dentro de cada experimento y los experimentos con igual peso.
   El fold change del resumen es 2**media(log2FC): una media geométrica.
6. sd_log2_fc es la desviación estándar ENTRE experimentos; sd_fish_log2_fc describe peces.

EFICIENCIA Y GEN DE REFERENCIA
Las columnas clásicas siempre usan 2^(-delta_delta_ct), que supone eficiencias comparables
y cercanas al 100%. Factores empleados: {json.dumps(factors, ensure_ascii=False)}.
Las columnas *_efficiency y las figuras usan factores suministrados si se especifican.
¿Se suministró una corrección distinta de 2?: {corrected}.
Fórmula corregida: log2(E_target)*(Ct_control_target-Ct_target)
                   - log2(E_reference)*(Ct_control_reference-Ct_reference).
En el archivo actual, con todos los factores en 2, ambas expresiones coinciden.
La estabilidad de beta-actina y la eficiencia de cada ensayo requieren validación experimental.

FIGURA PRINCIPAL
Figura_expresion_tres_experimentos: seis paneles, sangre/corazón/bazo por columnas,
infectados y cohabitantes expuestos por filas. Cada semana contiene una franja por
experimento en el orden indicado en la figura. Los colores muestran la media log2FC
de cada experimento, conservando la heterogeneidad entre ellos. Rojo = aumento;
azul = disminución frente al control correspondiente. Gris = dato no disponible.
Escala común: {-color_limit:g} a {color_limit:g}; no se agrupan tiempos por similitud.
Los límites entre familias separan RIG-I/IFN-alpha/Mx, IL-1beta/IL-10 y SOD/CAT.
La anchura de las semanas en el heatmap es categórica; las curvas opcionales usan
las distancias temporales reales. PNG 400 dpi por defecto; TIFF 600 dpi; PDF/SVG vectoriales.
Si se usó --alternativas, se incluyen una media de experimentos y curvas por familia
con puntos por experimento y media ± SD entre experimentos.

CONTROL DE CALIDAD Y DISEÑO
Se marcan rangos técnicos >{args.rango_qc:g} Ct y medias Ct >= {args.ct_alto:g}, sin excluir datos.
Estos valores son umbrales de revisión, NO límites de detección/cuantiﬁcación ni criterios
de positividad validados. No se eliminan outliers ni se cambian números automáticamente.
Se señalan triplicados exactos repetidos entre experimentos distintos, con sus filas/celdas.
La coincidencia requiere revisar el archivo de origen; no demuestra por sí misma un error.
En este diseño hay peces muestreados de un mismo estanque; no se consideran
réplicas independientes de tratamiento. No se generan p-valores ni estrellas.
Los valores de semana 0 son comparaciones contemporáneas frente a controles; no se fuerzan a cero.

Resumen de revisión por experimento (los tipos de alerta pueden superponerse):
{qc_counts}

Avisos del análisis:
''' + '\n'.join('- ' + str(w) for w in data['warnings']) + '''

ARCHIVOS
datos_delta_delta_ct.csv: Ct crudos/promedios, delta_ct, calibrador, delta_delta_ct,
log2_fc, fold_change, corrección opcional de eficiencia y QC para TODAS las muestras/gen.
resumen_por_estanque.csv: medias por estanque.
resumen_por_experimento.csv: efecto por experimento, grupo, semana, tejido y gen.
resumen_entre_experimentos.csv: medias, SD y número de experimentos disponibles.
muestras_y_beta_actina.csv: metadatos y Ct del gen de referencia.
triplicados_repetidos_revisar.csv: coincidencias exactas entre experimentos y procedencia.
alertas_qc.csv: subconjunto con marcas de revisión.
manifest_analisis.json: trazabilidad, parámetros, hash del Excel y versiones.
Las tablas CSV se guardan con BOM UTF-8 para que Excel reconozca los acentos.

REFERENCIAS METODOLÓGICAS
Livak KJ, Schmittgen TD. Methods 2001;25:402–408. doi:10.1006/meth.2001.1262.
MIQE 2.0. Clinical Chemistry 2025;71:634–651. doi:10.1093/clinchem/hvaf043.
'''
    (output / 'LEEME_resultados.txt').write_text(text, encoding='utf-8')
    legend = '''Figure X. Antiviral, inflammatory and antioxidant transcriptional responses across three PRV-3 exposure experiments. Heatmaps show gene expression in blood (A, D), heart (B, E) and spleen (C, F) from infected fish relative to mock fish (A–C), and exposed cohabitants relative to mock cohabitants (D–F). Within each week, the three adjacent strips represent experiments 1, 2 and 3, from left to right. Technical Ct replicates were averaged before normalization to beta-actin. Delta-delta Ct values were calculated against the matched control group within each experiment, tissue and sampling week. Each strip shows the mean log2 fold change for that experiment, obtained by averaging fish within tanks and then assigning equal weight to tanks. Red and blue indicate increased and decreased expression, respectively, relative to the corresponding control; zero indicates no difference. White horizontal dividers separate antiviral (RIG-I, IFN-alpha and Mx), inflammatory (IL-1beta and IL-10), and antioxidant (SOD and CAT) genes. Gray indicates unavailable values. Results are descriptive; technical replicates and fish within a tank were not treated as independent treatment replicates. The classical 2^(-delta-delta Ct) calculation assumes comparable amplification efficiencies.\n'''
    fish_counts = data['experiments'].loc[data['experiments'].group.isin(EXPOSED_GROUPS), 'n_fish'].dropna().unique()
    if len(fish_counts) == 1:
        legend += f"Each experiment contributed {int(fish_counts[0])} fish per exposed group, tissue and sampling week.\n"
    if corrected:
        legend += 'Displayed log2 fold changes were corrected using the assay amplification factors specified in manifest_analisis.json.\n'
    (output / 'Figure_legend_EN.txt').write_text(legend, encoding='utf-8')


def main(argv=None):
    parser = argparse.ArgumentParser(description='Calcula delta-delta Ct y grafica los tres experimentos de PRV-3.',
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('excel', nargs='?', help='Archivo XLSX con los Ct crudos y metadatos; sin ruta abre un selector.')
    parser.add_argument('--salida', help='Carpeta de resultados; por defecto crea una junto al Excel.')
    parser.add_argument('--hoja', help='Nombre exacto de la hoja; por defecto detecta la tabla de Ct.')
    parser.add_argument('--alternativas', action='store_true', help='Genera además heatmap medio y curvas por familia.')
    parser.add_argument('--anotar-media', action='store_true', help='Escribe valores en el heatmap medio opcional.')
    parser.add_argument('--limite-color', type=float, help='Límite absoluto simétrico de la escala log2FC.')
    parser.add_argument('--rango-qc', type=float, default=1.0, help='Rango técnico Ct por encima del cual se marca revisión.')
    parser.add_argument('--ct-alto', type=float, default=35.0, help='Media Ct a partir de la cual se marca revisión.')
    parser.add_argument('--min-replicas', type=int, choices=[1, 2, 3], default=2, help='Mínimo de Ct técnicos válidos.')
    parser.add_argument('--eficiencias', help='CSV opcional gene,factor; 2.0 corresponde a 100%% de eficiencia.')
    parser.add_argument('--sobrescribir', action='store_true', help='Permite escribir en una carpeta que ya contiene resultados.')
    parser.add_argument('--dpi', type=int, default=400, help='Resolución PNG; PDF/SVG conservan texto y trazos vectoriales.')
    parser.add_argument('--sin-tiff', action='store_true', help='Omite el TIFF de 600 dpi de la figura principal.')
    args = parser.parse_args(argv)
    if not math.isfinite(args.rango_qc) or not math.isfinite(args.ct_alto) or args.rango_qc < 0 or args.ct_alto <= 0 or args.dpi < 100:
        parser.error('Revisa --rango-qc, --ct-alto y --dpi (mínimo 100).')
    if args.limite_color is not None and (not math.isfinite(args.limite_color) or args.limite_color <= 0):
        parser.error('--limite-color debe ser positivo y finito.')
    source = Path(args.excel).expanduser().resolve() if args.excel else choose_input().resolve()
    if not source.is_file() or source.suffix.lower() != '.xlsx':
        raise ValueError('Selecciona un archivo .xlsx existente: ' + str(source))
    factors = read_efficiencies(args.eficiencias)
    print('Leyendo Ct y calculando delta-delta Ct...')
    data = analyze_workbook(source, sheet_name=args.hoja, min_replicates=args.min_replicas,
                            qc_range=args.rango_qc, high_ct=args.ct_alto, efficiency_factors=factors if args.eficiencias else None)
    finite = data['experiments'].query('group in @EXPOSED_GROUPS')['mean_log2_fc_efficiency'].dropna()
    maximum = float(finite.abs().max()) if len(finite) else 1.0
    color_limit = args.limite_color if args.limite_color else max(2.0, math.ceil(maximum / 2) * 2.0)
    if maximum > color_limit:
        data['warnings'].append('Escala de color fijada por el usuario: algunos valores exceden el límite y saturan el color.')
    output = make_output_folder(source, args.salida, args.sobrescribir)
    print('Generando figura principal y tablas...')
    heatmap_figure(data, output / 'Figura_expresion_tres_experimentos', color_limit,
                   dpi=args.dpi, tiff=not args.sin_tiff)
    if args.alternativas:
        alternative = output / 'alternativas'
        alternative.mkdir(exist_ok=True)
        heatmap_figure(data, alternative / 'Heatmap_media_tres_experimentos', color_limit,
                       striped=False, dpi=args.dpi, annotate=args.anotar_media)
        for name, genes in [('Respuesta_antiviral', GENES_ORDER[:3]),
                            ('Respuesta_inflamatoria', GENES_ORDER[3:5]),
                            ('Respuesta_antioxidante', GENES_ORDER[5:])]:
            temporal_figure(data, genes, alternative / name, dpi=args.dpi)
    write_results(data, output, source, args, factors, color_limit)
    print('Listo. Resultados en:', output)
    print('Muestras:', len(data['samples']), '| registros muestra-gen:', len(data['records']))
    for warning in data['warnings']:
        print('REVISAR:', warning)
    return output


if __name__ == '__main__':
    try:
        main()
    except (ValueError, FileNotFoundError, PermissionError, zipfile.BadZipFile) as exc:
        print('No se completó el análisis:', exc, file=sys.stderr)
        sys.exit(1)
