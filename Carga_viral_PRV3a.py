#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Análisis descriptivo de carga de PRV-3 en salmón coho, versión 3.0.

Carlos Loncoman | VirionLab | Universidad Austral de Chile
Python >= 3.9. Abrir en Spyder y presionar F5, sin argumentos obligatorios.

Lee .xlsx directamente con la biblioteca estándar, incluso cuando Excel ha
formateado un millón de filas vacías. No modifica los archivos de entrada.
Dependencias de análisis: numpy, pandas, scipy y matplotlib.

Primero ajusta la curva completa y retira, sucesivamente, niveles enteros de
menor concentración. Por defecto utiliza el rango desde 10² hasta el nivel
superior disponible; informa su eficiencia real. El límite 100 es fijo.
Después solicita el dataset. Las trayectorias incluyen las estimaciones fuera
del rango con líneas sólidas; su interpretación se explica en la leyenda externa.
La calibración usa Ct = pendiente * log10(cantidad nominal) + intercepto.
No aplica delta-delta-Ct, no imputa Ct ni convierte un Ct tardío en negativo.
Las réplicas técnicas se promedian dentro de cada muestra. Las comparaciones
biológicas son descriptivas; los estanques son las unidades experimentales.

Ejemplo opcional para ejecución no interactiva:
python analizar_carga_viral_PRV3_v3_publicacion.py --standard curva.xlsx --data datos.xlsx \
    --batch --outdir resultados
"""

import argparse
import hashlib
import importlib
import json
import math
import os
import re
import shlex
import subprocess
import sys
import unicodedata
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path
from zipfile import ZipFile

VERSION = "3.0.0"
CALIBRATION_LOWER = 100.0
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
GROUPS = ["PRV-3 inoculated", "PRV-3 cohabitants", "Mock", "Mock cohabitants"]
COLORS = dict(zip(GROUPS, ["#C45427", "#00799A", "#525252", "#7C9576"]))
TISSUES = ["Blood", "Heart", "Spleen"]
DEPS = ("numpy", "pandas", "scipy", "matplotlib")
SOURCES = [
    "Bustin et al. (2025). MIQE 2.0. https://doi.org/10.1093/clinchem/hvaf043",
    "Percie du Sert et al. (2020). Reporting animal research: Explanation and "
    "elaboration for ARRIVE 2.0. https://doi.org/10.1371/journal.pbio.3000411",
]


def dependencies(interactive=True):
    """Instala sólo si falta una dependencia y el usuario acepta."""
    missing = []
    for name in DEPS:
        try:
            importlib.import_module(name)
        except ImportError:
            missing.append(name)
    if missing:
        command = [sys.executable, "-m", "pip", "install"] + missing
        print("Faltan: " + ", ".join(missing))
        if not interactive or input("¿Instalarlas en este Python? [s/N]: ").strip().lower() not in ("s", "si", "sí", "y"):
            raise RuntimeError("Instale las dependencias con:\n" + shlex.join(command))
        subprocess.check_call(command)
        importlib.invalidate_caches()
    global np, pd, plt, stats, Line2D
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from scipy import stats
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": .7, "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none"})


def norm(value):
    text = unicodedata.normalize("NFKD", str(value or "").strip().lower())
    text = "".join(c for c in text if not unicodedata.combining(c))
    return re.sub(r"[^a-z0-9]+", " ", text.replace("µ", "u").replace("μ", "u")).strip()


def number(value):
    if value is None or isinstance(value, bool):
        return float("nan")
    try:
        result = float(str(value).strip().replace(",", "."))
        return result if math.isfinite(result) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def ct_status(value):
    n = number(value)
    if math.isfinite(n):
        return (n, "numeric") if n > 0 else (float("nan"), "invalid")
    token = norm(value)
    if token in ("undetermined", "no ct", "not detected", "no detectado", "nd"):
        return float("nan"), "undetermined"
    if token in ("", "na", "nan", "n a", "none"):
        return float("nan"), "missing"
    return float("nan"), "invalid"


def read_xlsx(path):
    """Devuelve {hoja: {fila: {columna Excel: valor}}}; omite celdas vacías.

    Las fórmulas requieren un valor en caché. Los promedios del dataset no se
    utilizan para calcular la carga: se recalculan desde los Ct originales.
    """
    result = {}
    with ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", NS):
                shared.append("".join(t.text or "" for t in si.iter("{" + NS["m"] + "}t")))
        rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        workbook = ET.fromstring(z.read("xl/workbook.xml"))
        for sheet in workbook.find("m:sheets", NS):
            target = rels[sheet.get(RID)]
            import posixpath
            target = target.lstrip("/") if target.startswith("/") else posixpath.normpath("xl/" + target)
            if target not in z.namelist():
                continue  # Chartsheets contain no tabular cells.
            rows = {}
            root = ET.fromstring(z.read(target))
            for row in root.findall("m:sheetData/m:row", NS):
                values = {}
                for cell in row:
                    address = cell.get("r", "")
                    if not address:
                        continue
                    col = re.sub(r"\d", "", address)
                    v, inline = cell.find("m:v", NS), cell.find("m:is", NS)
                    if v is not None and v.text is not None:
                        value = shared[int(v.text)] if cell.get("t") == "s" else v.text
                    elif inline is not None:
                        value = "".join(t.text or "" for t in inline.iter("{" + NS["m"] + "}t"))
                    elif cell.find("m:f", NS) is not None:
                        value = "FORMULA_SIN_CACHE"
                    else:
                        continue
                    values[col] = value
                if values:
                    rows[int(row.get("r"))] = values
            result[sheet.get("name")] = rows
    return result


def select_candidate(candidates, requested, interactive, kind):
    if requested:
        candidates = [c for c in candidates if c[0] == requested]
        if not candidates:
            raise ValueError("No se encontró una tabla compatible en la hoja: " + requested)
    if not candidates:
        raise ValueError("No se encontró una tabla de " + kind + ". Consulte LEEME.md.")
    if len(candidates) > 1:
        if not interactive:
            raise ValueError("Hay varias tablas de " + kind + ". Indique explícitamente la hoja.")
        for i, c in enumerate(candidates, 1):
            print("  {}. {} (encabezado en fila {})".format(i, c[0], c[1]))
        while True:
            try:
                i = int(input("Seleccione tabla de " + kind + ": ")) - 1
                if 0 <= i < len(candidates):
                    return candidates[i]
            except ValueError:
                pass
    return candidates[0]


def is_replicate(header):
    return bool(re.match(r"^(ct|cq)\b", header) and re.search(r"\d+$", header)
                and not any(word in header for word in ("mean", "media", "promedio", "sd")))


def load_standard(book, requested=None, interactive=True):
    candidates = []
    for name, rows in book.items():
        for r, values in rows.items():
            h = {c: norm(v) for c, v in values.items()}
            cc = [c for c, v in h.items() if ("copies" in v or "copias" in v) and "log" not in v]
            ct = [c for c, v in h.items() if is_replicate(v) or v in ("ct", "cq")]
            if len(cc) == 1 and ct:
                candidates.append((name, r, cc[0], ct))
    name, row, copies_col, ct_cols = select_candidate(candidates, requested, interactive, "curva estándar")
    records = []
    for r, values in book[name].items():
        if r <= row or copies_col not in values:
            continue
        amount = number(values[copies_col])
        if not math.isfinite(amount):
            raise ValueError("Cantidad nominal no numérica en {}!{}{}".format(name, copies_col, r))
        for col in ct_cols:
            ct, state = ct_status(values.get(col))
            records.append({"hoja": name, "fila": r, "celda_ct": col + str(r),
                            "cantidad_nominal": amount, "ct_original": values.get(col, ""),
                            "ct": ct, "estado_ct": state})
    if not records:
        raise ValueError("La curva no contiene mediciones.")
    header = norm(book[name][row][copies_col])
    units = "copies_per_ul" if re.search(r"\bul\b", header) else "unknown"
    return pd.DataFrame(records), name, units


def table_records(rows, required):
    """Lector de hojas instrumentales por sus encabezados exactos."""
    for r, vals in rows.items():
        headers = {c: norm(v) for c, v in vals.items()}
        if all(x in headers.values() for x in required):
            return [{headers[c]: vals.get(c, "") for c in headers}
                    for rr, vals in rows.items() if rr > r and vals.get(next(c for c, h in headers.items() if h == required[0])) is not None]
    return []


def instrument_audit(book, std, alerts):
    """Conserva Ct, cantidades nominales, software y melting por pozo.

    Nunca usa Concentration de Quan. Result como cantidad del estándar.
    """
    plate = table_records(book.get("Plate", {}), ["well", "std con"])
    quan = table_records(book.get("Quan. Result", {}), ["well", "ct"])
    melt = table_records(book.get("Melt Result", {}), ["well", "peak count"])
    if not plate or not quan:
        return pd.DataFrame()
    qmap = {r["well"]: r for r in quan}
    mmap = {r["well"]: r for r in melt}
    result = []
    for p in plate:
        q, m = qmap.get(p["well"], {}), mmap.get(p["well"], {})
        result.append({"well": p["well"], "target": p.get("target"), "property": p.get("property"),
                       "nominal": number(p.get("std con")), "ct": number(q.get("ct")),
                       "software_concentration_no_usada": number(q.get("concentration")),
                       "peak_count": number(m.get("peak count")),
                       "tm1": number(m.get("temp 1")), "tm2": number(m.get("temp 2"))})
    df = pd.DataFrame(result)
    for _, r in df.iterrows():
        if r.nominal == 0 and math.isfinite(r.ct):
            alerts.append(("estandar_cero", r.well,
                           "Cantidad nominal 0 con Ct {:.2f}; verificar asignación. No equivale automáticamente a NTC.".format(r.ct)))
        if math.isfinite(r.ct) and r.peak_count != 1:
            alerts.append(("melting", r.well, "Ct numérico con número de picos de melting distinto de 1: {}".format(r.peak_count)))
    targets = df.target.dropna().unique()
    if len(targets) == 1:
        for amount, g in std.groupby("cantidad_nominal"):
            source = df[(df.nominal == amount) & (df.property.str.lower() == "standard")].ct.dropna()
            values = g.ct.dropna()
            if len(source) and (len(source) != len(values) or not np.allclose(sorted(source), sorted(values), atol=1e-8)):
                alerts.append(("curva_vs_instrumento", str(amount), "Ct de tabla estándar distintos de exportación por pozo."))
    return df


def canonical_condition(value):
    n = norm(value)
    if n in ("mock", "mock inoculated", "control"):
        return "Mock"
    if n in ("cohabitante mock", "cohabitantes mock", "mock cohabitants"):
        return "Mock cohabitants"
    if n in ("infectado pvr 3", "infectado prv 3", "inoculado prv 3", "prv 3 inoculated"):
        return "PRV-3 inoculated"
    if n in ("cohabitante prv 3", "cohabitantes prv 3", "cohabitante pvr 3", "prv 3 cohabitants"):
        return "PRV-3 cohabitants"
    raise ValueError("Condición no reconocida: {!r}. Revise la etiqueta.".format(value))


def load_data(book, requested=None, interactive=True):
    alias = {"experiment": ("experimento", "experiment"), "tank": ("estanque", "tank"),
             "week": ("semana", "week"), "condition": ("condicion", "condition", "grupo"),
             "fish": ("id salmon", "id pez", "fish id", "sample id"), "tissue": ("tejido", "tissue")}
    candidates = []
    for name, rows in book.items():
        for r, vals in rows.items():
            h = {c: norm(v) for c, v in vals.items()}
            mapping = {key: next((c for c, v in h.items() if v in names), None) for key, names in alias.items()}
            replicates = [c for c, v in h.items() if is_replicate(v)]
            if all(mapping.values()) and replicates:
                avg = next((c for c, v in h.items() if v in ("promedio triplicado", "ct mean", "ct media")), None)
                candidates.append((name, r, mapping, replicates, avg))
    name, row, mapping, replicate_cols, avg_col = select_candidate(candidates, requested, interactive, "datos")
    records, technical = [], []
    tissue_map = {"sangre": "Blood", "blood": "Blood", "corazon": "Heart", "heart": "Heart", "bazo": "Spleen", "spleen": "Spleen"}
    for r, vals in book[name].items():
        if r <= row:
            continue
        if not any(vals.get(c) is not None for c in mapping.values()):
            continue
        if any(vals.get(c) in (None, "") for c in mapping.values()):
            raise ValueError("Metadatos incompletos en {} fila {}.".format(name, r))
        rec = {key: vals[c] for key, c in mapping.items()}
        for key in ("experiment", "week"):
            rec[key] = number(rec[key])
            if not math.isfinite(rec[key]) or rec[key] < 0:
                raise ValueError("Experimento/semana inválido en fila {}.".format(r))
            if key == "experiment" and not rec[key].is_integer():
                raise ValueError("El identificador de experimento debe ser entero.")
        rec["experiment"] = int(rec["experiment"])
        rec["tank"], rec["fish"] = str(rec["tank"]).strip(), str(rec["fish"]).strip()
        rec["condicion_original"] = rec["condition"]
        rec["condition"] = canonical_condition(rec["condition"])
        rec["tejido_original"] = rec["tissue"]
        rec["tissue"] = tissue_map.get(norm(rec["tissue"]))
        if rec["tissue"] is None:
            raise ValueError("Tejido desconocido en fila {}: {}".format(r, rec["tejido_original"]))
        rec.update({"hoja": name, "fila": r, "id_registro": "{}:{}".format(name, r)})
        original_headers = {c: norm(v) for c, v in book[name][row].items()}
        for field, aliases in {
                "rna_extraccion_ng_ul": ("extraccion rna ng ul",),
                "ratio_260_280": ("260 280 ratio",)}.items():
            source_col = next((c for c, v in original_headers.items() if v in aliases), None)
            rec[field] = number(vals.get(source_col)) if source_col else np.nan
        finite, states = [], []
        for index, col in enumerate(replicate_cols, 1):
            raw = vals.get(col, "")
            ct, state = ct_status(raw)
            if math.isfinite(ct):
                finite.append(ct)
            states.append(state)
            rec["ct_replica_{}_original".format(index)] = raw
            technical.append({"id_registro": rec["id_registro"], "hoja": name,
                              "celda": col + str(r), "replica": index,
                              "ct_original": raw, "ct": ct, "estado": state})
        rec["ct_mean"] = float(np.mean(finite)) if finite else np.nan
        rec["ct_sd"] = float(np.std(finite, ddof=1)) if len(finite) > 1 else np.nan
        rec["ct_range"] = max(finite) - min(finite) if finite else np.nan
        rec["n_ct"] = len(finite)
        rec["n_ct_expected"] = len(replicate_cols)
        rec["all_undetermined"] = all(s == "undetermined" for s in states)
        rec["complete_ct"] = all(s == "numeric" for s in states)
        rec["promedio_archivo"] = number(vals.get(avg_col)) if avg_col else np.nan
        rec["diferencia_promedio"] = rec["ct_mean"] - rec["promedio_archivo"]
        records.append(rec)
    df = pd.DataFrame(records)
    if df.empty:
        raise ValueError("No hay muestras en la tabla.")
    keys = ["experiment", "tank", "week", "condition", "fish", "tissue"]
    dup = df.duplicated(keys, keep=False)
    if dup.any():
        raise ValueError("Identificadores de muestra duplicados: " + ", ".join(df.loc[dup, "id_registro"].head(8)))
    return df, pd.DataFrame(technical), name


def fit_curve(standard, lower, upper, sd_threshold, alerts):
    if not 0 < lower < upper:
        raise ValueError("El intervalo de calibración debe cumplir 0 < mínimo < máximo.")
    std = standard.copy()
    std["incluida_ajuste"] = std.cantidad_nominal.between(lower, upper) & (std.ct > 0)
    for _, r in std[std.cantidad_nominal.between(lower, upper) & ~(std.ct > 0)].iterrows():
        alerts.append(("ct_estandar_ausente", "{}!{}".format(r.hoja, r.celda_ct),
                       "Ct ausente/no numérico dentro del intervalo elegido; no pudo entrar al ajuste."))
    used = std[std.incluida_ajuste]
    if used.cantidad_nominal.nunique() < 3 or len(used) < 4:
        raise ValueError("Se necesitan al menos tres niveles positivos y cuatro Ct para ajustar la curva.")
    x, y = np.log10(used.cantidad_nominal.to_numpy(float)), used.ct.to_numpy(float)
    reg = stats.linregress(x, y)
    if reg.slope >= 0:
        raise ValueError("La pendiente es positiva/cero. Revise cantidades y Ct antes de cuantificar.")
    n, dof = len(x), len(x) - 2
    residual = y - (reg.intercept + reg.slope * x)
    s2 = float(np.sum(residual ** 2) / dof)
    tcrit = float(stats.t.ppf(.975, dof))
    slope_ci = [float(reg.slope - tcrit * reg.stderr), float(reg.slope + tcrit * reg.stderr)]
    efficiency_ci = sorted([(10 ** (-1 / s) - 1) * 100 for s in slope_ci]) if slope_ci[1] < 0 else [None, None]
    fit = {"slope": float(reg.slope), "intercept": float(reg.intercept), "r2": float(reg.rvalue ** 2),
           "efficiency_pct": float((10 ** (-1 / reg.slope) - 1) * 100), "slope_ci95": slope_ci,
           "efficiency_ci95": efficiency_ci, "n_wells": n, "n_levels": int(used.cantidad_nominal.nunique()),
           "lower": float(used.cantidad_nominal.min()), "upper": float(used.cantidad_nominal.max()),
           "requested_lower": lower, "requested_upper": upper, "dof": dof, "s2": s2,
           "rmse_ct": math.sqrt(s2), "xbar": float(x.mean()), "sxx": float(np.sum((x - x.mean()) ** 2)),
           "tcrit": tcrit}
    if not 90 <= fit["efficiency_pct"] <= 110:
        alerts.append(("eficiencia", "curva", "Eficiencia {:.2f}% fuera del intervalo orientativo 90–110%.".format(fit["efficiency_pct"])))
    if fit["r2"] < .99:
        alerts.append(("linealidad", "curva", "R² = {:.5f}; revisar linealidad y residuales. R² alto tampoco valida por sí solo.".format(fit["r2"])))
    for amount, g in used.groupby("cantidad_nominal"):
        sd = g.ct.std(ddof=1)
        if sd > sd_threshold:
            alerts.append(("dispersion_estandar", str(amount), "SD Ct = {:.3f}; se conservan todos los pozos.".format(sd)))
    std["ct_ajustado"] = np.nan
    positive = std.cantidad_nominal > 0
    std.loc[positive, "ct_ajustado"] = reg.intercept + reg.slope * np.log10(std.loc[positive, "cantidad_nominal"])
    std["residuo_ct"] = std.ct - std.ct_ajustado
    return std, fit


def compare_standard_curves(standard, qc_sd=.5, min_levels=3, curve_index=None):
    """Compara la curva completa y todos los recortes contiguos por abajo.

    Mantiene fijo el extremo superior y conserva todas las réplicas numéricas
    de cada nivel retenido. El criterio solicitado es |eficiencia - 100| mínimo;
    R² y QC se informan por separado, sin presentar la selección como validación.
    En un empate numérico (10 decimales), se conserva el intervalo más amplio.
    """
    if isinstance(min_levels, bool) or int(min_levels) != min_levels or min_levels < 3:
        raise ValueError("El mínimo de niveles debe ser un entero >= 3.")
    levels = sorted(float(x) for x in standard.cantidad_nominal.unique()
                    if math.isfinite(float(x)) and float(x) > 0)
    if len(levels) < min_levels:
        raise ValueError("La curva contiene menos niveles positivos que el mínimo configurado.")
    records, fits = [], {}
    for dropped in range(len(levels) - min_levels + 1):
        index, lower, upper = dropped + 1, levels[dropped], levels[-1]
        row = {"opcion": index, "niveles_retirados": dropped,
               "ultimo_nivel_retirado": levels[dropped - 1] if dropped else None,
               "minimo": lower, "maximo": upper,
               "niveles_nominales": len(levels) - dropped,
               "excluidos": "; ".join("{:g}".format(x) for x in levels[:dropped]),
               "ajuste_disponible": False, "n_ct": 0, "pendiente": np.nan,
               "intercepto": np.nan, "eficiencia_pct": np.nan, "r2": np.nan,
               "distancia_a_100": np.nan, "rmse_ct": np.nan,
               "eficiencia_90_110": False, "r2_ge_099": False, "observaciones": ""}
        try:
            local_alerts = []
            fitted, fit = fit_curve(standard, lower, upper, qc_sd, local_alerts)
            if fit["n_levels"] < min_levels:
                raise ValueError("Hay menos niveles con Ct numéricos que el mínimo configurado.")
            fits[index] = (fitted, fit, local_alerts)
            warnings = []
            if not 90 <= fit["efficiency_pct"] <= 110:
                warnings.append("E fuera de 90-110%")
            if fit["r2"] < .99:
                warnings.append("R2 < 0.99")
            if any(a[0] == "ct_estandar_ausente" for a in local_alerts):
                warnings.append("Ct ausentes")
            if any(a[0] == "dispersion_estandar" for a in local_alerts):
                warnings.append("dispersion tecnica")
            row.update({"ajuste_disponible": True, "n_ct": fit["n_wells"],
                        "pendiente": fit["slope"], "intercepto": fit["intercept"],
                        "eficiencia_pct": fit["efficiency_pct"], "r2": fit["r2"],
                        "distancia_a_100": abs(fit["efficiency_pct"] - 100),
                        "rmse_ct": fit["rmse_ct"],
                        "eficiencia_90_110": 90 <= fit["efficiency_pct"] <= 110,
                        "r2_ge_099": fit["r2"] >= .99,
                        "observaciones": "; ".join(warnings) or "Sin alertas numericas; validar especificidad"})
        except (ValueError, OverflowError, FloatingPointError) as exc:
            row["observaciones"] = "No ajustable: " + str(exc)
        records.append(row)
    comparison = pd.DataFrame(records)
    available = comparison[comparison.ajuste_disponible]
    if available.empty:
        details = " | ".join(comparison.observaciones.tolist())
        raise ValueError("Ninguna curva pudo ajustarse: " + details)
    best = min(available.to_dict("records"),
               key=lambda r: (round(r["distancia_a_100"], 10), -r["niveles_nominales"]))
    best_index = int(best["opcion"])
    selected = best_index if curve_index is None else curve_index
    if isinstance(selected, bool) or selected not in fits:
        raise ValueError("La opción de curva solicitada no existe o no tiene ajuste válido.")
    selected = int(selected)
    comparison["mas_cercana_a_100"] = comparison.opcion == best_index
    comparison["seleccionada"] = comparison.opcion == selected
    chosen = comparison[comparison.seleccionada].iloc[0]
    selection = {
        "criterion": ("Minimizar abs(eficiencia_pct - 100); empate numérico conserva más niveles"
                      if curve_index is None else "Opción de la tabla elegida explícitamente"),
        "selection_type": "automatic_efficiency" if curve_index is None else "manual_curve_index",
        "best_efficiency_option": best_index, "selected_option": selected,
        "minimum_levels": int(min_levels), "candidate_count": len(comparison),
        "input_positive_levels": levels, "excluded_levels": levels[:selected - 1],
        "included_levels": levels[selected - 1:],
        "selected_lower": float(chosen.minimo), "selected_upper": float(chosen.maximo),
        "analytically_validated": False,
        "note": "Selección exploratoria sobre los mismos datos; los umbrales de QC no validan el ensayo."
    }
    return comparison, fits, selection


def select_lower_bound(comparison, fits, selection, lower):
    """Selecciona un límite real del estándar; nunca cambia sólo el rótulo."""
    if not math.isfinite(lower) or lower <= 0:
        raise ValueError("El límite inferior solicitado debe ser positivo y finito.")
    candidates = comparison[comparison.minimo.map(lambda v: math.isclose(v, lower, rel_tol=1e-9))]
    if candidates.empty or not bool(candidates.iloc[0].ajuste_disponible):
        raise ValueError("No hay un ajuste disponible desde {:g}. Revise los niveles y Ct del estándar. "
                         "Esta versión no sustituye el límite fijo por otro nivel.".format(lower))
    index = int(candidates.iloc[0].opcion)
    fit = fits[index][1]
    if not math.isclose(fit["lower"], lower, rel_tol=1e-9):
        raise ValueError("El nivel inferior solicitado no tiene Ct utilizables. No se rotulará un límite ficticio.")
    comparison = comparison.copy()
    comparison["seleccionada"] = comparison.opcion == index
    selection = dict(selection)
    levels = selection["input_positive_levels"]
    selection.update({"criterion": "Límite inferior nominal especificado; eficiencia informada sin optimizarla",
                      "selection_type": "specified_lower_bound", "selected_option": index,
                      "requested_lower": float(lower), "selected_lower": fit["lower"],
                      "selected_upper": fit["upper"],
                      "excluded_levels": [v for v in levels if v < fit["lower"]],
                      "included_levels": [v for v in levels if v >= fit["lower"]]})
    return comparison, selection


def show_curve_comparison(comparison, selection):
    print("\n2. Curva completa y retiro sucesivo de las diluciones más bajas")
    print("Cada retiro elimina un NIVEL completo del ajuste, con todas sus réplicas.")
    print("{:<6} {:>12} {:>12} {:>7} {:>10} {:>9}  {}".format(
        "Opción", "Mínimo", "Máximo", "Niveles", "Efic. (%)", "R²", "Estado"))
    for r in comparison.itertuples():
        marker = "SELECCIONADA" if r.seleccionada else "completa" if r.opcion == 1 else ""
        e = "{:.2f}".format(r.eficiencia_pct) if r.ajuste_disponible else "n/a"
        r2 = "{:.5f}".format(r.r2) if r.ajuste_disponible else "n/a"
        print("{:<6d} {:>12g} {:>12g} {:>7d} {:>10} {:>9}  {}".format(
            r.opcion, r.minimo, r.maximo, r.niveles_nominales, e, r2, marker))
    chosen = comparison[comparison.seleccionada].iloc[0]
    print("\nSelección: {:g} a {:g}; eficiencia {:.2f}%; R² {:.5f}.".format(
        chosen.minimo, chosen.maximo, chosen.eficiencia_pct, chosen.r2))
    print("Mejor eficiencia significa MÁS CERCANA A 100%, no la más alta.")
    print("Opción más cercana a 100%: {}. Método utilizado: {}.".format(
        selection["best_efficiency_option"], selection["selection_type"]))
    print("Se evaluaron todos los recortes permitidos, aunque un paso intermedio empeorara.")
    print("Observaciones: " + chosen.observaciones)
    print("La selección es exploratoria; revisar R², residuales y controles antes de publicar.")


def calibration_report(comparison, selection, fit, out):
    lines = ["# Comparación y selección de la curva estándar", "",
             "Carlos Loncoman · VirionLab · Universidad Austral de Chile", "",
             "Primero se ajusta la curva completa con todos los niveles positivos. Luego se retira",
             "el nivel de menor concentración, con todas sus réplicas, y se recalcula la recta.",
             "Se repite hasta conservar al menos {} niveles con Ct. El extremo superior permanece fijo.".format(selection["minimum_levels"]),
             "", "El criterio automático es minimizar la distancia de la eficiencia a 100%. En un empate",
             "numérico se conserva el intervalo más amplio. R², RMSE y dispersión técnica se muestran",
             "como diagnósticos independientes. Los umbrales E=90–110% y R²>=0,99 son alertas orientativas,",
             "no una validación del ensayo ni una garantía de exactitud.", "",
             "| Opción | Intervalo nominal | Niveles | Ct | Eficiencia (%) | R² | Seleccionada | Observaciones |",
             "|---:|---|---:|---:|---:|---:|---|---|"]
    for r in comparison.itertuples():
        lines.append("| {} | {:g}–{:g} | {} | {} | {} | {} | {} | {} |".format(
            r.opcion, r.minimo, r.maximo, r.niveles_nominales, r.n_ct,
            "{:.3f}".format(r.eficiencia_pct) if r.ajuste_disponible else "n/a",
            "{:.6f}".format(r.r2) if r.ajuste_disponible else "n/a",
            "Sí" if r.seleccionada else "", r.observaciones.replace("|", "/")))
    lines.extend(["", "## Ajuste utilizado", "",
                  "- Opción elegida: {}. Método: {}.".format(selection["selected_option"], selection["selection_type"]),
                  "- Intervalo: {:g}–{:g}, en las unidades nominales del estándar.".format(fit["lower"], fit["upper"]),
                  "- Ct = {:.8f} × log10(Q) + {:.8f}.".format(fit["slope"], fit["intercept"]),
                  "- Eficiencia = (10^(-1/pendiente) − 1) × 100 = {:.3f}%.".format(fit["efficiency_pct"]),
                  "- Niveles excluidos por concentración: {}.".format(
                      ", ".join("{:g}".format(v) for v in selection["excluded_levels"]) or "ninguno"),
                  "", "## Interpretación", "",
                  "Este procedimiento compara ajustes y documenta todas las exclusiones; no modifica los Excel.",
                  "No se eliminan réplicas individuales por su Ct, ni puntos internos, ni se modifica el extremo superior.",
                  "Los niveles sin Ct numéricos quedan documentados; no se imputan. Cantidades nominales <=0",
                  "no pueden entrar en log10 y se conservan para revisión en la tabla de origen.",
                  "", "Seleccionar el rango con los mismos datos puede dar una impresión optimista del rendimiento.",
                  "La curva elegida sigue siendo preliminar. Documente las exclusiones y confirme el rango con",
                  "diluciones y corridas independientes, especificidad, controles y precisión. Los intervalos",
                  "de calibración calculados no incluyen incertidumbre de selección del rango, extracción ni RT.",
                  "", "En la versión 3.0, el límite inferior nominal es FIJO en 100. Se reajusta",
                  "la recta con ese nivel y los superiores y se informa su eficiencia real. La comparación",
                  "de curvas es informativa; no cambia el rango prefijado para cuantificar y graficar.",
                  "Los límites se convierten a las unidades del eje Y con el mismo factor que las muestras.",
                  "", "La figura seleccionada contiene únicamente los niveles utilizados. La curva completa,",
                  "las tablas y la figura comparativa se conservan por separado para mostrar el proceso.",
                  "Las cifras fuera del intervalo se incluyen sólo en las trayectorias descriptivas visuales,",
                  "con líneas sólidas; sombreado y símbolos identifican el exterior del rango. Se excluyen",
                  "de los resúmenes cuantitativos en rango. La interpretación está en la leyenda externa.",
                  "", "## Referencias", "", *SOURCES, ""])
    (out / "INFORME_seleccion_curva.md").write_text("\n".join(lines), encoding="utf-8")


def inverse_interval(ct_mean, k, fit):
    """Inversión del intervalo predictivo t de la recta OLS.

    Supone errores independientes y homocedásticos en Ct. No incluye variación
    de extracción/RT, incertidumbre en concentraciones ni efectos de corrida.
    """
    m, b = fit["slope"], fit["intercept"]
    d = ct_mean - (b + m * fit["xbar"])
    t2s = fit["tcrit"] ** 2 * fit["s2"]
    a = m * m - t2s / fit["sxx"]
    bb = -2 * d * m
    cc = d * d - t2s * (1 / k + 1 / fit["n_wells"])
    disc = bb * bb - 4 * a * cc
    if a <= 0 or disc < 0:
        return np.nan, np.nan
    roots = [fit["xbar"] + (-bb - math.sqrt(disc)) / (2 * a),
             fit["xbar"] + (-bb + math.sqrt(disc)) / (2 * a)]
    return min(roots), max(roots)


def unit_config(args, alerts):
    """Escala de salida según unidades confirmadas. Nunca presume volúmenes."""
    factor, denominator = 1.0, "standard-unit equivalents"
    calibrated = False
    if args.units == "copies_per_reaction":
        calibrated, denominator = True, "S1 copy equivalents / reaction"
    elif args.units == "copies_per_ul" and args.standard_volume_ul:
        factor, calibrated = args.standard_volume_ul, True
        denominator = "S1 copy equivalents / reaction"
    elif args.units == "copies_per_ul":
        denominator = "S1 equivalents / uL of standard"
        alerts.append(("unidad", "volumen_estandar", "Falta volumen del estándar: la salida mantiene equivalentes por µL del estándar, no copias/µL de muestra."))
    else:
        alerts.append(("unidad", "desconocida", "Unidad del estándar sin confirmar. Salida en unidades equivalentes de la curva."))
    reaction_factor = factor if calibrated else None
    if calibrated and args.rna_ng:
        factor *= 1000 / args.rna_ng
        denominator = "S1 copy equivalents / ug total RNA"
    elif args.rna_ng and not calibrated:
        alerts.append(("normalizacion", "RNA", "Masa de RNA no aplicada: primero se necesita convertir a copias por reacción."))
    return factor, reaction_factor, denominator


def quantify(data, fit, args, alerts):
    df = data.copy()
    factor, reaction_factor, label = unit_config(args, alerts)
    df["qc_dispersion"] = df.ct_sd > args.qc_sd
    df["status"] = "missing"
    df.loc[df.all_undetermined, "status"] = "undetermined"
    df.loc[(df.n_ct > 0) & ~df.complete_ct, "status"] = "incomplete"
    implied = (df.ct_mean - fit["intercept"]) / fit["slope"]
    good = df.complete_ct
    lo, hi = math.log10(fit["lower"]), math.log10(fit["upper"])
    df.loc[good & (implied < lo - 1e-10), "status"] = "below_range"
    df.loc[good & (implied > hi + 1e-10), "status"] = "above_range"
    inside = good & implied.between(lo - 1e-10, hi + 1e-10)
    df.loc[inside, "status"] = "in_range"
    df["log10_equivalente_curva"] = implied.where(inside)
    df["equivalente_curva"] = 10 ** df.log10_equivalente_curva
    df["log10_carga"] = df.log10_equivalente_curva + math.log10(factor)
    df["carga"] = 10 ** df.log10_carga
    # La extrapolación se conserva para visualizarla, en columnas separadas.
    # Separada de la carga interpolada y los resúmenes cuantitativos en rango.
    # Sí se utiliza en medias exclusivamente visuales, identificadas como tales.
    df["es_extrapolacion"] = df.status.isin(["below_range", "above_range"])
    df["log10_estimacion_visual"] = implied.where(good) + math.log10(factor)
    df["log10_extrapolacion"] = df.log10_estimacion_visual.where(df.es_extrapolacion)
    df["carga_extrapolada_solo_visualizacion"] = 10 ** df.log10_extrapolacion
    df["unidad_carga"] = label
    df["copias_equivalentes_reaccion"] = df.equivalente_curva * reaction_factor if reaction_factor else np.nan
    df["copias_equivalentes_ul_muestra_en_reaccion"] = (
        df.copias_equivalentes_reaccion / args.sample_volume_ul if args.sample_volume_ul else np.nan)
    df["ip95_log10_inferior"] = np.nan
    df["ip95_log10_superior"] = np.nan
    for idx, r in df[inside].iterrows():
        a, b = inverse_interval(r.ct_mean, r.n_ct, fit)
        df.loc[idx, ["ip95_log10_inferior", "ip95_log10_superior"]] = [a + math.log10(factor), b + math.log10(factor)]
    df["ip95_carga_inferior"] = 10 ** df.ip95_log10_inferior
    df["ip95_carga_superior"] = 10 ** df.ip95_log10_superior
    for _, r in df.iterrows():
        if r.qc_dispersion:
            alerts.append(("dispersion_muestra", r.id_registro, "SD Ct = {:.3f}; Ct = {}; media conservada, revisar originales.".format(r.ct_sd, r.ct_mean)))
        if not r.complete_ct:
            alerts.append(("ct_incompleto", r.id_registro, "{}/{} Ct numéricos; no se publica una cantidad.".format(r.n_ct, r.n_ct_expected)))
    nmean = int((df.diferencia_promedio.abs() > .011).sum())
    if nmean:
        alerts.append(("promedios", "dataset", "{} medias difieren >0.011 Ct del archivo (puede incluir redondeo); recalculadas desde réplicas.".format(nmean)))
    baseline = df[(df.week == 0) & df.condition.isin(GROUPS[:2]) & (df.status == "in_range")]
    if len(baseline):
        alerts.append(("semana_cero", "dataset", "{} muestras de grupos expuestos en semana 0 dentro del intervalo; verificar qué significa semana 0 y la transcripción de Ct.".format(len(baseline))))
    controls = df[df.condition.isin(GROUPS[2:])]
    if len(controls[controls.n_ct > 0]):
        alerts.append(("controles_mock", "dataset", "Los controles mock tienen Ct numéricos. Fuera del intervalo no significa negativo; verificar amplificación, melting y controles de corrida."))
    if args.standard_kind == "dna":
        alerts.append(("calibrador_ADN", "metodo", "El estándar de ADN no calibra la retrotranscripción. Reportar equivalentes de copias de S1, no viriones ni infectividad."))
    if not args.calibration_verified:
        alerts.append(("corridas", "metodo", "Se aplicó una única curva a todas las muestras sin confirmar transferencia entre corridas PCR."))
    lower_log, upper_log = lo + math.log10(factor), hi + math.log10(factor)
    visible = df.log10_estimacion_visual.dropna()
    plot_lower = min(lower_log - .8, float(visible.min()) - .5) if len(visible) else lower_log - .8
    plot_upper = max(upper_log + .7, float(visible.max()) + .5) if len(visible) else upper_log + .7
    return df, {"factor": factor, "reaction_factor": reaction_factor, "label": label,
                "nominal_lower": fit["lower"], "nominal_upper": fit["upper"],
                "lower_log": lower_log, "upper_log": upper_log,
                "plot_lower": plot_lower, "plot_upper": plot_upper}


def summarize(df, alerts):
    tank_keys = ["experiment", "week", "condition", "tissue", "tank"]
    records = []
    for keys, g in df.groupby(tank_keys, sort=True):
        r = dict(zip(tank_keys, keys))
        visual = g.log10_estimacion_visual.dropna()
        r.update({"n_muestras": len(g), "n_en_intervalo": int((g.status == "in_range").sum()),
                  "n_bajo_intervalo": int((g.status == "below_range").sum()),
                  "n_sobre_intervalo": int((g.status == "above_range").sum()),
                  "n_ct_incompletos": int(g.status.isin(["missing", "incomplete", "undetermined"]).sum()),
                  "n_qc_dispersion": int(g.qc_dispersion.sum()),
                  "log10_media_estanque": float(g.log10_carga.mean()) if (g.status == "in_range").all() else np.nan,
                  "n_muestras_visual": len(visual),
                  "log10_media_visual_estanque": float(visual.mean()) if len(visual) else np.nan})
        records.append(r)
    tanks = pd.DataFrame(records)
    group_keys = tank_keys[:-1]
    records = []
    for keys, g in tanks.groupby(group_keys, sort=True):
        r = dict(zip(group_keys, keys))
        all_q = g.log10_media_estanque.notna().all()
        visual = g.log10_media_visual_estanque.dropna()
        r.update({"n_estanques": len(g), "n_estanques_completos_en_intervalo": int(g.log10_media_estanque.notna().sum()),
                  "n_muestras": int(g.n_muestras.sum()), "n_en_intervalo": int(g.n_en_intervalo.sum()),
                  "n_bajo_intervalo": int(g.n_bajo_intervalo.sum()),
                  "n_sobre_intervalo": int(g.n_sobre_intervalo.sum()),
                  "n_ct_incompletos": int(g.n_ct_incompletos.sum()),
                  "n_qc_dispersion": int(g.n_qc_dispersion.sum()),
                  "log10_media_tanques": float(g.log10_media_estanque.mean()) if all_q else np.nan,
                  "sd_entre_estanques": float(g.log10_media_estanque.std(ddof=1)) if all_q and len(g) > 1 else np.nan,
                  "n_muestras_visual": int(g.n_muestras_visual.sum()),
                  "n_estanques_visual": len(visual),
                  "log10_media_visual_tanques": float(visual.mean()) if len(visual) else np.nan,
                  "visual_incluye_extrapolaciones": bool((g.n_bajo_intervalo + g.n_sobre_intervalo).sum()),
                  "visual_datos_parciales": bool(g.n_ct_incompletos.sum())})
        records.append(r)
    groups = pd.DataFrame(records)
    single = int((groups.n_estanques == 1).sum())
    if single:
        alerts.append(("replicacion_estanques", "diseño", "{} de {} combinaciones experimento/semana/condición/tejido tienen un solo estanque. No hay SD entre estanques ni prueba inferencial para esas celdas.".format(single, len(groups))))
    return tanks, groups


def save_figure(fig, directory, name, tiff_dpi):
    fig.savefig(directory / (name + ".png"), dpi=300, facecolor="white")
    fig.savefig(directory / (name + ".pdf"), facecolor="white")
    fig.savefig(directory / (name + ".svg"), facecolor="white")
    if tiff_dpi:
        fig.savefig(directory / (name + ".tiff"), dpi=tiff_dpi, facecolor="white",
                    pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def plot_standard(std, fit, args, directory, name="Curva_estandar_SELECCIONADA", title=None):
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.5), gridspec_kw={"width_ratios": [1.35, 1]})
    used = std[std.incluida_ajuste]
    x = np.linspace(math.log10(fit["lower"]), math.log10(fit["upper"]), 200)
    y = fit["intercept"] + fit["slope"] * x
    variance = fit["s2"] * (1 / fit["n_wells"] + (x - fit["xbar"]) ** 2 / fit["sxx"])
    ci = fit["tcrit"] * np.sqrt(variance)
    pi = fit["tcrit"] * np.sqrt(variance + fit["s2"])
    axes[0].fill_between(x, y - pi, y + pi, color="#DDE9EF", label="95% prediction interval")
    axes[0].fill_between(x, y - ci, y + ci, color="#97BDCE", label="95% mean confidence interval")
    axes[0].plot(x, y, color="#17516B", lw=1.6)
    axes[0].scatter(np.log10(used.cantidad_nominal), used.ct, c="#153E50", s=25, zorder=3, label="Included wells")
    axes[0].text(.03, .04, "Ct = {:.4f} log10(Q) + {:.4f}\nR² = {:.4f}; efficiency = {:.2f}%".format(fit["slope"], fit["intercept"], fit["r2"], fit["efficiency_pct"]),
                 transform=axes[0].transAxes, fontsize=8, va="bottom", bbox={"facecolor": "white", "edgecolor": "none", "alpha": .9})
    axes[0].set_ylabel("Ct")
    axes[0].legend(loc="upper right", fontsize=7, frameon=False)
    axes[1].axhline(0, color="#444444", lw=.8)
    axes[1].scatter(np.log10(used.cantidad_nominal), used.residuo_ct, c="#17516B", s=28)
    axes[1].set_ylabel("Ct residual")
    unit = {"copies_per_ul": "Nominal DNA copies/uL" if args.standard_kind == "dna" else "Nominal RNA copies/uL",
            "copies_per_reaction": "Nominal copies/reaction", "unknown": "Nominal standard quantity"}[args.units]
    for i, ax in enumerate(axes):
        ax.set_xlabel("log10(" + unit + ")")
        ax.text(-.12, 1.03, "AB"[i], transform=ax.transAxes, fontsize=12, fontweight="bold")
    fig.suptitle(title or "PRV-3 S1 selected standard curve", y=.97, fontsize=13)
    excluded = int(std.loc[(std.cantidad_nominal > 0) & ~std.cantidad_nominal.between(fit["lower"], fit["upper"]), "cantidad_nominal"].nunique())
    foot = "Range: {:g}–{:g}; {} levels retained; {} levels excluded. Selected range is not a validated LOD or LOQ.".format(
        fit["lower"], fit["upper"], fit["n_levels"], excluded)
    fig.text(.5, .015, foot, ha="center", fontsize=7.3)
    fig.subplots_adjust(left=.08, right=.98, bottom=.19, top=.85, wspace=.32)
    save_figure(fig, directory, name, args.tiff_dpi)


def plot_curve_comparison(comparison, args, directory):
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.6))
    labels = [r"$10^{%g}$" % math.log10(x) if abs(math.log10(x) - round(math.log10(x))) < 1e-8
              else "{:g}".format(x) for x in comparison.minimo]
    xs = comparison.opcion.to_numpy()
    chosen = comparison[comparison.seleccionada].iloc[0]
    axes[0].axhspan(90, 110, color="#F0F0F0", zorder=0)
    axes[0].axhline(100, color="#6F6F6F", ls="--", lw=.8, label="100% target")
    axes[0].plot(xs, comparison.eficiencia_pct, color="#17516B", marker="o", lw=1.2)
    axes[0].scatter(chosen.opcion, chosen.eficiencia_pct, color="#C45427", marker="*", s=130, zorder=4, label="Selected fit")
    axes[0].set_ylabel("PCR efficiency (%)")
    axes[0].legend(frameon=False, fontsize=8, loc="best")
    axes[1].axhline(.99, color="#6F6F6F", ls="--", lw=.8, label="R² = 0.99 reference")
    axes[1].plot(xs, comparison.r2, color="#17516B", marker="o", lw=1.2)
    axes[1].scatter(chosen.opcion, chosen.r2, color="#C45427", marker="*", s=130, zorder=4)
    axes[1].set_ylabel("R²")
    axes[1].legend(frameon=False, fontsize=8, loc="best")
    for i, ax in enumerate(axes):
        ax.set_xticks(xs)
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_xlabel("Lowest nominal concentration retained")
        ax.text(-.13, 1.03, "AB"[i], transform=ax.transAxes, fontsize=12, fontweight="bold")
    fig.suptitle("PRV-3 S1 calibration: sequential removal of lowest levels", y=.97, fontsize=12)
    fig.text(.5, .025, "Each step removes one complete concentration level. Star: selected range; all Ct within that range are retained.", ha="center", fontsize=7.3)
    fig.subplots_adjust(left=.085, right=.98, bottom=.20, top=.84, wspace=.28)
    save_figure(fig, directory, "Comparacion_curvas_estandar", args.tiff_dpi)


def scientific_amount(amount):
    exponent = math.floor(math.log10(amount))
    mantissa = amount / 10 ** exponent
    if math.isclose(mantissa, 1, rel_tol=1e-9):
        return r"$10^{%d}$" % exponent
    return r"$%g\times10^{%d}$" % (mantissa, exponent)


def plot_panel(ax, df, summary, unit, exp, tissue, letter, bottom=True, show_bounds=True):
    d = df[(df.experiment == exp) & (df.tissue == tissue)]
    s = summary[(summary.experiment == exp) & (summary.tissue == tissue)]
    weeks = sorted(d.week.unique())
    offsets = [-.15, -.05, .05, .15]
    lo, hi = unit["lower_log"], unit["upper_log"]
    ymin, ymax = unit["plot_lower"], unit["plot_upper"]
    ax.axhspan(ymin, lo, color="#F1F1F1", zorder=0)
    ax.axhspan(hi, ymax, color="#F1F1F1", zorder=0)
    for bound, nominal, label in [(lo, unit["nominal_lower"], "Lower"),
                                  (hi, unit["nominal_upper"], "Upper")]:
        ax.axhline(bound, color="#676767", ls=(0, (4, 3)), lw=.9, zorder=1)
        if show_bounds:
            text = label + "\n" + scientific_amount(nominal)
            if not math.isclose(unit["factor"], 1, rel_tol=1e-9):
                text = label + " std.\n" + scientific_amount(nominal) + "\nY: " + scientific_amount(10 ** bound)
            ax.annotate(text, xy=(1.01, bound), xycoords=("axes fraction", "data"),
                        xytext=(0, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=6.5, color="#444444", annotation_clip=False, zorder=6)
    for gi, condition in enumerate(GROUPS):
        color, offset = COLORS[condition], offsets[gi]
        dg = d[d.condition == condition]
        sg = s[s.condition == condition].set_index("week").reindex(weeks)
        for week, wg in dg.groupby("week"):
            wg = wg.sort_values(["tank", "fish", "fila"])
            jitter = np.linspace(-.055, .055, len(wg)) if len(wg) > 1 else np.array([0.])
            for j, (_, r) in enumerate(wg.iterrows()):
                xx = week + offset + jitter[j]
                if r.status == "in_range":
                    ax.scatter(xx, r.log10_carga, s=12,
                               facecolors="none" if r.qc_dispersion else color,
                               edgecolors=color, lw=.55, alpha=.62, zorder=3)
                elif r.status == "below_range":
                    ax.scatter(xx, r.log10_estimacion_visual, marker="v", s=17,
                               facecolors="none", edgecolors=color, lw=.65, alpha=.7, zorder=3)
                elif r.status == "above_range":
                    ax.scatter(xx, r.log10_estimacion_visual, marker="^", s=18,
                               facecolors="none", edgecolors=color, lw=.7, alpha=.7, zorder=3)
                else:
                    ax.scatter(xx, .018, transform=ax.get_xaxis_transform(), marker="x",
                               s=15, color=color, lw=.7, zorder=3)
        # Trayectoria visual independiente del resumen cuantitativo en rango.
        # Los valores fuera de calibración permanecen en su posición calculada.
        xx = np.array(weeks) + offset
        yy = sg.log10_media_visual_tanques.to_numpy(dtype=float)
        uncertain = (sg.visual_incluye_extrapolaciones.fillna(False).astype(bool) |
                     sg.visual_datos_parciales.fillna(False).astype(bool)).to_numpy()
        partial = sg.visual_datos_parciales.fillna(False).astype(bool).to_numpy()
        for k in range(len(weeks) - 1):
            if not np.isfinite(yy[k:k + 2]).all():
                continue  # No unir a través de una semana enteramente sin Ct utilizables.
            line, = ax.plot(xx[k:k + 2], yy[k:k + 2], color=color, lw=1.25,
                            ls="-", zorder=4)
            line.set_gid("trajectory:{}:{}".format(condition, k))
        for k in np.flatnonzero(np.isfinite(yy)):
            ax.plot(xx[k], yy[k], marker="D" if partial[k] else "s", ms=4,
                    markerfacecolor="white" if uncertain[k] else color,
                    markeredgecolor=color, markeredgewidth=.9, color=color, ls="none", zorder=5)
        valid = sg.sd_entre_estanques.notna() & sg.log10_media_tanques.notna()
        if valid.any():
            ax.errorbar(np.array(weeks)[valid] + offset, sg.loc[valid, "log10_media_tanques"],
                        yerr=sg.loc[valid, "sd_entre_estanques"], color=color, fmt="none", capsize=2, lw=.8)
    ax.set_xlim(min(weeks) - .65, max(weeks) + .6)
    ax.set_ylim(ymin, ymax)
    ax.set_xticks(weeks)
    ax.set_xticklabels(["{:g}".format(x) for x in weeks], fontsize=8)
    ax.tick_params(axis="x", labelbottom=bottom)
    ticks = np.arange(math.ceil(ymin), math.floor(ymax) + 1)
    ax.set_yticks(ticks)
    ax.set_yticklabels(["{:g}".format(x) for x in ticks], fontsize=8)
    ax.tick_params(length=3)
    ax.set_title(tissue, fontsize=11, pad=12)
    ax.text(-.09, 1.035, letter, transform=ax.transAxes, fontweight="bold", fontsize=12)
    ax.set_xlabel("")  # Una sola etiqueta X compartida en la figura.


def plot_experiments(df, summary, unit, args, directory):
    """Figura limpia: leyenda metodológica externa, claves de grupo conservadas."""
    experiments = sorted(df.experiment.unique())
    legend = [Line2D([0], [0], color=COLORS[g], marker="s", ms=4, lw=1.3, label=g) for g in GROUPS]
    label = "log10(" + unit["label"].replace("uL", "µL").replace("ug", "µg") + ")"
    for exp in experiments:
        fig, axes = plt.subplots(1, 3, figsize=(11.6, 4.2), sharey=True, sharex=True)
        for j, tissue in enumerate(TISSUES):
            plot_panel(axes[j], df, summary, unit, exp, tissue, "ABC"[j], show_bounds=j == 2)
        fig.subplots_adjust(left=.14, right=.92, top=.87, bottom=.24, wspace=.17)
        center = (axes[0].get_position().y0 + axes[0].get_position().y1) / 2
        fig.text(.07, center, "Experiment {}".format(exp), rotation=90, ha="center", va="center", fontsize=11)
        fig.text(.018, center, label, rotation=90, ha="center", va="center", fontsize=10)
        fig.supxlabel("Week", y=.115, fontsize=11)
        fig.legend(handles=legend, loc="lower center", ncol=4, bbox_to_anchor=(.53, .015), frameon=False, fontsize=8)
        save_figure(fig, directory, "Experimento_{}_carga_viral".format(exp), args.tiff_dpi)
    fig, axes = plt.subplots(len(experiments), 3, figsize=(11.6, 2.65 * len(experiments) + 1.05),
                             sharey=True, sharex=True, squeeze=False)
    for i, exp in enumerate(experiments):
        for j, tissue in enumerate(TISSUES):
            plot_panel(axes[i, j], df, summary, unit, exp, tissue, chr(65 + (i * 3 + j) % 26),
                       bottom=i == len(experiments) - 1, show_bounds=j == 2)
            if i > 0:
                axes[i, j].set_title("")
    fig.subplots_adjust(left=.14, right=.92, top=.94, bottom=.14, hspace=.22, wspace=.17)
    for i, exp in enumerate(experiments):
        position = axes[i, 0].get_position()
        fig.text(.07, (position.y0 + position.y1) / 2, "Experiment {}".format(exp),
                 rotation=90, ha="center", va="center", fontsize=11)
    fig.text(.018, .54, label, rotation=90, ha="center", va="center", fontsize=10)
    fig.supxlabel("Week", y=.075, fontsize=11)
    fig.legend(handles=legend, loc="lower center", ncol=4, bbox_to_anchor=(.53, .015), frameon=False, fontsize=9)
    save_figure(fig, directory, "Figura_1_PRV3_publicacion", args.tiff_dpi)


def write_csv(df, path):
    df.to_csv(path, index=False, encoding="utf-8-sig", float_format="%.10g")


def report(df, summary, fit, unit, alerts, args, out, selection=None):
    counts = df.groupby(["experiment", "condition", "status"]).size().unstack(fill_value=0)
    table = ["| Experimento | Condición | En intervalo | Bajo intervalo | Otros |",
             "|---|---|---:|---:|---:|"]
    for (exp, condition), r in counts.iterrows():
        inside, below = int(r.get("in_range", 0)), int(r.get("below_range", 0))
        table.append("| {} | {} | {} | {} | {} |".format(exp, condition, inside, below, int(r.sum()) - inside - below))
    summary_alerts = ["- **{}:** {}".format(a, c) for a, _, c in alerts if a not in ("dispersion_muestra", "ct_incompleto")]
    examples = ["| Hoja:fila | Experimento | Semana | Condición | Tejido | Ct originales | SD Ct |",
                "|---|---:|---:|---|---|---|---:|"]
    ct_cols = [c for c in df.columns if re.match(r"ct_replica_\d+_original$", c)]
    for _, row in df[df.qc_dispersion].nlargest(10, "ct_sd").iterrows():
        examples.append("| {} | {} | {:g} | {} | {} | {} | {:.3f} |".format(
            row.id_registro, row.experiment, row.week, row.condition, row.tissue,
            "; ".join(str(row[c]) for c in ct_cols), row.ct_sd))
    total_qc = int(df.qc_dispersion.sum())
    single = int((summary.n_estanques == 1).sum())
    content = """# Carga viral de PRV-3: informe descriptivo

Carlos Loncoman · VirionLab · Universidad Austral de Chile

Generado: {date}. Script versión {version}.

## Estado de los resultados

Figuras preliminares calculadas con la curva suministrada. El ajuste matemático no
demuestra por sí mismo especificidad, LOD, LOQ ni validez de transferencia entre
corridas PCR. Revise las alertas antes de usar esta Figura 1 en el manuscrito.

## Curva y transformación

- Ct = {slope:.8f} × log10(cantidad nominal) + {intercept:.8f}.
- R² = {r2:.6f}; eficiencia = {eff:.3f}%; RMSE = {rmse:.3f} Ct.
- Intervalo efectivamente ajustado: {lower:g}–{upper:g}, en la unidad nominal del archivo.
- {n} Ct individuales de {levels} niveles. IC95% de pendiente: {slo:.4f} a {shi:.4f}.
- log10(cantidad equivalente) = (Ct medio − intercepto) / pendiente.
- Unidad de las figuras: **{label}**. Factor multiplicativo: {factor:g}.
- La calibración se ajusta a los Ct individuales, sin eliminar valores para mejorar R².
  La curva completa se conserva en una figura separada para documentar todos los niveles.
- Los intervalos predictivos de calibración en CSV se obtienen invirtiendo la recta
  OLS y su variación residual. Suponen homocedasticidad y no incorporan extracción,
  retrotranscripción, errores de concentración del estándar ni diferencias de corrida.

## Réplicas, censura y figuras

- {total} registros de tejido. {qc} tienen SD entre Ct técnicos > {threshold:g} ciclos.
  Se conservan, se marcan con círculos abiertos y se listan para revisión. El umbral
  es una alerta editable, no una regla universal de exclusión ni de positividad.
- Se recalcula la media aritmética de Ct técnicos; su conversión equivale a la media
  geométrica de las cantidades por réplica. Réplicas técnicas no son peces adicionales.
- Se guardan dos resúmenes distintos. El cuantitativo en rango exige que todas
  las muestras tengan Ct completos y estén dentro del intervalo. El visual usa
  las estimaciones de todas las muestras con Ct completos, incluidas las
  extrapoladas, para conservar las trayectorias. La media de log10 se calcula
  primero por estanque y después entre estanques con el mismo peso para cada uno.
  Las columnas visuales tienen nombres explícitos y no se usan para inferencia.
  Las barras de SD se reservan para grupos completos en rango con >=2 estanques.
- {single}/{cells} combinaciones experimento/semana/condición/tejido contienen un
  único estanque. No se calcula SD entre estanques para esas combinaciones.
- Las líneas discontinuas rotuladas indican el límite inferior y superior de la
  calibración seleccionada. Las zonas exteriores están sombreadas. No son LOD/LOQ.
- Los triángulos muestran las estimaciones extrapoladas a partir de Ct completos
  fuera de ese intervalo. Se conservan en columnas separadas de los CSV y sí
  participan en las medias visuales. No son cantidades validadas y no entran
  en los resúmenes cuantitativos en rango. Las líneas de color permanecen sólidas
  fuera del rango: la continuidad es gráfica, no una validación de esas cantidades.
  Los cuadrados vacíos identifican medias con extrapolaciones y los rombos
  vacíos identifican grupos parciales; su n efectivo queda registrado en CSV.
  Las cruces al pie del panel señalan Ct incompletos, ausentes o explícitamente
  no determinados, sin asignarles carga numérica. Los CSV distinguen cada caso.
- No se imputan Ct, no se define Ct=35/40 como negativo y no se resta el mock.
  Un resultado por debajo del intervalo no establece ausencia de PRV-3.
- Si falta algún Ct, la muestra no aporta una cantidad; la trayectoria visual
  utiliza las restantes muestras completas y lo marca como grupo parcial.
  Si una semana entera carece de cantidades calculables, la línea se interrumpe:
  no se inventa una media ni se conecta a través de ese tiempo sin datos.
- La figura tiene una sola etiqueta X compartida; los números de semana aparecen
  únicamente en la fila inferior. Los rótulos de límite se muestran a la derecha.
  Blood, Heart y Spleen identifican las columnas; cada experimento se indica una
  vez por fila. Las explicaciones metodológicas están fuera de la imagen, en
  `leyenda_Figura_1_EN.txt`. La imagen conserva únicamente la clave de los grupos.
  Cuando hay normalización, "std." muestra el límite nominal y "Y:" el límite
  convertido. Por ejemplo, 100 copias/µL por 2 µL / 1 µg = 200 equivalentes/µg.
- Las líneas unen resúmenes descriptivos; no representan seguimiento del mismo pez.
- No se realizan ANOVA, Mann–Whitney ni comparaciones múltiples automáticas.
  El diseño por estanques y la validación analítica deben resolverse primero.

{table}

## Observaciones para revisión

{alerts}

### Mayores discrepancias entre Ct técnicos

{examples}

## Cómo presentar los resultados a revisores

La estructura de tres experimentos por tres tejidos hace visibles las diferencias
temporales sin agrupar los ensayos como si fueran réplicas técnicas. Mantenga los
controles y los puntos individuales. Considere la curva y sus residuales como una
figura suplementaria, y documente el n de peces y de estanques por tiempo.

Si el estándar es un plásmido o amplicón de ADN, describa **equivalentes de copias
del segmento S1 estimados frente a un estándar de ADN**. No caracteriza la eficiencia
de RT y no mide partículas infectivas. Una curva de RNA puede caracterizar también
la etapa de RT. Indique cómo se calcularon las copias del plásmido (longitud total,
incluido el inserto), su cuantificación y, si corresponde, su linealización.

Las unidades del estándar no se convierten solas en copias/µg RNA o copias/mg de
tejido. Para copias/reacción, se necesita conocer si la curva se cargó como copias
por reacción o como concentración multiplicada por volumen. Para copias/µg RNA,
se necesita la masa realmente cargada por reacción; la concentración de extracción
en ng/µL no basta. Si la masa varió entre muestras, no use una masa común.

Compruebe NTC, blancos de extracción, no-RT cuando corresponda, curvas de
amplificación y melting, eficiencia, linealidad, repetibilidad y calibración entre
corridas. No elimine un punto sólo porque mejora el ajuste. Confirme el intervalo
cuantitativo con criterios predefinidos y diluciones replicadas independientes.

La planilla conserva semanas y estanques tal como fueron recibidos. Si el estanque
cambia con bloques de semanas, tiempo y estanque pueden estar confundidos. Los
cinco peces de un estanque no equivalen a cinco réplicas experimentales del
tratamiento. Aclare asimismo si semana 0 fue antes o después de la inoculación.

## Archivos

- `figuras/`: curva, un gráfico por experimento y Figura 1 compuesta, en PNG, PDF,
  SVG y TIFF si se activó. PDF/SVG conservan elementos vectoriales.
- `tablas/`: Ct originales, cantidades dentro del intervalo, resúmenes de
  estanques/condiciones, diseño y alertas. CSV UTF-8 se puede abrir con Excel.
- `configuracion.json`: decisiones, versiones y SHA-256 de archivos de entrada.
- `leyenda_Figura_1_EN.txt`: leyenda adaptada a la configuración de esta ejecución.

## Referencias

{sources}
""".format(date=datetime.now().isoformat(timespec="seconds"), version=VERSION,
           slope=fit["slope"], intercept=fit["intercept"], r2=fit["r2"], eff=fit["efficiency_pct"],
           rmse=fit["rmse_ct"], lower=fit["lower"], upper=fit["upper"], n=fit["n_wells"],
           levels=fit["n_levels"], slo=fit["slope_ci95"][0], shi=fit["slope_ci95"][1],
           label=unit["label"], factor=unit["factor"], total=len(df), qc=total_qc,
           threshold=args.qc_sd, single=single, cells=len(summary), table="\n".join(table),
           alerts="\n".join(summary_alerts), examples="\n".join(examples), sources="\n\n".join(SOURCES))
    if selection:
        extra = ("## Selección previa de la curva\n\n"
                 "La curva completa se comparó con recortes sucesivos de los niveles más bajos. "
                 "La comparación informa la eficiencia pero el límite 100 permanece fijo; "
                 "la tabla completa está en `tablas/comparacion_curvas.csv` y su interpretación "
                 "en `INFORME_seleccion_curva.md`.\n\n"
                 "En esta ejecución se utilizó la opción {} ({}) y el intervalo {:g}–{:g}. "
                 "La selección es exploratoria, no una validación analítica. Los intervalos "
                 "de incertidumbre son condicionales a la curva elegida y no incorporan "
                 "la incertidumbre de haber seleccionado el rango con estos mismos datos.\n\n").format(
                     selection["selected_option"], selection["selection_type"], fit["lower"], fit["upper"])
        content = content.replace("## Curva y transformación\n", extra + "## Curva y transformación\n")
    (out / "INFORME_revision.md").write_text(content, encoding="utf-8")
    legend = (
        "Figure 1. Tissue-specific PRV-3 S1 target abundance during independent in vivo challenges in coho salmon (Oncorhynchus kisutch). "
        "Rows show experiments and columns show blood, heart and spleen, respectively. "
        "Sampling weeks are reproduced as recorded in the source dataset. "
        "PRV-3-inoculated fish, their uninoculated cohabitants, mock-inoculated fish and mock cohabitants are shown separately. "
        "The y-axis represents log10({}). Quantities were estimated by inverse interpolation or, outside the selected range, extrapolation of mean technical Ct on the supplied standard curve. "
        "Small circles represent individual tissue samples; open circles flag technical Ct SD exceeding {:g} cycles and are retained pending review. "
        "Squares represent descriptive means of tank-level mean log10 estimates, with equal weight per tank; these visual summaries include extrapolated estimates. "
        "Open squares mark summaries containing extrapolations; open diamonds mark partial groups calculated from available samples with complete numeric Ct replicates. "
        "Solid lines connect descriptive tank-based means, including estimates outside the selected calibration range. Extrapolated estimates are shown for visual context and should not be interpreted as validated quantitative measurements. Entirely missing time points are not bridged. "
        "Error bars, when present, show SD across at least two tanks for fully observed groups within range. "
        "Open downward/upward triangles show individual extrapolated estimates below/above the selected calibration range; they are not validated quantities and are excluded from the separate quantitative summaries restricted to fully in-range groups. "
        "Crosses at the bottom of each panel indicate missing, incomplete or explicitly undetermined Ct results without an assigned quantity. "
        "Gray dashed lines mark the lower and upper calibration bounds; shaded zones lie outside this range. Bounds undergo the same unit conversion as sample estimates. When conversion is applied, labels show nominal standard bounds (std.) and converted y-axis values (Y:). These boundaries are not independently validated detection or quantification limits. "
        "Lines connect descriptive summaries and do not imply repeated sampling of the same fish. "
    ).format(unit["label"], args.qc_sd)
    legend += (" The calibration range was fixed from {:.0f} to {:.0f} in nominal standard units, "
               "giving an efficiency of {:.2f}% and R²={:.4f}. The complete curve and comparisons "
               "are provided separately.").format(fit["lower"], fit["upper"], fit["efficiency_pct"], fit["r2"])
    if args.standard_kind == "dna":
        legend += " An S1 DNA standard was used; the reported values are copy equivalents and do not account for reverse-transcription efficiency."
    n_fish = df.groupby(["experiment", "week", "condition", "tissue"]).size()
    legend += (" The source dataset contains {}–{} fish per experiment, condition, tissue and time point; "
               "the number of tanks is {}–{}. Effective sample counts after unavailable Ct are "
               "listed in the accompanying tables.").format(int(n_fish.min()), int(n_fish.max()),
                   int(summary.n_estanques.min()), int(summary.n_estanques.max()))
    (out / "leyenda_Figura_1_EN.txt").write_text(legend + "\n", encoding="utf-8")


def desktop_path():
    """Localiza el escritorio real en macOS, Windows o Linux."""
    home = Path.home()
    if sys.platform == "win32":
        try:
            import winreg
            with winreg.OpenKey(winreg.HKEY_CURRENT_USER, r"Software\Microsoft\Windows\CurrentVersion\Explorer\User Shell Folders") as key:
                folder = os.path.expandvars(winreg.QueryValueEx(key, "Desktop")[0])
                if folder:
                    return Path(folder)
        except (OSError, ImportError):
            pass
    if sys.platform.startswith("linux"):
        config = home / ".config/user-dirs.dirs"
        if config.exists():
            match = re.search(r'XDG_DESKTOP_DIR="([^"]+)"', config.read_text())
            if match:
                return Path(match.group(1).replace("$HOME", str(home)))
    for path in (home / "Desktop", home / "Escritorio", home / "OneDrive/Desktop"):
        if path.is_dir():
            return path
    return home / "Desktop"


def ask_path(message):
    while True:
        raw = input(message + "\nPegue/arrastre la ruta, o Enter para abrir el selector: ").strip()
        if not raw:
            try:
                import tkinter as tk
                from tkinter import filedialog
                root = tk.Tk()
                root.withdraw()
                try:
                    raw = filedialog.askopenfilename(title=message, filetypes=[("Excel", "*.xlsx")])
                finally:
                    root.destroy()
            except Exception as exc:
                print("Selector no disponible ({}). Pegue la ruta completa.".format(type(exc).__name__))
                continue
        # Acepta rutas normales, entre comillas y escapes de arrastre en macOS.
        # shlex sólo interpreta la cadena; nunca ejecuta comandos.
        path = Path(raw.strip().strip("\"'")).expanduser()
        if not path.is_file() and os.name != "nt":
            try:
                parts = shlex.split(raw)
                if len(parts) == 1:
                    path = Path(parts[0]).expanduser()
            except ValueError:
                pass
        if path.is_file() and path.suffix.lower() == ".xlsx":
            return str(path.resolve())
        print("No se encontró un archivo .xlsx en esa ruta.")


def ask_number(message, default=None, allow_empty=False):
    while True:
        suffix = " [{}]".format(default) if default is not None else " [Enter = desconocido]" if allow_empty else ""
        answer = input(message + suffix + ": ").strip()
        if not answer and (default is not None or allow_empty):
            return default
        value = number(answer)
        if math.isfinite(value) and value > 0:
            return value
        print("Ingrese un número positivo. Puede usar 1e8 o 100000000.")


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--standard", help="Excel de curva estándar")
    p.add_argument("--data", help="Excel de experimentos")
    p.add_argument("--standard-sheet")
    p.add_argument("--data-sheet")
    p.add_argument("--outdir", help="Carpeta base; por defecto Escritorio/resultados carga viral")
    p.add_argument("--batch", action="store_true", help="Sin preguntas; requiere --standard y --data salvo --curve-only")
    p.add_argument("--curve-only", action="store_true", help="Compara y guarda curvas; no solicita datos de peces")
    p.add_argument("--min-levels", type=int, default=3, help="Mínimo de concentraciones retenidas por candidato (>=3)")
    p.add_argument("--units", choices=["copies_per_ul", "copies_per_reaction", "unknown"])
    p.add_argument("--standard-volume-ul", type=float)
    p.add_argument("--sample-volume-ul", type=float)
    mass = p.add_mutually_exclusive_group()
    mass.add_argument("--rna-ug", type=float, help="Masa común de RNA por reacción en µg; 1 significa 1 µg")
    mass.add_argument("--rna-ng", type=float, help="Alternativa en ng; 1000 ng = 1 µg")
    p.add_argument("--standard-kind", choices=["dna", "rna"], default="dna")
    p.add_argument("--calibration-verified", action="store_true", help="Transferencia entre corridas ya validada")
    p.add_argument("--qc-sd", type=float, default=.5, help="Umbral de alerta, no de exclusión")
    p.add_argument("--tiff-dpi", type=int, default=600, help="0 omite TIFF; por defecto 600 dpi")
    return p


def run(args):
    interactive = not args.batch
    if args.batch and (not args.standard or (not args.data and not args.curve_only)):
        raise ValueError("--batch requiere --standard y --data; --curve-only permite analizar sólo la curva.")
    if args.rna_ug is not None:
        args.rna_ng = args.rna_ug * 1000
    for key in ("standard_volume_ul", "sample_volume_ul", "rna_ng", "qc_sd"):
        value = getattr(args, key)
        if value is not None and (not math.isfinite(value) or value <= 0):
            raise ValueError("{} debe ser positivo y finito.".format(key))
    if args.tiff_dpi < 0 or args.tiff_dpi > 1200:
        raise ValueError("TIFF dpi debe estar entre 0 y 1200.")
    print("\nVIRIONLAB | Carga viral PRV-3 in vivo | versión " + VERSION)
    print("Carlos Loncoman · Universidad Austral de Chile\n")
    # FASE 1: completar ajuste y selección ANTES de solicitar/leer el dataset.
    if not args.standard:
        args.standard = ask_path("1. Seleccione su curva estándar")
    dependencies(interactive)
    print("Leyendo la curva estándar...")
    stdbook = read_xlsx(args.standard)
    original, stdsheet, inferred_units = load_standard(stdbook, args.standard_sheet, interactive)
    comparison, fits, selection = compare_standard_curves(original, args.qc_sd, args.min_levels)
    comparison, selection = select_lower_bound(comparison, fits, selection, CALIBRATION_LOWER)
    selection["selection_type"] = "fixed_lower_100"
    selection["criterion"] = "Rango prefijado desde 100; comparación de eficiencias sólo informativa"
    show_curve_comparison(comparison, selection)
    print("Límite nominal inferior FIJO: 100 (10²). La comparación no cambia el ajuste utilizado.")
    standard, fit, chosen_alerts = fits[selection["selected_option"]]
    alerts = []
    audit = instrument_audit(stdbook, original, alerts)
    alerts.extend(chosen_alerts)
    alerts.append(("seleccion_curva", "metodo", "Método: {}. Rango {:g}–{:g}; documentado en INFORME_seleccion_curva.md. No valida el intervalo.".format(
        selection["selection_type"], fit["lower"], fit["upper"])))
    standard = standard.copy()
    standard["estado_seleccion"] = "ct_no_utilizable"
    standard.loc[standard.cantidad_nominal <= 0, "estado_seleccion"] = "cantidad_no_positiva"
    standard.loc[(standard.cantidad_nominal > 0) & (standard.cantidad_nominal < fit["lower"]), "estado_seleccion"] = "nivel_bajo_retirado"
    standard.loc[standard.incluida_ajuste, "estado_seleccion"] = "incluida"
    if args.units is None:
        args.units = inferred_units
    if interactive:
        print("\n3. Unidad y material del estándar")
        code = {"copies_per_ul": "1", "copies_per_reaction": "2", "unknown": "3"}[args.units]
        print("Unidad nominal: 1 = copias/µL; 2 = copias/reacción; 3 = desconocida.")
        while True:
            chosen = input("Unidad [{}]: ".format(code)).strip() or code
            if chosen in ("1", "2", "3"):
                args.units = {"1": "copies_per_ul", "2": "copies_per_reaction", "3": "unknown"}[chosen]
                break
        if args.units == "copies_per_ul":
            args.standard_volume_ul = ask_number("µL de estándar realmente añadidos a cada reacción", args.standard_volume_ul, True)
        while True:
            default_kind = "d" if args.standard_kind == "dna" else "r"
            kind = input("Estándar: ADN plasmídico/amplicón [d] o RNA [r] [{}]: ".format(default_kind)).strip().lower() or default_kind
            if kind not in ("d", "r"):
                print("Escriba d o r.")
                continue
            args.standard_kind = "dna" if kind == "d" else "rna"
            break
    root = Path(args.outdir).expanduser() if args.outdir else desktop_path() / "resultados carga viral"
    out = root / datetime.now().strftime("analisis_v3_%Y%m%d_%H%M%S_%f")
    out.mkdir(parents=True, exist_ok=False)
    tables, figures = out / "tablas", out / "figuras"
    tables.mkdir(); figures.mkdir()
    for filename, frame in [("curva_original.csv", original), ("curva_estandar.csv", standard),
                            ("comparacion_curvas.csv", comparison), ("calibracion_instrumento.csv", audit)]:
        if len(frame):
            write_csv(frame, tables / filename)
    versions = {d: importlib.import_module(d).__version__ for d in DEPS}
    config = {"script_version": VERSION, "python": sys.version, "dependencies": versions,
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "phase": "calibration_ready", "options": dict(vars(args)), "standard_sheet": stdsheet,
              "fit": fit, "selection": selection,
              "candidate_fits": json.loads(comparison.to_json(orient="records", double_precision=15)),
              "source_sha256": {str(Path(args.standard).resolve()): hashlib.sha256(Path(args.standard).read_bytes()).hexdigest()}}
    calibration_report(comparison, selection, fit, out)
    if 1 in fits:
        full_std, full_fit, _ = fits[1]
        plot_standard(full_std, full_fit, args, figures, "Curva_estandar_COMPLETA", "PRV-3 S1 complete standard curve")
    else:
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        raw = original[(original.cantidad_nominal > 0) & (original.ct > 0)]
        ax.scatter(np.log10(raw.cantidad_nominal), raw.ct, color="#17516B")
        ax.set(xlabel="log10(nominal standard quantity)", ylabel="Ct", title="Complete curve: no valid negative-slope fit")
        fig.tight_layout()
        save_figure(fig, figures, "Curva_estandar_COMPLETA", args.tiff_dpi)
    plot_standard(standard, fit, args, figures)
    plot_curve_comparison(comparison, args, figures)
    write_csv(pd.DataFrame(alerts, columns=["tipo", "registro", "detalle"]), tables / "alertas.csv")
    (out / "configuracion.json").write_text(json.dumps(config, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print("\nCurva completa, curva seleccionada y comparación guardadas en:\n" + str(figures.resolve()))
    if args.curve_only:
        print("Análisis de curva completado; no se solicitaron datos de experimentos.")
        return out

    # FASE 2: sólo ahora se solicita y se lee el dataset de los peces.
    if not args.data:
        args.data = ask_path("4. Seleccione ahora el Excel con los experimentos")
    databook = read_xlsx(args.data)
    data, technical, datasheet = load_data(databook, args.data_sheet, interactive)
    print("Datos: {}. Registros: {}. Experimentos: {}.".format(datasheet, len(data), sorted(int(x) for x in data.experiment.unique())))
    ignored = [s for s in databook if s != datasheet]
    print("Hojas auxiliares no combinadas con el dataset: " + ", ".join(ignored))
    if interactive:
        if args.units == "copies_per_reaction" or args.standard_volume_ul:
            args.sample_volume_ul = ask_number("µL de muestra añadidos a cada reacción (opcional)", args.sample_volume_ul, True)
            print("La concentración del extracto (ng/µL) no equivale a la masa cargada por reacción.")
            mass_ug = ask_number("µg de RNA por reacción (1 = 1 µg = 1000 ng), sólo si la masa fue IGUAL en todas",
                                 args.rna_ng / 1000 if args.rna_ng is not None else None, True)
            args.rna_ng = mass_ug * 1000 if mass_ug is not None else None
            args.rna_ug = mass_ug
        print("Una curva común requiere la misma corrida o transferencia validada entre corridas PCR.")
        default_valid = "S/n" if args.calibration_verified else "s/N"
        answer = input("¿Esa correspondencia está verificada? [{}]: ".format(default_valid)).strip().lower()
        if answer:
            args.calibration_verified = answer in ("s", "si", "sí", "y")
    data, unit = quantify(data, fit, args, alerts)
    print("Conversión: factor {:g}; unidad final: {}.".format(unit["factor"], unit["label"]))
    print("Límite nominal: 100; límite convertido al eje Y: {:g}.".format(10 ** unit["lower_log"]))
    if args.rna_ng is not None:
        print("RNA por reacción: {:g} µg = {:g} ng.".format(args.rna_ng / 1000, args.rna_ng))
    tanks, summary = summarize(data, alerts)
    for filename, frame in [("datos_individuales.csv", data), ("replicas_tecnicas.csv", technical),
                            ("resumen_estanques.csv", tanks), ("resumen_grupos.csv", summary)]:
        write_csv(frame, tables / filename)
    design = data.groupby(["experiment", "week", "condition", "tank", "tissue"]).agg(n_muestras=("fish", "size")).reset_index()
    write_csv(design, tables / "diseno_muestreo.csv")
    write_csv(pd.DataFrame(alerts, columns=["tipo", "registro", "detalle"]), tables / "alertas.csv")
    config.update({"phase": "experiments_ready", "options": dict(vars(args)), "data_sheet": datasheet,
                   "ignored_data_sheets": ignored, "output_unit": unit})
    config["source_sha256"][str(Path(args.data).resolve())] = hashlib.sha256(Path(args.data).read_bytes()).hexdigest()
    (out / "configuracion.json").write_text(json.dumps(config, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    report(data, summary, fit, unit, alerts, args, out, selection)
    print("Generando gráficos con el intervalo seleccionado y Figura 1 compuesta...")
    plot_experiments(data, summary, unit, args, figures)
    config["phase"] = "experiments_complete"
    (out / "configuracion.json").write_text(json.dumps(config, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print("\nAnálisis completado. Figuras preliminares: revise INFORME_revision.md.")
    print("Resultados guardados en:\n" + str(out.resolve()))
    print("{} registros; {} con alerta de dispersión técnica.".format(len(data), int(data.qc_dispersion.sum())))
    if interactive:
        answer = input("¿Abrir la carpeta de resultados? [S/n]: ").strip().lower()
        if answer not in ("n", "no"):
            try:
                if sys.platform == "darwin":
                    subprocess.Popen(["open", str(out)])
                elif sys.platform == "win32":
                    os.startfile(str(out))
                else:
                    subprocess.Popen(["xdg-open", str(out)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            except OSError:
                pass
    return out


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        return run(args)
    except KeyboardInterrupt:
        print("\nAnálisis cancelado. No se modificaron los archivos originales.")
    except Exception as exc:
        print("\nNo se pudo completar el análisis: {}".format(exc), file=sys.stderr)
        if args.batch:
            raise
        print("Revise la ruta o el dato indicado y vuelva a ejecutar el script.")
        return None


if __name__ == "__main__":
    main()
