#!/usr/bin/env python3
"""design_csv_to_yaml.py - convert a legacy sc design file (wide, transposed CSV with section headers;
e.g. scripts/snIPF_GSE286182/design/sc.design.file.csv) into
  <out>.design.yaml   project / analysis / database / documentation / gene-set settings (human readable)
  <out>.samples.csv   sample sheet, ONE ROW PER SAMPLE (all "Sample Parameters" rows as columns)
(skill sc-rnaseq-base-skill). Standard library only.

  python design_csv_to_yaml.py <legacy.csv> <out_prefix>
"""
import csv, sys, datetime
from pathlib import Path

SECTIONS = {"ParameterList": "analysis", "Sample Parameters": "samples", "Database Parameters": "database",
            "Documentation Parameter": "documentation", "ReferenceTableSelection": "reference_gene_sets",
            "Cell Signature Selection": "cell_signatures", "DGEParameters": "dge",
            "Parameters for app display": "app_display"}
# legacy key -> (section, new key); unknown keys are kept under their section with their original name
RENAME = {"singleCellClusterParameter": ("analysis", "cluster_resolution"), "NtopGenes": ("analysis", "n_top_genes"),
          "scNintegrationFeatures": ("analysis", "n_integration_features"), "primReduction": ("analysis", "primary_reduction"),
          "vars.to.regress": ("analysis", "vars_to_regress"), "singleCellSeuratNpcs4PCA": ("analysis", "n_pcs"),
          "scIntegrationMethod": ("analysis", "integration_assay"), "project_id": ("project", "project_id"),
          "labname": ("project", "lab"), "lims.id": ("project", "lims_id"), "experiment.type": ("project", "experiment_type"),
          "species": ("project", "species"), "release": ("project", "ensembl_release"), "folder": ("project", "legacy_folder"),
          "gse.id.vector": ("project", "gse_ids"), "sra.id.vector": ("project", "sra_ids")}

def q(v):
    """YAML scalar (quoted when needed)"""
    if v in ("TRUE", "FALSE"): return v.lower()
    try: float(v); return v
    except ValueError: pass
    return '"' + v.replace('"', '\\"') + '"' if any(c in v for c in ':#[]{},&*!|>%@`"\'') or v.strip() != v else v

def main(src, out):
    rows = list(csv.reader(open(src, encoding="utf-8-sig", errors="replace")))
    project_name = rows[0][0].strip()
    sec = "project"; data = {"project": {}}; samples = {}; lists = {}
    for r in rows[1:]:
        key = r[0].strip(); vals = [v.strip() for v in r[1:] if v.strip() != ""]
        if not key: continue
        if key in SECTIONS:
            sec = SECTIONS[key]; data.setdefault(sec, {}); continue
        if sec == "samples":
            samples[key] = [v.strip() for v in r[1:]]; continue
        if sec in ("reference_gene_sets", "cell_signatures"):
            if len(vals) >= 2: lists.setdefault(sec, []).append(vals[:2])
            continue
        s, k = RENAME.get(key, (sec, key))
        if s == "analysis" and sec == "project": pass
        vals = [v for v in vals if not v.startswith("#")]
        data.setdefault(s, {})[k] = vals if len(vals) > 1 else (vals[0] if vals else None)
    n = max((len(v) for v in samples.values()), default=0)
    cols = list(samples)
    with open(f"{out}.samples.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(cols)
        for i in range(n):
            row = [samples[c][i] if i < len(samples[c]) else "" for c in cols]
            if any(row): w.writerow(row)
    L = [f"# Single-cell design file - converted {datetime.date.today()} from {Path(src).name}",
         "# (skill sc-rnaseq-base-skill). Human readable; edit freely. Samples: see samples_sheet.", ""]
    def emit(name, d):
        L.append(f"{name}:")
        for k, v in d.items():
            if v is None: L.append(f"  {k}: null")
            elif isinstance(v, list): L.append(f"  {k}: [{', '.join(q(x) for x in v)}]")
            else: L.append(f"  {k}: {q(v)}")
        L.append("")
    data["project"].setdefault("project_name", project_name)
    for s in ["project", "analysis", "database", "documentation", "dge", "app_display"]:
        if data.get(s): emit(s, data[s])
    for s in ("reference_gene_sets", "cell_signatures"):
        if lists.get(s):
            L.append(f"{s}:"); L += [f"  - {{label: {q(a)}, table: {q(b)}}}" for a, b in lists[s]]; L.append("")
    L.append(f"samples_sheet: {Path(out).name}.samples.csv   # one row per sample")
    Path(f"{out}.design.yaml").write_text("\n".join(L) + "\n")
    print(f"written {out}.design.yaml and {out}.samples.csv ({sum(1 for _ in open(f'{out}.samples.csv')) - 1} samples, {len(cols)} sample columns)")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
