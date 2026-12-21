#!/usr/bin/env python3
"""Convert the final project AnnData object to a CELLxGENE-schema (7.1.0) AnnData object.

Usage:
    python cellxgene_convert.py --project-dir <project> --params <params.yaml> [--which <object name>]
                                [--download-only] [--skip-validate] [--output-dir <dir>]
    --which names one entry of objects.inputs in the parameter file (default: objects.default).
    (or set CXG_PARAMS / CXG_PROJECT_DIR / CXG_WHICH as environment variables, e.g. from a Slurm job)

The input object is read only and never modified. The output is written next to it as
<input stem>.CELLxGENE.synced.h5ad, with an md5 file, a manifest row, a conversion report and the
`cellxgene-schema validate` log in the report folder.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml

# Organisms with a GENCODE symbol -> id route. Other organisms in the schema work with genes.id_column (Ensembl ids
# already in var) and genes.legacy_gencode_releases: [].
ORGANISMS = {
    "NCBITaxon:9606": {"genes": "genes_homo_sapiens.csv.gz", "dev": "HsapDv", "prefix": "",
                       "gtf": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_{v}/"
                              "gencode.v{v}.primary_assembly.annotation.gtf.gz"},
    "NCBITaxon:10090": {"genes": "genes_mus_musculus.csv.gz", "dev": "MmusDv", "prefix": "M",
                        "gtf": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M{v}/"
                               "gencode.vM{v}.primary_assembly.annotation.gtf.gz"},
}
AGE_LABEL = {"years": "{n}-year-old stage", "months": "{n}-month-old stage", "weeks": "{n}-week-old stage"}

# obs columns CELLxGENE Discover writes itself, or deprecated names: must not be in a submitted file
OBS_RESERVED = {"assay", "cell_type", "development_stage", "disease", "self_reported_ethnicity", "sex", "tissue",
                "organism", "organism_ontology_term_id", "ethnicity", "ethnicity_ontology_term_id",
                "observation_joinid", "perturbation_types", "experimental_condition"}
VAR_RESERVED = {"feature_biotype", "feature_length", "feature_name", "feature_reference", "feature_type"}
UNS_RESERVED = {"schema_version", "schema_reference", "citation", "organism", "is_pre_analysis",
                "X_normalization", "default_field", "layer_descriptions", "tags", "version", "contributors",
                "preprint_doi", "project_description", "project_links", "project_name", "publication_doi"}
COLORS_FORBIDDEN = {"assay", "cell_type", "development_stage", "disease", "self_reported_ethnicity", "sex", "tissue"}
OBSM_KEY = re.compile(r"^X_[a-zA-Z][a-zA-Z0-9_.-]*$")
HEX = re.compile(r"^#[0-9a-fA-F]{6}$")


def log(msg: str) -> None:
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


# ----------------------------------------------------------------------------- genes
def schema_gene_table(org: dict) -> pd.DataFrame:
    """Gene list pinned by the installed cellxgene-schema (human: GENCODE v48 for schema 7.x)."""
    import cellxgene_schema
    f = Path(cellxgene_schema.__file__).parent / "gencode_files" / org["genes"]
    return pd.read_csv(f, header=None, names=["gene_id", "gene_name", "gene_version", "gene_length", "gene_type"])


def gencode_table(v: int, cache: Path, org: dict) -> pd.DataFrame:
    """gene_id (unversioned), gene_name, gene_type of a GENCODE release; downloaded once into the cache."""
    v = f"{org['prefix']}{v}"
    out = cache / f"gencode_v{v}_genes.csv"
    if not out.exists():
        cache.mkdir(parents=True, exist_ok=True)
        log(f"download GENCODE v{v}")
        tmp = cache / f"gencode_v{v}.gtf.gz.part"
        url = org["gtf"].format(v=str(v).lstrip("M"))
        for attempt in range(8):  # the EBI FTP refuses or truncates transfers now and then: resume with curl
            if shutil.which("curl"):
                r = subprocess.run(["curl", "-sSfL", "-C", "-", "--retry", "3", "-o", str(tmp), url])
                ok = r.returncode == 0
            else:
                try:
                    urllib.request.urlretrieve(url, tmp)
                    ok = True
                except OSError:
                    ok = False
            if ok:
                try:  # completeness check: the gzip stream must read to its end
                    with gzip.open(tmp, "rb") as fh:
                        while fh.read(1 << 24):
                            pass
                    break
                except (OSError, EOFError):
                    ok = False
            if attempt == 7:
                raise SystemExit(f"GENCODE v{v} download failed: {url}")
            log(f"retry GENCODE v{v} download (attempt {attempt + 2})")
            time.sleep(15 * (attempt + 1))
        rows = []
        pat = {k: re.compile(rf'{k} "([^"]+)"') for k in ("gene_id", "gene_name", "gene_type")}
        with gzip.open(tmp, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 8)
                if f[2] != "gene":
                    continue
                rows.append({k: p.search(f[8]).group(1) for k, p in pat.items()})
        tmp.unlink()
        pd.DataFrame(rows).to_csv(out, index=False)
    g = pd.read_csv(out)
    g = g[~g.gene_id.str.endswith("_PAR_Y")].copy()
    g["gene_id"] = g.gene_id.str.replace(r"\.\d+$", "", regex=True)
    return g


def seurat_unique_names(names: pd.Series) -> pd.Series:
    """Feature names as Seurat stores them: make.unique() suffixes (.1, .2) and '_' -> '-'."""
    cnt: collections.Counter = collections.Counter()
    out = []
    for n in names:
        out.append(n if cnt[n] == 0 else f"{n}.{cnt[n]}")
        cnt[n] += 1
    return pd.Series(out, index=names.index).str.replace("_", "-", regex=False)


def map_symbols(symbols: pd.Index, releases: list[int], cache: Path, org: dict,
                ids_in: pd.Series | None = None) -> pd.DataFrame:
    """Map genes to Ensembl ids of the schema gene list: author Ensembl ids first (if given), then symbols through
    older GENCODE releases (in the given order), then unique current gene names. One row per input gene."""
    target = schema_gene_table(org)
    valid = set(target.gene_id)
    sym = pd.Series(symbols, index=range(len(symbols)))
    res = pd.Series(pd.NA, index=sym.index, dtype=object)
    src = pd.Series("", index=sym.index)
    if ids_in is not None:
        ids = pd.Series(np.asarray(ids_in).astype(str), index=sym.index).str.replace(r"\.\d+$", "", regex=True)
        ok = ids.isin(valid)
        res[ok], src[ok] = ids[ok], "author_gene_id"
    for v in releases:
        g = gencode_table(v, cache, org)
        lut = pd.Series(g.gene_id.values, index=seurat_unique_names(g.gene_name.reset_index(drop=True)).values)
        lut = lut[~lut.index.duplicated()]
        ids = sym.map(lut)
        ok = res.isna() & ids.isin(valid)
        res[ok], src[ok] = ids[ok], f"GENCODE_v{org['prefix']}{v}"
    uniq = target[~target.gene_name.duplicated(keep=False)].set_index("gene_name").gene_id
    ids = sym.map(uniq)
    ok = res.isna() & ids.notna()
    res[ok], src[ok] = ids[ok], "schema_gene_name"
    return pd.DataFrame({"symbol": sym, "gene_id": res, "id_source": src})


# ----------------------------------------------------------------------------- helpers
def to_csr32(m) -> sp.csr_matrix:
    m = sp.csr_matrix(m) if not sp.issparse(m) else m.tocsr()
    m = m.astype(np.float32)
    m.eliminate_zeros()
    return m


def ontology_check(terms: dict[str, set[str]]) -> list[str]:
    """Return problems for terms that are unknown or obsolete in the ontologies pinned by cellxgene-ontology-guide."""
    from cellxgene_ontology_guide.ontology_parser import OntologyParser
    op = OntologyParser()
    problems = []
    for col, vals in terms.items():
        for t in sorted(vals):
            if t in ("unknown", "na", "nucleus", "cell", "tissue"):
                continue
            for part in t.split(" || "):
                try:
                    if op.is_term_deprecated(part):
                        problems.append(f"{col}: {part} is obsolete")
                except Exception as e:  # noqa: BLE001
                    problems.append(f"{col}: {part} not found ({e})")
    return problems


def devstage_for_age(ages: pd.Series, ontology: str, unit: str) -> dict[str, str]:
    """Age values -> "<n>-<unit>-old stage" terms of HsapDv / MmusDv; 'unknown' where no such term exists."""
    from cellxgene_ontology_guide.ontology_parser import OntologyParser
    op = OntologyParser()
    lut = {v["label"]: k for k, v in op.cxg_schema.ontology(ontology).items() if not v.get("deprecated")}
    out = {}
    for a in pd.unique(ages.astype(str)):
        try:
            n = int(float(a))
            out[a] = lut.get(AGE_LABEL[unit].format(n=n), "unknown")
        except ValueError:
            out[a] = "unknown"
    return out


def obs_term(adata, spec: dict, key: str) -> pd.Series:
    """One obs ontology column from a spec: {constant: term} or {column: c, map: {value: term}}."""
    if "constant" in spec:
        return pd.Series(str(spec["constant"]), index=adata.obs_names)
    src = adata.obs[spec["column"]].astype(str)
    mp = {str(k): str(v) for k, v in spec["map"].items()}
    miss = sorted(set(src) - set(mp))
    if miss:
        raise SystemExit(f"{key}: no ontology term for {miss}")
    return src.map(mp)


def input_objects(P: dict) -> tuple[dict, str]:
    """objects.inputs {name: path} + objects.default; the older final_full / final_geosketch keys still work."""
    o = P["objects"]
    inputs = dict(o.get("inputs") or {})
    for name in ("full", "geosketch"):
        if o.get(f"final_{name}"):
            inputs.setdefault(name, o[f"final_{name}"])
    default = o.get("default") or ("geosketch" if o.get("use_geosketch", True) and "geosketch" in inputs
                                   else next(iter(inputs)))
    return inputs, default


def prune_uns(d):
    """Drop empty values (the schema refuses zero-size uns values), recursively."""
    if isinstance(d, dict):
        out = {}
        for k, v in d.items():
            v = prune_uns(v)
            if v is None or isinstance(v, (bool, np.bool_)):
                out[k] = v
                continue
            if hasattr(v, "__len__") and not isinstance(v, (str, bytes)) and len(v) == 0:
                continue
            if isinstance(v, (str, bytes)) and len(v) == 0:
                continue
            if isinstance(v, np.ndarray) and v.size == 0:
                continue
            out[k] = v
        return out
    return d


def md5sum(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project-dir", default=os.environ.get("CXG_PROJECT_DIR"))
    ap.add_argument("--params", default=os.environ.get("CXG_PARAMS"))
    ap.add_argument("--which", default=os.environ.get("CXG_WHICH"), help="name in objects.inputs")
    ap.add_argument("--output-dir", default=os.environ.get("CXG_OUTPUT_DIR"),
                    help="override objects.output_dir (test runs); no manifest row is written then")
    ap.add_argument("--download-only", action="store_true", help="only fill the GENCODE cache (needs internet)")
    ap.add_argument("--skip-validate", action="store_true")
    a = ap.parse_args()
    proj = Path(a.project_dir).resolve()
    P = yaml.safe_load(open(a.params if os.path.isabs(a.params) else proj / a.params))
    rp = lambda x: Path(x) if os.path.isabs(x) else proj / x  # noqa: E731

    org_id = P["schema"]["organism_ontology_term_id"]
    org = ORGANISMS.get(org_id)
    releases = [int(v) for v in P["genes"].get("legacy_gencode_releases") or []]
    if org is None:
        if releases or not P["genes"].get("id_column"):
            raise SystemExit(f"{org_id}: no GENCODE route; set genes.id_column and legacy_gencode_releases: []")
        org = {"genes": None, "dev": None, "prefix": ""}
    cache = rp(P["genes"]["gencode_cache"])
    if a.download_only:
        for v in releases:
            gencode_table(v, cache, org)
        log("GENCODE cache ready")
        return 0

    inputs, default = input_objects(P)
    which = a.which or default
    if which not in inputs:
        raise SystemExit(f"--which {which}: not in objects.inputs {sorted(inputs)} (only the final objects are converted)")
    inp = rp(inputs[which])
    out_dir = rp(a.output_dir) if a.output_dir else rp(P["objects"]["output_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{inp.stem}.CELLxGENE.synced.h5ad"
    if out.resolve() == inp.resolve():
        raise SystemExit("output would overwrite the input")
    rdir = out_dir / "reports" if a.output_dir else rp(P["objects"]["report_dir"])  # test runs keep reports apart
    rdir.mkdir(parents=True, exist_ok=True)
    report: dict = {"input": str(inp), "output": str(out), "which": which, "schema": P["schema"],
                    "started": dt.datetime.now().isoformat(timespec="seconds")}

    import anndata as ad
    log(f"read {inp} (final object, read only)")
    adata = ad.read_h5ad(inp)
    report["input_shape"] = list(adata.shape)

    # ---- genes ------------------------------------------------------------
    M = P["matrices"]
    if M["raw_layer"] == "raw":  # counts in adata.raw: align to var_names
        rv = pd.Index(adata.raw.var_names)
        miss = adata.var_names.difference(rv)
        if len(miss):
            raise SystemExit(f"adata.raw lacks {len(miss)} genes of var_names, e.g. {list(miss[:5])}")
        raw = to_csr32(adata.raw.X[:, rv.get_indexer(adata.var_names)])
    elif M["raw_layer"] == "X":
        raw = to_csr32(adata.X)
    else:
        raw = to_csr32(adata.layers[M["raw_layer"]])
    if not np.allclose(raw.data, np.round(raw.data)) or (raw.data < 0).any():
        raise SystemExit(f"layer {M['raw_layer']} is not raw integer counts")
    X = to_csr32(adata.X if M["normalized"] == "X" else adata.layers[M["normalized"]])

    G = P["genes"]
    sym = adata.var_names if G.get("symbol_source", "var_names") == "var_names" else adata.var[G["symbol_source"]]
    idc = G.get("id_column")
    gm = map_symbols(pd.Index(np.asarray(sym).astype(str)), releases, cache, org,
                     adata.var[idc] if idc else None)
    gm["raw_total_counts"] = np.asarray(raw.sum(0)).ravel()
    mapped = gm[gm.gene_id.notna()].copy()
    mapped = mapped.sort_values("raw_total_counts", ascending=False)
    gm["kept"] = False
    gm.loc[mapped[~mapped.gene_id.duplicated()].index, "kept"] = True
    gm["reason"] = np.where(gm.gene_id.isna(), "no id in schema gene list",
                            np.where(gm.kept, "", "duplicate id (fewer counts)"))
    gm.to_csv(rdir / f"{inp.stem}.gene_mapping.csv", index=False)
    keep = np.flatnonzero(gm.kept.values)
    tot = raw.sum()
    report["genes"] = {"input": int(len(gm)), "kept": int(len(keep)),
                       "unmapped": int(gm.gene_id.isna().sum()),
                       "duplicate_dropped": int((gm.gene_id.notna() & ~gm.kept).sum()),
                       "raw_counts_fraction_kept": float(raw[:, keep].sum() / tot),
                       "id_source": gm[gm.kept].id_source.value_counts().to_dict()}
    log(f"genes: {report['genes']}")

    raw_k, X_k = raw[:, keep], X[:, keep]
    var = adata.var.iloc[keep].copy()
    var = var.drop(columns=[c for c in var.columns if c in VAR_RESERVED or c.startswith("__")])
    var.insert(0, "gene_symbol_original", var.index.astype(str))
    var.insert(1, "gene_id_source", gm.id_source.values[keep])
    var.index = pd.Index(gm.gene_id.values[keep].astype(str), name=None)
    x_nnz = np.diff(X_k.tocsc().indptr)
    raw_nnz = np.diff(raw_k.tocsc().indptr)
    var["feature_is_filtered"] = (x_nnz == 0) & (raw_nnz > 0)
    report["genes"]["feature_is_filtered"] = int(var.feature_is_filtered.sum())

    # ---- raw matrix checks (scRNA-seq UMI rules) ---------------------------
    empty = np.flatnonzero(np.diff(raw_k.indptr) == 0)
    rows = [hash((raw_k.indices[raw_k.indptr[i]:raw_k.indptr[i + 1]].tobytes(),
                  raw_k.data[raw_k.indptr[i]:raw_k.indptr[i + 1]].tobytes())) for i in range(raw_k.shape[0])]
    dup = pd.Series(rows).duplicated(keep=False)
    report["cells"] = {"empty_raw": int(len(empty)), "identical_raw_profiles": int(dup.sum())}
    if len(empty) or dup.any():
        log(f"WARNING raw matrix: {report['cells']} (the validator will refuse these cells)")

    # ---- obs --------------------------------------------------------------
    O = P["obs"]
    obs = adata.obs.copy()
    renamed = {c: f"author_{c}" for c in obs.columns if c in OBS_RESERVED or c.endswith("_ontology_term_id")}
    obs = obs.rename(columns=renamed)
    obs = obs.drop(columns=[c for c in obs.columns if c.startswith("__")])
    report["obs_renamed"] = renamed
    for k, v in O["constants"].items():
        if k == "experimental_condition_ontology_term_id" and str(v) == "na":
            continue  # schema 7.1: the column MUST NOT be present when every value is "na"
        obs[k] =bool(v) if k == "is_primary_data" else pd.Categorical([str(v)] * obs.shape[0])
    if org_id != "NCBITaxon:9606" and str(obs.get("self_reported_ethnicity_ontology_term_id", pd.Series(["na"])).iloc[0]) != "na":
        log("non-human organism: self_reported_ethnicity_ontology_term_id set to 'na' (schema rule)")
        obs["self_reported_ethnicity_ontology_term_id"] = pd.Categorical(["na"] * obs.shape[0])
    d = O["donor_id"]
    obs["donor_id"] = pd.Categorical(d.get("prefix", "") + adata.obs[d["column"]].astype(str))
    for key, col in (("sex", "sex_ontology_term_id"), ("disease", "disease_ontology_term_id")):
        obs[col] = pd.Categorical(obs_term(adata, O[key], key))
    ds = O["development_stage"]
    if "constant" in ds or "map" in ds:
        obs["development_stage_ontology_term_id"] = pd.Categorical(obs_term(adata, ds, "development_stage"))
    else:  # age column -> "<n>-<unit>-old stage"
        if not org.get("dev"):
            raise SystemExit("development_stage: give constant or column + map for this organism")
        ages = adata.obs[ds["column"]].astype(str)
        hs = devstage_for_age(ages, org["dev"], ds.get("age_unit", "years"))
        obs["development_stage_ontology_term_id"] = pd.Categorical(ages.map(hs))
        report["development_stage"] = hs
    ct = pd.read_csv(rp(O["cell_type"]["mapping_csv"]))
    lut = dict(zip(ct.author_label, ct.cell_type_ontology_term_id))
    src = adata.obs[O["cell_type"]["column"]].astype(str)
    miss = sorted(set(src) - set(lut))
    if miss:
        raise SystemExit(f"cell_type: no CL term for {miss} - add them to {O['cell_type']['mapping_csv']}")
    obs["cell_type_ontology_term_id"] = pd.Categorical(src.map(lut))
    report["cell_type_review_status"] = ct.review_status.value_counts().to_dict()
    used = ct[ct.author_label.isin(set(src))]
    if O["cell_type"].get("require_approved", False) and (used.review_status != "APPROVED").any():
        raise SystemExit("cell_type: require_approved is set but these labels are not APPROVED: "
                         f"{used.author_label[used.review_status != 'APPROVED'].tolist()}")
    probs = ontology_check({c: set(obs[c].astype(str)) for c in obs.columns if c.endswith("_ontology_term_id")})
    report["ontology_problems"] = probs
    if probs:
        raise SystemExit("ontology problems:\n" + "\n".join(probs))

    # ---- obsm / obsp ------------------------------------------------------
    obsm = {}
    for k in adata.obsm.keys():
        m = adata.obsm[k]
        m = m.to_numpy() if isinstance(m, pd.DataFrame) else np.asarray(m)
        ok = (OBSM_KEY.match(k) and k != "X_spatial" and m.ndim == 2 and m.shape[1] >= 2
              and m.dtype.kind in "fiu" and not np.isinf(m).any() and not np.isnan(m).all())
        if ok:
            obsm[k] = m
        else:
            report.setdefault("obsm_dropped", []).append(k)
    obsp = {k: adata.obsp[k] for k in adata.obsp.keys() if adata.obsp[k].shape[0] > 0}

    # ---- uns --------------------------------------------------------------
    U = P["uns"]
    uns = {k: v for k, v in adata.uns.items() if k not in UNS_RESERVED and not k.startswith("__")}
    for k in [k for k in uns if k.endswith("_colors")]:
        col = k[: -len("_colors")]
        v = np.asarray(uns[k]).astype(str)
        ok = (col in obs.columns and col not in COLORS_FORBIDDEN and isinstance(obs[col].dtype, pd.CategoricalDtype)
              and v.ndim == 1 and len(v) >= len(obs[col].cat.categories) and all(HEX.match(c) for c in v))
        if not ok:
            report.setdefault("uns_colors_dropped", []).append(k)
            del uns[k]
        else:
            uns[k] = v.astype(object)
    uns = prune_uns(uns)
    title = U.get("title", U.get(f"title_{which}"))
    uns["title"] = title.get(which) if isinstance(title, dict) else title
    if not uns["title"]:
        raise SystemExit(f"uns.title: no title for object '{which}'")
    uns["organism_ontology_term_id"] = P["schema"]["organism_ontology_term_id"]
    if U.get("default_embedding") in obsm:
        uns["default_embedding"] = U["default_embedding"]
    uns["batch_condition"] = np.array([b for b in U.get("batch_condition", []) if b in obs.columns], dtype=object)
    uns["cellxgene_conversion"] = json.dumps({"source": inp.name, "schema": P["schema"]["version"],
                                              "date": dt.date.today().isoformat(),
                                              "skill": "sc-main-convert-anndata-object-to-CELLxGENE-andata-object"})

    # ---- layers -----------------------------------------------------------
    layers = {k: to_csr32(adata.layers[k])[:, keep] for k in M.get("keep_layers", []) if k in adata.layers}

    new = ad.AnnData(X=X_k, obs=obs, var=var, obsm=obsm, obsp=obsp, uns=uns, layers=layers)
    new.raw = ad.AnnData(X=raw_k, obs=pd.DataFrame(index=obs.index), var=pd.DataFrame(index=var.index))
    del adata
    log(f"write {out}")
    tmp = out.with_suffix(".h5ad.part")
    new.write_h5ad(tmp, compression="gzip")
    os.replace(tmp, out)
    md5 = md5sum(out)
    out.with_suffix(out.suffix + ".md5").write_text(f"{md5}  {out.name}\n")
    report.update({"output_shape": list(new.shape), "md5": md5, "obsm_kept": list(obsm), "layers": list(layers)})

    # ---- validate ---------------------------------------------------------
    if not a.skip_validate:
        cli = Path(sys.executable).parent / "cellxgene-schema"
        logf = rdir / f"{out.stem}.validation.log"
        log(f"cellxgene-schema validate -> {logf}")
        r = subprocess.run([str(cli), "validate", str(out)], capture_output=True, text=True)
        logf.write_text(r.stdout + "\n" + r.stderr)
        report["validation"] = {"exit_code": r.returncode, "log": str(logf),
                                "errors": [l for l in (r.stdout + r.stderr).splitlines() if "ERROR" in l][:200]}
        log(f"validation exit code {r.returncode}")
    valid = report.get("validation", {}).get("exit_code")
    status = "valid" if valid == 0 else ("not_validated" if valid is None else "INVALID")
    report["status"] = status
    manifest = P["objects"].get("manifest")
    if manifest and not a.output_dir:
        with open(rp(manifest), "a") as fh:  # one row per written file, with its validation status
            fh.write("\t".join([dt.datetime.now().isoformat(timespec="seconds"), out.name, md5,
                                str(out.stat().st_size), str(new.n_obs), str(new.n_vars),
                                "claude_skills/sc-main-convert-anndata-object-to-CELLxGENE-andata-object",
                                f"cellxgene_{which}_{status}"]) + "\n")
    report["finished"] = dt.datetime.now().isoformat(timespec="seconds")
    (rdir / f"{out.stem}.conversion_report.json").write_text(json.dumps(report, indent=2, default=str))
    return 0 if report.get("validation", {}).get("exit_code", 0) == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
