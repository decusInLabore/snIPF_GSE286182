#!/usr/bin/env python3
"""Cross-species evidence for fission-yeast genes from PomBase: deletion phenotypes (FYPO, incl. the Bähler-lab
phenomics screen, Rodríguez-López et al. 2023, PMID:37787768) and GO annotations, summarised per gene into themes
that a human single-cell result can be compared with (quiescence / G0 survival, oxidative stress, DNA damage, ...).

    python pombase_evidence.py --gene-list <tsv with 'Systematic ID'> --cache <dir> --out <dir>

Library use: fetch(cache); phenotypes(gene_ids, cache) -> long table; themes(long) -> per gene x theme;
go_terms(gene_ids, cache). Files are downloaded once into the cache (PomBase, OBO Foundry, GO), with the date.
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import re
import time
import urllib.request
from pathlib import Path

import pandas as pd

URLS = {
    "phaf": "https://www.pombase.org/data/annotations/Phenotype_annotations/phenotype_annotations.pombase.phaf.gz",
    "gaf": "https://www.pombase.org/data/annotations/Gene_ontology/gene_association.pombase.gz",
    "fypo": "https://purl.obolibrary.org/obo/fypo.obo",
    "fyeco": "https://raw.githubusercontent.com/pombase/fypo/master/fyeco.obo",
    "go": "https://current.geneontology.org/ontology/go-basic.obo",
}
MIRRORS = {"go": ["https://purl.obolibrary.org/obo/go/go-basic.obo"]}   # tried in order if the main URL fails
UA = {"User-Agent": "bahler-gene-scan/1.0 (python urllib)"}               # some servers refuse urllib's default agent
PHENOMICS_PMID = "PMID:37787768"   # Rodríguez-López et al. 2023 eLife, Bähler lab phenomics / ML screen

# theme -> regex on the FYPO term name (+ condition names, except for TERM_ONLY themes). Order matters: first match wins.
THEMES = {
    # survival / entry / exit of the non-dividing state only; growth-rate phenotypes under starvation belong to metabolism
    "quiescence_G0_survival": r"quiesc|\bG0\b|viability (in|upon|during) (stationary phase|.*starvation)|chronological|lifespan",
    "spore_dormancy": r"spore|germination|sporulation",
    "oxidative_stress": r"diamide|hydroperoxide|hydrogen peroxide|menadione|oxidative|paraquat",
    "dna_damage_replication": r"methyl methanesulfonate|hydroxyurea|bleomycin|camptothecin|ultraviolet|ionizing|phleomycin",
    "translation_protein_homeostasis": r"cycloheximide|anisomycin|hygromycin|geneticin|tunicamycin|unfolded|proteasome|bortezomib",
    "membrane_cell_wall_ion": r"sodium dodecyl sulfate|caspofungin|calcofluor|egtazic|vanadate|lithium|potassium chloride|magnesium|sodium chloride|calcium|sorbitol|osmotic",
    "metabolism_nutrients": r"glucose|nitrogen source|galactose|glycerol|amino acid|rapamycin|caffeine|torin",
    "cell_growth_division_morphology": r"cell population growth|cell morphology|elongated|septum|mitosis|cytokinesis|cell size|cell length",
    "viability_essentiality": r"inviable|viable vegetative cell population|vegetative cell population viability",
}
TERM_ONLY = {"quiescence_G0_survival"}   # matched on the phenotype name only: an assay grown 'to stationary phase' is not a G0 phenotype


def _get(name: str, cache: Path) -> Path:
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / Path(URLS[name]).name
    if not out.exists():
        tmp = out.with_suffix(out.suffix + ".part")
        errors = []
        for url in [URLS[name]] + MIRRORS.get(name, []):
            for attempt in range(3):
                try:
                    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r, open(tmp, "wb") as fh:
                        while chunk := r.read(1 << 20):
                            fh.write(chunk)
                    break
                except Exception as e:          # noqa: BLE001 - record and try again / next mirror
                    errors.append(f"{url}: {e}"); time.sleep(5 * (attempt + 1))
            else:
                continue
            break
        else:
            raise RuntimeError(f"download of {name} failed: " + " | ".join(errors))
        tmp.rename(out)
        (cache / f"{out.name}.download_date").write_text(dt.date.today().isoformat() + "\n")
    return out


def fetch(cache: Path) -> dict:
    return {k: _get(k, Path(cache)) for k in URLS}


def obo_names(path: Path) -> dict:
    names, cur = {}, None
    for line in open(path, encoding="utf-8"):
        if line.startswith("id: "):
            cur = line[4:].strip()
        elif line.startswith("name: ") and cur:
            names[cur] = line[6:].strip()
    return names


def phenotypes(gene_ids, cache: Path) -> pd.DataFrame:
    """One row per PomBase phenotype annotation of the given genes, with term and condition names, evidence and
    reference; deletion alleles flagged (allele type 'deletion')."""
    f = fetch(Path(cache))
    fy, ec = obo_names(f["fypo"]), obo_names(f["fyeco"])
    ids = set(gene_ids)
    rows = []
    with gzip.open(f["phaf"], "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            x = line.rstrip("\n").split("\t")
            if len(x) < 18 or x[1] not in ids:
                continue
            conds = [c.strip() for c in x[13].split(",") if c.strip()]
            rows.append(dict(yeast_systematic_id=x[1], fypo_id=x[2], phenotype=fy.get(x[2], x[2]), allele_type=x[11],
                             expression=x[4], evidence=x[12], conditions="; ".join(ec.get(c, c) for c in conds),
                             penetrance=x[14], severity=x[15], reference=x[17]))
    df = pd.DataFrame(rows)
    if len(df):
        df["deletion"] = df.allele_type.eq("deletion")
        df["phenomics_screen"] = df.reference.eq(PHENOMICS_PMID)
        df["direction"] = df.phenotype.str.extract(r"^(sensitive|resistance|increased|decreased|loss|abnormal|normal|inviable|viable)",
                                                   expand=False).fillna("other")
        df["themes"] = [";".join(t for t, rx in THEMES.items() if re.search(rx, p if t in TERM_ONLY else f"{p} {c}", re.I))
                        for p, c in zip(df.phenotype, df.conditions.fillna(""))]
    return df


def themes(long: pd.DataFrame, gene_ids) -> pd.DataFrame:
    """Per gene x theme: number of abnormal (non-'normal', non-'viable ...normal') deletion phenotypes, of which in
    the Bähler phenomics screen, and example terms. 'normal'/'viable vegetative' wild-type-like calls are excluded,
    because they record the absence of a phenotype."""
    if not len(long):
        return pd.DataFrame(columns=["yeast_systematic_id", "theme", "n_abnormal", "n_phenomics", "examples"])
    ab = long[long.deletion & ~long.direction.isin(["normal", "viable"])].copy()
    ab = ab.assign(theme=ab.themes.str.split(";")).explode("theme")
    ab = ab[ab.theme.fillna("") != ""]
    g = ab.groupby(["yeast_systematic_id", "theme"])
    out = pd.DataFrame({"n_abnormal": g.size(), "n_phenomics": g.phenomics_screen.sum(),
                        "examples": g.phenotype.apply(lambda s: "; ".join(pd.unique(s)[:4]))}).reset_index()
    # genes without abnormal phenotypes stay visible
    missing = sorted(set(gene_ids) - set(out.yeast_systematic_id))
    if missing:
        out = pd.concat([out, pd.DataFrame(dict(yeast_systematic_id=missing, theme="none_recorded", n_abnormal=0,
                                                n_phenomics=0, examples=""))], ignore_index=True)
    return out


def go_terms(gene_ids, cache: Path) -> pd.DataFrame:
    """GO annotations of the genes (aspect P/F/C, term name, evidence code). ND = no biological data available,
    the formal 'unknown' that defines a priority unstudied gene."""
    f = fetch(Path(cache))
    go = obo_names(f["go"])
    ids, rows = set(gene_ids), []
    with gzip.open(f["gaf"], "rt") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            x = line.rstrip("\n").split("\t")
            if len(x) < 9 or x[1] not in ids:
                continue
            rows.append(dict(yeast_systematic_id=x[1], qualifier=x[3], go_id=x[4], go_term=go.get(x[4], x[4]),
                             evidence=x[6], aspect=x[8], reference=x[5]))
    return pd.DataFrame(rows)


def gene_summary(gene_ids, long: pd.DataFrame, th: pd.DataFrame, go: pd.DataFrame) -> pd.DataFrame:
    """One row per yeast gene: deletion viability, phenotype counts, quiescence/G0 survival flag, top themes,
    experimental GO process terms (non-IEA, non-ND)."""
    rows = []
    for g in gene_ids:
        L = long[long.yeast_systematic_id.eq(g)] if len(long) else long
        T = th[th.yeast_systematic_id.eq(g) & th.n_abnormal.gt(0)].sort_values("n_abnormal", ascending=False)
        G = go[go.yeast_systematic_id.eq(g)] if len(go) else go
        dele = L[L.deletion] if len(L) else L
        inv = bool(len(dele)) and dele.phenotype.str.contains(r"^inviable", regex=True).any()
        gp = G[(G.aspect == "P") & ~G.evidence.isin(["IEA", "ND"])] if len(G) else G
        rows.append(dict(
            yeast_systematic_id=g, n_phenotype_annotations=len(L), n_deletion_abnormal=int(T.n_abnormal.sum()) if len(T) else 0,
            n_phenomics_screen=int(L.phenomics_screen.sum()) if len(L) else 0,
            deletion_viability="inviable (essential)" if inv else ("viable" if len(dele) else "not recorded"),
            quiescence_G0_phenotype=bool(len(T)) and T.theme.eq("quiescence_G0_survival").any(),
            quiescence_G0_examples="; ".join(T[T.theme.eq("quiescence_G0_survival")].examples.tolist()),
            top_themes=", ".join(f"{t} ({n})" for t, n in zip(T.theme.head(4), T.n_abnormal.head(4))),
            go_process_experimental="; ".join(pd.unique(gp.go_term)[:6]) if len(gp) else "",
            go_process_unknown_ND=bool(len(G)) and G[(G.aspect == "P")].evidence.eq("ND").any()))
    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene-list", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    gl = pd.read_csv(a.gene_list, sep="\t", dtype=str)
    ids = gl["Systematic ID"].dropna().unique().tolist()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    long = phenotypes(ids, Path(a.cache)); th = themes(long, ids); go = go_terms(ids, Path(a.cache))
    summ = gene_summary(ids, long, th, go)
    long.to_csv(out / "pombase_phenotypes_long.tsv", sep="\t", index=False)
    th.to_csv(out / "pombase_phenotype_themes.tsv", sep="\t", index=False)
    go.to_csv(out / "pombase_go_annotations.tsv", sep="\t", index=False)
    summ.to_csv(out / "pombase_gene_summary.tsv", sep="\t", index=False)
    print(f"{len(ids)} yeast genes: {len(long)} phenotype annotations, {summ.quiescence_G0_phenotype.sum()} genes with a "
          f"quiescence/G0-survival deletion phenotype, {len(go)} GO annotations -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
