"""abbreviate.py - shorten process-step labels for metro-map stations (skill general-nf-metro-dokumentation-skill).
abbreviate("Highly variable gene selection") -> "HVG selection"; labels <= max_len are returned unchanged.
"""
import re

MAX_LEN = 16          # station labels longer than this are abbreviated
# whole-phrase replacements first, then single words (case-insensitive, word boundaries)
PHRASES = [
    ("count matri(x|ces)", "counts"), ("harmoni[sz]e sample metadata", "Sample metadata"),
    ("reference label transfer", "Label transfer"), ("label transfer", "Label transfer"),
    ("ambient rna removal", "Ambient RNA"), ("leiden clustering", "Leiden"), ("louvain clustering", "Louvain"),
    ("cut-?off filtering", "Cut-offs"), ("mad filtering", "MAD filter"), ("integration benchmark", "Integr. bench."),
    ("highly variable genes?", "HVG"), ("differential gene expression", "DGE"), ("differential expression", "DE"),
    ("differential abundance", "DA"), ("cell[- ]type annotation", "Cell-type annot."), ("quality control", "QC"),
    ("principal component analysis", "PCA"), ("principal components?", "PCs"), ("gene set enrichment", "GSEA"),
    ("over[- ]representation analysis", "ORA"), ("cell[- ]cell communication", "CCC"), ("single[- ]nuclei", "sn"),
    ("single[- ]cell", "sc"), ("doublet detection", "Doublets"), ("ambient rna", "Ambient RNA"),
    ("batch correction", "Batch corr."), ("dimensionality reduction", "Dim. red."), ("nearest neighbou?rs?", "kNN"),
    ("pseudo[- ]?bulk", "Pseudobulk"), ("trajectory inference", "Trajectory"), ("gene expression", "expr."),
]
WORDS = {
    "normalisation": "norm.", "normalization": "norm.", "integration": "integr.", "annotation": "annot.",
    "selection": "sel.", "clustering": "clust.", "benchmark": "bench.", "benchmarking": "bench.",
    "preprocessing": "preproc.", "processing": "proc.", "filtering": "filter", "regression": "regr.",
    "correction": "corr.", "comparison": "comp.", "reference": "ref.", "analysis": "anal.", "analyses": "anal.",
    "proportions": "prop.", "proportion": "prop.", "estimation": "est.", "calculation": "calc.",
    "visualisation": "vis.", "visualization": "vis.", "resolution": "res.", "parameters": "param.",
    "parameter": "param.", "subclustering": "subclust.", "enrichment": "enrich.", "transfer": "transf.",
    "harmonise": "harmon.", "harmonize": "harmon.", "removal": "rm.", "detection": "det.",
    "and": "+", "with": "w/", "versus": "vs", "samples": "smpl.", "sample": "smpl.",
}

def _cap(s, like):
    """keep the capital first letter of the original label"""
    return s[:1].upper() + s[1:] if like[:1].isupper() and s[:1].islower() else s

def abbreviate(label, max_len=MAX_LEN):
    if label is None or len(label) <= max_len:
        return label
    return _cap(_abbreviate(label, max_len), label)

def _abbreviate(label, max_len):
    s = label
    for pat, rep in PHRASES:
        s = re.sub(rf"\b{pat}\b", rep, s, flags=re.I)
        if len(s) <= max_len:
            return s.strip()
    for w, rep in WORDS.items():
        s = re.sub(rf"\b{w}\b", rep, s, flags=re.I)
        if len(s) <= max_len:
            return s.strip()
    s = re.sub(r"\s+", " ", s).strip()
    if len(s) <= max_len:
        return s
    return s[: max_len - 1].rstrip(" .+") + "."          # last resort: truncate with a dot

def abbreviate_spec(spec, max_len=MAX_LEN):
    """Abbreviate every station label of a process-map spec module/dict in place.
    Returns [(station, full label, shown label)] for the labels that were shortened."""
    changed = []
    def fix(pairs):
        out = []
        for item in pairs:
            sid, lab = item[0], item[1]
            short = abbreviate(lab, max_len)
            if short != lab:
                changed.append((sid, lab, short))
            out.append((sid, short, *item[2:]))
        return out
    regions = spec["REGIONS"] if isinstance(spec, dict) else spec.REGIONS
    for r in regions:
        r["main"] = fix(r.get("main", []))
        if r.get("extra"):
            r["extra"] = fix(r["extra"])
        if r.get("spurs"):
            r["spurs"] = {k: fix(v) for k, v in r["spurs"].items()}
    return changed
