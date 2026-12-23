"""08_discovery, chapter 15 input: download the public DepMap data used for mechanistic follow-up (2026-12-22).

Sources (all public, deposited by their authors; the DepMap portal itself blocks scripted downloads):
  DepMap 24Q4 Public       figshare article 27993248 (Model, CRISPRGeneEffect, expression TPM)
  PRISM Repurposing 24Q2   figshare article 25917643 (collapsed LFC, treatment + cell-line metadata)
  CCLE metabolomics        Li et al. 2019 Nat Med (doi:10.1038/s41591-019-0404-8), Supplementary Table 1

Writes to <project>/data/reference_depmap_24Q4 (outside the git repo) plus manifest.tsv (url, bytes, md5, date).
Files that already exist with the recorded md5 are not downloaded again.
"""
import hashlib, os, subprocess, time
from pathlib import Path
import pandas as pd

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
OUT = PROJ / "data/reference_depmap_24Q4"; OUT.mkdir(parents=True, exist_ok=True)
FILES = {
    "Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "CRISPRGeneEffect.csv": "https://ndownloader.figshare.com/files/51064667",
    "OmicsExpressionProteinCodingGenesTPMLogp1.csv": "https://ndownloader.figshare.com/files/51065489",
    "Repurposing_Public_24Q2_LFC_COLLAPSED.csv": "https://ndownloader.figshare.com/files/46631056",
    "Repurposing_Public_24Q2_Treatment_Meta_Data.csv": "https://ndownloader.figshare.com/files/46631146",
    "Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv": "https://ndownloader.figshare.com/files/46630978",
    "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv": "https://ndownloader.figshare.com/files/46630981",
    "CCLE_metabolomics_Li2019_SuppTable1.xlsx":
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-019-0404-8/MediaObjects/41591_2019_404_MOESM2_ESM.xlsx",
}


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


man_p = OUT / "manifest.tsv"
man = pd.read_csv(man_p, sep="\t") if man_p.exists() else pd.DataFrame(columns=["file", "url", "bytes", "md5", "downloaded"])
rows = []
for name, url in FILES.items():
    p = OUT / name
    old = man[man.file == name]
    if p.exists() and len(old) and md5(p) == old.md5.iloc[0]:
        rows.append(old.iloc[0].to_dict()); print("kept", name); continue
    tmp = p.with_suffix(p.suffix + ".part")
    subprocess.run(["curl", "-sSL", "--retry", "5", "--retry-delay", "10", "-o", str(tmp), url], check=True)
    os.replace(tmp, p)
    rows.append(dict(file=name, url=url, bytes=p.stat().st_size, md5=md5(p), downloaded=time.strftime("%Y-%m-%d")))
    print("downloaded", name, p.stat().st_size)
pd.DataFrame(rows).to_csv(man_p, sep="\t", index=False)

# convert the metabolomics sheet to csv once (openpyxl is slow); keep the xlsx as the source of record
x = OUT / "CCLE_metabolomics_Li2019_SuppTable1.xlsx"
for sheet, fn in (("1-clean data", "CCLE_metabolomics_clean.csv"), ("1-cell line annotations", "CCLE_metabolomics_lines.csv")):
    pd.read_excel(x, sheet_name=sheet).to_csv(OUT / fn, index=False)
print(pd.read_csv(man_p, sep="\t").to_string())
