#!/usr/bin/env python3
"""Literature cache (Europe PMC titles + abstracts) and verbatim-quote verification for transformative-potential
statements.

    python literature.py fetch  --genes GFOD1,TTLL7 --contexts lung,fibrosis --cache <dir> [--max 25]
    python literature.py verify --statements <yaml> --cache <dir> --out <tsv>

fetch: one Europe PMC query per gene x context ('"<GENE>" AND <context>') plus one per gene alone, abstracts cached as
JSON (one file per PMID) with a query index. verify: every statement must carry pmid + quote; the quote must occur in
the cached title + abstract after whitespace / case normalisation (plain substring match, nothing cleverer, so a
reconstructed quote fails). Statements that fail go to the retrieval list, never into the report as 'published'.
"""
from __future__ import annotations

import argparse
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd
import yaml

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def _norm(s: str) -> str:
    s = re.sub(r"<[^>]+>", " ", s or "")
    return re.sub(r"\s+", " ", s).strip().lower()


def query(q: str, cache: Path, max_records=25) -> list[str]:
    cache.mkdir(parents=True, exist_ok=True)
    idx = cache / "queries.json"
    seen = json.loads(idx.read_text()) if idx.exists() else {}
    if q in seen:
        return seen[q]
    url = API + "?" + urllib.parse.urlencode(dict(query=q, format="json", resultType="core", pageSize=max_records))
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "bahler-gene-scan/1.0 (python urllib)"}), timeout=60) as r:
                res = json.load(r)
            break
        except OSError:
            time.sleep(5 * (attempt + 1))
    else:
        return []
    pmids = []
    for rec in res.get("resultList", {}).get("result", []):
        pmid = rec.get("pmid")
        if not pmid:
            continue
        pmids.append(pmid)
        f = cache / f"PMID_{pmid}.json"
        if not f.exists():
            f.write_text(json.dumps(dict(pmid=pmid, doi=rec.get("doi", ""), title=rec.get("title", ""),
                                         journal=rec.get("journalTitle", ""), year=rec.get("pubYear", ""),
                                         abstract=rec.get("abstractText", ""), read="abstract")))
    seen[q] = pmids
    idx.write_text(json.dumps(seen, indent=1))
    time.sleep(0.3)
    return pmids


def fetch(genes, contexts, cache: Path, max_records=25) -> pd.DataFrame:
    rows = []
    for g in genes:
        for c in [None] + list(contexts):
            q = f'"{g}"' + (f" AND {c}" if c else "")
            ids = query(q, Path(cache), max_records)
            rows.append(dict(gene=g, context=c or "any", query=q, n_records=len(ids), pmids=",".join(ids)))
    return pd.DataFrame(rows)


def record(pmid: str, cache: Path) -> dict | None:
    f = Path(cache) / f"PMID_{str(pmid).replace('PMID:', '')}.json"
    return json.loads(f.read_text()) if f.exists() else None


def verify(statements: list[dict], cache: Path) -> pd.DataFrame:
    """statements: [{id, gene, consequence_class, text, pmid, quote}]. Adds verified (bool) and reason."""
    out = []
    for s in statements:
        rec = record(s.get("pmid", ""), cache)
        if rec is None:
            ok, why = False, "PMID not in the cache (retrieval list)"
        elif not s.get("quote"):
            ok, why = False, "no quote"
        else:
            ok = _norm(s["quote"]) in _norm(rec["title"] + " " + rec["abstract"])
            why = "quote found in cached title/abstract" if ok else "quote NOT found verbatim (rejected)"
        out.append(dict(**{k: s.get(k, "") for k in ("id", "gene", "consequence_class", "text", "pmid", "quote")},
                        doi=(rec or {}).get("doi", ""), year=(rec or {}).get("year", ""), read=(rec or {}).get("read", "not_accessed"),
                        verified=ok, reason=why))
    return pd.DataFrame(out)


def digest(genes, cache: Path, per_gene: int = 8, aliases: dict | None = None) -> dict:
    """Compact reading list for a drafting step: per gene, at most per_gene cached records whose title or abstract
    names the gene (or an alias) as a whole word, ranked by the number of context queries that returned them, then
    gene in title, then year. Records that merely matched the query text elsewhere are dropped (symbol noise)."""
    cache = Path(cache)
    idx = json.loads((cache / "queries.json").read_text()) if (cache / "queries.json").exists() else {}
    out = {}
    for g in genes:
        names = [g] + list((aliases or {}).get(g, []))
        rx = re.compile(r"\b(" + "|".join(map(re.escape, names)) + r")\b")
        hits = {}
        for q, pmids in idx.items():
            if re.search(r'"' + re.escape(g) + r'"', q):
                for p in pmids:
                    hits.setdefault(str(p), set()).add(q)
        recs = []
        for p, qs in hits.items():
            r = record(p, cache)
            if not r or not rx.search(f"{r.get('title', '')} {r.get('abstract', '')}"):
                continue
            recs.append((len(qs), bool(rx.search(r.get("title", ""))), str(r.get("year", "")), r))
        recs.sort(key=lambda t: (t[0], t[1], t[2]), reverse=True)
        out[g] = [dict(pmid=r["pmid"], year=r.get("year", ""), title=r.get("title", ""), abstract=r.get("abstract", ""))
                  for *_, r in recs[:per_gene]]
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch"); f.add_argument("--genes", required=True); f.add_argument("--contexts", default="")
    f.add_argument("--cache", required=True); f.add_argument("--max", type=int, default=25); f.add_argument("--out")
    v = sub.add_parser("verify"); v.add_argument("--statements", required=True); v.add_argument("--cache", required=True)
    v.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.cmd == "fetch":
        df = fetch(a.genes.split(","), [c for c in a.contexts.split(",") if c], Path(a.cache), a.max)
        if a.out:
            df.to_csv(a.out, sep="\t", index=False)
        print(f"{len(df)} queries, {df.n_records.sum()} records (with repeats) cached in {a.cache}")
    else:
        st = yaml.safe_load(Path(a.statements).read_text()) or []
        df = verify(st, Path(a.cache)); df.to_csv(a.out, sep="\t", index=False)
        print(f"{len(df)} statements, {int(df.verified.sum())} verified, {int((~df.verified).sum())} rejected -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
