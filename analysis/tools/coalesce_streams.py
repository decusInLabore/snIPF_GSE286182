#!/usr/bin/env python3
"""coalesce_streams.py - merge consecutive stream outputs (same stdout/stderr) of every code cell into one output.
rpy2 %%R cells emit every printed R fragment as its own stream output, and progress bars (tqdm/numpyro, e.g. scCODA:
25,000 updates) are stored as one line per update with carriage returns. Quarto/pandoc then runs for hours on such a page.
Fix: merge consecutive stream outputs and apply terminal carriage-return semantics (keep the text after the last '\r' of
each line, i.e. the final state of a progress bar).
Usage: python tools/coalesce_streams.py <notebook.ipynb> [...]   (run after execution; see slurm/run_notebooks.sh)"""
import json, sys
for p in sys.argv[1:]:
    nb = json.load(open(p)); before = after = 0
    for c in nb["cells"]:
        if c.get("cell_type") != "code": continue
        out = []
        for o in c.get("outputs") or []:
            if o.get("output_type") == "stream":
                before += 1
                t = "".join(o["text"]) if isinstance(o["text"], list) else o["text"]
                if out and out[-1].get("output_type") == "stream" and out[-1]["name"] == o["name"]:
                    out[-1]["text"] += t; continue
                o = dict(o, text=t)
            out.append(o)
        for o in out:
            if o.get("output_type") == "stream":
                after += 1
                lines = [seg.rsplit("\r", 1)[-1] for seg in o["text"].split("\n")]      # carriage return = overwrite
                txt = "\n".join(lines)
                o["text"] = [l + "\n" for l in txt.split("\n")[:-1]] + ([txt.split("\n")[-1]] if txt.split("\n")[-1] else [])
        c["outputs"] = out
    json.dump(nb, open(p, "w"), indent=1, ensure_ascii=False); open(p, "a").write("\n")
    print(f"{p.split('/')[-1]}: stream outputs {before} -> {after}")
