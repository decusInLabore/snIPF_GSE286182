# discovery-cost-gate

One question per run instead of fifteen. Rules: `SKILL.md`.

    python scripts/build_run_plan.py <input_dir> --profile standard --output <run_dir>
    python scripts/build_run_plan.py <input_dir> --profile lean --yes
    python scripts/build_run_plan.py <input_dir> --explain

Profiles: `lean` (ungated modules only), `standard` (+ harvest, hypothesis board),
`full` (+ CELLxGENE, transformative potential, test design, mechanism model, sandbox).
Every answer lands in `discovery/run/cost_ledger.json` and in chapter 11 of the book.
