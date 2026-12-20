# discovery-evidence-tier

Five tiers - measured, inferred, published, proposed, speculative - and the audit that stops
an unlabelled claim reaching the book. Rules: `SKILL.md`.

    python scripts/tier_audit.py <project>/analysis/NN_discovery/discovery/work
    python scripts/tier_audit.py <work_dir> --strict

Every module appends `discovery/work/<module>/statements.jsonl` as it computes, never
afterwards from memory.
