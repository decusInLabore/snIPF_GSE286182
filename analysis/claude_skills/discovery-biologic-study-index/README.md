# discovery-biologic-study-index

One ontology-typed row per bioLOGIC project and per contrast - lab, species, assay, UBERON
tissue, MONDO disease, EFO trait, perturbation, sample and significant-gene counts. Rules:
`SKILL.md`.

    python scripts/build_study_index.py --backfill --output discovery/work/study_index
    python scripts/build_study_index.py --project RN19010 --write-db   # publication hook
    python scripts/build_study_index.py --demo --output /tmp/idx       # offline

Without it, every cross-project query returns noise: nothing in the bioLOGIC schema
distinguishes a lung project from a liver one. Terms that OLS4 cannot resolve exactly are
written `UNRESOLVED: <text>` and raised with the analyst once, at the end of the run.
Read-only on the operational tables; cost very_low, never gated.
