# discovery-observation-harvest

Five code-side sweeps for results outside the study's question, ranked and capped at 20 rows
before any model reads them. Rules: `SKILL.md`.

    python scripts/harvest.py <project>/analysis/NN_discovery/discovery/input \
        --output <...>/discovery/work/observation-harvest --max-rows 20
    python scripts/harvest.py <input_dir> --sweeps A,B,E
    python scripts/harvest.py <input_dir> --explain

Sweeps: A unexplained latent components, B reproducible fold changes in no gene set,
C method disagreements, D composition against transcriptome (single-cell, needs
`composition.tsv`, skipped gracefully without it), E subject heterogeneity above the condition
effect. Output `unexplained_observations.tsv` carries an empty `verdict` column - keep,
explain or dismiss is the analyst's call, and dismissed rows go to the abandoned-path ledger.
Gated at `medium_low` (~12k tokens).
