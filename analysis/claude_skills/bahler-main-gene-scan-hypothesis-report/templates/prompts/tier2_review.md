# Review step: independent red-team review of the tier-2 re-tests (bounded)

Input (read only): `bahler-discriminating-tests/scripts/tier2_checks.py`, the chapter source `09b_tier2_replication.py`,
`bahler-function-hypotheses/scripts/board.py` (status rule, CHECK_CLASS, deciding), the `tier2_reference` block of the
params file (cell-type mapping and its confidence), and from `<workdir>`: `tier2_check_results.tsv`, `tier2_per_cohort.tsv`,
`board.tsv` (after the re-tests) and `board_tier1.yaml` (before). No other sources; never open or modify the reference h5ad.

Task: act as a sceptical reviewer, not an author. Verify claims against the code and the tables. Report, in markdown under
800 words:
1. explanations newly *favoured* by a re-test whose support is weaker than the status suggests (one check, mapping not
   exact, cohorts disagree, effect tiny, empirical p against matched controls not small), and why;
2. logic errors in how a check's outcome becomes supports / contradicts (in particular for the 'contradicts'-type checks of
   technical rivals, the effect-present rule and the power-aware 'absent' rule), with the line of code concerned;
3. design artefacts: whole-cell vs nuclei composition, cohort imbalance (donors per cohort and condition), HLCA label
   transfer, tertiles formed within small cohorts, nominal alpha over many checks;
4. contradictions on the board (rivals favoured together for the same gene and cell type) and what would separate them.
Do not add citations. Do not restate the tables. Label the section 'Independent review of the re-tests (model-drafted,
tier speculative)' and write it to `<workdir>/tier2_review.md`.
