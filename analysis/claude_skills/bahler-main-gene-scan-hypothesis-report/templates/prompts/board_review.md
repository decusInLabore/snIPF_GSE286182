# Review step: independent red-team review of the hypothesis board (bounded)

Input (read only): `<workdir>/board.tsv`, `<workdir>/tier1_check_results.tsv`, `<workdir>/observations.tsv`,
`<workdir>/coexpression_summary.json`, and the chapter text of the module (statistical rules). No other sources.

Task: act as a sceptical reviewer, not an author. Report, in markdown under 700 words:
1. favoured explanations whose supporting checks are weaker than their status suggests (and why);
2. rivals that the board is missing for the top genes, each with a check from the vocabulary that would test it;
3. checks whose outcome could be an artefact of the design (sketch size, donor numbers, nominal alpha, snRNA-seq);
4. observations that deserve a verdict of 'keep' and why.
Do not add citations. Do not restate the board. Label the section 'Independent review (model-drafted, tier
speculative)' and write it to `<workdir>/board_review.md`.
