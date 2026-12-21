# Drafting step 2: transformative potential (bounded, verified)

Input (read only): `<workdir>/board.tsv` (explanations with status after the checks) and
`<workdir>/literature_digest.json` (per board gene, at most 8 cached Europe PMC records - pmid, year, title, abstract -
that name the gene as a whole word; written by chapter 10 from the cache with `literature.digest`).
Use only these abstracts; never cite from memory. A record that names the gene in passing (e.g. in a list of
differentially expressed genes) supports at most an `other_systems` statement.

Task: for the favoured and alive explanations of the top genes, state what would change in biology if the explanation
were true, in one of three classes:
- `reinterpret`: a published finding would read differently (quote states the finding),
- `other_systems`: the same behaviour is predicted elsewhere (quote shows the same molecular players there),
- `contradicts`: a standard assumption would fail (quote states the assumption as established).

Each statement: `id` (TP001...), `gene`, `explanation` (board id), `consequence_class`, `text` (one or two sentences),
`pmid`, `quote` (copied character for character from that PMID's title or abstract, 8-40 words), `drafted_by`.
At most 3 statements per gene; zero is an acceptable answer. No novelty claims, no scores.
Output: a YAML list written to `<workdir>/transformative_statements.yaml`. Statements whose quote is not found
verbatim are rejected by `literature.py verify` and recorded in the ledger.
