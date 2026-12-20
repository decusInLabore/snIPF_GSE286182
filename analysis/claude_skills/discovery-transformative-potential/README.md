# discovery-transformative-potential

Not how new a hypothesis is, but what would change if it were true - which published findings
would need reinterpreting, which other systems the mechanism predicts, which standard
assumption it contradicts. Rules: `SKILL.md`.

    python scripts/trace_consequences.py <board> --input <input_dir> --output <work_dir> \
        --hypotheses H03,H07 --max-hypotheses 2
    python scripts/trace_consequences.py <board> --input <input_dir> --abstracts-only
    python scripts/verify_quotes.py <work_dir>/sources.jsonl --strict

Every statement is tier `published` with a verbatim quote re-matched against the cached source
text in `workdir/litcache/`; an unmatched quote is dropped, never corrected, and anything that
could not be read goes to `retrieval_list.tsv` for the analyst. Produces a sourced paragraph
per hypothesis and **no score**. Gated at `very_high` (~60k tokens), top 2 hypotheses, on
explicit request only.
