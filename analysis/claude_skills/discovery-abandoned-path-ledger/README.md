# discovery-abandoned-path-ledger

An append-only, machine-readable record of what this analysis tried and set aside. Rules:
`SKILL.md`.

    python scripts/collect_ledger.py --input discovery/input --work discovery/work --output discovery/output
    python scripts/query_ledger.py --kind contrast_null --gene COL1A1
    python scripts/query_ledger.py --kind integration_method --tissue lung --across-projects

Nine kinds, each collected from a file another module already wrote: integration methods and
clusterings that lost a sweep with the metric that decided it, parameter choices, contrasts
with null results, cell states looked for and not found, observations the analyst dismissed
with the reason, gated modules declined, graph edges removed, sandbox validations failed. Every
`contrast_null` entry carries the minimum detectable effect, which is what separates an
informative null from an underpowered one. The nf-metro map already draws rejected options as
dotted spurs; this is the queryable twin. Cost `very_low`, never gated, runs every time.
