# discovery-biologic-category-resonance

Hypergeometric tests of this study's significant lists against every other bioLOGIC project's
CategoryView sets, BH-corrected over the whole run and scoped by the study index. Rules:
`SKILL.md`.

    python scripts/category_resonance.py --input discovery/input --output discovery/work/category_resonance
    python scripts/category_resonance.py --build-background     # once per archive refresh
    python scripts/category_resonance.py --demo --output /tmp/res

The correction that makes it usable: each category's background hit rate across all indexed
projects is computed once, and enrichment is reported relative to that rather than to the
genome. A set that lights up in every project (proliferation, interferon, stress, dissociation,
sex) is not a link - those are labelled `generic` and shown in a separate collapsed table.
Every hit links to `<site>/<project_id>/category-view/<cat_id>`. Cost very_low, never gated.
