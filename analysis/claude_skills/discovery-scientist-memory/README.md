# discovery-scientist-memory

The project-conventions mechanism pointed at the scientist and loaded across projects. Rules:
`SKILL.md`.

    python scripts/memory.py init   --memory memory/<scientist_id> --owner <scientist_id>
    python scripts/memory.py recall --memory memory/<scientist_id> --input discovery/input
    python scripts/memory.py match  --memory memory/<scientist_id> --work discovery/work

Four sections: the questions a lab keeps returning to, explanations they discarded with
**their own** stated reason (not the analysis's reason), unresolved observations carried
forward with the dataset and figure that showed them, and preferences - which readouts they
trust, what effect size they consider worth following. Behaviour is the point: `recall` says
what in the old record the new data bear on before the analysis starts; `match` asks whether an
observation parked two projects ago has just become explicable. Governance first - private to
the scientist and their BABS analyst, per-entry opt-in before anything crosses labs, the
scientist owns and can export or delete the file. Cost `low` but recurring; never gated.
