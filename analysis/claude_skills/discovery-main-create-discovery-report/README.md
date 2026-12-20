# discovery-main-create-discovery-report

The bracket: the one skill a session loads to run the discovery module end to end.
Rules and stage order: `SKILL.md`.

    bash scripts/run_discovery.sh --project <project> --profile lean
    bash scripts/run_discovery.sh --project <project> --profile standard
    bash scripts/run_discovery.sh --project <project> --resume

Twelve stages: set up, adapt, validate, plan and ask once, carry forward, look inward, look
sideways at the Crick, look outward as null models, explain, model, decide what next, record
and render. Contains no analysis of its own; every rule lives in the module that owns it.
