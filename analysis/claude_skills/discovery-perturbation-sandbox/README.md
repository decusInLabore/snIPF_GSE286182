# discovery-perturbation-sandbox

Built last and cautiously: predicts the effect of removing or activating one node of the
mechanism graph, and is judged on held-out ground truth before any prediction is reported.
Rules: `SKILL.md`.

    python scripts/validate_sandbox.py --input discovery/input --graph discovery/work/mechanism
    python scripts/sandbox.py --input discovery/input --graph discovery/work/mechanism \
        --output discovery/work/sandbox --nodes STAT1,TGFB1

Ground truth, in order of preference: an intervention arm already in the design, a cached
published perturbation of the same system, a held-out contrast. Signed personalised-PageRank
propagation, scored by AUROC, Spearman rho and precision@100 against three baselines
(regulon-only, degree-matched random seed, edge-shuffled graph). If it cannot predict a
perturbation it has in hand, it writes the failure and no predictions - and that is a
successful run. Every prediction carries its validation score in the same row, tier `inferred`.
There is no flag to skip validation. Gated at `low` (~6k tokens).
