# discovery-hypothesis-board

A standing YAML object that keeps competing explanations of the headline results alive, with
what each rival predicts and what the data cannot settle. Rules: `SKILL.md`.

    python scripts/build_board.py <input_dir> --output <work_dir> --max-results 5 --max-rivals 3
    python scripts/build_board.py <input_dir> --board <...>/hypothesis_board.yaml --revise
    python scripts/build_board.py <input_dir> --limits-only
    python scripts/weaken.py <board> --explanation H03.b --by S214 --note "re-test survived"

Rivals come from five families (mixture, technical/ambient, confounded covariate, reversed
causation, shared upstream cause); a rival that predicts nothing different is dropped. The
`cannot_settle` entries - power for the smallest group, confounding, ambient RNA, pseudobulk
heterogeneity, direction of causation - are computed in code, never written by the agent.
Append-only: explanations are marked weakened, never deleted. Gated at `high` (~18k tokens);
`--limits-only` is free and worth running always.
