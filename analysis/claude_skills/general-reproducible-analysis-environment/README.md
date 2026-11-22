# general-reproducible-analysis-environment

Sub-skill of the project 632 IPF integration skill: Jupyter + rpy2 notebooks in the apptainer
`r450.python310.ubuntu.22.04` (R 4.5.0 / Python 3.10), renv per module, venv in the container, Quarto book draft, and
the environment record in `envs/`. Rules: `SKILL.md`.

| folder | content |
|---|---|
| `scripts/` | `get_container.sh`, `image_fingerprint.sh`, `env.example.sh`, `create_venv.sh`, `setup_nbstripout.sh`, `renv_init_module.R`, `document_env.sh`, `run_jupyter.sh` |
| `templates/notebook/` | `analysis_template.ipynb` (venv check, rpy2 start-up, renv, paths, environment record) |
| `templates/quarto_book/` | Quarto book (R + python via reticulate): `_quarto.yml`, `_common.R`, `index.qmd`, `01_environment.qmd`, `02_analysis.qmd` |
| `templates/envs_README.md` | README for the project's `envs/` folder |
| `reference/` | container `.def` copy; stripped copy of the reference notebook `option_A_biologicViewer.ipynb` |
