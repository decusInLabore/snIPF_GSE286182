# envs/ - analysis environment of this project

Written by the skill `general-reproducible-analysis-environment` (`document_env.sh` regenerates the records).

| file | content |
|---|---|
| `environment.json` | set-up choices (container source, venv name); written on first use |
| `r450.python310.ubuntu.22.04.def` | apptainer definition (R 4.5.0, Python 3.10, Ubuntu 22.04, Quarto, Jupyter, renv, conda) |
| `venv.lock` | `pip freeze` of the project venv |
| `container_info.txt`, `ENVIRONMENT.md` | image, versions, renv cache, date |
| `container_fingerprint.txt` | sif sha256 + Docker Hub digest and pinned pull command |
| `R_sessionInfo.txt`, `quarto_version.txt`, `renv_locks.txt` | R session, Quarto version, renv.lock files of all modules |
| `env.example.sh` / `env.<user>.sh` | per-user paths (container, venv, renv) - source before work |
| `*.sif` (+ `.sha256`) | container image, only when pulled from Docker Hub |

## Re-create
1. Container - Crick: `/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif`;
   elsewhere: `apptainer pull envs/r450.python310.ubuntu.22.04_<tag>.sif docker://boeings/r450.python310.ubuntu.22.04:<tag>`
   or build from the `.def`: `apptainer build r450.sif envs/r450.python310.ubuntu.22.04.def`.
2. `cp envs/env.example.sh envs/env.$USER.sh`, edit, `source` it.
3. venv (inside the container): `python3 -m venv $PROJECT_VENV && $PROJECT_VENV/bin/pip install -r envs/venv.lock`.
4. R packages per module (inside the container, module folder): `Rscript -e 'renv::restore()'`.
