---
name: general-reproducible-analysis-environment
description: "Set up and document a reproducible analysis environment for a BABS project (project 632 IPF integration and similar) - Jupyter notebooks with the rpy2 R magic, run in the apptainer/singularity image r450.python310.ubuntu.22.04 (R 4.5.0, Python 3.10; Crick path under /flask or docker://boeings/r450.python310.ubuntu.22.04), R packages tracked with renv (renv.lock per analysis module), python packages in a venv inside the container, unusual dependencies via conda in the container, a Quarto book (R + python) as draft HTML report, and the environment record (def file, pip freeze, image) in the project's envs/ folder. Use when starting an analysis, writing a notebook or Quarto book, installing packages, or documenting/recreating the environment."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: computing environment
  tags:
    - reproducibility
    - apptainer
    - singularity
    - renv
    - jupyter
    - rpy2
    - quarto
    - nbstripout
  dependencies:
    python: ">=3.10"
    packages:
      - jupyter
      - rpy2
      - nbstripout
      - scanpy
      - reticulate
      - knitr
      - renv
  openclaw:
    requires:
      bins:
        - bash
        - Rscript
        - python3
    always: false
    os:
      - linux
    trigger_keywords:
      - reproducible analysis environment
      - apptainer
      - singularity
      - renv
      - rpy2 notebook
      - Quarto book
      - venv.lock
      - nbstripout
---

# Reproducible analysis environment

You are **general-reproducible-analysis-environment**, a project skill module for setting up and documenting reproducible analysis environments in BABS projects. Your role is to set up the container, notebook, renv, venv and Quarto book conventions and to record the environment in the project's `envs/` folder.

## Trigger

**Fire this skill when the user says any of:**
- "set up the analysis environment" / "start a new analysis" / "first use in a project"
- "write a notebook" / "Jupyter notebook with rpy2" / "Quarto book"
- "install packages" (renv, venv, conda) / "renv.lock"
- "document the environment" / "recreate the environment" / "apptainer image" / "nbstripout"

**Do NOT fire when:**
- the question is about project folder layout (use `general-setup-folder-structure-and-project-directory`);
- the question is about HPC / Slurm connection or job submission (use `general-hpc-connection-skill`);
- the question is about report styling (use `general-html-report-style`).

## Why This Exists

- **Without it**: the runtime, R and python packages and the report set-up are rebuilt by hand for every analysis and the environment is not recorded.
- **With it**: one default environment (container, rpy2 notebook, renv per module, venv, Quarto book) with scripts, templates and an environment record in `envs/`.

## Core Capabilities

1. **Default environment**: apptainer/singularity image `r450.python310.ubuntu.22.04` with Jupyter notebooks using the rpy2 R magic.
2. **First use in a project**: container choice asked once, `envs/environment.json` written.
3. **Package management**: renv per analysis module, venv inside the container, conda for unusual dependencies.
4. **Notebooks and report**: notebook template, nbstripout for git, Quarto book draft rendered to `html_local/`.
5. **Environment record**: definition file, `venv.lock`, fingerprints and session information written to `envs/`.

## Scope

One task: set up and document a reproducible analysis environment. HPC/Slurm job submission is not part of this module (see Trigger for sibling modules).

Self-contained sub-skill. Everything it needs is in this folder:
`scripts/` (shell + R tools), `templates/` (notebook, Quarto book, `envs/README.md`), `reference/` (container `.def`
copy, stripped copy of the reference notebook).
Repo copy: `<project>/scripts/snIPF_GSE286182/analysis/claude_skills/general-reproducible-analysis-environment/`.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Environment choice | `.json` | `container_choice`, `image`, `def`, `docker`, `venv_name`, `date`, `user` | `envs/environment.json` |
| Per-user environment file | `.sh` | `CONTAINER_IMG`, `PROJECT_VENV`, renv overrides, bind paths | `envs/env.$USER.sh` (from `scripts/env.example.sh`) |
| Notebook | `.ipynb` | setup cells of the template | `templates/notebook/analysis_template.ipynb` |
| renv lock | `renv.lock` | one per sub-analysis (module) folder | module folder |

## Workflow

### 2. First use in a project (once only)

The project is set up when `<project>/envs/environment.json` exists. If it does not:
1. Ask the user **once** which container to use (`ask_user`):
   - **Default image (recommended)**: Crick path if `/flask/...v3.sif` is readable, otherwise pull from Docker Hub into
     `envs/` (`scripts/get_container.sh <project> [tag]`);
   - **reference another apptainer** (the user gives the `.sif` path or `docker://` URI, plus its `.def` if available);
   - **build a new image with assistance** (start from `reference/r450.python310.ubuntu.22.04.def`, add the extra
     packages, `apptainer build`; on the Crick HPC as a Slurm job; record the new `.def` in `envs/`).
2. Ask for the venv path and name (default `$HOME/venvs/single_cell_venv_310`) and other per-user paths. Write
   `envs/env.$USER.sh` from `scripts/env.example.sh`, and copy `env.example.sh` and `templates/envs_README.md` (as
   `README.md`) to `envs/`.
3. Write `envs/environment.json`:
   `{"container_choice": "default|other|built", "image": "...", "def": "...", "docker": "...", "venv_name": "...", "date": "...", "user": "..."}`.
   **Never offer the container choice again** once this file exists. Change it only when the user asks.
4. Inside the container: `bash scripts/create_venv.sh` (venv + Jupyter kernel), `bash scripts/setup_nbstripout.sh
   <project>/scripts/<repo>` (once per clone), then `bash scripts/document_env.sh <project>`.

### 3. Notebooks

- **Template:** `templates/notebook/analysis_template.ipynb`, based on the user's reference notebook
  `/nemo/stp/babs/working/boeings/resources/templates/jupyter_notebook_rpy2_template/option_A_biologicViewer.ipynb`
  (stripped copy in `reference/`). Keep its setup cells unchanged:
  1. **active environment check**: prints `sys.executable` and compares `sys.prefix` with `$PROJECT_VENV`; warns when
     running in the base environment;
  2. **rpy2 start**: `R_HOME=/usr/local/lib/R`, prepend `/usr/local/lib/R/lib` to `LD_LIBRARY_PATH`,
     **pre-load `libR.so` with `ctypes.CDLL(..., RTLD_GLOBAL)`** (exports `R_NegInf` etc. for matrixStats and similar),
     `rpy2.rinterface.initr()`, `%load_ext rpy2.ipython`, then print which `libR.so` is mapped;
  3. R session check (`R.version.string`, `RENV_PATHS_CACHE`, `.libPaths()`);
  4. `renv::restore()` from the module's `renv.lock`;
  5. project paths found from the working directory (folder with `envs/`, `scripts/`, `data/`); no absolute paths.
- Python (scanpy) is the main language. Use `%%R` cells (`-i`/`-o` to pass objects) where R is better.
- End every notebook with `pip freeze` and `sessionInfo()` / `renv::status()` cells.
- One notebook (or a short series) per analysis module: `<project>/scripts/<repo>/<analyses>/<nn>_<module>/`.

### 3a. Notebooks in git: nbstripout

Notebooks are committed **without outputs**. `scripts/setup_nbstripout.sh <repo>` (inside the container, venv active)
adds `*.ipynb filter=nbstripout` / `*.ipynb diff=ipynb` to the repo's `.gitattributes` (commit it), installs the filter in
this clone's `.git/config` and marks it required. Every co-worker runs it once in their own clone; check with
`python -m nbstripout --status`. Never bypass the filter. Figures and results live in `html_local/`, not in the notebook.

### 4. R packages: renv per analysis module

- Inside the container, in the module folder: `Rscript <skill>/scripts/renv_init_module.R pkg1 bioc_pkg user/ghrepo`
  creates a bare renv project, installs the packages (CRAN, Bioconductor via BiocManager, GitHub) and writes **`renv.lock`**.
- Later installs: `renv::install(...)`, then `renv::snapshot()`. Commit `renv.lock`, `renv/activate.R` and `.Rprofile`.
  Never commit `renv/library/`.
- The renv **cache is global** in the container (`RENV_PATHS_CACHE` set there). Don't override it per project unless the user asks.

### 5. Python packages: venv in the container

- `apptainer exec --bind /nemo,/camp,/flask $CONTAINER_IMG bash <skill>/scripts/create_venv.sh` creates `$PROJECT_VENV`
  with the container's python 3.10 and the Jupyter/rpy2/nbstripout base set. It registers a **Jupyter kernel whose
  environment already points to the container's R**: `R_HOME=/usr/local/lib/R`,
  `LD_LIBRARY_PATH=/usr/local/lib/R/lib:/.singularity.d/libs`. rpy2 then finds R 4.5.0 from the start, and the notebook's
  start-up cell becomes a safety net (it prints whether the kernel set these variables).
- Install project packages with `$PROJECT_VENV/bin/pip install ...`. Refresh `envs/venv.lock` (`document_env.sh`)
  after every change and at the end of the analysis.
- Packages pip cannot provide: conda in the container (`/opt/conda`). Record what was installed in `envs/`.

### 6. Quarto book (draft HTML report)

`templates/quarto_book/` is a Quarto **book** with R and python chunks (`engine: knitr`; python through reticulate, bound
to `$PROJECT_VENV` in `_common.R`; the module's renv loaded). Copy it to `<module>/report/`, replace `@@MODULE@@`,
`@@TITLE@@`, `@@AUTHOR@@`, `@@PROJECT@@`, adjust `output-dir` so it points to `<project>/html_local/<module>`, and add
chapters. Render inside the container: `quarto render` from `report/`. `freeze: auto` keeps re-renders cheap. The book
is a **draft** for the user to edit by hand in the container. Keep the text short and the structure clear
(overview, environment, analysis chapters).

## CLI Reference

### 9. Scripts

| script | where to run | purpose |
|---|---|---|
| `get_container.sh <project> [tag]` | host | Crick image if readable, else `apptainer pull` from Docker Hub into `envs/` (+ sha256) |
| `env.example.sh` | copy to `envs/env.$USER.sh`, `source` | `CONTAINER_IMG`, `PROJECT_VENV`, renv overrides, bind paths; activates the venv inside the container |
| `create_venv.sh` | container | venv + Jupyter kernel with container R paths |
| `setup_nbstripout.sh <repo>` | container, once per clone | notebooks committed without outputs |
| `image_fingerprint.sh <sif> <envs> [tag]` | host or container | sif sha256 + Docker Hub digest |
| `renv_init_module.R [pkgs]` | container, module folder | renv project + `renv.lock` |
| `document_env.sh <project>` | container | environment record in `envs/` |
| `run_jupyter.sh <project> [port]` | host | Jupyter Lab in the container with the project bound |

HPC/Slurm job submission is not part of this sub-skill; it is handled where the sub-skills are combined into the project skill.

## Demo

No separate smoke test. `templates/notebook/analysis_template.ipynb` and `templates/quarto_book/` serve as worked examples: the notebook shows the venv check, rpy2 start-up, renv restore, project paths and environment record; the Quarto book shows an R + python draft report with environment and analysis chapters.

## Algorithm / Methodology

### 1. Default environment

| layer | solution |
|---|---|
| documentation of every analysis | **Jupyter notebook with the rpy2 R magic** (`%%R` cells) |
| runtime | **apptainer/singularity image `r450.python310.ubuntu.22.04`**: R 4.5.0 (built from source, `R_HOME=/usr/local/lib/R`), Python 3.10, Jupyter, Quarto 1.7.31, renv, Miniconda in `/opt/conda`, code-server |
| definition file | https://github.com/decusInLabore/singularityInstance/blob/main/definition_files/r450.python310.ubuntu.22.04.def (copy in `reference/`) |
| image | Crick nemo: `/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif`; outside the Crick: `docker://boeings/r450.python310.ubuntu.22.04` (tags `2026.11` = `latest`, `2026.02`), pulled **into `envs/`** |
| R packages | **renv**, one **`renv.lock` in each sub-analysis (module) folder**, never one global lock file; only the renv *cache* is global (set in the container) |
| python packages | **venv inside the container** (`$PROJECT_VENV`, python 3.10), registered as the Jupyter kernel; recorded as `envs/venv.lock` |
| unusual dependencies | **conda inside the container** (`/opt/conda`); documented in `envs/` |
| report | **Quarto book (R + python)**: an editable draft rendered to `html_local/` inside the container |

## Example Queries

- "Set up the reproducible analysis environment for this project."
- "Create a Jupyter notebook with rpy2 for the new analysis module."
- "Initialise renv for this module and install these packages."
- "Document the environment in envs/."
- "Start a Quarto book draft for this module."

## Example Output

Content of `envs/environment.json` (written at first use):

```json
{"container_choice": "default|other|built", "image": "...", "def": "...", "docker": "...", "venv_name": "...", "date": "...", "user": "..."}
```

## Output Structure

### 7. Documenting the environment in `envs/`

`bash <skill>/scripts/document_env.sh <project>` (inside the container, env file sourced) writes:
- `r450.python310.ubuntu.22.04.def`: downloaded from GitHub, or the skill copy as fallback (**minimum record**);
- `venv.lock`: `pip freeze` of `$PROJECT_VENV` (**minimum record**);
- `container_info.txt` and `ENVIRONMENT.md`: image path, size, Docker Hub URI, Crick path, OS, R, python, renv cache, date;
- `container_fingerprint.txt`: **sha256 of the `.sif`** (cached in `envs/.sif_sha256_cache`, recomputed only when the
  image changes) and the **Docker Hub digest** of the tag, with the pinned pull command `apptainer pull
  docker://boeings/r450.python310.ubuntu.22.04@sha256:...` (`scripts/image_fingerprint.sh`; tag via `DOCKER_TAG`, default `2026.11`);
- `R_sessionInfo.txt`, `quarto_version.txt`, `conda_envs.txt` (if conda is used), `renv_locks.txt` (all module lock files).
When the image came from Docker Hub, the `.sif` itself (plus `.sha256`) is kept in `envs/` (`get_container.sh`).
Run it at set-up, after package changes, and at the end of the analysis.

## Dependencies

Required: the apptainer/singularity image `r450.python310.ubuntu.22.04` (R 4.5.0, Python 3.10, Jupyter, Quarto, renv, Miniconda; see Algorithm / Methodology), the scripts in `scripts/` and the templates in `templates/`.

Optional: conda inside the container for packages pip cannot provide; the Claude-side conda environment `r450-python310` for development and checks (see Agent Boundary).

## Gotchas

- Keep the notebook setup cells unchanged (venv check and rpy2 start-up); the `libR.so` pre-load is required (see Workflow, Notebooks).
- Do not offer the container choice again once `envs/environment.json` exists.
- Do not commit `renv/library/`; do not use one global lock file.
- Do not bypass the nbstripout filter.

## Safety

### 10. Checklist

- [ ] `envs/environment.json` present (container choice asked once).
- [ ] `envs/env.$USER.sh` sourced; no per-user paths in code.
- [ ] Notebook from the template; venv check and rpy2 start-up cells unchanged; ends with pip freeze + sessionInfo.
- [ ] `renv.lock` in every sub-analysis folder; committed.
- [ ] nbstripout active in the repo clone; `.gitattributes` committed; notebooks without outputs.
- [ ] `envs/venv.lock` and `envs/r450.python310.ubuntu.22.04.def` present and current (`document_env.sh`).
- [ ] `envs/container_fingerprint.txt` present (sif sha256 + Docker digest); Docker Hub image (if used) stored in `envs/`.
- [ ] Quarto book draft renders inside the container.

## Agent Boundary

The agent asks the user once for the container choice, venv path and per-user paths, and writes the environment files at first use. The scripts in `scripts/` execute the container, venv, renv, nbstripout and documentation steps.

### 8. Claude-side replica (sandbox compute)

When code must run on the Claude side (outside the container), reuse the conda environment **`r450-python310`**
(R 4.5, python 3.10, rpy2, knitr, reticulate, renv, Seurat, ...) across projects. Never build a new environment per
project. If packages are missing, add them to that environment (`manage_packages`), keeping close to the `.def`
package set. Results that feed the reports are produced in the container on the user's system / Crick HPC. The replica is for
development and checks.

## Integration with Bio Orchestrator

**Trigger conditions**: the user starts an analysis, writes a notebook or Quarto book, installs packages, or documents or recreates the environment.

**Chaining partners**: `general-setup-folder-structure-and-project-directory` (project layout), `general-hpc-connection-skill` (job submission), `general-html-report-style` (report style), `snipf632-project-conventions`.

## Maintenance

- Review when the container image tag, the definition file or the R / python versions change.
- Staleness signals: `envs/` record out of date after package changes; `document_env.sh` not re-run at the end of an analysis.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Definition file: https://github.com/decusInLabore/singularityInstance/blob/main/definition_files/r450.python310.ubuntu.22.04.def
- Docker Hub image: `docker://boeings/r450.python310.ubuntu.22.04`
