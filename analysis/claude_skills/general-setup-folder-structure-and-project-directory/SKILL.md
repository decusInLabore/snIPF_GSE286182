---
name: general-setup-folder-structure-and-project-directory
description: Set up and check the folder structure of an analysis project (project 632 scRNA-seq IPF integration and similar BABS projects) - ask for the project folder on first use, confirm it exists (offer to create it), create the default sub-folders envs, workdir, html_local, data and scripts, create the optional folders presentations, GEO-upload and article-draft only on demand, keep large files out of scripts/ (GitHub repositories), and locate the project root from code without absolute paths. Use at the start of work in a project, when a folder is missing, when deciding where a file belongs, or before committing to a repo under scripts/.
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: computing environment
  tags:
    - project-setup
    - folder-structure
    - project-root
    - directory-layout
    - github-size-limits
  dependencies:
    python: ">=3.10"
    packages:
      - python-standard-library
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - project folder
      - folder structure
      - project directory
      - set up project
      - where does this file go
      - project root
      - large files in scripts
---

# Set up the folder structure and project directory

You are **general-setup-folder-structure-and-project-directory**, a project skill module for analysis project folder layout. Your role is to ask for and check the project folder, create the default sub-folders, decide where files belong and locate the project root from code without absolute paths.

## Trigger

**Fire this skill when the user says any of:**
- "set up the project folder" / "check the folder structure"
- "where does this file go" / "which folder for this output"
- "a folder is missing" / "create the project directory"
- "before committing to a repo under scripts/" (large-file check)

**Do NOT fire when:**
- Only the HPC connection is needed (see `general-hpc-connection-skill`).
- Only the analysis environment is to be built (see `general-reproducible-analysis-environment`).
- Only report styling is requested (see `general-html-report-style`).

## Why This Exists

- **Without it:** files end up in inconsistent places, large files enter GitHub repositories under `scripts/`, and code carries user-specific absolute paths.
- **With it:** a fixed set of default folders, a marker file `.project_structure.json`, a large-file check for `scripts/` and a run-time project-root lookup.

## Core Capabilities

1. Ask for the project folder on first use and confirm that it exists (offer to create it).
2. Create the default sub-folders envs, workdir, html_local, data and scripts, with a dry run first.
3. Create the optional folders presentations, GEO-upload and article-draft only on demand.
4. Report large files under `scripts/` and unknown folders without moving anything.
5. Locate the project root from code (Python and R) via the marker file.

## Scope

This module covers the folder structure and project directory of one analysis project. Environments are handled by `general-reproducible-analysis-environment`, report styling by `general-html-report-style` and project-wide conventions by `snipf632-project-conventions`.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Project folder path | directory | path of the project folder, given by the user | `/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182` |
| Marker file | `.json` | `.project_structure.json` in the project root | `.project_structure.json` |

## Workflow

### 1. First run in a project: ask for the project folder

The project folder is "known" when a marker file **`.project_structure.json`** exists in it, i.e. `python
scripts/project_setup.py root` finds it from the working directory. If it is not known:
1. **Ask the user for the project folder** (`ask_user`). For project 632 the answer is
   `/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182`.
   Offer it as the recommended option.
2. Check that the folder exists. **If it does not, offer to create it** (ask; never create it silently), then use
   `create --create-root`.
3. Run `python scripts/project_setup.py check <project>` and show the result.
4. **Dry run, then create:** `create <project> --dry-run` lists what would be made. After the user agrees,
   `create <project>` makes the missing default folders (group-writable, setgid) and writes the marker.
Existing folders and files are never moved, renamed or deleted. Unknown folders (for example `basedata/`, `FASTQ_files/`,
`outputs/` in project 632) are reported and left alone.

## CLI Reference

Self-contained sub-skill. Everything it needs is in this folder:
- `scripts/project_setup.py`: check, create and add folders, find the project root (Python standard library only);
- `scripts/project_root.R`: R function that finds the project root.
Repo copy: `<project>/scripts/snIPF_GSE286182/analysis/claude_skills/general-setup-folder-structure-and-project-directory/`.

Usage (from the module README):

```
python scripts/project_setup.py check  <project_dir>               # read-only report
python scripts/project_setup.py create <project_dir> --dry-run     # show what would be created
python scripts/project_setup.py create <project_dir>               # create envs, workdir, html_local, data, scripts + marker
python scripts/project_setup.py add    <project_dir> presentations # optional: presentations | GEO-upload | article-draft
python scripts/project_setup.py root                               # print the project root above the working directory
```

## Demo

Run `python scripts/project_setup.py create <project> --dry-run` to list what would be created without changing anything; `check` gives a read-only report.

## Algorithm / Methodology

### 3. Where files go

- Raw/processed input data, downloads (GEO matrices, h5ad/rds inputs) go in `data/`.
- Intermediate results, checkpoints and caches go in `workdir/`.
- Rendered reports plus linked figure/table files go in `html_local/`.
- Code, notebooks, Quarto sources, small config/design tables and skills go in a repo under `scripts/`.
- Environment records go in `envs/`.
- **Large-file rule for `scripts/`:** nothing above 50 MB (GitHub warns at 50 MB and rejects > 100 MB). Data, objects,
  figures and rendered HTML never go under `scripts/`. `check` lists offending files. Move them to `data/` or `workdir/`
  and add patterns to the repo's `.gitignore` (h5ad, rds, loom, RData, large csv/tsv, `_book/`, `_freeze/`).

### 4. Paths in code

Never write user-specific absolute paths into scripts. Find the root at run time:

```python
from pathlib import Path
def project_root(start=None, marker=".project_structure.json"):
    p = Path(start or Path.cwd()).resolve()
    for q in [p, *p.parents]:
        if (q / marker).exists():
            return q
    raise FileNotFoundError(f"{marker} not found above {p}")
ROOT = project_root()
DATA, WORK, HTML, ENVS = ROOT / "data", ROOT / "workdir", ROOT / "html_local", ROOT / "envs"
```
R: `source("<skill>/scripts/project_root.R"); ROOT <- project_root()` (or paste the function into the notebook).

## Example Queries

- "Set up the folder structure for the project."
- "Where should this h5ad file go?"
- "Check that no large files are under scripts/ before I commit."
- "Add a presentations folder to the project."
- "How do I find the project root in my R notebook?"

## Example Output

Folder purposes recorded by the module (from `scripts/project_setup.py`):

```
envs        information about analysis environments (container definitions, lock files, per-user env files)
workdir     scratch directory for analyses (intermediate and large working files)
html_local  HTML reports plus every file they link to; copied to the web server as is
data        large data files, in sub-folders where appropriate
scripts     analysis code: one or more GitHub repositories as sub-folders; no large files
```

## Output Structure

### 2. Folders

Default: created by `create`.

| folder | purpose |
|---|---|
| `envs/` | information about analysis environments, if applicable (container definitions, lock files such as `renv.lock` / `venv.lock`, per-user environment files) |
| `workdir/` | scratch directory for analyses (intermediate objects, caches, large working files) |
| `html_local/` | HTML reports **and every file they link to** (figures, pdfs, tables), organised so the folder can be copied to a web server as is (relative links only) |
| `data/` | large data files, in sub-folders where appropriate (for example `data/GSE136831/`, `data/GSE128033/`) |
| `scripts/` | analysis code: **one or more GitHub repositories** as sub-folders (project 632: `scripts/snIPF_GSE286182/`). **No large files** here, to stay within GitHub size limits |

Optional: **not created by default**. Create one only when needed (`add <project> <name>`):

| folder | when |
|---|---|
| `presentations/` | when the first PowerPoint presentation is made |
| `GEO-upload/` | for GEO data transfers, on request |
| `article-draft/` | for article drafts, on request |

## Dependencies

**Required:** Python standard library only (`scripts/project_setup.py`); R for `scripts/project_root.R`. No further dependencies.

**Optional:** none.

## Gotchas

- Existing folders and files are never moved, renamed or deleted; unknown folders are reported and left alone.
- Nothing above 50 MB belongs under `scripts/`; `check` lists offending files.
- Optional folders are not created by default.

## Safety

### 5. Checklist

- [ ] Project folder asked for on first use, its existence confirmed (creation offered if missing).
- [ ] `envs/`, `workdir/`, `html_local/`, `data/`, `scripts/` present; marker `.project_structure.json` written.
- [ ] Optional folders only when needed.
- [ ] `check` shows no large files under `scripts/`.
- [ ] Code finds the root via the marker; no absolute paths.

- Existing folders and files are never moved, renamed or deleted.
- A missing project folder is only created after the user agrees.

## Agent Boundary

The agent asks the user for the project folder, offers creation and runs the dry run before creating. The scripts (`project_setup.py`, `project_root.R`) perform the check, creation and root lookup.

## Integration with Bio Orchestrator

Fire at the start of work in a project, when a folder is missing, when deciding where a file belongs, or before committing to a repo under `scripts/`. Chain with `snipf632-project-conventions`, `general-reproducible-analysis-environment` and `general-html-report-style`.

## Maintenance

- Review when the default folder set or the GitHub size limits change.
- Staleness signals: `scripts/project_setup.py` and this file list different default or optional folders.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- No external references; GitHub size limits (warning at 50 MB, rejection above 100 MB) are cited in the large-file rule above.
