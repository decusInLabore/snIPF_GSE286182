# general-setup-folder-structure-and-project-directory

Sub-skill of the project 632 IPF integration skill: create and check the project folder structure. Rules: `SKILL.md`.

    python scripts/project_setup.py check  <project_dir>               # read-only report
    python scripts/project_setup.py create <project_dir> --dry-run     # show what would be created
    python scripts/project_setup.py create <project_dir>               # create envs, workdir, html_local, data, scripts + marker
    python scripts/project_setup.py add    <project_dir> presentations # optional: presentations | GEO-upload | article-draft
    python scripts/project_setup.py root                               # print the project root above the working directory

`scripts/project_root.R` provides `project_root()` for R. Standard library only; no dependencies.
