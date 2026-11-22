# general-hpc-connection-skill

Skill module: submit Slurm jobs to the Crick HPC from a Claude Science session (SSH to a login node, house
environment preamble, preflight job, job template, submit-and-poll helper). Rules and background: `SKILL.md`.

| file | content |
|---|---|
| `SKILL.md` | the HPC connection skill (attached text, unchanged) with a module header |
| `scripts/lib/preamble.sh` | house environment for batch jobs; fill in the PROJECT block (shipped values are a worked example) |
| `scripts/preflight.sh` | 10-minute environment/input validation job |
| `scripts/job_template.sh` | sbatch skeleton running a python or R step inside the image |
| `scripts/submit.sh` | submit over SSH and poll squeue from the sandbox |
| `reference/skill_crick_HPC_connection.md` | original attachment |

Copy `scripts/` into an analysis module as `slurm/` (keep `lib/`), fill in the PROJECT block, `chmod 750`.
