---
name: general-hpc-connection-skill
description: Submit Slurm jobs to the Crick NEMO/CAMP HPC from a Claude Science session (skill module for the project 632 IPF integration project skill; content of the crick-hpc-connection skill). Covers the prerequisites (SSH key at ~/.ssh/id_rsa, cluster username, login node, consent), why submission goes over SSH from inside the apptainer sandbox, house rules for login nodes and home space, the ncpu/nhmem/GPU partition table, the u_babs account, the house environment preamble (Singularity module, python venv, renv/R_LIBS paths, cache redirects, thread pinning) and the failure modes that cost the most time (R library platform subdirectory, /camp-vs-/nemo container working directory, $SLURM_SUBMIT_DIR anchoring, 256-core thread pools). Use when a job is too big for the sandbox (long compute, many cores, large memory) or when the submission recipe is needed.
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: computing environment
  tags:
    - hpc
    - slurm
    - sbatch
    - singularity
    - ssh
    - crick-nemo
  dependencies:
    packages:
      - ssh
      - slurm
      - singularity
  openclaw:
    requires:
      bins:
        - bash
        - ssh
    always: false
    os:
      - linux
    trigger_keywords:
      - submit Slurm job
      - Crick HPC
      - NEMO
      - sbatch
      - ncpu nhmem partition
      - run on the cluster
      - job too big for the sandbox
---

# HPC connection module: submitting Slurm jobs to the Crick HPC

You are **general-hpc-connection-skill**, a project skill module for computing-environment work on the Crick NEMO/CAMP HPC. Your role is to submit Slurm jobs from a Claude Science session over SSH to a login node, using the house environment preamble, a preflight job, a job template and a submit-and-poll helper.

## Trigger

**Fire this skill when the user says any of:**
- "submit a Slurm job" / "run this on the cluster" / "Crick HPC" / "NEMO"
- the job is too big for the sandbox (long compute, many cores, large memory)
- the submission recipe, partition table or house environment preamble is needed

**Do NOT fire when:**
- the work fits in the sandbox and needs no scheduler;
- the question is about the analysis itself rather than how to submit it (use the relevant analysis module in `analysis/claude_skills`).

## Why This Exists

- **Without it**: the Claude Science sandbox has no Slurm client, and jobs lose hours to the failure modes listed under Gotchas (wrong R library layout, lost working directory, unresolved helper path, oversized thread pools).
- **With it**: one documented SSH route, a sourceable house environment preamble, a preflight job, a job template and a submit-and-poll helper.

## Core Capabilities

1. **Prerequisites and consent**: establish SSH key, cluster username, login node and agreement before connecting.
2. **Submission over SSH**: `sbatch` and `squeue` run on the login node, polling runs from the sandbox.
3. **House environment**: Singularity module, python venv, renv/R_LIBS paths, cache redirects and thread pinning in `scripts/lib/preamble.sh`.
4. **Preflight and job template**: environment and input validation job, and an `sbatch` skeleton for a Python or R step inside the image.

## Scope

One task: submit and monitor Slurm jobs on the Crick NEMO/CAMP HPC from a Claude Science session. The analysis scripts that the jobs run belong to the analysis modules (see `analysis/claude_skills`).

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Shell script | `.sh` | `PROJECT` block in `lib/preamble.sh` (`MOD`, `IMG`, `VENV`, `RLIB_ROOT`, `SCRATCH`) | `scripts/lib/preamble.sh` |
| Slurm job script | `.sh` | `STEP` (`py` or `R`), `SCRIPT` (path relative to the module) | `scripts/job_template.sh` |

## Workflow

### Prerequisites — establish these before the first connection

1. **SSH key access to the cluster.** Submission depends on it: the private key
   is expected at **`~/.ssh/id_rsa`** and its public half must already be
   authorised on the cluster (`~/.ssh/authorized_keys`). Home is the same shared
   filesystem the cluster mounts, so a key that works from a login shell works
   from the sandbox. If the key carries a passphrase, this route will not work
   unattended — register the host in the Compute panel instead
   (Customize -> Compute -> add an SSH target).
2. **Ask the user for their cluster username.** Do not infer it from paths, the
   project directory, or a name seen elsewhere in the conversation — those
   belong to whoever set the project up, not necessarily to the person you are
   working with. `id -un` inside the sandbox is a reasonable default to *offer*,
   not to assume silently.
3. **State which login node you intend to use, and get agreement.** Name it
   explicitly (`login007.nemo.thecrick.org` has been verified to work) before
   connecting, so the user can redirect you to the node their site expects.
4. **Ask before using the key.** It acts as the user on the cluster. One
   sentence of consent, then proceed.

A single opening message covers 2-4: *"I'll connect as `<username>` to
`login007.nemo.thecrick.org` using `~/.ssh/id_rsa`, running only `sbatch` and
`squeue` there — confirm the username and node."*

### Workflow

1. **Preflight first.** Submit `scripts/preflight.sh` (10 minutes, 2 cores). It
   prints the resolved `.libPaths()`, the versions of the packages the analysis
   needs, the python stack inside the image, and whether the inputs exist — then
   aborts if anything is missing. Ten seconds of failure beats discovering a
   missing package three hours into a job.
2. **Submit the real job** from `scripts/job_template.sh`, overriding resources
   and parameters at submit time rather than editing the script:
   `sbatch --export=ALL,STEP=py,SCRIPT=py/05_x.py --cpus-per-task=32 --mem=128G job.sh`
3. **Poll from the sandbox** with `scripts/submit.sh`, which submits and then
   watches `squeue` over SSH at a low frequency.
4. **Read logs and outputs directly** — they are on the shared filesystem under
   the module's `slurm/logs/` and `results/`.

## CLI Reference

### Scripts

- `scripts/lib/preamble.sh` — sourceable house environment (module, venv, renv
  paths, `R_LIBS` pin, cache redirects, thread pinning, the `$SING` invocation).
  Everything else sources this.
- `scripts/preflight.sh` — environment and input validation job.
- `scripts/job_template.sh` — `sbatch` skeleton running a Python or R step
  inside the image.
- `scripts/submit.sh` — submit-and-poll helper for use from a Claude Science
  sandbox.

Copy the scripts into the analysis module (e.g. `<module>/slurm/`) so they are
version-controlled next to the code they run, then fill in the **PROJECT block**
at the top of `lib/preamble.sh`: `MOD` (the module), `IMG` (the container),
`VENV` (the python venv), `RLIB_ROOT` (the R library root) and `SCRATCH` (where
caches go). The values shipped in the file are a worked example from one BABS
project — they show the shape each value takes and are not defaults to inherit.
`submit.sh` takes the username and login node from `USERNAME` and `LOGIN`; set
them from what the user told you.

### Appendix: scripts

Copy these into the analysis module as `slurm/` (keeping `lib/` as a
subfolder), fill in the PROJECT block in `lib/preamble.sh`, and `chmod 750`
them.

#### `slurm/lib/preamble.sh`

```bash
#!/usr/bin/env bash
# Crick NEMO house environment for batch jobs. Source this from every job
# script: . "$(dirname "$0")/lib/preamble.sh"
#
# Project-specific values are the four variables under "PROJECT" below.

# ---- Singularity is a module on the login/compute nodes ---------------------
ml Singularity/3.6.4

# ---- PROJECT ---------------------------------------------------------------
# FILL THESE IN for the current project (or export them before sourcing this
# file). The preamble stops with an error if any of them is unset.
MOD=${MOD:?set MOD to the analysis module directory of the current project}
IMG=${IMG:?set IMG to the container image (.sif) used by the current project}
VENV=${VENV:?set VENV to the python venv activated before entering the container}
RLIB_ROOT=${RLIB_ROOT:?set RLIB_ROOT to the R library root (holds library/, cache/, renv/)}
SCRATCH=${SCRATCH:?set SCRATCH to the shared reference-data directory}

# ---- python venv (house practice: activate before entering the container) ---
# shellcheck disable=SC1091
source "$VENV/bin/activate"

# ---- R / renv paths --------------------------------------------------------
export R_LIBS_USER="$RLIB_ROOT/library/"
export RENV_PATHS_LIBRARY="$RLIB_ROOT/library"
export RENV_PATHS_CACHE="$RLIB_ROOT/cache"
export RENV_PATHS_ROOT="$RLIB_ROOT/renv"

# GOTCHA 1: R_LIBS_USER above points at the library ROOT, which holds an older
# layout (e.g. Seurat 5.3.0, no CellChat). Inside the analysis container renv
# expands to the platform subdirectory; a batch job does not get that, so pin it
# or cluster jobs silently use different package versions than the session.
export R_LIBS="$RLIB_ROOT/library/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu"

# ---- keep caches off the small home directory ------------------------------
export PYTHONPYCACHEPREFIX="$RLIB_ROOT/pycache"
export SINGULARITY_CACHEDIR="$SCRATCH/.singularity_cache"
export APPTAINER_CACHEDIR="$SINGULARITY_CACHEDIR"
export MPLCONFIGDIR="$SCRATCH/.mplconfig"
export NUMBA_CACHE_DIR="$SCRATCH/.numba_cache"
export TMPDIR="${TMPDIR:-$SCRATCH/.tmp}"
mkdir -p "$SINGULARITY_CACHEDIR" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$TMPDIR" "$PYTHONPYCACHEPREFIX"

# ---- thread pinning --------------------------------------------------------
# Nodes have 256 cores; numpy/OpenBLAS/tensorly size their pools from that
# rather than from the allocation and will thrash a shared node otherwise.
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

# ---- container invocation --------------------------------------------------
# GOTCHA 2: the filesystem is visible as BOTH /nemo and /camp (HOME=/camp/home/
# <user>). Binding only /nemo makes singularity fall back to $HOME as the
# working directory, and relative paths fail with
#   can't open file '/camp/home/<user>/py/script.py'
# Bind both, pin --pwd, and use absolute paths inside the container.
SING="singularity exec --bind /nemo:/nemo --bind /camp:/camp --pwd $MOD $IMG"
export SING MOD IMG VENV

cd "$MOD"
```

#### `slurm/preflight.sh`

```bash
#!/usr/bin/env bash
#SBATCH --job-name=preflight
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=00:10:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
#
# Validate the environment INSIDE the container before committing hours to a
# real job. Edit PY_PKGS / R_PKGS / INPUTS for the analysis at hand.
set -euo pipefail
# Slurm stages this script into /tmp/slurmd/job<id>/, so "$(dirname $0)" is NOT
# the module directory. $SLURM_SUBMIT_DIR is the directory sbatch was run from.
. "${SLURM_SUBMIT_DIR:-$(dirname "$0")}/slurm/lib/preamble.sh"

PY_PKGS=${PY_PKGS:-"numpy pandas scipy"}
R_PKGS=${R_PKGS:-"Seurat ComplexHeatmap edgeR"}
INPUTS=${INPUTS:-""}

echo "== node =="; hostname; nproc; free -g | head -2
echo "== container =="; echo "$IMG"

echo "== python stack inside the image =="
$SING "$VENV/bin/python" - <<EOF
import importlib
for m in "${PY_PKGS}".split():
    try:
        mod = importlib.import_module(m)
        print(f"{m:<16}", getattr(mod, "__version__", "(no __version__)"))
    except Exception as e:
        print(f"{m:<16} MISSING -> {type(e).__name__}"); raise SystemExit(1)
EOF

echo "== R stack inside the image (resolved libPaths) =="
$SING Rscript -e "
cat('R', as.character(getRversion()), '\n'); print(.libPaths())
pk <- strsplit('${R_PKGS}', ' ')[[1]]
missing <- character(0)
for (p in pk) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) NA_character_)
  cat(sprintf('%-18s %s\n', p, ifelse(is.na(v), 'MISSING', v)))
  if (is.na(v)) missing <- c(missing, p)
}
if (length(missing)) { cat('MISSING:', paste(missing, collapse=', '), '\n'); quit(status = 1) }
"

if [ -n "$INPUTS" ]; then
  echo "== inputs =="
  for f in $INPUTS; do
    [ -e "$f" ] && ls -la "$f" || { echo "MISSING INPUT: $f"; exit 1; }
  done
fi
echo "PREFLIGHT OK"
```

#### `slurm/job_template.sh`

```bash
#!/usr/bin/env bash
#SBATCH --job-name=analysis
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
#
# Run one analysis step inside the project container. Override resources and
# parameters at submit time instead of editing this file:
#
#   sbatch --export=ALL,STEP=py,SCRIPT=py/05_tensor.py \
#          --cpus-per-task=32 --mem=128G --time=08:00:00 \
#          --job-name=tensor_robust slurm/job_template.sh
#
#   sbatch --export=ALL,STEP=R,SCRIPT=R/08_nichenet.R \
#          --cpus-per-task=4 --mem=32G slurm/job_template.sh
#
# Any extra variables passed through --export=ALL,... reach the script as
# environment variables (use them for parameters, not for editing the file).
set -euo pipefail
# Slurm stages this script into /tmp/slurmd/job<id>/, so "$(dirname $0)" is NOT
# the module directory. $SLURM_SUBMIT_DIR is the directory sbatch was run from.
. "${SLURM_SUBMIT_DIR:-$(dirname "$0")}/slurm/lib/preamble.sh"

STEP=${STEP:?set STEP=py or STEP=R}
SCRIPT=${SCRIPT:?set SCRIPT=<path relative to the module>}
export WS=${WS:-$MOD/results}
mkdir -p "$WS" slurm/logs

echo "== node =="; hostname
echo "cpus=${SLURM_CPUS_PER_TASK:-?} mem=${SLURM_MEM_PER_NODE:-?} step=$STEP script=$SCRIPT"
start=$SECONDS

case "$STEP" in
  py) $SING "$VENV/bin/python" -u "$MOD/$SCRIPT" ;;
  R)  $SING Rscript "$MOD/$SCRIPT" ;;
  *)  echo "STEP must be 'py' or 'R'"; exit 2 ;;
esac

echo "== done in $(( (SECONDS - start) / 60 )) min; outputs newer than the job start =="
find "$WS" -newermt "-$(( SECONDS - start + 5 )) seconds" -type f -printf '%10s  %p\n' | head -20
```

#### `slurm/submit.sh`

```bash
#!/usr/bin/env bash
# Submit a Slurm job to the Crick HPC from a Claude Science sandbox and poll it.
#
# The sandbox has no Slurm client (it is an apptainer container), so submission
# goes over SSH to a login node. The login node is used ONLY for sbatch/squeue;
# polling runs here.
#
# Usage:
#   scripts/submit.sh <module-dir> <job-script> [sbatch args ...]
#
# Example:
#   scripts/submit.sh "$MOD" slurm/job_template.sh \
#       --export=ALL,STEP=py,SCRIPT=py/05_tensor.py --cpus-per-task=32 --mem=128G
set -euo pipefail

# LOGIN and USERNAME must be set from what the user told you - ask, do not
# guess. login007.nemo.thecrick.org is verified to work; id -un is a default to
# OFFER, not to assume. KEY must be an unencrypted key the cluster accepts.
LOGIN=${LOGIN:-login007.nemo.thecrick.org}
USERNAME=${USERNAME:-$(id -un)}
KEY=${KEY:-$HOME/.ssh/id_rsa}
[ -r "$KEY" ] || { echo "no readable SSH key at $KEY - see SKILL.md prerequisites"; exit 2; }
POLL=${POLL:-30}

MODDIR=${1:?module directory}; shift
JOBSCRIPT=${1:?job script, relative to the module directory}; shift

SSH="ssh -i $KEY -o BatchMode=yes -o ConnectTimeout=15 $USERNAME@$LOGIN"

jid=$($SSH "cd '$MODDIR' && sbatch --parsable $* '$JOBSCRIPT'")
echo "submitted job $jid"

while :; do
  state=$($SSH "squeue -h -j $jid -o '%T %M %L'" || true)
  [ -z "$state" ] && break
  echo "$(date +%H:%M:%S)  $state"
  sleep "$POLL"
done

echo "== accounting =="
$SSH "sacct -j $jid --format=JobID,JobName%24,State,Elapsed,MaxRSS,AllocCPUS -P" || true
echo "== logs =="
ls -t "$MODDIR"/slurm/logs/*."$jid".* 2>/dev/null | head -2
tail -20 "$MODDIR"/slurm/logs/*."$jid".out 2>/dev/null || true
```

## Demo

The module ships `scripts/preflight.sh` (10 minutes, 2 cores), which prints the resolved `.libPaths()`, the package versions, the python stack inside the image and whether the inputs exist, and aborts if anything is missing. It serves as the smoke test for a new project set-up.

## Algorithm / Methodology

### Why SSH, not sbatch

A Claude Science session runs **inside an apptainer/singularity container**.
That container has no Slurm client: `sbatch`, `srun`, `squeue` and `sinfo` are
absent, there is no `/etc/slurm/slurm.conf` and no munge socket, so the
scheduler cannot be reached directly no matter how the job is specified.

What the container *does* have is `ssh`, `scp`, `ssh-keygen`, the user's
`~/.ssh` (home is the same shared filesystem the cluster mounts) and DNS
resolution for `nemo.thecrick.org` / `camp.thecrick.org`. So submission is:

```
sandbox  --ssh-->  login007.nemo.thecrick.org  --sbatch-->  compute node
```

Confirm the route once per project before relying on it:

```bash
USERNAME=<ask the user>            # do not guess
LOGIN=login007.nemo.thecrick.org   # state which node you are using

ssh -i ~/.ssh/id_rsa -o BatchMode=yes -o ConnectTimeout=15 \
    "$USERNAME@$LOGIN" 'hostname; which sbatch; sinfo -s'
```

On the very first connection add `-o StrictHostKeyChecking=accept-new` so the
host key is recorded without an interactive prompt.

`BatchMode=yes` is deliberate: it fails immediately instead of hanging on a
password or passphrase prompt. A **connection timeout** means outbound SSH is
filtered and the platform's Compute panel (Customize -> Compute, add an SSH
target) is the alternative route; a **permission denial** means the key needs a
passphrase or is not authorised.

### Cluster facts (verified 2026-09-16)

| Partition | Time limit | Nodes | Shape | Use |
|---|---|---|---|---|
| `ncpu` (default) | 7 days | 91 | 256 cores, 2 TB | all CPU work |
| `nhmem` | 3 days | 2 | 256 cores, 4 TB | memory-bound jobs |
| `nint` | 12 h | 2 | - | interactive |
| `vis` | 16 h | 2 | GPU | visualisation |
| `ga100` / `gl40` / `gh100` | 7 days | 40 / 17 / 16 | A100 / L40 / H100 | GPU work |

Account: `u_babs` for BABS projects — confirm the user's own default with
`sacctmgr -nP show user $USER format=User,DefaultAccount` rather than assuming.
Apptainer is **not** on the login node `PATH` — load it with
`ml Singularity/3.6.4`.

### Adapting to another project or site

Everything project-specific is in `lib/preamble.sh`: `MOD`, `IMG`, `VENV` and
the R library path. For another Crick project, change `MOD` (and `IMG`/`VENV` if
it uses a different container). For another site, the SSH route, the partition
table and the account string change too — but the two failure modes above are
generic to any "container sandbox + shared filesystem + module-loaded
Singularity" cluster, and are worth checking first when a job fails for no
apparent reason.

## Example Queries

- "Submit this script as a Slurm job on the Crick HPC."
- "This job is too big for the sandbox; run it on the cluster with 32 cores and 128G."
- "Which partition should a memory-bound job use?"
- "Set up the house environment preamble for my analysis module."
- "My batch job sees different R package versions than the interactive session."

## Example Output

```
I'll connect as `<username>` to `login007.nemo.thecrick.org` using `~/.ssh/id_rsa`, running only `sbatch` and `squeue` there — confirm the username and node.
```

## Output Structure

Logs and outputs are on the shared filesystem under the module's `slurm/logs/` and `results/`:

```
<module>/
  slurm/
    lib/preamble.sh
    preflight.sh
    job_template.sh
    submit.sh
    logs/      # <job-name>.<jobid>.out / .err
  results/
```

## Dependencies

**Required**: `ssh`, `scp`, a Slurm cluster reached through a login node, `Singularity/3.6.4` (module), the project container image and python venv named in the PROJECT block.

**Optional**: the platform Compute panel (Customize -> Compute, add an SSH target) as the alternative route when the key carries a passphrase or outbound SSH is filtered.

## Gotchas

### The failure modes that waste hours

**1. The R library resolves to the wrong layout.** The house exports set
`R_LIBS_USER=/nemo/lab/.../R/library`, and *inside* the analysis container
`renv` expands that to the platform subdirectory
`.../R/library/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu`. A batch job does
not get that expansion: it sees the library **root**, which holds an older
layout (Seurat 5.3.0, no CellChat), so package versions silently differ from
the interactive session and recently installed packages are simply missing.
Fix: pin `R_LIBS` to the platform subdirectory explicitly (the preamble does).

**2. Singularity loses the working directory.** This filesystem is visible
under both `/nemo` and `/camp` (`HOME=/camp/home/<user>`). Binding only `/nemo`
means the container cannot resolve the host working directory and falls back to
`$HOME`, so relative paths fail with
`can't open file '/camp/home/<user>/py/script.py'`. Fix: bind both, pass
`--pwd`, and use absolute paths inside the container.

**3. Sourcing a helper "next to the job script" fails.** Slurm copies the batch
script into `/tmp/slurmd/job<id>/` before running it, so `$(dirname "$0")` is
that temp directory, not the module — `. "$(dirname "$0")/lib/preamble.sh"`
dies with *No such file or directory* two seconds into the job. Anchor on
`$SLURM_SUBMIT_DIR` (the directory `sbatch` was invoked from) instead.

A fourth, quieter one: nodes have **256 cores**, and numpy/tensorly/OpenBLAS size
their thread pools from that rather than from the allocation. Always export the
thread limits from `$SLURM_CPUS_PER_TASK`.

**Rank sweeps and other "robust" options.** Check what a library's robustness
setting actually does before giving it a job: `cell2cell`'s
`tf_optimization="robust"` runs 100 decompositions per rank, which at
~15-40 min each is 22-64 hours *per rank*. Fan fixed parameter values out as
parallel jobs and repeat the chosen one under a few random seeds instead.

## Safety

### Rules of the house

- **Login nodes are for submission and status only** — `sbatch`, `squeue`,
  `sinfo`, `sacctmgr`. Never run analysis steps or an interactive `srun` shell
  there. Poll job state from the sandbox, not in a loop on the login node.
- **`/camp/home/<user>` is small.** Write results to the project directory on
  `/nemo`, and redirect every cache that defaults to `$HOME` (see the preamble).
  If something insists on a home-relative path, symlink it to
  `/nemo/stp/babs/working/boeings/projects/reference_data/`.
- **Compute nodes have the shared filesystem** — no staging step is needed.
  Inputs and outputs live in the project directory; jobs read and write in place.

- Ask the user for the cluster username, login node and consent before using the key (see Prerequisites under Workflow).
- Run only `sbatch` and `squeue` on the login node.

## Agent Boundary

The agent asks the user for the username and login node, obtains consent, chooses the partition and resources, and reads logs. The scripts (`preamble.sh`, `preflight.sh`, `job_template.sh`, `submit.sh`) execute the environment set-up, validation, job run and polling.

## Integration with Bio Orchestrator

**Trigger conditions**: a job is too big for the sandbox (long compute, many cores, large memory) or the submission recipe is needed.

**Chaining partners**: the analysis modules in `analysis/claude_skills` whose scripts are run as Slurm jobs through this module.

## Maintenance

- **Review cadence**: re-check the cluster facts when the partition table, account or login node changes.
- **Staleness signals**: the verified date of the cluster facts (2026-09-16) is old, or a job fails for no apparent reason.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

> **Skill module `general-hpc-connection-skill`.** Stored in the repo at
> `analysis/claude_skills/general-hpc-connection-skill/` for assembly into the modular project skill.
> The text below is the attached skill unchanged. The appendix scripts are also provided as files in
> `scripts/` (`scripts/lib/preamble.sh`, `scripts/preflight.sh`, `scripts/job_template.sh`, `scripts/submit.sh`),
> extracted verbatim. The original attachment is kept in `reference/skill_crick_HPC_connection.md`.

### Connecting a Claude Science session to the Crick HPC (Slurm)

*Installed as the skill `crick-hpc-connection`; this file is the standalone,
self-contained copy for sharing.*

## Citations

No external references are cited in this module; the original attachment is kept in `reference/skill_crick_HPC_connection.md`.
