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
