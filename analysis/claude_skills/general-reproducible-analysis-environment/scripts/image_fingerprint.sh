#!/usr/bin/env bash
# image_fingerprint.sh <image.sif> <envs_dir> [docker_tag]
# Records the sha256 of the .sif (cached by path + size + mtime, so the 4-5 GB file is hashed only once) and the
# Docker Hub digest of boeings/r450.python310.ubuntu.22.04:<tag> in <envs_dir>/container_fingerprint.txt.
set -euo pipefail
IMG=${1:?image}; E=${2:?envs dir}; TAG=${3:-2026.11}; mkdir -p "$E"
CACHE="$E/.sif_sha256_cache"; KEY="$IMG|$(stat -c%s "$IMG")|$(stat -c%Y "$IMG")"
SHA=$(grep -F "$KEY|" "$CACHE" 2>/dev/null | tail -1 | awk -F'|' '{print $4}' || true)
if [ -z "$SHA" ]; then SHA=$(sha256sum "$IMG" | cut -d' ' -f1); echo "$KEY|$SHA" >> "$CACHE"; fi
REPO=boeings/r450.python310.ubuntu.22.04
DIG=$(curl -fsS -m 20 "https://hub.docker.com/v2/repositories/$REPO/tags/$TAG" 2>/dev/null \
      | python3 -c 'import sys,json; d=json.load(sys.stdin); print(d.get("digest") or (d.get("images") or [{}])[0].get("digest","n/a"))' 2>/dev/null || echo n/a)
{
  echo "image: $IMG"; echo "sif_sha256: $SHA"; echo "size_bytes: $(stat -c%s "$IMG")"; echo "modified: $(stat -c%y "$IMG")"
  echo "docker_hub: docker://$REPO:$TAG"; echo "docker_digest: $DIG"
  echo "pull_pinned: apptainer pull docker://$REPO@$DIG"
  echo "recorded: $(date -Iseconds)"
} > "$E/container_fingerprint.txt"
cat "$E/container_fingerprint.txt"
