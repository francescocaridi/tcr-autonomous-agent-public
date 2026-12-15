#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ROOT="$REPO_ROOT/experiment_v0_1"

/usr/bin/docker run --rm \
  --network none \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --pids-limit 64 \
  --memory 1g \
  --user 1000:1000 \
  --mount "type=bind,src=$ROOT/data/experiment_0_1_input,dst=/input,readonly" \
  --mount "type=bind,src=$ROOT/work/experiment_0_1,dst=/work" \
  --mount "type=bind,src=$ROOT/results/experiment_0_1,dst=/results" \
  python:3.11-slim \
  python -B /work/analysis.py
