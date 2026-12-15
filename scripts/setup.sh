#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV="$HOME/tcr_science_v2_env"

case "${1:-}" in

  python)
    REQUIRED="$(cat "$REPO_ROOT/environment/python-version.txt")"
    PYTHON="${TCR_BOOTSTRAP_PYTHON:-python3.14}"

    command -v "$PYTHON" >/dev/null || {
      echo "Install Python $REQUIRED first." >&2
      exit 1
    }

    ACTUAL="$("$PYTHON" -c 'import platform; print(platform.python_version())')"

    if [[ "$ACTUAL" != "$REQUIRED" ]]; then
      echo "Expected Python $REQUIRED; found $ACTUAL" >&2
      exit 1
    fi

    if [[ -e "$VENV" || -L "$VENV" ]]; then
      echo "Existing environment preserved: $VENV"
      echo "No packages installed or changed."
      exit 0
    fi

    "$PYTHON" -m venv "$VENV"

    "$VENV/bin/python" -m pip install \
      -r "$REPO_ROOT/environment/requirements-science.txt"

    "$VENV/bin/python" -m pip check

    echo "Scientific Python environment created: $VENV"
    ;;

  docker)
    docker build \
      -f "$REPO_ROOT/environment/Dockerfile.single_agent" \
      -t tcr-opencode:2.0.18 \
      "$REPO_ROOT/environment"

    docker build \
      -f "$REPO_ROOT/environment/Dockerfile.multiagent" \
      -t tcr-opencode-ma:2.3.2-claude \
      "$REPO_ROOT/environment"

    echo "Runtime images built."
    ;;

  *)
    echo "Usage:"
    echo "  bash scripts/setup.sh python"
    echo "  bash scripts/setup.sh docker"
    echo
    echo "Both installation modes may download dependencies."
    echo "Neither mode starts a scientific investigation."
    exit 2
    ;;

esac
