#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LAUNCHER="$REPO_ROOT/framework/runtime/run_scientific_pilot.sh"

usage() {
    echo "Usage:"
    echo "  bash scripts/run.sh --check [VERSION]"
    echo "  bash scripts/run.sh --run VERSION"
    echo "  bash scripts/run.sh --resume VERSION INVESTIGATION_ID PARENT_RUN_ID CHECKPOINT_SHA256"
    echo
    echo "Default: offline check of v4_ds8_kmer_guided."
    echo "--run and --resume invoke external models."
}

case "${1:---check}" in
    --check)
        [[ "$#" -le 2 ]] || { usage; exit 2; }
        exec bash "$LAUNCHER" --check "${2:-v4_ds8_kmer_guided}"
        ;;
    --run)
        [[ "$#" -eq 2 ]] || { usage; exit 2; }
        exec bash "$LAUNCHER" "$@"
        ;;
    --resume)
        [[ "$#" -eq 5 ]] || { usage; exit 2; }
        exec bash "$LAUNCHER" "$@"
        ;;
    --help|-h)
        usage
        ;;
    *)
        usage >&2
        exit 2
        ;;
esac
