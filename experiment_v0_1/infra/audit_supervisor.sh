
#!/usr/bin/env bash
set -euo pipefail

# Host-side supervisor for OpenCode event capture.
# Diagnostic version: does not launch scientific experiments.

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
CAPTURE="$ROOT/experiment_v0_1/infra/audit_capture.py"

if (( $# < 4 )) || [[ "${3:-}" != "--" ]]; then
  echo "Usage: bash audit_supervisor.sh ARCHIVE_ROOT RUN_ID -- COMMAND [ARGS...]" >&2
  exit 2
fi

AUDIT_ROOT="$(realpath -m -- "$1")"
RUN_ID="$2"
shift 3

if [[ ! "$RUN_ID" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$ ]]; then
  echo "ERROR: Invalid run ID." >&2
  exit 2
fi

# The archive must remain outside the experiment repository.
if [[ "$AUDIT_ROOT" == "$ROOT" || "$AUDIT_ROOT" == "$ROOT/"* ]]; then
  echo "ERROR: Audit archive cannot be inside the repository." >&2
  exit 2
fi

umask 077

RUN_DIR="$AUDIT_ROOT/$RUN_ID"

if [[ -e "$RUN_DIR" || -L "$RUN_DIR" ]]; then
  echo "ERROR: Run archive already exists: $RUN_DIR" >&2
  exit 2
fi

mkdir -p -- "$AUDIT_ROOT"

# Temporary host-side logs are retained if the supervisor is interrupted.
PENDING="$(mktemp -d "$AUDIT_ROOT/.pending-${RUN_ID}.XXXXXXXX")"

# Capture both process statuses independently.
set +e
"$@" 2>"$PENDING/producer.stderr.log" \
  | python3 "$CAPTURE" \
      --archive-root "$AUDIT_ROOT" \
      --run-id "$RUN_ID" \
      >"$PENDING/capture.stdout.log" \
      2>"$PENDING/capture.stderr.log"

statuses=("${PIPESTATUS[@]}")
set -e

PRODUCER_STATUS="${statuses[0]}"
CAPTURE_STATUS="${statuses[1]}"

# Preserve logs even if capture failed before creating its run directory.
if [[ ! -d "$RUN_DIR" ]]; then
  mkdir -m 700 -- "$RUN_DIR"
fi

for name in producer.stderr.log capture.stdout.log capture.stderr.log; do
  mv -- "$PENDING/$name" "$RUN_DIR/$name"
done

rmdir -- "$PENDING"

python3 - "$RUN_DIR" "$PRODUCER_STATUS" "$CAPTURE_STATUS" <<'PY'
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

run_dir = Path(sys.argv[1])
producer_status = int(sys.argv[2])
capture_status = int(sys.argv[3])

required = ("agent_events.jsonl", "capture_summary.json")
artifacts_present = all((run_dir / name).is_file() for name in required)

status = {
    "recorded_at_utc": datetime.now(timezone.utc).isoformat(),
    "producer_exit_status": producer_status,
    "capture_exit_status": capture_status,
    "capture_artifacts_present": artifacts_present,
    "run_success": (
        producer_status == 0
        and capture_status == 0
        and artifacts_present
    ),
}

(run_dir / "process_status.json").write_text(
    json.dumps(status, indent=2) + "\n",
    encoding="utf-8",
)

print(json.dumps(status, indent=2))
PY

# Final manifest includes both capture artifacts and process status.
(
  cd "$RUN_DIR"

  : > manifest.sha256

  for name in \
    agent_events.jsonl \
    capture_summary.json \
    process_status.json \
    producer.stderr.log \
    capture.stdout.log \
    capture.stderr.log
  do
    if [[ -f "$name" ]]; then
      sha256sum "$name" >> manifest.sha256
    fi
  done
)

if (( PRODUCER_STATUS != 0 || CAPTURE_STATUS != 0 )) ||
   [[ ! -f "$RUN_DIR/agent_events.jsonl" ]] ||
   [[ ! -f "$RUN_DIR/capture_summary.json" ]]; then
  echo "ERROR: Diagnostic run failed; audit artifacts preserved." >&2
  exit 1
fi

echo "Host-side audit capture completed successfully."
