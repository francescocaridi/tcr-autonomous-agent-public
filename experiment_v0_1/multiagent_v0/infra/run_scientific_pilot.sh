#!/usr/bin/env bash
set -euo pipefail

# Multi-agent scientific pilot launcher (separate from historic single-agent runs).
# DEFAULT IS OFFLINE. Only --run invokes DeepSeek.
MODE="${1:---check}"
case "$MODE" in
  --check|--run) ;;
  *) echo "Usage: bash $0 [--check|--run] [v0|v1]" >&2; exit 2 ;;
esac

PILOT_VERSION="${2:-v0}"
case "$PILOT_VERSION" in
  v0|v1) ;;
  *) echo "Unsupported pilot version: $PILOT_VERSION" >&2; exit 2 ;;
esac

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"    # multiagent_v0/infra
ROOT="$(cd "$HERE/.." && pwd)"                         # multiagent_v0
PROTOCOL_SOURCE="$ROOT/multiagent_pilot_${PILOT_VERSION}.md"
if [[ "$PILOT_VERSION" == v1 ]]; then
  PROMPT_SOURCE="$ROOT/scientific_pilot_prompt_v1.txt"
else
  PROMPT_SOURCE="$ROOT/scientific_pilot_prompt.txt"
fi

EXP_ROOT="$(cd "$ROOT/.." && pwd)"                     # experiment_v0_1
HISTORIC="$EXP_ROOT/infra/run_scientific_0_2c_web.sh"
SUPERVISOR="$EXP_ROOT/infra/audit_supervisor.sh"
STAGER="$HERE/stage_scientific_pilot.sh"
INPUT="$EXP_ROOT/data/experiment_0_2_input"
MODEL="opencode/deepseek-v4.1-flash-free"
IMAGE="tcr-opencode-ma:2.0.18-rg"
AUDIT_ROOT="${TCR_AUDIT_ROOT:-$HOME/tcr_opencode_audit}"
MAX_RUNTIME_SECONDS="${TCR_MA_MAX_RUNTIME_SECONDS:-5400}"
RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)_ma_scientific_$$"
STAGE="$(mktemp -d /tmp/tcr-ma-scientific.XXXXXXXX)"
STATE=""
WORK="$ROOT/work/runs/$RUN_ID"
RESULTS="$ROOT/results/runs/$RUN_ID"
NETWORK="tcr_ma_scientific_net_$$"
PROXY="tcr_ma_scientific_proxy_$$"
GATEWAY="tcr_ma_scientific_gateway_$$"
AGENT_BOX="tcr_ma_scientific_agent_$$"
MONITOR_PID=""
MONITOR_DIR=""

cleanup() {
  status=$?
  if [[ -n "$MONITOR_PID" ]]; then
    kill "$MONITOR_PID" 2>/dev/null || true
    wait "$MONITOR_PID" 2>/dev/null || true
  fi
  if (( status != 0 )) && [[ "$MODE" == --run ]]; then
    echo '=== SCIENTIFIC LAUNCHER: SIDE-CAR DIAGNOSTICS ===' >&2
    docker logs "$PROXY" 2>&1 | tail -n 15 || true
    docker logs "$GATEWAY" 2>&1 | tail -n 15 || true
  fi
  if [[ "$MODE" == --run ]]; then
    docker rm -f "$AGENT_BOX" >/dev/null 2>&1 || true
    docker rm -f "$GATEWAY" >/dev/null 2>&1 || true
    docker rm -f "$PROXY" >/dev/null 2>&1 || true
    docker network rm "$NETWORK" >/dev/null 2>&1 || true
  fi
  if [[ "$MODE" == --run ]]; then
    local audit_dir="$AUDIT_ROOT/$RUN_ID"
    local pending

    for pending in "$AUDIT_ROOT"/.pending-"$RUN_ID".*; do
      [[ -d "$pending" ]] || continue

      mkdir -p -- "$audit_dir"
      chmod 700 -- "$audit_dir"

      if [[ -e "$audit_dir/pending_capture_logs" ]]; then
        echo "WARNING: capture archive already exists; retained at $pending" >&2
      elif mv -- "$pending" "$audit_dir/pending_capture_logs"; then
        echo "Capture logs preserved: $audit_dir/pending_capture_logs" >&2
      else
        echo "WARNING: capture logs retained at $pending" >&2
      fi
    done
  fi
  if [[ -n "$MONITOR_DIR" && -d "$MONITOR_DIR" ]]; then
    local dest="$AUDIT_ROOT/$RUN_ID"
    mkdir -p -- "$dest"
    chmod 700 -- "$dest"

    if [[ -e "$dest/resource_monitor" ]]; then
      echo "WARNING: monitor archive exists; retained at $MONITOR_DIR" >&2
    elif mv -- "$MONITOR_DIR" "$dest/resource_monitor"; then
      echo "Resource monitor preserved: $dest/resource_monitor" >&2
    else
      echo "WARNING: monitor logs retained at $MONITOR_DIR" >&2
    fi
  fi
  rm -rf -- "$STAGE"
  if [[ -n "$STATE" && -d "$STATE" ]]; then
    if [[ "$MODE" == --run ]]; then
      local archive="$AUDIT_ROOT/$RUN_ID"
      mkdir -p -- "$archive"
      chmod 700 -- "$archive"

      if [[ -e "$archive/opencode_state" ]]; then
        echo "WARNING: session archive already exists; temporary state retained at $STATE" >&2
      elif mv -- "$STATE" "$archive/opencode_state"; then
        echo "OpenCode session state preserved: $archive/opencode_state" >&2
      else
        echo "WARNING: state archiving failed; temporary state retained at $STATE" >&2
      fi
    else
      rm -rf -- "$STATE"
    fi
  fi
}
trap cleanup EXIT

for file in "$HISTORIC" "$SUPERVISOR" "$STAGER" \
  "$PROMPT_SOURCE" "$INPUT/metadata.csv.gz" \
  "$PROTOCOL_SOURCE"; do
  [[ -f "$file" ]] || { echo "Missing prerequisite: $file" >&2; exit 1; }
done

if [[ ! "$MAX_RUNTIME_SECONDS" =~ ^[0-9]+$ ]] || (( MAX_RUNTIME_SECONDS < 60 )); then
  echo 'TCR_MA_MAX_RUNTIME_SECONDS must be integer >= 60' >&2
  exit 2
fi

# Stage independently of historical agents and without copying any dataset.
bash "$STAGER" "$STAGE" "$PILOT_VERSION"
mkdir -p "$STAGE/data/experiment_0_2_input" "$STAGE/work" "$STAGE/results"
cp "$PROMPT_SOURCE" "$STAGE/scientific_pilot_prompt.txt"

python3 - "$STAGE" "$INPUT" "$PILOT_VERSION" <<'PY_CHECK'
import csv
import gzip
import json
import sys
from pathlib import Path
stage, data = map(Path, sys.argv[1:3])
version = sys.argv[3]
assert (stage / 'protocols' / f'multiagent_pilot_{version}.md').is_file()
assert f'/workspace/protocols/multiagent_pilot_{version}.md' in (
    stage / 'scientific_pilot_prompt.txt'
).read_text()
reviewer = (
    stage / '.opencode/agents/tcr-ma-reviewer.md'
).read_text()
assert f"steps: {20 if version == 'v1' else 8}" in reviewer
config = json.loads((stage / 'opencode.json').read_text())
assert config.get('default_agent') == 'tcr-ma-coordinator'
assert 'tcr_literature' in config.get('mcp', {}).get('servers', {})
expected = ('tcr-ma-coordinator', 'tcr-ma-biology', 'tcr-ma-statistics', 'tcr-ma-reviewer')
assert all((stage / '.opencode' / 'agents' / (name + '.md')).is_file() for name in expected)
with gzip.open(data / 'metadata.csv.gz', 'rt', newline='') as stream:
    reader = csv.DictReader(stream)
    assert set(reader.fieldnames or []) == {'repertoire_id', 'filename', 'label_positive'}
    rows = list(reader)
assert len(rows) == 100
assert sorted(row['label_positive'] for row in rows).count('True') == 50
assert all(Path(row['filename']).name == row['filename'] and
           (data / row['filename']).is_file() for row in rows)
print('Scientific staging and dataset metadata: OK')
print('Holdout and historical results: NOT staged')
PY_CHECK

if [[ "$MODE" == --check ]]; then
  printf 'OFFLINE CHECK PASSED.\n'
  printf 'Model: %s\nImage: %s\n' "$MODEL" "$IMAGE"
  printf 'Dataset mount (future --run): %s -> /workspace/data/experiment_0_2_input (read-only)\n' "$INPUT"
  printf 'Outputs (future --run): %s/work|results/runs/<run_id>\n' "$ROOT"
  printf 'Run limit: %s seconds; agent step limits remain per session, not a global model-call cap.\n' "$MAX_RUNTIME_SECONDS"
  printf 'NO Docker containers, NO model calls, NO dataset analyses.\n'
  exit 0
fi

# Explicit --run requested. Persist scientific outputs even if inference fails.
mkdir -p "$WORK/coordination" "$WORK/biology" "$WORK/statistics" \
         "$RESULTS/coordination" "$RESULTS/biology" "$RESULTS/statistics"

# Reuse the exact audited CONNECT-only proxy source; never edit the historic launcher.
python3 - "$HISTORIC" "$STAGE/provider_proxy.py" <<'PY_PROXY'
from pathlib import Path
import sys
source = Path(sys.argv[1]).read_text()
start = 'cat > "$STAGE/no_web_proxy.py" <<\'PYPROXY\'\n'
end = '\nPYPROXY'
if source.count(start) != 1:
    raise SystemExit('Historic proxy marker changed; refusing to run')
proxy = source.split(start, 1)[1].split(end, 1)[0]
if 'class ProxyHandler' not in proxy or 'ALLOWED' not in proxy:
    raise SystemExit('Historic proxy source unexpected')
Path(sys.argv[2]).write_text(proxy + '\n')
PY_PROXY

# Initialize a fresh temporary OpenCode state without a valid model call.
STATE="$(mktemp -d /tmp/tcr-ma-model-state.XXXXXXXX)"
(
  cd /tmp
  XDG_DATA_HOME="$STATE" opencode run --standalone \
    --model tcr-bootstrap/does-not-exist --format json \
    'Initialize temporary OpenCode database only.' >/dev/null 2>&1 || true
)
DB="$STATE/opencode/opencode.db"
[[ -f "$DB" ]] || { echo 'Temporary OpenCode database missing' >&2; exit 1; }

# Copy only the cached model catalog and active provider credential.
# Never mount the user's original OpenCode profile into Docker.
python3 - "$HOME/.local/share/opencode/opencode.db" "$DB" <<'PY_STATE'
import os
import sqlite3
import sys
from pathlib import Path
source, target = map(Path, sys.argv[1:])
if not source.is_file() or not target.is_file():
    raise SystemExit('OpenCode catalog or temporary database missing')
with sqlite3.connect(f'file:{source}?mode=ro', uri=True) as src:
    src.row_factory = sqlite3.Row
    with sqlite3.connect(target) as dst:
        for table, query in (
            ('kv', "SELECT * FROM kv WHERE key='models-dev:catalog'"),
            ('credential', "SELECT * FROM credential WHERE integration_id='opencode' ORDER BY active DESC, time_updated DESC LIMIT 1"),
        ):
            src_cols = {r[1] for r in src.execute(f'PRAGMA table_info({table})')}
            dst_cols = [r[1] for r in dst.execute(f'PRAGMA table_info({table})')]
            if not dst_cols or not set(dst_cols).issubset(src_cols):
                raise RuntimeError(f'Incompatible SQLite table: {table}')
            row = src.execute(query).fetchone()
            if row is None:
                raise RuntimeError(f'Missing OpenCode row: {table}')
            columns = ','.join('"'+col+'"' for col in dst_cols)
            marks = ','.join('?' for _ in dst_cols)
            dst.execute(
                f'INSERT OR REPLACE INTO {table} ({columns}) VALUES ({marks})',
                [row[col] for col in dst_cols],
            )
        dst.commit()
os.chmod(target, 0o600)
print('Fresh OpenCode model state prepared.')
PY_STATE

# The agent has no direct internet path. Provider and scientific literature
# access go through separate dual-homed sidecars.
docker network create --driver bridge --internal "$NETWORK" >/dev/null

docker run -d \
  --name "$PROXY" --network "$NETWORK" --network-alias tcr-proxy \
  --read-only --cap-drop ALL --security-opt no-new-privileges \
  --pids-limit 64 --memory 128m --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=16m \
  --mount "type=bind,src=$STAGE/provider_proxy.py,dst=/proxy.py,readonly" \
  --env TCR_ALLOWED_HOSTS=opencode.ai,models.dev,models.opencode.ai \
  "$IMAGE" python3 -u /proxy.py >/dev/null
docker network connect bridge "$PROXY"

docker run -d \
  --name "$GATEWAY" --network "$NETWORK" --network-alias literature-gateway \
  --read-only --cap-drop ALL --security-opt no-new-privileges \
  --pids-limit 64 --memory 256m --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=32m \
  --mount "type=bind,src=$STAGE/tools/europepmc_gateway.py,dst=/gateway.py,readonly" \
  "$IMAGE" python3 -u /gateway.py >/dev/null
docker network connect bridge "$GATEWAY"

# Health only. Do not perform a literature search during preflight.
docker run --rm -i --network "$NETWORK" --read-only \
  --cap-drop ALL --security-opt no-new-privileges --user 1000:1000 \
  "$IMAGE" python3 - <<'PY_GATEWAY'
import json
import time
from urllib.request import build_opener, ProxyHandler
opener = build_opener(ProxyHandler({}))
for attempt in range(30):
    try:
        with opener.open('http://literature-gateway:8765/health', timeout=2) as response:
            status = json.load(response)
        if status.get('status') == 'ok':
            print('Europe PMC gateway health: OK')
            break
    except (OSError, ValueError):
        if attempt == 29:
            raise
        time.sleep(0.5)
else:
    raise RuntimeError('Europe PMC gateway health failed')
PY_GATEWAY

printf 'SCIENTIFIC PILOT RUN ID: %s\n' "$RUN_ID"
printf 'Audit directory: %s/%s\n' "$AUDIT_ROOT" "$RUN_ID"
printf 'Persistent work: %s\nPersistent results: %s\n' "$WORK" "$RESULTS"
printf 'No holdout or historical results are mounted.\n'
printf 'Wall-clock timeout: %s seconds. This is NOT a hard token or request cap.\n' "$MAX_RUNTIME_SECONDS"

mkdir -p -- "$AUDIT_ROOT"
MONITOR_DIR="$(mktemp -d "$AUDIT_ROOT/.monitor-${RUN_ID}.XXXXXXXX")"

(
  printf 'timestamp_utc|state|cpu|memory|pids\n' \
    > "$MONITOR_DIR/resources.log"

  while true; do
    now="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

    if [[ "$(docker inspect --format '{{.State.Running}}' "$AGENT_BOX" 2>/dev/null)" == true ]]; then
      sample="$(timeout 6s docker stats --no-stream \
        --format '{{.CPUPerc}}|{{.MemUsage}}|{{.PIDs}}' \
        "$AGENT_BOX" 2>/dev/null)" || sample="unavailable|unavailable|unavailable"

      printf '%s|running|%s\n' "$now" "$sample" \
        >> "$MONITOR_DIR/resources.log"

      {
        printf '\n=== %s ===\n' "$now"
        timeout 6s docker top "$AGENT_BOX" \
          -eo pid,comm,etime 2>&1 || true
      } >> "$MONITOR_DIR/processes.log"
    else
      printf '%s|not-running|||\n' "$now" \
        >> "$MONITOR_DIR/resources.log"
    fi

    sleep 15
  done
) >/dev/null 2>&1 &

MONITOR_PID=$!

set +e
timeout --signal=TERM --kill-after=20s "${MAX_RUNTIME_SECONDS}s" \
  bash "$SUPERVISOR" "$AUDIT_ROOT" "$RUN_ID" -- \
    docker run --rm \
      --name "$AGENT_BOX" --network "$NETWORK" \
      --read-only --cap-drop ALL --security-opt no-new-privileges \
      --pids-limit 128 --memory 2g --user 1000:1000 \
      --tmpfs /tmp:rw,nosuid,size=256m \
      --tmpfs /home/agent:rw,nosuid,uid=1000,gid=1000,mode=0700,size=256m \
      --mount "type=bind,src=$STAGE,dst=/workspace,readonly" \
      --mount "type=bind,src=$INPUT,dst=/workspace/data/experiment_0_2_input,readonly" \
      --mount "type=bind,src=$WORK,dst=/workspace/work" \
      --mount "type=bind,src=$RESULTS,dst=/workspace/results" \
      --mount "type=bind,src=$STATE,dst=/opencode-data" \
      --env HOME=/home/agent \
      --env XDG_DATA_HOME=/opencode-data \
      --env XDG_CONFIG_HOME=/home/agent/.config \
      --env XDG_CACHE_HOME=/home/agent/.cache \
      --env OPENCODE_CONFIG=/workspace/opencode.json \
      --env HTTP_PROXY=http://tcr-proxy:3128 \
      --env HTTPS_PROXY=http://tcr-proxy:3128 \
      --env NO_PROXY=localhost,127.0.0.1,::1,literature-gateway \
      --workdir /workspace \
      "$IMAGE" opencode run --standalone \
        --agent tcr-ma-coordinator --model "$MODEL" \
        --format json --title "TCR multi-agent scientific pilot $RUN_ID" \
        "$(cat "$STAGE/scientific_pilot_prompt.txt")"
run_status=$?
set -e

AUDIT_DIR="$AUDIT_ROOT/$RUN_ID"
mkdir -p "$AUDIT_DIR"
cp "$STAGE/opencode.json" "$AUDIT_DIR/runtime_opencode_config.json"
cp "$STAGE/scientific_pilot_prompt.txt" "$AUDIT_DIR/scientific_pilot_prompt.txt"
cp "$STAGE/protocols/multiagent_pilot_${PILOT_VERSION}.md" "$AUDIT_DIR/experiment_protocol.md"
cp "$STAGE"/.opencode/agents/tcr-ma-*.md "$AUDIT_DIR/"
cp "$HERE/run_scientific_pilot.sh" "$AUDIT_DIR/runtime_launcher.sh"
cp "$STAGER" "$AUDIT_DIR/runtime_stager.sh"
cp "$STAGE/tools/literature_mcp.py" "$AUDIT_DIR/runtime_literature_mcp.py"
cp "$STAGE/tools/europepmc_gateway.py" "$AUDIT_DIR/runtime_europepmc_gateway.py"
cp "$STAGE/provider_proxy.py" "$AUDIT_DIR/runtime_provider_proxy.py"
docker logs "$PROXY" > "$AUDIT_DIR/provider_proxy.log" 2>&1 || true
docker logs "$GATEWAY" > "$AUDIT_DIR/literature_gateway.log" 2>&1 || true
{
  printf 'run_id=%s\n' "$RUN_ID"
  printf 'pilot_version=%s\n' "$PILOT_VERSION"
  printf 'mode=multiagent_scientific_pilot\nmodel=%s\nimage=%s\n' "$MODEL" "$IMAGE"
  printf 'max_wallclock_seconds=%s\n' "$MAX_RUNTIME_SECONDS"
  printf 'input_metadata_sha256=%s\n' "$(sha256sum "$INPUT/metadata.csv.gz" | cut -d' ' -f1)"
  printf 'git_commit=%s\n' "$(git -C "$ROOT" rev-parse HEAD 2>/dev/null || echo unknown)"
  printf 'producer_exit_status=%s\n' "$run_status"
  printf 'historical_results_mounted=no\nholdout_mounted=no\n'
} > "$AUDIT_DIR/experiment_manifest.txt"
(
  cd "$AUDIT_DIR"
  sha256sum runtime_opencode_config.json scientific_pilot_prompt.txt \
    experiment_protocol.md tcr-ma-*.md runtime_launcher.sh runtime_stager.sh \
    runtime_literature_mcp.py runtime_europepmc_gateway.py \
    runtime_provider_proxy.py provider_proxy.log literature_gateway.log \
    experiment_manifest.txt > manifest.sha256
)

# Preserve the parent session export if possible; raw supervisor events remain authoritative.
if [[ -f "$AUDIT_DIR/agent_events.jsonl" ]]; then
  SESSION_ID="$(python3 - "$AUDIT_DIR/agent_events.jsonl" <<'PY_SESSION'
import json, sys
session = ''
for line in open(sys.argv[1]):
    try:
        event = json.loads(line)
    except json.JSONDecodeError:
        continue
    session = event.get('sessionID') or session
print(session)
PY_SESSION
)"
  if [[ -n "$SESSION_ID" ]]; then
    XDG_DATA_HOME="$STATE" opencode session export --standalone "$SESSION_ID" \
      > "$AUDIT_DIR/session_export.json" || \
      echo 'Warning: session export unavailable; raw events are preserved.' >&2
  fi
fi

printf 'Run exit status: %s\n' "$run_status"
printf 'Audit preserved: %s\n' "$AUDIT_DIR"
printf 'Scientific work preserved: %s\n' "$WORK"
printf 'Scientific results preserved: %s\n' "$RESULTS"
if (( run_status == 124 )); then
  echo 'WARNING: wall-clock limit reached; do not automatically repeat the run.' >&2
fi
exit "$run_status"
