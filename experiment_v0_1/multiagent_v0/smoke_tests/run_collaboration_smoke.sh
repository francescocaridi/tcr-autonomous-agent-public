#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"  # experiment_v0_1/multiagent_v0
HISTORIC="$ROOT/../infra/run_scientific_0_2c_web.sh"
SUPERVISOR="$ROOT/../infra/audit_supervisor.sh"
STAGER="$HERE/stage_collaboration.sh"
MODEL="opencode/deepseek-v4.1-flash-free"
IMAGE="tcr-opencode-ma:2.0.18-rg"
AUDIT_ROOT="${TCR_AUDIT_ROOT:-$HOME/tcr_opencode_audit}"
RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)_ma_collaboration_$$"
STAGE="$(mktemp -d /tmp/tcr-ma-smoke.XXXXXXXX)"
STATE="$(mktemp -d /tmp/tcr-ma-model.XXXXXXXX)"
NETWORK="tcr_ma_smoke_net_$$"
PROXY="tcr_ma_smoke_proxy_$$"
GATEWAY="tcr_ma_literature_gateway_$$"

cleanup() {
  status=$?
  if (( status != 0 )); then
    echo '=== GATEWAY LOGS (failure diagnostics) ===' >&2
    docker logs "$GATEWAY" 2>&1 | tail -n 25 || true
    echo '=== PROVIDER PROXY LOGS (failure diagnostics) ===' >&2
    docker logs "$PROXY" 2>&1 | tail -n 25 || true
  fi
  docker rm -f "$GATEWAY" >/dev/null 2>&1 || true
  docker rm -f "$PROXY" >/dev/null 2>&1 || true
  docker network rm "$NETWORK" >/dev/null 2>&1 || true
  rm -rf -- "$STAGE" "$STATE"
}
trap cleanup EXIT

for file in "$HISTORIC" "$SUPERVISOR" "$STAGER" "$ROOT/opencode.json" \
  "$HERE/../../../prompts/smoke_tests/collaboration_prompt.txt"; do
  [[ -f "$file" ]] || { echo "Missing prerequisite: $file" >&2; exit 1; }
done

# Stage new multi-agent files only; never mount historic experiment data.
bash "$STAGER" "$STAGE"
# The delegation prompt is unrelated to this smoke test.
rm -f "$STAGE/delegation_prompt.txt"
python3 - "$STAGE/opencode.json" <<'PY_CONFIG'
import json
import sys
config = json.load(open(sys.argv[1]))
assert config.get('default_agent') == 'tcr-ma-coordinator'
assert 'tcr_literature' in config.get('mcp', {}).get('servers', {})
print('Collaborative OpenCode configuration: validated')
PY_CONFIG

# Reuse the *exact*, audited CONNECT-only proxy from the historic launcher.
python3 - "$HISTORIC" "$STAGE/provider_proxy.py" <<'PY'
from pathlib import Path
import sys
source = Path(sys.argv[1]).read_text()
start = 'cat > "$STAGE/no_web_proxy.py" <<\'PYPROXY\'\n'
end = '\nPYPROXY'
assert source.count(start) == 1, 'Historic proxy marker changed'
proxy = source.split(start, 1)[1].split(end, 1)[0]
assert 'class ProxyHandler' in proxy and 'ALLOWED' in proxy
Path(sys.argv[2]).write_text(proxy + '\n')
print('Historic provider proxy reused unchanged.')
PY

# Initialize a fresh OpenCode schema without making a model call.
(
  cd /tmp
  XDG_DATA_HOME="$STATE" opencode run --standalone \
    --model tcr-bootstrap/does-not-exist --format json \
    'Local database initialization only.' >/dev/null 2>&1 || true
)
DB="$STATE/opencode/opencode.db"
[[ -f "$DB" ]] || { echo 'OpenCode temporary database missing' >&2; exit 1; }

# Copy exactly one cached public model-catalog row and the active
# OpenCode credential. Never mount the personal OpenCode profile.
python3 - "$HOME/.local/share/opencode/opencode.db" "$DB" <<'PY'
import os
import sqlite3
import sys
from pathlib import Path

source, target = map(Path, sys.argv[1:])
if not source.is_file() or not target.is_file():
    raise SystemExit('Source or temporary OpenCode database missing')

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
                raise RuntimeError(f'{table}: incompatible SQLite schema')
            row = src.execute(query).fetchone()
            if row is None:
                raise RuntimeError(f'{table}: required row not found')
            cols = ','.join('"' + col + '"' for col in dst_cols)
            marks = ','.join('?' for _ in dst_cols)
            dst.execute(
                f'INSERT OR REPLACE INTO {table} ({cols}) VALUES ({marks})',
                [row[col] for col in dst_cols],
            )
        dst.commit()
os.chmod(target, 0o600)
print('Temporary OpenCode model state prepared; no model call made.')
PY

# Internal network: only the allowlisted proxy has public connectivity.
docker network create --driver bridge --internal "$NETWORK" >/dev/null
docker run -d \
  --name "$PROXY" --network "$NETWORK" --network-alias tcr-proxy \
  --read-only --cap-drop ALL --security-opt no-new-privileges \
  --pids-limit 64 --memory 128m --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=16m \
  --mount "type=bind,src=$STAGE/provider_proxy.py,dst=/proxy.py,readonly" \
  --env TCR_ALLOWED_HOSTS=opencode.ai,models.dev \
  "$IMAGE" python3 -u /proxy.py >/dev/null
docker network connect bridge "$PROXY"

# Europe PMC gateway: only the sidecar gets a bridge-network interface.
# The scientific agent stays on the internal network.
docker run -d \
  --name "$GATEWAY" --network "$NETWORK" \
  --network-alias literature-gateway \
  --read-only --cap-drop ALL --security-opt no-new-privileges \
  --pids-limit 64 --memory 256m --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=32m \
  --mount "type=bind,src=$STAGE/tools/europepmc_gateway.py,dst=/gateway.py,readonly" \
  "$IMAGE" python3 -u /gateway.py >/dev/null
docker network connect bridge "$GATEWAY"

# Health-only preflight. Do NOT search Europe PMC here: the later gateway
# log must distinguish a real agent-initiated search from preflight traffic.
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
            payload = json.load(response)
        if payload.get('status') == 'ok':
            print('Literature gateway health: OK')
            break
    except (OSError, ValueError):
        if attempt == 29:
            raise
        time.sleep(0.5)
else:
    raise RuntimeError('Literature gateway health failed')
PY_GATEWAY

# Preflight provider connectivity without inference or project data.
docker run --rm -i \
  --network "$NETWORK" --read-only --cap-drop ALL \
  --security-opt no-new-privileges --user 1000:1000 \
  --env HTTP_PROXY=http://tcr-proxy:3128 \
  --env HTTPS_PROXY=http://tcr-proxy:3128 \
  "$IMAGE" python3 - <<'PY'
import urllib.error
import urllib.request
proxy = urllib.request.ProxyHandler({
    'http': 'http://tcr-proxy:3128',
    'https': 'http://tcr-proxy:3128',
})
opener = urllib.request.build_opener(proxy)
try:
    with opener.open('https://opencode.ai/', timeout=15) as response:
        print('Provider connectivity:', response.status)
except urllib.error.HTTPError as error:
    print('Provider connectivity: HTTPS reached, status', error.code)
PY

printf 'Diagnostic run ID: %s\n' "$RUN_ID"
printf 'Audit directory: %s/%s\n' "$AUDIT_ROOT" "$RUN_ID"
printf 'This is a DeepSeek collaboration smoke test; no TCR dataset is mounted.\n'

# Capture raw JSON events independently on the WSL host.
# Exit status is propagated; audit artifacts remain even on failures.
set +e
bash "$SUPERVISOR" "$AUDIT_ROOT" "$RUN_ID" -- \
  docker run --rm \
    --network "$NETWORK" --read-only --cap-drop ALL \
    --security-opt no-new-privileges --pids-limit 128 \
    --memory 1g --user 1000:1000 \
    --tmpfs /tmp:rw,nosuid,size=128m \
    --tmpfs /home/agent:rw,nosuid,uid=1000,gid=1000,mode=0700,size=128m \
    --mount "type=bind,src=$STAGE,dst=/workspace,readonly" \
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
      --format json --title "Multi-agent collaboration smoke $RUN_ID" \
      "$(cat "$STAGE/collaboration_prompt.txt")"
run_status=$?
set -e

AUDIT_DIR="$AUDIT_ROOT/$RUN_ID"
if [[ -d "$AUDIT_DIR" ]]; then
  # Preserve non-secret provenance even if inference or capture failed.
  cp "$STAGE/opencode.json" "$AUDIT_DIR/runtime_opencode_config.json"
  cp "$STAGE/collaboration_prompt.txt" "$AUDIT_DIR/collaboration_prompt.txt"
  cp "$STAGE"/.opencode/agents/tcr-ma-*.md "$AUDIT_DIR/"
  cp "$HERE/run_collaboration_smoke.sh" "$AUDIT_DIR/runtime_launcher.sh"
  cp "$STAGER" "$AUDIT_DIR/runtime_stager.sh"
  cp "$HERE/stage_delegation.sh" "$AUDIT_DIR/runtime_base_stager.sh"
  cp "$STAGE/tools/literature_mcp.py" "$AUDIT_DIR/runtime_literature_mcp.py"
  cp "$STAGE/tools/europepmc_gateway.py" "$AUDIT_DIR/runtime_europepmc_gateway.py"
  cp "$STAGE/provider_proxy.py" "$AUDIT_DIR/runtime_provider_proxy.py"
  docker logs "$PROXY" > "$AUDIT_DIR/provider_proxy.log" 2>&1 || true
  docker logs "$GATEWAY" > "$AUDIT_DIR/literature_gateway.log" 2>&1 || true
  (
    cd "$AUDIT_DIR"
    sha256sum runtime_opencode_config.json collaboration_prompt.txt \
      tcr-ma-*.md runtime_launcher.sh runtime_stager.sh \
      runtime_base_stager.sh runtime_literature_mcp.py \
      runtime_europepmc_gateway.py runtime_provider_proxy.py \
      provider_proxy.log literature_gateway.log \
      >> manifest.sha256
    sha256sum -c manifest.sha256 >/dev/null
  )
fi

if (( run_status != 0 )); then
  echo "Collaboration run failed; audit preserved at: $AUDIT_DIR" >&2
  exit "$run_status"
fi

# Preserve the parent session export from the isolated SQLite state.
SESSION_ID="$(python3 - "$AUDIT_DIR/agent_events.jsonl" <<'PY_ID'
import json
import sys
session = ''
with open(sys.argv[1]) as stream:
    for line in stream:
        event = json.loads(line)
        session = event.get('sessionID') or session
print(session)
PY_ID
)"
if [[ -n "$SESSION_ID" ]]; then
  XDG_DATA_HOME="$STATE" opencode session export --standalone "$SESSION_ID" \
    > "$AUDIT_DIR/session_export.json" || \
    echo 'Warning: session export failed; raw events are preserved.' >&2
fi

python3 - "$AUDIT_DIR/agent_events.jsonl" "$AUDIT_DIR/literature_gateway.log" <<'PY_EVENTS'
import json
import sys
from pathlib import Path

events_file, gateway_file = map(Path, sys.argv[1:])
events = [json.loads(line) for line in events_file.read_text().splitlines() if line.strip()]
tool_events = [e for e in events if e.get('type') == 'tool_use']
print('Captured events:', len(events))
print('Parent-session tool events:', len(tool_events))
for agent in ('tcr-ma-biology', 'tcr-ma-statistics'):
    matches = [e for e in tool_events
               if e.get('part', {}).get('tool') == 'subagent'
               and e.get('part', {}).get('state', {}).get('input', {}).get('agent') == agent]
    completed = sum(e.get('part', {}).get('state', {}).get('status') == 'completed'
                    for e in matches)
    print(f'{agent} delegated: {len(matches)}, completed: {completed}')

searches = []
for line in gateway_file.read_text(errors='replace').splitlines():
    try:
        event = json.loads(line)
    except json.JSONDecodeError:
        continue
    if event.get('event') == 'search':
        searches.append(event)
print('Europe PMC searches recorded by gateway:', len(searches))
for event in searches:
    print('  Query:', event.get('query'), '| IDs:', event.get('ids'))
if not searches:
    print('WARNING: Europe PMC scientific usage NOT verified.')
if not all(any(e.get('part', {}).get('tool') == 'subagent'
                   and e.get('part', {}).get('state', {}).get('input', {}).get('agent') == name
                   and e.get('part', {}).get('state', {}).get('status') == 'completed'
                   for e in tool_events)
               for name in ('tcr-ma-biology', 'tcr-ma-statistics')):
    print('WARNING: both specialist delegations NOT verified as completed.')
print('Inspect captured output to assess actual scientific collaboration.')
PY_EVENTS
printf 'Audit preserved: %s\n' "$AUDIT_DIR"
