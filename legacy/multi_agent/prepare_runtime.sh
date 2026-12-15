#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ROOT="$REPO_ROOT/experiment_v0_1/multiagent_v0"
EXP_ROOT="$REPO_ROOT/experiment_v0_1"
STAGE="$(mktemp -d /tmp/tcr-ma-stage.XXXXXX)"

trap 'rm -rf "$STAGE"' EXIT

mkdir -p \
  "$STAGE/.opencode/agents" \
  "$STAGE/tools" \
  "$STAGE/protocols" \
  "$STAGE/background" \
  "$STAGE/work/coordination" \
  "$STAGE/work/biology" \
  "$STAGE/work/statistics" \
  "$STAGE/results/coordination" \
  "$STAGE/results/biology" \
  "$STAGE/results/statistics"

cp "$REPO_ROOT/framework/config/opencode.json" "$STAGE/opencode.json"

for name in \
  tcr-ma-coordinator \
  tcr-ma-biology \
  tcr-ma-statistics \
  tcr-ma-reviewer
do
  cp \
    "$REPO_ROOT/prompts/roles/$name.md" \
    "$STAGE/.opencode/agents/$name.md"
done

cp \
  "$REPO_ROOT/protocols/multi_agent/multiagent_pilot_v0.md" \
  "$STAGE/protocols/multiagent_pilot_v0.md"

cp \
  "$REPO_ROOT/background/biological_background_v1.md" \
  "$STAGE/background/biological_background_v1.md"

cp \
  "$REPO_ROOT/framework/tools/literature/literature_mcp.py" \
  "$STAGE/tools/literature_mcp.py"

echo "=== STAGED RUNTIME ==="
find "$STAGE" -type f -printf '%P\n' | sort

echo
echo "=== DOCKER AGENT DISCOVERY ==="

docker run --rm -i \
  --network none \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=64m \
  --tmpfs /home/agent:rw,nosuid,uid=1000,gid=1000,mode=0700,size=128m \
  --mount "type=bind,src=$STAGE,dst=/workspace,readonly" \
  --mount "type=bind,src=$STAGE/work,dst=/workspace/work" \
  --mount "type=bind,src=$STAGE/results,dst=/workspace/results" \
  --workdir /workspace \
  --env HOME=/home/agent \
  --env XDG_DATA_HOME=/home/agent/.local/share \
  --env XDG_CONFIG_HOME=/home/agent/.config \
  --env XDG_CACHE_HOME=/home/agent/.cache \
  --env OPENCODE_CONFIG=/workspace/opencode.json \
  tcr-opencode-ma:2.0.18-rg \
  python3 - <<'PY'
import json
import subprocess

def run(*args):
    return subprocess.run(
        args,
        capture_output=True,
        text=True,
        check=True
    ).stdout

from pathlib import Path

for relative in (
    "work/coordination",
    "work/biology",
    "work/statistics",
    "results/coordination",
    "results/biology",
    "results/statistics",
):
    probe = Path("/workspace") / relative / ".write_test"
    probe.write_text("ok")
    probe.unlink()

print("Docker output directories: WRITABLE")

try:
    Path("/workspace/.readonly_test").write_text("test")
except OSError:
    print("Docker project root: READ-ONLY")
else:
    raise RuntimeError("Project root unexpectedly writable")

run("opencode", "debug", "config")
run("opencode", "debug", "agents")

response = json.loads(run(
    "opencode", "api", "get",
    "/api/agent?location%5Bdirectory%5D=%2Fworkspace"
))

agents = {
    a["id"]: a
    for a in response.get("data", [])
}

expected = {
    "tcr-ma-coordinator": "primary",
    "tcr-ma-biology": "subagent",
    "tcr-ma-statistics": "subagent",
    "tcr-ma-reviewer": "subagent",
}

failed = False

for name, mode in expected.items():
    agent = agents.get(name)
    ok = agent is not None and agent.get("mode") == mode
    print(f"{name}: {'OK' if ok else 'FAILED'}")
    failed |= not ok

if failed:
    raise SystemExit("Agent discovery failed")

print("DOCKER MULTI-AGENT DISCOVERY PASSED")
PY
