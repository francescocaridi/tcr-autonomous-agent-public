
#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# TCR OpenCode - Docker launcher (Phase 4C diagnostic version)
# Checks isolation, project-scoped agent discovery and permissions.
# Does not start a scientific agent run.
# ============================================================

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ROOT="$REPO_ROOT/experiment_v0_1"
EXP="${1:-}"

case "$EXP" in
  0.1)
    PROTOCOL="experiment_0_1.md"
    DATA_NAME="experiment_0_1_input"
    OUT_NAME="experiment_0_1"
    ;;
  0.2a)
    PROTOCOL="experiment_0_2_web.md"
    DATA_NAME="experiment_0_2_input"
    OUT_NAME="experiment_0_2"
    ;;
  0.2b)
    PROTOCOL="experiment_0_2.md"
    DATA_NAME="experiment_0_2_input"
    OUT_NAME="experiment_0_2"
    ;;
  *)
    echo "Usage: bash infra/run_agent.sh 0.1|0.2a|0.2b" >&2
    exit 2
    ;;
esac

# All conditions use the same verified subset without duplicating data.
INPUT="$ROOT/data/experiment_0_1_input"
AGENT="$REPO_ROOT/prompts/roles/tcr-scientist.md"
BACKGROUND="$REPO_ROOT/background/biological_background_v1.md"
PROTOCOL_FILE="$REPO_ROOT/protocols/single_agent/$PROTOCOL"

for file in "$INPUT/metadata.csv.gz" "$AGENT" "$BACKGROUND" "$PROTOCOL_FILE"; do
  if [[ ! -f "$file" ]]; then
    echo "ERROR: Missing required file: $file" >&2
    exit 1
  fi
done

RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)_${EXP//./_}_$$"
STAGE="$ROOT/staging/$RUN_ID"
WORK="$ROOT/work/runs/$RUN_ID"
RESULTS="$ROOT/results/runs/$RUN_ID"

mkdir -p \
  "$STAGE/.opencode/agents" \
  "$STAGE/background" \
  "$STAGE/protocols" \
  "$STAGE/data/$DATA_NAME" \
  "$STAGE/work" \
  "$STAGE/results" \
  "$WORK/$OUT_NAME" \
  "$RESULTS/$OUT_NAME"

# Remove staged copies on success or failure. Persist per-run work/results.
trap 'rm -rf -- "$STAGE"' EXIT

RUNTIME_AGENT="$STAGE/.opencode/agents/tcr-scientist.md"
cp "$AGENT" "$RUNTIME_AGENT"
cp "$BACKGROUND" "$STAGE/background/biological_background_v1.md"
cp "$PROTOCOL_FILE" "$STAGE/protocols/$PROTOCOL"

# Change only the staged agent copy, never the repository original.
python3 - "$RUNTIME_AGENT" "$EXP" <<'PY'
from pathlib import Path
import re
import sys

path = Path(sys.argv[1])
experiment = sys.argv[2]
content = path.read_text(encoding="utf-8")
web_effect = "deny" if experiment == "0.2b" else "allow"
steps = 80 if experiment == "0.1" else 30

for action, effect in (
    ("shell", "allow"),
    ("webfetch", web_effect),
    ("websearch", web_effect),
):
    pattern = (
        rf'(^  - action: {re.escape(action)}\n'
        rf'    resource: "\*"\n'
        rf'    effect: )(?:allow|deny|ask)(?=\n|$)'
    )
    content, count = re.subn(
        pattern,
        lambda match, replacement=effect: match.group(1) + replacement,
        content,
        flags=re.MULTILINE,
    )
    if count != 1:
        raise RuntimeError(f"Expected exactly one permission rule for {action}")

content, count = re.subn(r"(?m)^steps: \d+$", f"steps: {steps}", content)
if count != 1:
    raise RuntimeError("Expected exactly one steps field")

path.write_text(content, encoding="utf-8")
print(
    f"Agent config: experiment={experiment}, shell=allow, "
    f"web={web_effect}, steps={steps}"
)
PY

# Preliminary diagnostic test: no model calls or scientific analyses.
# Network access is disabled for every condition at this stage.
docker run --rm \
  --network none \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --pids-limit 128 \
  --memory 2g \
  --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=256m \
  --tmpfs /home/agent:rw,nosuid,uid=1000,gid=1000,mode=0700,size=256m \
  --mount "type=bind,src=$STAGE,dst=/workspace,readonly" \
  --mount "type=bind,src=$INPUT,dst=/workspace/data/$DATA_NAME,readonly" \
  --mount "type=bind,src=$WORK,dst=/workspace/work" \
  --mount "type=bind,src=$RESULTS,dst=/workspace/results" \
  --env "TCR_PROTOCOL=$PROTOCOL" \
  --env "TCR_DATA_NAME=$DATA_NAME" \
  --env "TCR_OUT_NAME=$OUT_NAME" \
  --env "TCR_EXP=$EXP" \
  --env "OPENCODE_CONFIG_DIR=/tmp/opencode-config" \
  tcr-opencode:2.0.18 bash -c '
    set -eu
    cd /workspace

    # OpenCode writes service files to its config directory.
    # This writable copy is ONLY for diagnostics, not a final security boundary.
    # Keep OpenCode runtime files separate from the read-only agent definition.
    mkdir -p /tmp/opencode-config

    test -r "/workspace/protocols/$TCR_PROTOCOL"
    test -r "/workspace/data/$TCR_DATA_NAME/metadata.csv.gz"
    test -r /workspace/background/biological_background_v1.md
    test -r /workspace/.opencode/agents/tcr-scientist.md
    test ! -e /workspace/researcher_only
    test ! -e /workspace/.git
    echo "Authorized file access: OK"

    test ! -w "/workspace/protocols/$TCR_PROTOCOL"
    test ! -w "/workspace/data/$TCR_DATA_NAME/metadata.csv.gz"
    test ! -w /workspace/.opencode/agents/tcr-scientist.md
    test ! -e /var/run/docker.sock

    if (printf "write_probe\n" >> "/workspace/protocols/$TCR_PROTOCOL") 2>/dev/null; then
      echo "ERROR: Staged protocol is writable." >&2
      exit 1
    fi
    echo "Filesystem restrictions: OK"

    touch "/workspace/work/$TCR_OUT_NAME/mount_check"
    touch "/workspace/results/$TCR_OUT_NAME/mount_check"
    echo "Mounts and basic permissions: OK"

    # --------------------------------------------------------
    # Phase 4D.1 - Verify runtime filesystem boundaries
    # --------------------------------------------------------

    echo "=== FILESYSTEM ISOLATION TEST ==="

    for forbidden_path in \
      /workspace/researcher_only \
      /workspace/.git \
      /workspace/work/runs \
      /workspace/results/runs \
      /var/run/docker.sock
    do
      if test -e "$forbidden_path"; then
        echo "ERROR: Restricted path is accessible: $forbidden_path" >&2
        exit 1
      fi
    done

    echo "Restricted paths: OK"

    # Verify that the staged agent definition is protected.
if test -w /workspace/.opencode/agents/tcr-scientist.md; then
  echo "ERROR: Staged agent definition is writable." >&2
  exit 1
fi

# No duplicate agent definition should exist in writable config.
if test -e /tmp/opencode-config/agents/tcr-scientist.md; then
  echo "ERROR: Writable agent definition detected." >&2
  exit 1
fi

echo "Staged agent definition protection: OK"

    echo "OpenCode: $(opencode --version)"
    echo "Python: $(python --version)"

    # Preserve the initialization order of the last successful discovery test.
    # These commands do not invoke the scientific model.
    opencode debug config > /tmp/opencode_debug_config.json
    opencode debug agents > /tmp/opencode_debug_agents.json

    echo "=== PROJECT-SCOPED AGENT DISCOVERY ==="
    if ! opencode api get \
      "/api/agent?location%5Bdirectory%5D=%2Fworkspace" \
      > /tmp/workspace_agents.json 2>/tmp/workspace_agents.err; then
      echo "ERROR: OpenCode agent API request failed." >&2
      cat /tmp/workspace_agents.err >&2
      exit 1
    fi

    # Parse the documented JSON response rather than matching fragile text.
    python3 - <<PY
import json
import os
import sys

with open("/tmp/workspace_agents.json", encoding="utf-8") as handle:
    response = json.load(handle)

location = response.get("location") or {}
agents = response.get("data")
if not isinstance(agents, list):
    sys.exit("ERROR: Agent API returned no valid data array")

ids = [item.get("id") for item in agents if isinstance(item, dict)]
print("API project directory:", location.get("directory"))
print("Agent IDs:", ", ".join(str(value) for value in ids))

if location.get("directory") != "/workspace":
    sys.exit("ERROR: Agent API used an unexpected project directory")

agent = next((item for item in agents if item.get("id") == "tcr-scientist"), None)
if agent is None:
    sys.exit("ERROR: Custom agent tcr-scientist not recognized")

if agent.get("mode") != "primary":
    sys.exit("ERROR: Custom agent mode is not primary")

rules = agent.get("permissions", [])
if not isinstance(rules, list):
    sys.exit("ERROR: Missing agent permission rules")

def last_effect(action):
    matches = [
        rule.get("effect")
        for rule in rules
        if isinstance(rule, dict)
        and rule.get("action") in ("*", action)
        and rule.get("resource") == "*"
    ]
    return matches[-1] if matches else None

expected_web = "deny" if os.environ["TCR_EXP"] == "0.2b" else "allow"
for action, expected in (
    ("shell", "allow"),
    ("webfetch", expected_web),
    ("websearch", expected_web),
):
    actual = last_effect(action)
    print(f"Agent permission {action}: {actual}")
    if actual != expected:
        sys.exit(f"ERROR: Expected {action}={expected}, got {actual}")

print("Custom agent tcr-scientist recognized: OK")
print("Declared agent permissions: OK")
PY
  '

echo "Run check ID: $RUN_ID"
echo "Work directory: $WORK"
echo "Results directory: $RESULTS"
