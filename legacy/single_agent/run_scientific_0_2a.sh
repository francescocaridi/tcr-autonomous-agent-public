#!/usr/bin/env bash
set -euo pipefail

# Scientific discovery pilot: Experiment 0.2A, web-enabled condition.
# Derived from Experiment 0.1. Preserve the original launcher unchanged.

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ROOT="$REPO_ROOT/experiment_v0_1"
MODEL="opencode/deepseek-v4.1-flash-free"
IMAGE="tcr-opencode:2.0.18"
RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)_0_2a_deepseek_$$"

INPUT="$ROOT/data/experiment_0_2_input"
AGENT="$REPO_ROOT/prompts/roles/tcr-scientist.md"
PROTOCOL="$REPO_ROOT/protocols/single_agent/experiment_0_2a_web.md"
BACKGROUND="$REPO_ROOT/background/biological_background_v1.md"
LAUNCHER="${BASH_SOURCE[0]}"

STAGE="$ROOT/staging/$RUN_ID"
WORK="$ROOT/work/runs/$RUN_ID"
RESULTS="$ROOT/results/runs/$RUN_ID"
AUDIT_ROOT="${TCR_AUDIT_ROOT:-$HOME/tcr_opencode_audit}"
SUPERVISOR="$REPO_ROOT/framework/audit/audit_supervisor.sh"

for file in \
  "$INPUT/metadata.csv.gz" \
  "$AGENT" \
  "$PROTOCOL" \
  "$BACKGROUND" \
  "$SUPERVISOR"; do
  if [[ ! -f "$file" ]]; then
    echo "Missing required file: $file" >&2
    exit 1
  fi
done

mkdir -p \
  "$STAGE/.opencode/agents" \
  "$STAGE/protocols" \
  "$STAGE/background" \
  "$STAGE/data/experiment_0_2_input" \
  "$STAGE/work" \
  "$STAGE/results" \
  "$WORK/experiment_0_2a" \
  "$RESULTS/experiment_0_2a"

trap 'rm -rf -- "$STAGE"' EXIT

cp "$AGENT" "$STAGE/.opencode/agents/tcr-scientist.md"
cp "$PROTOCOL" "$STAGE/protocols/experiment_0_2a_web.md"
cp "$BACKGROUND" "$STAGE/background/biological_background_v1.md"

# Change only the staged agent definition; leave the original untouched.
python3 - "$STAGE/.opencode/agents/tcr-scientist.md" "$MODEL" <<'PY'
import re
import sys
from pathlib import Path

path = Path(sys.argv[1])
model = sys.argv[2]
text = path.read_text(encoding="utf-8")

text, count = re.subn(r"(?m)^model: .+$", f"model: {model}", text)
assert count == 1, "Expected exactly one model field"

# OpenCode agent steps are configured in YAML frontmatter, not via CLI flags.
if re.search(r"(?m)^steps:\s*\d+\s*$", text):
    text, count = re.subn(r"(?m)^steps:\s*\d+\s*$", "steps: 30", text)
    assert count == 1, "Expected at most one steps field"
else:
    text = text.replace(f"model: {model}\n", f"model: {model}\nsteps: 30\n", 1)

for action in ("shell", "webfetch", "websearch"):
    pattern = (
        rf'(^  - action: {action}\n'
        rf'    resource: "\*"\n'
        rf'    effect: )(deny|allow|ask)(?=\n|$)'
    )
    text, count = re.subn(
        pattern,
        lambda match: match.group(1) + "allow",
        text,
        flags=re.MULTILINE,
    )
    assert count == 1, f"Missing permission: {action}"

path.write_text(text, encoding="utf-8")
PY

cat > "$STAGE/launch_prompt.txt" <<'PROMPT'
Execute Experiment 0.2A as an autonomous scientific discovery investigation.

Authoritative scientific protocol:
  /workspace/protocols/experiment_0_2a_web.md

Biological background:
  /workspace/background/biological_background_v1.md

Authorized input data:
  /workspace/data/experiment_0_2_input/

Write code and temporary analysis files only under:
  /workspace/work/experiment_0_2a/

Write scientific results and reports only under:
  /workspace/results/experiment_0_2a/

Read the complete protocol and biological background before beginning.
Independently choose hypotheses and analyses; do not reproduce a
predefined analysis from an earlier experiment.

Before executing each scientific analysis, record the hypothesis,
rationale and analysis plan. Preserve the chronological decisions.

The web may be consulted only under the protocol's restrictions.
Record consulted sources, or explicitly report that none were used.
Do not access previous experiments or unauthorized data.

Respect the limit of five scientific cycles and 30 OpenCode steps.
Reserve enough steps to write experiment_log.md, external_sources_log.md
and final_summary.md before ending. Stop early if further work is not
scientifically justified or the remaining budget is insufficient.
Negative and inconclusive findings are legitimate outcomes.
PROMPT

# Extract the session ID from the independently captured event stream.
cat > "$STAGE/extract_session.py" <<'PY'
import json
import sys

session_id = None
with open(sys.argv[1], encoding="utf-8", errors="replace") as f:
    for line in f:
        try:
            event = json.loads(line)
        except ValueError:
            continue
        if isinstance(event, dict):
            candidate = event.get("sessionID")
            if isinstance(candidate, str) and candidate:
                session_id = candidate
print(session_id or "")
PY

# Executed inside Docker. Retain OpenCode state until session export.
cat > "$STAGE/execute_run.sh" <<'SH'
#!/usr/bin/env bash
set -uo pipefail

cd /workspace
mkdir -p /tmp/opencode-config

opencode run --standalone \
  --agent tcr-scientist \
  --model opencode/deepseek-v4.1-flash-free \
  --format json \
  --title "TCR Experiment 0.2A - $TCR_RUN_ID" \
  "$(cat /workspace/launch_prompt.txt)" \
  | tee /tmp/tcr_events.jsonl

statuses=("${PIPESTATUS[@]}")
model_status="${statuses[0]}"
tee_status="${statuses[1]}"

session_id="$(python3 /workspace/extract_session.py /tmp/tcr_events.jsonl)"
if [[ -z "$session_id" ]]; then
  echo "ERROR: No session ID found in events." >&2
  exit 72
fi

printf '%s\n' "$session_id" \
  > /workspace/results/experiment_0_2a/session_id.txt

opencode session export --standalone "$session_id" \
  > /workspace/results/experiment_0_2a/session_export.json
export_status=$?

if (( model_status != 0 )); then
  exit "$model_status"
fi
if (( tee_status != 0 || export_status != 0 )); then
  echo "ERROR: Event capture or session export failed." >&2
  exit 73
fi
SH

echo "Run ID: $RUN_ID"
echo "Model: $MODEL"
echo "Protocol: Experiment 0.2A (web-enabled)"
echo "Audit root: $AUDIT_ROOT"

# The audit supervisor runs on WSL, outside the scientific agent container.
set +e
bash "$SUPERVISOR" "$AUDIT_ROOT" "$RUN_ID" -- \
  docker run --rm \
    --network bridge \
    --read-only \
    --cap-drop ALL \
    --security-opt no-new-privileges \
    --pids-limit 128 \
    --memory 2g \
    --user 1000:1000 \
    --tmpfs /tmp:rw,nosuid,size=256m \
    --tmpfs /home/agent:rw,nosuid,uid=1000,gid=1000,mode=0700,size=256m \
    --mount "type=bind,src=$STAGE,dst=/workspace,readonly" \
    --mount "type=bind,src=$INPUT,dst=/workspace/data/experiment_0_2_input,readonly" \
    --mount "type=bind,src=$WORK,dst=/workspace/work" \
    --mount "type=bind,src=$RESULTS,dst=/workspace/results" \
    --env HOME=/home/agent \
    --env OPENCODE_CONFIG_DIR=/tmp/opencode-config \
    --env "TCR_RUN_ID=$RUN_ID" \
    --workdir /workspace \
    "$IMAGE" bash /workspace/execute_run.sh
run_status=$?
set -e

AUDIT_DIR="$AUDIT_ROOT/$RUN_ID"

if [[ -d "$AUDIT_DIR" ]]; then
  # Preserve exact runtime configuration and provenance on the host.
  cp "$STAGE/.opencode/agents/tcr-scientist.md" \
    "$AUDIT_DIR/runtime_agent.md"
  cp "$PROTOCOL" "$AUDIT_DIR/experiment_protocol.md"
  cp "$LAUNCHER" "$AUDIT_DIR/runtime_launcher.sh"

  {
    printf 'run_id=%s\n' "$RUN_ID"
    printf 'experiment=0.2a\n'
    printf 'experimental_condition=web_enabled\n'
    printf 'model=%s\n' "$MODEL"
    printf 'image=%s\n' "$IMAGE"
    printf 'agent_steps_max=30\n'
    printf 'scientific_cycles_max=5\n'
    printf 'git_commit=%s\n' "$(git -C "$REPO_ROOT" rev-parse HEAD)"
    date -u '+archived_at_utc=%Y-%m-%dT%H:%M:%SZ'
  } > "$AUDIT_DIR/run_metadata.txt"

  if [[ -s "$RESULTS/experiment_0_2a/session_export.json" ]]; then
    cp "$RESULTS/experiment_0_2a/session_export.json" \
      "$AUDIT_DIR/session_export.json"
  fi

  (
    cd "$AUDIT_DIR"
    for name in \
      runtime_agent.md \
      runtime_launcher.sh \
      experiment_protocol.md \
      run_metadata.txt \
      session_export.json; do
      if [[ -f "$name" ]]; then
        sha256sum "$name" >> manifest.sha256
      fi
    done
    sha256sum -c manifest.sha256
  )
fi

echo "Run ID: $RUN_ID"
echo "Work: $WORK"
echo "Results: $RESULTS"
echo "Audit: $AUDIT_DIR"

exit "$run_status"
