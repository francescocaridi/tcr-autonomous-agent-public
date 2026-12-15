#!/usr/bin/env bash
set -euo pipefail

# Multi-agent scientific pilot launcher (separate from historic single-agent runs).
# DEFAULT IS OFFLINE. Only --run invokes Claude.
MODE="${1:---check}"
case "$MODE" in
  --check|--run) ;;
  *) echo "Usage: bash $0 [--check|--run] [v0|v1|v2|v3]" >&2; exit 2 ;;
esac

PILOT_VERSION="${2:-v0}"
case "$PILOT_VERSION" in
  v0|v1|v2|v3) ;;
  *) echo "Unsupported pilot version: $PILOT_VERSION" >&2; exit 2 ;;
esac

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"    # multiagent_v0/infra
ROOT="$(cd "$HERE/.." && pwd)"                         # multiagent_v0
PROTOCOL_SOURCE="$ROOT/../../protocols/multi_agent/multiagent_pilot_${PILOT_VERSION}.md"
if [[ "$PILOT_VERSION" == v3 ]]; then
  PROMPT_SOURCE="$ROOT/../../prompts/investigations/scientific_pilot_prompt_v3.txt"
elif [[ "$PILOT_VERSION" == v2 ]]; then
  PROMPT_SOURCE="$ROOT/../../prompts/investigations/scientific_pilot_prompt_v2.txt"
elif [[ "$PILOT_VERSION" == v1 ]]; then
  PROMPT_SOURCE="$ROOT/../../prompts/investigations/scientific_pilot_prompt_v1.txt"
else
  PROMPT_SOURCE="$ROOT/../../prompts/investigations/scientific_pilot_prompt.txt"
fi

EXP_ROOT="$(cd "$ROOT/.." && pwd)"                     # experiment_v0_1
HISTORIC="$EXP_ROOT/infra/run_scientific_0_2c_web.sh"
SUPERVISOR="$EXP_ROOT/infra/audit_supervisor.sh"
STAGER="$HERE/stage_scientific_pilot.sh"
if [[ "$PILOT_VERSION" == v3 ]]; then
  INPUT="$EXP_ROOT/data/experiment_0_2_input"
  DATA_MOUNT="/workspace/data/benchmark_100"
elif [[ "$PILOT_VERSION" == v2 ]]; then
  INPUT="$HOME/tcr_airrml25_discovery_320"
  DATA_MOUNT="/workspace/data/discovery_320"
else
  INPUT="$EXP_ROOT/data/experiment_0_2_input"
  DATA_MOUNT="/workspace/data/experiment_0_2_input"
fi
MODEL="claude-opus-5-5"
IMAGE="tcr-opencode-ma:2.3.2-claude"

# Scientific Python environment: V2 and V3.
V2_BWRAP_ARGS=()
V2_CLAUDE_ARGS=()
if [[ "$PILOT_VERSION" == v2 || "$PILOT_VERSION" == v3 ]]; then
  V2_ENV="$HOME/tcr_science_v2_env"
  V2_CLAUDE_ARGS=(--add-dir "$V2_ENV")

  if [[ ! -x "$V2_ENV/bin/python" ]]; then
    echo "V2 scientific environment missing: $V2_ENV" >&2
    exit 1
  fi

  V2_BWRAP_ARGS=(
    --ro-bind "$V2_ENV" "$V2_ENV"
    --setenv PATH "$V2_ENV/bin:/usr/local/bin:/usr/bin:/bin"
    --setenv VIRTUAL_ENV "$V2_ENV"
    --setenv CLAUDE_CODE_DISABLE_BACKGROUND_TASKS 1
    --setenv BASH_DEFAULT_TIMEOUT_MS 1800000
    --setenv BASH_MAX_TIMEOUT_MS 3600000
    --setenv PYTHONDONTWRITEBYTECODE 1
    --setenv OPENBLAS_NUM_THREADS 2
    --setenv OMP_NUM_THREADS 2
  )
fi

AUDIT_ROOT="${TCR_AUDIT_ROOT:-$HOME/tcr_opencode_audit}"
if [[ "$PILOT_VERSION" == v3 ]]; then
  DEFAULT_MAX_RUNTIME_SECONDS=10800
  COORDINATOR_MAX_TURNS=72
elif [[ "$PILOT_VERSION" == v2 ]]; then
  DEFAULT_MAX_RUNTIME_SECONDS=7200
  COORDINATOR_MAX_TURNS=48
else
  DEFAULT_MAX_RUNTIME_SECONDS=5400
  COORDINATOR_MAX_TURNS=24
fi
MAX_RUNTIME_SECONDS="${TCR_MA_MAX_RUNTIME_SECONDS:-$DEFAULT_MAX_RUNTIME_SECONDS}"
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
MCP_PID=""
MONITOR_DIR=""

cleanup() {
  status=$?
  if [[ -n "$MCP_PID" ]]; then
    kill "$MCP_PID" 2>/dev/null || true
    wait "$MCP_PID" 2>/dev/null || true
  fi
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
mkdir -p "$STAGE/${DATA_MOUNT#/workspace/}" "$STAGE/work" "$STAGE/results"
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
assert f"steps: {20 if version in ('v1', 'v2', 'v3') else 8}" in reviewer
config = json.loads((stage / 'opencode.json').read_text())
assert config.get('default_agent') == 'tcr-ma-coordinator'
assert 'tcr_literature' in config.get('mcp', {}).get('servers', {})
expected = ('tcr-ma-coordinator', 'tcr-ma-biology', 'tcr-ma-statistics', 'tcr-ma-reviewer')
assert all((stage / '.opencode' / 'agents' / (name + '.md')).is_file() for name in expected)
with gzip.open(data / 'metadata.csv.gz', 'rt', newline='') as stream:
    reader = csv.DictReader(stream)
    assert set(reader.fieldnames or []) == {'repertoire_id', 'filename', 'label_positive'}
    rows = list(reader)
expected_total = 320 if version == 'v2' else 100
expected_class = 160 if version == 'v2' else 50
assert len(rows) == expected_total
assert len({row['repertoire_id'] for row in rows}) == expected_total
assert sum(row['label_positive'] == 'True' for row in rows) == expected_class
assert sum(row['label_positive'] == 'False' for row in rows) == expected_class
assert all(Path(row['filename']).name == row['filename'] and
           (data / row['filename']).is_file() for row in rows)
print('Scientific staging and dataset metadata: OK')
print('Holdout and historical results: NOT staged')
PY_CHECK

if [[ "$MODE" == --check ]]; then
  printf 'OFFLINE CHECK PASSED.\n'
  printf 'Model: %s\nImage: %s\n' "$MODEL" "$IMAGE"
  printf 'Dataset mount (future --run): %s -> %s (read-only)\n' "$INPUT" "$DATA_MOUNT"
  printf 'Outputs (future --run): %s/work|results/runs/<run_id>\n' "$ROOT"
  printf 'Run limit: %s seconds; agent step limits remain per session, not a global model-call cap.\n' "$MAX_RUNTIME_SECONDS"
  printf 'NO Docker containers, NO model calls, NO dataset analyses.\n'
  exit 0
fi

# Explicit --run requested. Persist scientific outputs even if inference fails.
mkdir -p "$WORK/coordination" "$WORK/biology" "$WORK/statistics" \
         "$RESULTS/coordination" "$RESULTS/biology" "$RESULTS/statistics"

# V3 continuation: recover the immutable scientific checkpoint.
# This block runs only after the explicit --run path has been entered.
[[ "$PILOT_VERSION" == "v3" ]] || {
  echo "Continuation supports only v3" >&2
  exit 2
}

python3 - "$ROOT" "$AUDIT_ROOT" "$WORK" "$RESULTS" <<'PY_RESTORE'
import hashlib
import json
import shutil
import sys
from pathlib import Path

root, audit, work, results = map(Path, sys.argv[1:])

parent = "20261128T113345Z_ma_scientific_2354"
manifest_path = (
    audit / "benchmark_evaluation" /
    "benchmark_v3_2354_checkpoint_manifest.json"
)

expected_manifest_sha = (
    "b3dcddf0b00115954fee229a8096154608f03b2971aa912c4ee8dd6c91b15be9"
)

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

if digest(manifest_path) != expected_manifest_sha:
    raise SystemExit("STOP: checkpoint manifest hash mismatch")

manifest = json.loads(manifest_path.read_text())

if manifest.get("source_run_id") != parent:
    raise SystemExit("STOP: unexpected checkpoint source")

if manifest.get("scientific_status", {}).get("cycle_2_real_labels") != "not executed":
    raise SystemExit("STOP: unexpected Cycle 2 status")

records = manifest["files"]

if len(records) != 67:
    raise SystemExit("STOP: unexpected checkpoint file count")

sources = {
    "work": root / "work/runs" / parent,
    "results": root / "results/runs" / parent,
}
destinations = {
    "work": work,
    "results": results,
}

actual = set()

for group, src_root in sources.items():
    for path in src_root.rglob("*"):
        if path.is_symlink():
            raise SystemExit(f"STOP: checkpoint symlink: {path}")
        if path.is_file():
            actual.add(f"{group}/{path.relative_to(src_root).as_posix()}")

if actual != set(records):
    raise SystemExit("STOP: checkpoint file inventory changed")

for key, record in sorted(records.items()):
    group, relative = key.split("/", 1)
    rel = Path(relative)

    if group not in sources or rel.is_absolute() or ".." in rel.parts:
        raise SystemExit(f"STOP: invalid checkpoint path: {key}")

    src = sources[group] / rel
    dst = destinations[group] / rel

    if digest(src) != record["sha256"]:
        raise SystemExit(f"STOP: source hash mismatch: {key}")

    if src.stat().st_size != record["bytes"]:
        raise SystemExit(f"STOP: source size mismatch: {key}")

    if dst.exists():
        raise SystemExit(f"STOP: destination already exists: {dst}")

    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)

    if digest(dst) != record["sha256"]:
        raise SystemExit(f"STOP: copied hash mismatch: {key}")

required = [
    "results/coordination/continuation_provenance.json",
    "results/coordination/08_reviewer_cycle1_results_review.md",
    "results/coordination/final_scientific_report.md",
    "results/statistics/02_cycle1_primary/results.json",
    "results/statistics/02_cycle1_primary/cycle1_results_report.md",
    "results/biology/02_cycle1_interpretation_and_cycle2_hypothesis.md",
    "work/coordination/continuation_log.md",
]

for key in required:
    if key not in records:
        raise SystemExit(f"STOP: required checkpoint file missing: {key}")

additional_required = [
    "results/coordination/continuation2_provenance.json",
    "results/statistics/02_cycle1_primary/cycle1_erratum_D8_corrections.md",
    "results/statistics/03_cycle2_design/design_preregistration_cycle2.md",
    "results/statistics/03_cycle2_design/freeze_manifest_cycle2.json",
    "results/statistics/03_cycle2_design/power_simulation_cycle2.json",
    "work/statistics/03_cycle2/c2_core.py",
    "work/statistics/03_cycle2/c2_run.py",
    "work/coordination/continuation2_log.md",
]

for key in additional_required:
    if key not in records:
        raise SystemExit(f"STOP: missing scientific artifact: {key}")

if "results/statistics/04_cycle2_primary/cycle2_results.json" in records:
    raise SystemExit("STOP: Cycle 2 real-label results already exist")

provenance = {
    "kind": "scientific_continuation_3",
    "source_run": parent,
    "original_parent": "20261127T152217Z_ma_scientific_4509",
    "checkpoint_manifest_sha256": expected_manifest_sha,
    "checkpoint_files": len(records),
    "completed_delegations": [1, 2, 3, 6, 7, 8, 9, 11, 12],
    "interrupted_delegations": [4, 5, 10, 13],
    "cycle_1": "executed and reviewed; erratum available",
    "cycle_2_design": "frozen; simulations completed",
    "cycle_2_reviewer": "D13 incomplete",
    "cycle_2_real_labels": "not executed",
    "independent_replication": False,
}

path = results / "coordination/continuation3_provenance.json"
path.parent.mkdir(parents=True, exist_ok=True)

if path.exists():
    raise SystemExit("STOP: continuation 2 provenance already exists")

path.write_text(json.dumps(provenance, indent=2) + "\n")

print("Continuation checkpoint copied and SHA-256 verified")
print("Files recovered:", len(records))
print("Parent run:", parent)
PY_RESTORE

# Replace only the staged prompt, never the frozen source protocol.
python3 - "$STAGE/scientific_pilot_prompt.txt" <<'PY_CONT_PROMPT'
from pathlib import Path
import sys

path = Path(sys.argv[1])
original = path.read_text()

old_boundary = (
    "Do not access any historical results or the reserved holdout."
)

if original.count(old_boundary) != 1:
    raise SystemExit("STOP: original prompt boundary unexpected")

original = original.replace(
    old_boundary,
    "Do not access any OTHER historical results or the reserved "
    "holdout. The explicitly recovered V3 parent checkpoint is "
    "the sole permitted exception.",
    1,
)

prefix = """V3 SCIENTIFIC CONTINUATION 3 - FINALISATION

This continues the same V3 investigation, not an independent
benchmark or replication.

Restored source:
20261128T113345Z_ma_scientific_2354

Original investigation:
20261127T152217Z_ma_scientific_4509

The launcher has restored 67 hash-verified files.
Preserve every inherited file unchanged.

SCIENTIFIC STATE

Cycle 1:
- H1/H3 primary analyses completed.
- All primary tests were null after Holm correction.
- Reviewer D8 assessed the results.
- A separate Cycle 1 erratum was produced in D11.
- Do not rerun Cycle 1 or rewrite inherited results.

Cycle 2:
- Biology proposed H2'.
- Statistics D12 completed the design, simulations,
  random-label rehearsal and freeze.
- The frozen design and code are in the recovered checkpoint.
- Reviewer D13 was interrupted by a Claude usage limit.
- No Cycle 2 real-label test has been executed.

FIRST ACTIONS

Read:
1. work/coordination/continuation2_log.md
2. results/coordination/continuation3_provenance.json
3. results/statistics/03_cycle2_design/design_preregistration_cycle2.md
4. results/statistics/03_cycle2_design/freeze_manifest_cycle2.json
5. results/statistics/03_cycle2_design/power_simulation_cycle2.json
6. results/statistics/02_cycle1_primary/cycle1_erratum_D8_corrections.md

PRIORITY 1: COMPLETE THE PRE-RESULTS REVIEW

Delegate a focused, independent methodological and implementation
review to the Reviewer.

The interrupted D13 did not deliver a GO or NO-GO.
Do not treat its partial handback as approval.

Inspect frozen c2_core.py and c2_run.py, the preregistration,
permutation/minP inference, feature construction, adjustment,
simulation evidence and interpretation rules.

Specific questions worth checking, without prejudging the review:
- Does the implementation match the frozen design?
- Are repertoire-label permutations and minP valid?
- Are exchangeability assumptions and confounding qualified?
- Does P4adj have an appropriately limited interpretation?
- Do automatic interpretation flags match the preregistration?
  In particular check the dense_shift flag.
- Are the candidate-level and Monte Carlo claims correct?

Produce an explicit written GO, GO WITH NON-BLOCKING CORRECTIONS,
or NO-GO, with evidence and reasons.

CRITICAL GATE

Do NOT execute Cycle 2 with real labels before this review.

If a substantive defect invalidates the frozen primary analysis,
do not silently patch the frozen code and run it.
Document the defect and stop the real-label analysis.
A corrected protocol would be a separate, explicitly versioned
exploratory analysis requiring a new decision.

If the reviewer approves the frozen primary analysis, the
Coordinator may authorise its exact real-label execution.

PRIORITY 2: EXECUTE H2' IF APPROVED

Use the frozen c2_run.py and c2_core.py unchanged,
with B=9999 as specified in the preregistration.
Do not tune parameters or inspect real-label results beforehand.

Do not rerun simulations or the random-label rehearsal unless
a specific issue makes it scientifically necessary.
The execution is expected to be computationally feasible.

PRIORITY 3: REVIEW AND FINAL SYNTHESIS

Obtain a critical Reviewer assessment of any real-label results.
Separate validity of computation from validity of interpretation.
Use preregistered interpretation rules, not just automatic flags.

Produce a conclusive report covering the investigation,
the completed experiments, null findings, limitations,
reviewer findings, unresolved questions and reproducibility.

This is an exploratory benchmark on previously explored data.
No independent validation or confirmed disease signature.
The holdout remains excluded.

RESOURCE MANAGEMENT

There have been 13 specialist delegation attempts across the
earlier sessions, including interrupted attempts.
The original cumulative maximum is 25.
Do not spend delegations merely to exhaust the allowance.

Complete the existing scientific investigation rather than
opening new cycles. Do not initiate Cycle 3.
Preserve enough capacity for review and final synthesis.

OPERATIONAL RULES

- Prefer saved Python scripts over python -c or heredocs.
- Avoid shell environment-assignment prefixes.
- Keep sandbox and network restrictions unchanged.
- Do not bypass permission denials.
- Write new outputs under new filenames only.
- Do not change inherited checkpoint artifacts.
- Do not access historical runs beyond the restored checkpoint.
- Do not access the reserved holdout.

The original scientific protocol and specialist roles otherwise
remain in effect.
"""

path.write_text(prefix + "\n\n" + original)
print("Continuation prompt prepared")
PY_CONT_PROMPT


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

# Prepare private temporary OpenCode state for Claude Agent.
# Claude authentication will be configured separately.
STATE="$(mktemp -d /tmp/tcr-ma-claude-state.XXXXXXXX)"
chmod 700 "$STATE"

# The agent has no direct internet path. Provider and scientific literature
# access go through separate dual-homed sidecars.
docker network create --driver bridge --internal "$NETWORK" >/dev/null

docker run -d \
  --name "$PROXY" --network "$NETWORK" --network-alias tcr-proxy \
  --read-only --cap-drop ALL --security-opt no-new-privileges \
  --pids-limit 64 --memory 128m --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=16m \
  --mount "type=bind,src=$STAGE/provider_proxy.py,dst=/proxy.py,readonly" \
  --env TCR_ALLOWED_HOSTS=opencode.ai,models.dev,models.opencode.ai,api.anthropic.com,claude.ai,claude.com,platform.claude.com \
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

# The Docker MCP bridge runs on the host side of Bubblewrap.
# Claude connects only to a restricted Unix socket.
cat > "$STAGE/claude_mcp_host_bridge.sh" <<'SH_MCP_BRIDGE'
#!/usr/bin/env bash
set -euo pipefail

exec docker run --rm -i \
  --network "$TCR_MCP_NETWORK" \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --pids-limit 32 \
  --memory 128m \
  --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=16m \
  --mount "type=bind,src=$TCR_MCP_SOURCE,dst=/mcp.py,readonly" \
  "$TCR_MCP_IMAGE" python3 -u /mcp.py
SH_MCP_BRIDGE

chmod 700 "$STAGE/claude_mcp_host_bridge.sh"

MCP_SOCKET="$STATE/literature.sock"

TCR_MCP_NETWORK="$NETWORK" \
TCR_MCP_SOURCE="$STAGE/tools/literature_mcp.py" \
TCR_MCP_IMAGE="$IMAGE" \
  socat \
    "UNIX-LISTEN:$MCP_SOCKET,fork,mode=0600" \
    "EXEC:$STAGE/claude_mcp_host_bridge.sh,pipes" \
    2>"$STATE/mcp_bridge.log" &

MCP_PID=$!

for attempt in {1..30}; do
  [[ -S "$MCP_SOCKET" ]] && break
  sleep 0.1
done

[[ -S "$MCP_SOCKET" ]] || {
  echo "Claude MCP socket failed to start" >&2
  exit 1
}

python3 - "$STAGE/claude_mcp.json" <<'PY_CLAUDE_MCP_CONFIG'
import json
import sys
from pathlib import Path

config = {
    "mcpServers": {
        "tcr_literature": {
            "type": "stdio",
            "command": "socat",
            "args": [
                "-",
                "UNIX-CONNECT:/run/tcr/literature.sock"
            ]
        }
    }
}

Path(sys.argv[1]).write_text(
    json.dumps(config, indent=2) + "\n"
)
PY_CLAUDE_MCP_CONFIG

echo "Claude MCP bridge: configured"

# Prepare Claude Code agents and settings from the existing sources.
[[ -x "$HOME/.local/bin/claude" ]] || {
  echo "Claude Code executable missing" >&2
  exit 1
}
[[ -d "$HOME/.claude" && -f "$HOME/.claude.json" ]] || {
  echo "WSL Claude login missing" >&2
  exit 1
}

python3 "$HERE/prepare_claude_runtime.py" "$STAGE/claude_runtime" "$PILOT_VERSION"
cp "$HERE/claude_runtime_settings.json"    "$STAGE/claude_runtime_settings.json"

printf 'SCIENTIFIC PILOT RUN ID: %s\n' "$RUN_ID"
printf 'Audit directory: %s/%s\n' "$AUDIT_ROOT" "$RUN_ID"
printf 'Persistent work: %s\nPersistent results: %s\n' "$WORK" "$RESULTS"
printf 'No holdout or historical results are mounted.\n'
printf 'Wall-clock timeout: %s seconds. This is NOT a hard token or request cap.\n' "$MAX_RUNTIME_SECONDS"

mkdir -p -- "$AUDIT_ROOT"
# Docker-agent resource monitoring does not apply to WSL Claude Code.
# The audit supervisor still captures events and process exit status.

set +e
timeout --signal=TERM --kill-after=20s "${MAX_RUNTIME_SECONDS}s" \
  bash "$SUPERVISOR" "$AUDIT_ROOT" "$RUN_ID" -- \
    bwrap --die-with-parent \
      --unshare-pid \
      --tmpfs / \
      --ro-bind /usr /usr \
      --ro-bind /etc /etc \
      --dir /mnt \
      --dir /mnt/wsl \
      --ro-bind "$(readlink -f /etc/resolv.conf)" /mnt/wsl/resolv.conf \
      --symlink usr/bin /bin \
      --symlink usr/lib /lib \
      --symlink usr/lib64 /lib64 \
      --dev-bind /dev /dev \
      --proc /proc \
      --tmpfs /tmp \
      --dir /home \
      --dir "$HOME" \
      "${V2_BWRAP_ARGS[@]}" \
      --dir /opt \
      --ro-bind "$(readlink -f "$HOME/.local/bin/claude")" /opt/claude \
      --dir /run \
      --bind "$STATE" /run/tcr \
      --dir /workspace \
      --ro-bind "$STAGE" /workspace \
      --ro-bind "$INPUT" "$DATA_MOUNT" \
      --bind "$WORK" /workspace/work \
      --bind "$RESULTS" /workspace/results \
      --bind "$HOME/.claude" "$HOME/.claude" \
      --bind "$HOME/.claude.json" "$HOME/.claude.json" \
      --chdir /workspace \
      --setenv DISABLE_AUTOUPDATER 1 \
      /opt/claude --restricted -p \
        "${V2_CLAUDE_ARGS[@]}" \
        --agent tcr-ma-coordinator \
        --agents /workspace/claude_runtime/agents.json \
        --model "$MODEL" \
        --effort xhigh \
        --max-turns "$COORDINATOR_MAX_TURNS" \
        --tools "Agent,Read,Grep,Glob,Write,Edit,Bash" \
        --settings /workspace/claude_runtime_settings.json \
        --strict-mcp-config \
        --mcp-config /workspace/claude_mcp.json \
        --permission-mode acceptEdits \
        --no-session-persistence \
        --output-format stream-json \
        --forward-subagent-text \
        --verbose \
        "$(cat "$STAGE/scientific_pilot_prompt.txt")"
run_status=$?
set -e

AUDIT_DIR="$AUDIT_ROOT/$RUN_ID"
mkdir -p "$AUDIT_DIR"
cp "$STAGE/opencode.json" "$AUDIT_DIR/runtime_opencode_config.json"
cp "$STAGE/claude_runtime/agents.json" "$AUDIT_DIR/runtime_claude_agents.json"
cp "$STAGE/claude_runtime_settings.json" "$AUDIT_DIR/runtime_claude_settings.json"
cp "$STAGE/claude_mcp.json" "$AUDIT_DIR/runtime_claude_mcp.json"
cp "$HERE/prepare_claude_runtime.py" "$AUDIT_DIR/runtime_claude_adapter.py"
cp "$STAGE/scientific_pilot_prompt.txt" "$AUDIT_DIR/scientific_pilot_prompt.txt"
cp "$STAGE/protocols/multiagent_pilot_${PILOT_VERSION}.md" "$AUDIT_DIR/experiment_protocol.md"
cp "$STAGE"/.opencode/agents/tcr-ma-*.md "$AUDIT_DIR/"
cp "$HERE/run_scientific_continuation3_v3.sh" "$AUDIT_DIR/runtime_launcher.sh"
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
  sha256sum runtime_claude_agents.json runtime_claude_settings.json \
    runtime_claude_mcp.json runtime_claude_adapter.py >> manifest.sha256
)

# Claude stream-json events are preserved by the audit supervisor.
# Session persistence is disabled for this pilot.

printf 'Run exit status: %s\n' "$run_status"
printf 'Audit preserved: %s\n' "$AUDIT_DIR"
printf 'Scientific work preserved: %s\n' "$WORK"
printf 'Scientific results preserved: %s\n' "$RESULTS"
if (( run_status == 124 )); then
  echo 'WARNING: wall-clock limit reached; do not automatically repeat the run.' >&2
fi
exit "$run_status"
