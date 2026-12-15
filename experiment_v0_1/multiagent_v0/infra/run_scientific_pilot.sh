#!/usr/bin/env bash
set -euo pipefail

# Multi-agent scientific pilot launcher (separate from historic single-agent runs).
# DEFAULT IS OFFLINE. Only --run invokes Claude.
MODE="${1:---check}"
RESUME_PARENT=""
RESUME_INVESTIGATION=""
RESUME_SHA=""

if [[ "$MODE" == --resume ]]; then
  if [[ "$#" -ne 5 || ( "${2:-}" != v3_ds8 && "${2:-}" != v4_ds8 && "${2:-}" != v4_ds8_kmer_guided ) ]]; then
    echo "Usage: $0 --resume {v3_ds8|v4_ds8|v4_ds8_kmer_guided} INVESTIGATION_ID PARENT_RUN_ID CHECKPOINT_SHA256" >&2
    exit 2
  fi

  RESUME_INVESTIGATION="$3"
  RESUME_PARENT="$4"
  RESUME_SHA="$5"

  if [[ ! "$RESUME_PARENT" =~ ^[0-9]{8}T[0-9]{6}Z_ma_scientific_[0-9]+$ ||
        ! "$RESUME_INVESTIGATION" =~ ^[0-9]{8}T[0-9]{6}Z_ma_scientific_[0-9]+$ ]]; then
    echo "Invalid parent or investigation ID" >&2
    exit 2
  fi

  if [[ ! "$RESUME_SHA" =~ ^[0-9a-f]{64}$ ]]; then
    echo "Invalid checkpoint SHA256" >&2
    exit 2
  fi

  MODE=--run
fi
case "$MODE" in
  --check|--run) ;;
  *) echo "Usage: bash $0 [--check|--run] [v0|v1|v2|v3|v3_ds8|v4_ds8|v4_ds8_kmer_guided]" >&2; exit 2 ;;
esac

PILOT_VERSION="${2:-v0}"
case "$PILOT_VERSION" in
  v0|v1|v2|v3|v3_ds8|v4_ds8|v4_ds8_kmer_guided) ;;
  *) echo "Unsupported pilot version: $PILOT_VERSION" >&2; exit 2 ;;
esac

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"    # multiagent_v0/infra
ROOT="$(cd "$HERE/.." && pwd)"                         # multiagent_v0
PROTOCOL_SOURCE="$ROOT/../../protocols/multi_agent/multiagent_pilot_${PILOT_VERSION}.md"
if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
  PROMPT_SOURCE="$ROOT/../../prompts/investigations/scientific_pilot_prompt_${PILOT_VERSION}.txt"
elif [[ "$PILOT_VERSION" == v3 ]]; then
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
if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
  INPUT="${TCR_DS8_INPUT:?Set TCR_DS8_INPUT to the original Dataset 8 directory}"
  DATA_MOUNT="/workspace/data/ds8"
elif [[ "$PILOT_VERSION" == v3 ]]; then
  INPUT="$EXP_ROOT/data/experiment_0_2_input"
  DATA_MOUNT="/workspace/data/benchmark_100"
elif [[ "$PILOT_VERSION" == v2 ]]; then
  INPUT="$HOME/tcr_airrml25_discovery_320"
  DATA_MOUNT="/workspace/data/discovery_320"
else
  INPUT="$EXP_ROOT/data/experiment_0_2_input"
  DATA_MOUNT="/workspace/data/experiment_0_2_input"
fi
METADATA_FILE="metadata.csv.gz"
if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
  METADATA_FILE="metadata.csv"
fi

MODEL="claude-opus-5-5"
IMAGE="tcr-opencode-ma:2.3.2-claude"

# Scientific Python environment: V2 and V3.
V2_BWRAP_ARGS=()
V2_CLAUDE_ARGS=()
if [[ "$PILOT_VERSION" == v2 || "$PILOT_VERSION" == v3 || "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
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
if [[ "$PILOT_VERSION" == v3 || "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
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
INVESTIGATION_ID="$RUN_ID"

if [[ -n "$RESUME_PARENT" ]]; then
  INVESTIGATION_ID="$RESUME_INVESTIGATION"
fi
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
  "$PROMPT_SOURCE" "$INPUT/$METADATA_FILE" \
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
assert f"steps: {20 if version in ('v1', 'v2', 'v3', 'v3_ds8', 'v4_ds8', 'v4_ds8_kmer_guided') else 8}" in reviewer
config = json.loads((stage / 'opencode.json').read_text())
assert config.get('default_agent') == 'tcr-ma-coordinator'
assert 'tcr_literature' in config.get('mcp', {}).get('servers', {})
expected = ('tcr-ma-coordinator', 'tcr-ma-biology', 'tcr-ma-statistics', 'tcr-ma-reviewer')
assert all((stage / '.opencode' / 'agents' / (name + '.md')).is_file() for name in expected)
if version in ('v3_ds8', 'v4_ds8', 'v4_ds8_kmer_guided'):
    from collections import Counter

    with (data / 'metadata.csv').open(
        encoding='utf-8-sig', newline=''
    ) as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        rows = list(reader)

    print('Metadata fields:', fields)

    required = {
        'repertoire_id', 'filename', 'label_positive',
        'study_group_description', 'sex', 'age'
    }

    assert required.issubset(fields)
    assert len(fields) == len(set(fields)) == 17
    assert len(rows) == 908
    assert len({row['repertoire_id'] for row in rows}) == 908
    assert len({row['filename'] for row in rows}) == 908

    labels = Counter(
        row['label_positive'].strip().lower() for row in rows
    )

    groups = Counter(
        row['study_group_description'] for row in rows
    )

    print('Label counts:', dict(labels))
    print('Study groups:', dict(groups))

    assert labels == {'true': 298, 'false': 610}
    assert groups == {
        'T1D': 298, 'CTRL': 131, 'FDR': 433, 'SDR': 46
    }

    assert all(
        (row['label_positive'].strip().lower() == 'true')
        == (row['study_group_description'] == 'T1D')
        for row in rows
    )

    expected_fields = {
        'junction_aa', 'v_call', 'j_call', 'd_call', 'templates'
    }

    for row in rows:
        filename = row['filename']
        assert Path(filename).name == filename
        assert filename.endswith('.tsv')

        repertoire = data / filename
        assert repertoire.is_file(), filename
        assert repertoire.resolve().parent == data.resolve()

        with repertoire.open(
            encoding='utf-8-sig', newline=''
        ) as stream:
            header = next(csv.reader(stream, delimiter='\t'))

        assert set(header) == expected_fields, filename
        assert len(header) == len(expected_fields), filename

    assert {
        p.name for p in data.glob('*.tsv')
    } == {
        row['filename'] for row in rows
    }

    assert not list((stage / 'background').glob('*.md'))
    assert len(list((stage / 'background/literature').glob('*.txt'))) == 3

    print('DS8 metadata and 908 repertoire headers: OK')
    print('No repertoire contents modified or copied')
else:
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

if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
  DATASET_MANIFEST="${TCR_DS8_MANIFEST:-$AUDIT_ROOT/dataset_manifests/train_dataset_8.sha256}"

  [[ -f "$DATASET_MANIFEST" ]] || {
    echo "Missing DS8 dataset manifest" >&2
    exit 1
  }

  cp "$DATASET_MANIFEST" "$STAGE/dataset_input.sha256"

  [[ "$(wc -l < "$STAGE/dataset_input.sha256")" -eq 909 ]]

  echo "DS8 dataset manifest SHA256:"
  sha256sum "$STAGE/dataset_input.sha256"

  if [[ "$MODE" == --run ]]; then
    echo "Verifying frozen DS8 dataset contents..."
    (
      cd "$INPUT"
      sha256sum --check --quiet --strict "$STAGE/dataset_input.sha256"
    )
    echo "DS8 dataset integrity: PASSED"
  fi
fi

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

if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
  REPO="$(git -C "$ROOT" rev-parse --show-toplevel)"

  if ! git -C "$REPO" diff --quiet ||
     ! git -C "$REPO" diff --cached --quiet; then
    echo "STOP: commit tracked framework changes before running DS8" >&2
    exit 1
  fi

  git -C "$HERE" ls-files --error-unmatch ds8_checkpoint.py >/dev/null

  DS8_COMMIT="$(git -C "$ROOT" rev-parse HEAD)"

  if [[ -n "$RESUME_PARENT" ]]; then
    python3 "$HERE/ds8_checkpoint.py" restore \
      --root "$ROOT" \
      --audit "$AUDIT_ROOT" \
      --version "$PILOT_VERSION" \
      --parent "$RESUME_PARENT" \
      --investigation "$INVESTIGATION_ID" \
      --new-run "$RUN_ID" \
      --checkpoint-sha "$RESUME_SHA" \
      --commit "$DS8_COMMIT" \
      --dataset-sha "$(sha256sum "$STAGE/dataset_input.sha256" | cut -d' ' -f1)"

    python3 - "$STAGE/scientific_pilot_prompt.txt" \
      "$INVESTIGATION_ID" "$RESUME_PARENT" "$RUN_ID" "$PILOT_VERSION" <<'PY_RESUME'
import sys
from pathlib import Path

path = Path(sys.argv[1])
investigation, parent, current, version = sys.argv[2:]
delegation_ceiling = {"v3_ds8": 25, "v4_ds8": 35, "v4_ds8_kmer_guided": 35}[version]

prefix = f"""DS8 SCIENTIFIC CONTINUATION

Investigation ID: {investigation}
Parent run: {parent}
Current run: {current}

This is an explicitly authorized continuation of the SAME
DS8 investigation, not a fresh investigation or replication.

The recovered work and results directories contain verified
artifacts from this investigation only.

Read the DS8 protocol, continuation provenance, incremental
coordination records and relevant scientific artifacts.

Reconstruct the scientific state and cumulative budget
before delegating further work. Reconcile incomplete
delegations and distinguish planned, frozen, executed
and reviewed analyses.

Do not restart the investigation or reset its scientific
budgets. The cumulative limits remain {delegation_ceiling} specialist
delegation attempts and five scientific cycles.

Preserve inherited artifacts. Write new files for new work,
corrections and coordination records.

Do not unnecessarily repeat completed computations.
Never assume that interrupted work was completed.

If scientific state or remaining budget cannot be
established reliably, report the uncertainty and stop
rather than inventing a recovered state.

The verified recovered checkpoint is the only permitted
exception to the exclusion of historical results.
Other investigations, datasets and holdouts remain excluded.

Scientific objectives, specialist roles and methodological
requirements remain unchanged.

The continuation instructions above supersede only the
fresh-start instructions in the original prompt below.

"""

path.write_text(prefix + path.read_text())
print("DS8 continuation prompt prepared.")
PY_RESUME

  else
    echo "Starting independent DS8 investigation: $INVESTIGATION_ID"
  fi
fi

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

if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
  cp "$STAGE/dataset_input.sha256" "$AUDIT_DIR/dataset_input.sha256"
fi

cp "$STAGE/opencode.json" "$AUDIT_DIR/runtime_opencode_config.json"
cp "$STAGE/claude_runtime/agents.json" "$AUDIT_DIR/runtime_claude_agents.json"
cp "$STAGE/claude_runtime_settings.json" "$AUDIT_DIR/runtime_claude_settings.json"
cp "$STAGE/claude_mcp.json" "$AUDIT_DIR/runtime_claude_mcp.json"
cp "$HERE/prepare_claude_runtime.py" "$AUDIT_DIR/runtime_claude_adapter.py"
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
  printf 'input_metadata_sha256=%s\n' "$(sha256sum "$INPUT/$METADATA_FILE" | cut -d' ' -f1)"
  if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
    printf 'investigation_id=%s\n' "$INVESTIGATION_ID"
    printf 'parent_run_id=%s\n' "${RESUME_PARENT:-none}"
    printf 'input_dataset_manifest_sha256=%s\n' "$(sha256sum "$AUDIT_DIR/dataset_input.sha256" | cut -d' ' -f1)"
  fi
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

  if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
    sha256sum dataset_input.sha256 >> manifest.sha256
  fi
)

if [[ "$PILOT_VERSION" == v3_ds8 || "$PILOT_VERSION" == v4_ds8 || "$PILOT_VERSION" == v4_ds8_kmer_guided ]]; then
  cp "$HERE/ds8_checkpoint.py" "$AUDIT_DIR/runtime_ds8_checkpoint.py"

  (
    cd "$AUDIT_DIR"
    sha256sum runtime_ds8_checkpoint.py >> manifest.sha256
  )

  if python3 "$HERE/ds8_checkpoint.py" create \
      --root "$ROOT" \
      --audit "$AUDIT_ROOT" \
      --version "$PILOT_VERSION" \
      --parent "$RUN_ID" \
      --investigation "$INVESTIGATION_ID"; then

    (
      cd "$AUDIT_DIR"
      sha256sum ds8_checkpoint.json >> manifest.sha256
    )

    echo "DS8 checkpoint preserved."
  else
    echo "WARNING: checkpoint creation failed; inspect before resuming." >&2
  fi
fi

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
