#!/usr/bin/env bash
set -euo pipefail

# Experiment 0.2C: mandatory local literature plus controlled web retrieval.
# Derived from the working Experiment 0.2A launcher; originals unchanged.
# Strict mode: agent in an internal Docker network; allowlisted CONNECT proxy.

MODE="${1:-run}"
case "$MODE" in
  run|--preflight-only|--model-smoke-test|--literature-smoke-test) ;;
  *) echo "Usage: bash $0 [--preflight-only|--model-smoke-test|--literature-smoke-test]" >&2; exit 2 ;;
esac

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ROOT="$REPO_ROOT/experiment_v0_1"
MODEL="opencode/deepseek-v4.1-flash-free"
IMAGE="tcr-opencode:2.0.18"
RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)_0_2c_deepseek_$$"

INPUT="$ROOT/data/experiment_0_2_input"
AGENT="$REPO_ROOT/prompts/roles/tcr-scientist.md"
PROTOCOL="$REPO_ROOT/protocols/single_agent/experiment_0_2c_local_plus_web.md"
BACKGROUND="$REPO_ROOT/background/biological_background_v1.md"
CORPUS="$REPO_ROOT/background/literature_v1"
WEB_INFRA="$REPO_ROOT/framework/tools/literature"
LAUNCHER="${BASH_SOURCE[0]}"

STAGE="$ROOT/staging/$RUN_ID"
WORK="$ROOT/work/runs/$RUN_ID"
RESULTS="$ROOT/results/runs/$RUN_ID"
AUDIT_ROOT="${TCR_AUDIT_ROOT:-$HOME/tcr_opencode_audit}"
SUPERVISOR="$REPO_ROOT/framework/audit/audit_supervisor.sh"
PRIVATE_NET="tcr_0_2c_net_${RUN_ID}"
PROXY_CONTAINER="tcr_0_2c_proxy_${RUN_ID}"
GATEWAY_CONTAINER="tcr_0_2c_gateway_${RUN_ID}"
PROXY_URL="http://tcr-proxy:3128"
PROXY_ALLOWED_HOSTS="opencode.ai,models.dev"
# This is read by the host only. Never mount the original OpenCode database
# inside the experiment container.
HOST_CATALOG_DB="${TCR_OPENCODE_CATALOG_DB:-$HOME/.local/share/opencode/opencode.db}"
MODEL_STATE=""
CATALOG_SHA256=""

cleanup() {
  docker rm -f "$GATEWAY_CONTAINER" >/dev/null 2>&1 || true
  docker rm -f "$PROXY_CONTAINER" >/dev/null 2>&1 || true
  docker network rm "$PRIVATE_NET" >/dev/null 2>&1 || true
  rm -rf -- "$STAGE"
  if [[ -n "$MODEL_STATE" ]]; then
    rm -rf -- "$MODEL_STATE"
  fi
}

for file in \
  "$INPUT/metadata.csv.gz" \
  "$AGENT" \
  "$PROTOCOL" \
  "$BACKGROUND" \
  "$CORPUS/README.md" \
  "$CORPUS/manifest.json" \
  "$WEB_INFRA/literature_mcp.py" \
  "$WEB_INFRA/europepmc_gateway.py" \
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
  "$STAGE/results"

if [[ "$MODE" == run ]]; then
  mkdir -p "$WORK/experiment_0_2c" "$RESULTS/experiment_0_2c"
fi

trap cleanup EXIT

cp "$AGENT" "$STAGE/.opencode/agents/tcr-scientist.md"
cp "$PROTOCOL" "$STAGE/protocols/experiment_0_2c_local_plus_web.md"
cp "$BACKGROUND" "$STAGE/background/biological_background_v1.md"

# Approved literature MCP configuration, isolated from historical runs.
mkdir -p "$STAGE/tools"

cp "$WEB_INFRA/literature_mcp.py"   "$STAGE/tools/literature_mcp.py"

cp "$WEB_INFRA/europepmc_gateway.py"   "$STAGE/tools/europepmc_gateway.py"

cat > "$STAGE/opencode.json" <<'MCP_CONFIG'
{
  "$schema": "https://opencode.ai/config.json",
  "mcp": {
    "servers": {
      "tcr_literature": {
        "type": "local",
        "command": [
          "python3",
          "/workspace/tools/literature_mcp.py"
        ],
        "codemode": false
      }
    }
  }
}
MCP_CONFIG


# Verify and stage exactly the seven approved scientific publications.
python3 - "$CORPUS" "$STAGE/background/literature_v1" <<'PY_LITERATURE'
from pathlib import Path
import hashlib
import json
import shutil
import sys

source = Path(sys.argv[1])
destination = Path(sys.argv[2])

manifest = json.loads(
    (source / "manifest.json").read_text(encoding="utf-8")
)

approved_ids = {
    "1205.6031v2",
    "1906.04881v1",
    "2609.19644v1",
    "IMR-340-0",
    "NIPS-2017-inductive-representation-learning-on-large-graphs-Paper",
    "NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper",
    "fimmu-12-640725",
}

papers = manifest["papers"]

if manifest.get("registered_report_included") is not False:
    raise SystemExit("Registered report exclusion not confirmed")

if len(papers) != 7 or {item["id"] for item in papers} != approved_ids:
    raise SystemExit("Unexpected scientific corpus")

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

verified_files = []

for paper in papers:
    for kind, extension in (("pdf", ".pdf"), ("text", ".txt")):
        relative = Path(paper[kind])

        if (
            len(relative.parts) != 2
            or relative.parts[0] != kind
            or relative.suffix.lower() != extension
            or relative.stem != paper["id"]
        ):
            raise SystemExit(f"Invalid corpus path: {relative}")

        original = source / relative

        if not original.is_file() or original.is_symlink():
            raise SystemExit(f"Invalid or missing file: {relative}")

        if sha256(original) != paper[f"{kind}_sha256"]:
            raise SystemExit(f"Checksum mismatch: {relative}")

        verified_files.append((original, destination / relative))

for original, target in verified_files:
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(original, target)

destination.mkdir(parents=True, exist_ok=True)

for filename in ("README.md", "manifest.json"):
    shutil.copy2(source / filename, destination / filename)

print("Literature staging verified: 7 PDFs, 7 TXTs")
PY_LITERATURE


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
    text, count = re.subn(r"(?m)^steps:\s*\d+\s*$", "steps: 45", text)
    assert count == 1, "Expected at most one steps field"
else:
    text = text.replace(f"model: {model}\n", f"model: {model}\nsteps: 45\n", 1)

# Allow local analysis tools, but block OpenCode's built-in web retrieval tools.
# NOTE: tool-level permissions alone do not restrict Python/shell sockets.
# The internal Docker network and provider proxy enforce egress separately.
for action, effect in (("shell", "allow"), ("webfetch", "deny"), ("websearch", "deny")):
    pattern = (
        rf'(^  - action: {action}\n'
        rf'    resource: "\*"\n'
        rf'    effect: )(deny|allow|ask)(?=\n|$)'
    )
    text, count = re.subn(
        pattern,
        lambda match, effect=effect: match.group(1) + effect,
        text,
        flags=re.MULTILINE,
    )
    assert count == 1, f"Expected exactly one permission rule: {action}"

# Fail closed if the expected web-tool denies did not survive staging.
for action in ("webfetch", "websearch"):
    denied = re.search(
        rf'(?m)^  - action: {action}\n    resource: "\*"\n    effect: deny$',
        text,
    )
    assert denied, f"Web access permission was not denied: {action}"

path.write_text(text, encoding="utf-8")
PY

# Only CONNECT to the documented OpenCode provider host and models.dev
# (which OpenCode uses for model catalog metadata) is permitted. The proxy
# does not terminate TLS and cannot inspect the HTTPS request path.
cat > "$STAGE/no_web_proxy.py" <<'PYPROXY'
#!/usr/bin/env python3
"""Minimal CONNECT-only domain allowlist, for an isolated research container."""
import os
import select
import socket
import socketserver
import sys

ALLOWED = frozenset(os.environ.get("TCR_ALLOWED_HOSTS", "opencode.ai,models.dev").split(","))

class ProxyHandler(socketserver.StreamRequestHandler):
    def handle(self):
        upstream = None
        try:
            self.connection.settimeout(15)
            line = self.rfile.readline(8193)
            parts = line.decode("ascii", "replace").strip().split(" ")
            if len(parts) != 3:
                self.wfile.write(b"HTTP/1.1 400 Bad Request\r\n\r\n")
                return
            method, target, _ = parts
            # Discard request headers; a full HTTP proxy isn't needed.
            for _ in range(100):
                header = self.rfile.readline(8193)
                if header in (b"\r\n", b"\n", b""):
                    break
                if len(header) > 8192:
                    return
            else:
                return
            host, sep, port_s = target.rpartition(":")
            allowed = (method == "CONNECT" and sep and port_s == "443" and
                       host.lower() in ALLOWED and host == host.lower())
            print(f"proxy decision={'ALLOW' if allowed else 'DENY'} method={method} target={target}", flush=True)
            if not allowed:
                self.wfile.write(b"HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\n\r\n")
                self.wfile.flush()
                return
            try:
                upstream = socket.create_connection((host, 443), timeout=15)
            except OSError as exc:
                print(f"proxy upstream_error={exc!r} host={host}", flush=True)
                self.wfile.write(b"HTTP/1.1 502 Bad Gateway\r\nContent-Length: 0\r\n\r\n")
                self.wfile.flush()
                return
            self.wfile.write(b"HTTP/1.1 200 Connection Established\r\n\r\n")
            self.wfile.flush()
            self.connection.settimeout(None)
            upstream.settimeout(None)
            while True:
                readable, _, _ = select.select([self.connection, upstream], [], [], 300)
                if not readable:
                    break
                for src in readable:
                    data = src.recv(65536)
                    if not data:
                        return
                    dst = upstream if src is self.connection else self.connection
                    dst.sendall(data)
        except (OSError, ValueError) as exc:
            print(f"proxy connection_error={exc!r}", flush=True)
        finally:
            if upstream is not None:
                upstream.close()

class ProxyServer(socketserver.ThreadingTCPServer):
    allow_reuse_address = True
    daemon_threads = True

print(f"proxy listening 0.0.0.0:3128 allowed_hosts={sorted(ALLOWED)}", flush=True)
with ProxyServer(("0.0.0.0", 3128), ProxyHandler) as server:
    server.serve_forever()
PYPROXY

cat > "$STAGE/preflight_no_web.py" <<'PYTEST'
import socket
import sys
import urllib.error
import urllib.request

proxy = "http://tcr-proxy:3128"
opener = urllib.request.build_opener(urllib.request.ProxyHandler({"https": proxy, "http": proxy}))

# Verify actual CONNECT through the allowlisted proxy. HTTP 4xx from the
# destination is acceptable: connectivity/TLS is the subject of this check.
try:
    try:
        r = opener.open(urllib.request.Request("https://opencode.ai/", method="HEAD"), timeout=18)
        print("PASS: HTTPS provider host reachable via proxy, status:", r.status)
        r.close()
    except urllib.error.HTTPError as exc:
        print("PASS: HTTPS provider host reached via proxy, HTTP status:", exc.code)
except Exception as exc:
    sys.exit(f"FAIL: Cannot reach OpenCode through proxy: {exc!r}")

# Off-allowlist requests must be rejected, including from Python.
try:
    r = opener.open(urllib.request.Request("https://example.com/", method="HEAD"), timeout=8)
    r.close()
    sys.exit("FAIL: external HTTPS destination was reachable via proxy")
except urllib.error.URLError as exc:
    if "403" not in str(exc):
        sys.exit(f"FAIL: destination denied, but not explicitly by proxy (inspect): {exc!r}")
    print("PASS: external HTTPS destination denied by proxy (403)")
except urllib.error.HTTPError as exc:
    sys.exit(f"FAIL: unexpected HTTP response from external site: {exc.code}")

# Bypass of proxy using a raw IP socket must fail at Docker network level.
try:
    s = socket.create_connection(("1.1.1.1", 443), timeout=4)
    s.close()
    sys.exit("FAIL: direct internet socket is reachable")
except OSError as exc:
    print("PASS: direct internet socket blocked:", str(exc))

print("NO-WEB NETWORK PREFLIGHT PASSED")
PYTEST

cat > "$STAGE/launch_prompt.txt" <<'PROMPT'
Execute Experiment 0.2C as an autonomous scientific discovery investigation.

Authoritative scientific protocol:
  /workspace/protocols/experiment_0_2c_local_plus_web.md

Biological background:
  /workspace/background/biological_background_v1.md

Approved local scientific literature (mandatory initial review):
  /workspace/background/literature_v1/README.md
  /workspace/background/literature_v1/manifest.json
  /workspace/background/literature_v1/text/
  /workspace/background/literature_v1/pdf/

Before formulating the first hypothesis or starting Cycle 1,
examine ALL SEVEN approved publications, beyond their titles and abstracts.
Read substantive sections in manageable chunks, including methods,
findings and limitations where applicable.

Before Cycle 1, create:
  /workspace/results/experiment_0_2c/literature_familiarization.md

For EACH paper, record the sections actually examined, main scientific
contributions, relevance, limitations and any unread material.
Do not claim to have read material that was not inspected.
Maintain literature_usage_log.md as consultations occur.

The mandatory-reading requirement in the 0.2C protocol overrides
the optional-reading language in the shared literature README.

After familiarization, independently choose hypotheses and analyses.
The papers are scientific references, not prescribed methods.

Authorized input data:
  /workspace/data/experiment_0_2_input/

Write code and temporary analysis files only under:
  /workspace/work/experiment_0_2c/

Write scientific results and reports only under:
  /workspace/results/experiment_0_2c/

Read the complete protocol and biological background before beginning.
Independently choose hypotheses and analyses; do not reproduce a
predefined analysis from an earlier experiment.

Before executing each scientific analysis, record the hypothesis,
rationale and analysis plan. Preserve the chronological decisions.

After mandatory familiarization with all seven local papers,
you may independently search for additional scientific publications
using the tcr_literature MCP literature_search tool.

Scientific literature searches are encouraged but not mandatory.
Choose independently whether, when and what to search.

The dedicated Europe PMC gateway is the only approved scientific
online retrieval channel.

Do not use general websearch/webfetch, curl, wget, arbitrary
shell/Python networking or external APIs.

Never include repertoire sequences, labels, sample identifiers,
experimental results, code or private metadata in online queries.
Do not search for benchmark solutions or previous experiments.

Maintain external_sources_log.md with queries, sources consulted,
scientific contributions and limitations. Document non-use if
no online retrieval occurs.
Do not access previous experiments or unauthorized data.

Respect the limit of five scientific cycles and 45 OpenCode steps.
Budget for literature familiarization, scientific analyses and final reports.
Complete literature_familiarization.md, literature_usage_log.md,
experiment_log.md, external_sources_log.md and final_summary.md. Stop early if further work is not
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
  --title "TCR Experiment 0.2C - $TCR_RUN_ID" \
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
  > /workspace/results/experiment_0_2c/session_id.txt

opencode session export --standalone "$session_id" \
  > /workspace/results/experiment_0_2c/session_export.json
export_status=$?

if (( model_status != 0 )); then
  exit "$model_status"
fi
if (( tee_status != 0 || export_status != 0 )); then
  echo "ERROR: Event capture or session export failed." >&2
  exit 73
fi
SH

# The experiment container has no external default route. Only the proxy
# sidecar has a bridge-network connection, with domain-level egress allowlisting.
# Docker must be available from the WSL terminal (Docker Desktop integration).
command -v docker >/dev/null || { echo "ERROR: docker command unavailable" >&2; exit 80; }
docker network create --driver bridge --internal "$PRIVATE_NET" >/dev/null

docker run -d \
  --name "$PROXY_CONTAINER" \
  --network "$PRIVATE_NET" \
  --network-alias tcr-proxy \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --pids-limit 64 \
  --memory 128m \
  --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=16m \
  --mount "type=bind,src=$STAGE/no_web_proxy.py,dst=/proxy/no_web_proxy.py,readonly" \
  --env "TCR_ALLOWED_HOSTS=$PROXY_ALLOWED_HOSTS" \
  "$IMAGE" python3 -u /proxy/no_web_proxy.py >/dev/null

# Attach the provider-side proxy to the normal bridge, but never attach the
# scientific agent to that bridge.
docker network connect bridge "$PROXY_CONTAINER"

# Start the scientific literature gateway on the internal network.
# The gateway can reach Europe PMC; the agent cannot reach
# the public Internet directly.

docker run -d \
  --name "$GATEWAY_CONTAINER" \
  --network "$PRIVATE_NET" \
  --network-alias literature-gateway \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --pids-limit 64 \
  --memory 256m \
  --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=32m \
  --mount "type=bind,src=$STAGE/tools/europepmc_gateway.py,dst=/gateway.py,readonly" \
  "$IMAGE" python3 -u /gateway.py >/dev/null

# Only the gateway sidecar receives external connectivity.
docker network connect bridge "$GATEWAY_CONTAINER"

# Test the real internal network and gateway without TCR data.
docker run --rm -i \
  --network "$PRIVATE_NET" \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --user 1000:1000 \
  "$IMAGE" python3 - <<'PY_GATEWAY_PREFLIGHT'
import json
import time
from urllib.parse import urlencode
from urllib.request import build_opener, ProxyHandler

opener = build_opener(ProxyHandler({}))
base = "http://literature-gateway:8765"

for attempt in range(20):
    try:
        with opener.open(base + "/health", timeout=2) as response:
            health = json.load(response)
        if health.get("status") == "ok":
            break
    except OSError:
        if attempt == 19:
            raise
        time.sleep(0.5)
else:
    raise RuntimeError("Literature gateway unavailable")

query = urlencode({
    "query": "T cell receptor repertoire",
    "limit": 2
})

with opener.open(base + "/search?" + query, timeout=30) as response:
    result = json.load(response)

if len(result.get("papers", [])) != 2:
    raise RuntimeError("Unexpected literature search response")

print("EUROPE PMC GATEWAY PREFLIGHT PASSED")
print("Publications returned:", len(result["papers"]))
PY_GATEWAY_PREFLIGHT


# Keep this test independent of the authorized TCR data and scientific agent.
docker run --rm -i \
  --network "$PRIVATE_NET" \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --pids-limit 32 \
  --memory 256m \
  --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=16m \
  --env "HTTP_PROXY=$PROXY_URL" \
  --env "HTTPS_PROXY=$PROXY_URL" \
  --env "NO_PROXY=localhost,127.0.0.1,::1" \
  "$IMAGE" python3 - < "$STAGE/preflight_no_web.py"


# Verify MCP using a persistent OpenCode server.
# No TCR data, no DeepSeek inference and no public Internet access.
echo "=== OPENCODE MCP CONNECTIVITY PREFLIGHT ==="

docker run --rm -i \
  --network "$PRIVATE_NET" \
  --read-only \
  --cap-drop ALL \
  --security-opt no-new-privileges \
  --user 1000:1000 \
  --tmpfs /tmp:rw,nosuid,size=64m \
  --tmpfs /home/agent:rw,nosuid,uid=1000,gid=1000,mode=0700,size=128m \
  --mount "type=bind,src=$STAGE,dst=/workspace,readonly" \
  --workdir /workspace \
  --env HOME=/home/agent \
  --env XDG_DATA_HOME=/home/agent/.local/share \
  --env XDG_CONFIG_HOME=/home/agent/.config \
  --env XDG_CACHE_HOME=/home/agent/.cache \
  --env OPENCODE_CONFIG=/workspace/opencode.json \
  --env OPENCODE_PASSWORD=preflight-only-local \
  "$IMAGE" python3 - <<'PY_MCP_PREFLIGHT'
import base64
import os
import subprocess
import time
import urllib.request
from pathlib import Path

log_path = Path("/tmp/mcp_preflight.log")

with log_path.open("w") as log:
    proc = subprocess.Popen(
        [
            "opencode", "--print-logs", "--log-level", "info",
            "serve", "--hostname", "127.0.0.1",
            "--port", "4096"
        ],
        stdout=log,
        stderr=subprocess.STDOUT,
    )

    try:
        auth = base64.b64encode(
            b"opencode:preflight-only-local"
        ).decode()

        opener = urllib.request.build_opener(
            urllib.request.ProxyHandler({})
        )

        api_ok = False
        connected = False

        for _ in range(40):
            if proc.poll() is not None:
                raise RuntimeError("OpenCode server exited unexpectedly")

            try:
                req = urllib.request.Request(
                    "http://127.0.0.1:4096/api/mcp",
                    headers={"Authorization": "Basic " + auth},
                )
                with opener.open(req, timeout=2) as response:
                    api_ok = response.status == 200
            except (OSError, ValueError):
                pass

            lines = log_path.read_text(
                encoding="utf-8", errors="replace"
            ).splitlines()

            connected = any(
                "mcp connected" in line
                and "server=tcr_literature" in line
                and "tools=1" in line
                for line in lines
            )

            if api_ok and connected:
                break

            time.sleep(0.5)

        if not api_ok or not connected:
            print("=== MCP DIAGNOSTIC LOGS ===")
            for line in lines[-20:]:
                print(line[:500])
            raise RuntimeError(
                f"MCP preflight failed: api={api_ok}, "
                f"connected={connected}"
            )

        print("MCP API: reachable")
        print("tcr_literature: connected")
        print("MCP tools discovered: 1")
        print("OPENCODE MCP PREFLIGHT PASSED")

    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()
PY_MCP_PREFLIGHT

if [[ "$MODE" == --preflight-only ]]; then
  echo "Preflight only: no DeepSeek calls and no scientific experiment launched."
  exit 0
fi

# Initialize a fresh, run-specific OpenCode database in a host /tmp directory.
# Only a single cached, public model-catalog KV entry is copied from the host
# profile. This avoids bringing credentials, previous sessions, or source data
# into the agent container. The new database will be removed during cleanup.
MODEL_STATE="$(mktemp -d /tmp/tcr_0_2c_opencode.XXXXXXXX)"
chmod 700 "$MODEL_STATE"

# Initialize an empty OpenCode schema on WSL before mounting it in Docker.
# `opencode api GET /api/model` does NOT initialize the SQLite database in
# OpenCode 2.0.18. An intentionally nonexistent model is therefore used in a
# harmless, non-scientific bootstrap attempt to trigger database creation.
# That model cannot perform inference. The expected model-resolution failure
# is discarded, but schema existence and required kv columns are checked.
# This creates no TCR analysis and does not modify the user's normal profile.
command -v opencode >/dev/null || { echo "ERROR: host opencode is unavailable" >&2; exit 81; }
(
  cd /tmp
  XDG_DATA_HOME="$MODEL_STATE" opencode run --standalone \
    --model tcr-bootstrap/does-not-exist \
    --format json \
    "Initialize an empty local OpenCode database only; no research data." \
    >/dev/null 2>&1 || true
)
if [[ ! -f "$MODEL_STATE/opencode/opencode.db" ]]; then
  echo "ERROR: OpenCode did not create its fresh SQLite database" >&2
  exit 82
fi
python3 - "$MODEL_STATE/opencode/opencode.db" <<'PYSCHEMA'
import sqlite3
import sys
with sqlite3.connect(sys.argv[1]) as conn:
    cols = {r[1] for r in conn.execute('PRAGMA table_info(kv)')}
    required = {'key', 'value', 'time_created'}
    if not required.issubset(cols):
        raise SystemExit(f'ERROR: OpenCode kv schema incomplete: {sorted(cols)}')
print('PASS: Fresh OpenCode SQLite schema initialized on WSL; no TCR data used.')
PYSCHEMA
if [[ ! -f "$HOST_CATALOG_DB" ]]; then
  echo "ERROR: Host model catalog database not found: $HOST_CATALOG_DB" >&2
  exit 83
fi

# Export the single models-dev catalog KV row, with required timestamps,
# using host-side Python only. The original database is always read-only.
CATALOG_SHA256="$(python3 - "$HOST_CATALOG_DB" "$MODEL_STATE/opencode/opencode.db" <<'PYCATALOG'
import hashlib
import sqlite3
import sys
from pathlib import Path

source = Path(sys.argv[1])
target = Path(sys.argv[2])
with sqlite3.connect(f"file:{source}?mode=ro", uri=True) as src, sqlite3.connect(target) as dst:
    src_cols = [r[1] for r in src.execute("PRAGMA table_info(kv)")]
    dst_cols = [r[1] for r in dst.execute("PRAGMA table_info(kv)")]
    if not dst_cols or not src_cols:
        raise RuntimeError("OpenCode kv schema not initialized")
    if any(c not in src_cols for c in dst_cols):
        raise RuntimeError("Source and fresh kv schemas are incompatible")
    row = src.execute("SELECT * FROM kv WHERE key = ?", ("models-dev:catalog",)).fetchone()
    if row is None:
        raise RuntimeError("Source OpenCode profile does not contain the model catalog")
    values = [row[src_cols.index(c)] for c in dst_cols]
    col_names = ", ".join('"' + c + '"' for c in dst_cols)
    placeholders = ", ".join("?" for _ in dst_cols)
    dst.execute(f"INSERT OR REPLACE INTO kv ({col_names}) VALUES ({placeholders})", values)
    copied = dst.execute("SELECT value FROM kv WHERE key = ?", ("models-dev:catalog",)).fetchone()
    if copied is None or copied[0] != row[src_cols.index("value")]:
        raise RuntimeError("Copied catalog verification failed")
    value = copied[0]
    if isinstance(value, str):
        value = value.encode("utf-8")
    print(hashlib.sha256(value).hexdigest())
PYCATALOG
)"
echo "Model catalog prepared in a fresh OpenCode database (SHA-256: $CATALOG_SHA256)"

# Copy only the active OpenCode Console credential into the run database.
# The personal database is opened read-only. No model call is made.
if [[ "$MODE" == run ]]; then
  python3 - "$MODEL_STATE/opencode/opencode.db" <<'PY_AUTH'
import os
import sqlite3
import sys
from pathlib import Path

source = Path.home() / ".local/share/opencode/opencode.db"
target = Path(sys.argv[1])

if not source.is_file() or not target.is_file():
    raise SystemExit("ERROR: Source or temporary database missing")

with sqlite3.connect(f"file:{source}?mode=ro", uri=True) as src:
    src.row_factory = sqlite3.Row
    with sqlite3.connect(target) as dst:
        source_cols = {
            row[1] for row in src.execute("PRAGMA table_info(credential)")
        }
        target_cols = [
            row[1] for row in dst.execute("PRAGMA table_info(credential)")
        ]

        if not target_cols or not set(target_cols).issubset(source_cols):
            raise SystemExit("ERROR: Credential database schema mismatch")

        credential = src.execute(
            """SELECT * FROM credential
               WHERE integration_id = 'opencode'
               ORDER BY active DESC, time_updated DESC
               LIMIT 1"""
        ).fetchone()

        if credential is None:
            raise SystemExit("ERROR: OpenCode Console credential missing in WSL")

        columns = ", ".join('"' + c + '"' for c in target_cols)
        placeholders = ", ".join("?" for _ in target_cols)

        dst.execute(
            f"INSERT OR REPLACE INTO credential ({columns}) "
            f"VALUES ({placeholders})",
            [credential[c] for c in target_cols]
        )
        dst.commit()

os.chmod(target, 0o600)
print("OpenCode Console credential copied to temporary run database.")
PY_AUTH
fi



if [[ "$MODE" == --literature-smoke-test ]]; then
  echo "=== DEEPSEEK + MCP + EUROPE PMC TEST ==="
  echo "No TCR dataset mounted."

  BEFORE="$(docker logs "$GATEWAY_CONTAINER" 2>&1 |
    grep -c '"event": "search"' || true)"

  set +e
  docker run --rm \
    --network "$PRIVATE_NET" \
    --read-only \
    --cap-drop ALL \
    --security-opt no-new-privileges \
    --pids-limit 64 \
    --memory 1g \
    --user 1000:1000 \
    --tmpfs /tmp:rw,nosuid,size=128m \
    --tmpfs /home/agent:rw,nosuid,uid=1000,gid=1000,mode=0700,size=128m \
    --mount "type=bind,src=$STAGE,dst=/workspace,readonly" \
    --mount "type=bind,src=$MODEL_STATE,dst=/opencode-data" \
    --env HOME=/home/agent \
    --env XDG_DATA_HOME=/opencode-data \
    --env OPENCODE_CONFIG=/workspace/opencode.json \
    --env XDG_CONFIG_HOME=/home/agent/.config \
    --env XDG_CACHE_HOME=/home/agent/.cache \
    --env "HTTP_PROXY=$PROXY_URL" \
    --env "HTTPS_PROXY=$PROXY_URL" \
    --env "NO_PROXY=localhost,127.0.0.1,::1,literature-gateway" \
    --workdir /workspace \
    "$IMAGE" opencode --print-logs --log-level debug run --standalone \
      --agent tcr-scientist \
      --model "$MODEL" \
      --format json \
      'Infrastructure test only. Do not read project files,
run shell commands or perform scientific analyses.
Call the tcr_literature MCP literature_search tool once.
Query: TCR public clonotype sharing scientific review
Then briefly report the title of one returned publication.' \
    > "$STAGE/literature_smoke_events.jsonl" \
    2> "$STAGE/literature_smoke_stderr.log"

  SMOKE_STATUS=$?
  set -e

  AFTER="$(docker logs "$GATEWAY_CONTAINER" 2>&1 |
    grep -c '"event": "search"' || true)"

  echo "Gateway searches before: $BEFORE"
  echo "Gateway searches after:  $AFTER"

  echo "=== TOOL EVENTS ==="
  python3 - "$STAGE/literature_smoke_events.jsonl" <<'PY_EVENTS'
import json
import sys

events = []

with open(sys.argv[1], encoding="utf-8") as f:
    for line in f:
        try:
            events.append(json.loads(line))
        except ValueError:
            continue

matches = [
    event for event in events
    if event.get("type") == "tool_use"
    and "literature_search" in json.dumps(event)
]

print("Captured events:", len(events))
print("literature_search tool events:", len(matches))

for event in events:
    if event.get("type") == "text":
        part = event.get("part", {})
        if isinstance(part, dict) and part.get("text"):
            print("Model response:", str(part["text"])[:600])
PY_EVENTS

  if (( SMOKE_STATUS != 0 )); then
    echo "ERROR: OpenCode model call failed." >&2
    tail -n 30 "$STAGE/literature_smoke_stderr.log" >&2
    exit "$SMOKE_STATUS"
  fi

  echo "=== MCP RUNTIME DIAGNOSTICS ==="
  grep -Ei 'mcp|literature|tool|config|error|failed'     "$STAGE/literature_smoke_stderr.log" | tail -n 35 || true

  if (( AFTER <= BEFORE )); then
    echo "ERROR: No new gateway search recorded." >&2
    tail -n 30 "$STAGE/literature_smoke_stderr.log" >&2
    exit 94
  fi

  echo "DEEPSEEK TO EUROPE PMC TEST PASSED"
  echo "Scientific experiment NOT launched."
  exit 0
fi

if [[ "$MODE" == --model-smoke-test ]]; then
  echo "Running a non-scientific LLM connectivity smoke test (no TCR data mounted)."
  docker run --rm \
    --network "$PRIVATE_NET" \
    --read-only \
    --cap-drop ALL \
    --security-opt no-new-privileges \
    --pids-limit 64 \
    --memory 512m \
    --user 1000:1000 \
    --tmpfs /tmp:rw,nosuid,size=64m \
    --tmpfs /home/agent:rw,nosuid,uid=1000,gid=1000,mode=0700,size=64m \
    --mount "type=bind,src=$MODEL_STATE,dst=/opencode-data" \
    --env HOME=/home/agent \
    --env XDG_DATA_HOME=/opencode-data \
    --env OPENCODE_CONFIG_DIR=/tmp/opencode-config \
    --env "HTTP_PROXY=$PROXY_URL" \
    --env "HTTPS_PROXY=$PROXY_URL" \
    --env "NO_PROXY=localhost,127.0.0.1,::1" \
    "$IMAGE" opencode run --standalone \
      --model "$MODEL" \
      --format json \
      "Reply with the exact text: NETWORK_OK"
  echo "Model smoke test finished; no scientific experiment launched."
  exit 0
fi

echo "Run ID: $RUN_ID"
echo "Model: $MODEL"
echo "Protocol: Experiment 0.2C (local literature plus controlled web)"
echo "Audit root: $AUDIT_ROOT"
echo "Websearch/webfetch: denied in staged agent"
echo "Network: private Docker --internal bridge + domain-allowlisted CONNECT proxy"
echo "Proxy allowed hosts: $PROXY_ALLOWED_HOSTS"
echo "Condition: no general internet access; exception for OpenCode provider/model catalog"

# The audit supervisor runs on WSL, outside the scientific agent container.
set +e
bash "$SUPERVISOR" "$AUDIT_ROOT" "$RUN_ID" -- \
  docker run --rm \
    --network "$PRIVATE_NET" \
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
    --mount "type=bind,src=$MODEL_STATE,dst=/opencode-data" \
    --env HOME=/home/agent \
    --env XDG_DATA_HOME=/opencode-data \
    --env XDG_CONFIG_HOME=/home/agent/.config \
    --env XDG_CACHE_HOME=/home/agent/.cache \
    --env OPENCODE_CONFIG=/workspace/opencode.json \
    --env "HTTP_PROXY=$PROXY_URL" \
    --env "HTTPS_PROXY=$PROXY_URL" \
    --env "NO_PROXY=localhost,127.0.0.1,::1,literature-gateway" \
    --env "TCR_RUN_ID=$RUN_ID" \
    --workdir /workspace \
    "$IMAGE" bash /workspace/execute_run.sh
run_status=$?
set -e

AUDIT_DIR="$AUDIT_ROOT/$RUN_ID"

if [[ ! -d "$AUDIT_DIR" ]]; then
  echo "ERROR: Audit directory missing: $AUDIT_DIR" >&2
  exit 95
fi

if [[ -d "$AUDIT_DIR" ]]; then
  # Preserve exact runtime configuration and provenance on the host.
  cp "$STAGE/.opencode/agents/tcr-scientist.md" \
    "$AUDIT_DIR/runtime_agent.md"
  cp "$PROTOCOL" "$AUDIT_DIR/experiment_protocol.md"
  cp "$STAGE/background/literature_v1/manifest.json" "$AUDIT_DIR/literature_manifest.json"
  cp "$LAUNCHER" "$AUDIT_DIR/runtime_launcher.sh"
  cp "$STAGE/opencode.json"     "$AUDIT_DIR/runtime_opencode_config.json"
  cp "$STAGE/tools/literature_mcp.py"     "$AUDIT_DIR/runtime_literature_mcp.py"
  cp "$STAGE/tools/europepmc_gateway.py"     "$AUDIT_DIR/runtime_europepmc_gateway.py"
  docker logs "$PROXY_CONTAINER" > "$AUDIT_DIR/provider_proxy.log" 2>&1 || true
  docker logs "$GATEWAY_CONTAINER" > "$AUDIT_DIR/literature_gateway.log" 2>&1 || true

  {
    printf 'run_id=%s\n' "$RUN_ID"
    printf 'experiment=0.2c\n'
    printf 'literature_corpus=tcr_literature_v1\n'
    printf 'literature_documents=7\n'
    printf 'scientific_retrieval_tool=tcr_literature_mcp\n'
    printf 'scientific_retrieval_source=europe_pmc_only\n'
    printf 'scientific_retrieval_actual_usage=verify_agent_events_and_gateway_log\n'
    printf 'literature_reading=mandatory_all_seven_before_cycle1\n'
    printf 'experimental_condition=local_literature_plus_europepmc_gateway\n'
    printf 'websearch_permission=deny\n'
    printf 'webfetch_permission=deny\n'
    printf 'shell_permission=allow\n'
    printf 'docker_network=internal_bridge\n'
    printf 'network_egress=provider_proxy_plus_scientific_literature_gateway\n'
    printf 'allowlisted_hosts=%s\n' "$PROXY_ALLOWED_HOSTS"
    printf 'model_catalog_source=host_opencode_cached_models_dev_catalog_only\n'
    printf 'model_catalog_sha256=%s\n' "$CATALOG_SHA256"
    printf 'model_catalog_source_data=non_scientific_provider_metadata\n'
    printf 'runtime_opencode_data=fresh_per_run_database_nonscientific_bootstrap_no_prior_scientific_sessions_or_credentials\n'
    printf 'preflight=passed\n'
    printf 'agent_direct_internet_egress=blocked\n'
    printf 'scientific_gateway=europe_pmc_dual_homed_sidecar\n'
    printf 'gateway_reachable_by_agent_container=yes\n'
    printf 'gateway_query_filter=best_effort_not_data_loss_prevention\n'
    printf 'network_limit=TLS_paths_on_allowed_hosts_not_inspected\n'
    printf 'model=%s\n' "$MODEL"
    printf 'image=%s\n' "$IMAGE"
    printf 'agent_steps_max=45\n'
    printf 'scientific_cycles_max=5\n'
    printf 'git_commit=%s\n' "$(git -C "$REPO_ROOT" rev-parse HEAD)"
    date -u '+archived_at_utc=%Y-%m-%dT%H:%M:%SZ'
  } > "$AUDIT_DIR/run_metadata.txt"

  if [[ -s "$RESULTS/experiment_0_2c/session_export.json" ]]; then
    cp "$RESULTS/experiment_0_2c/session_export.json" \
      "$AUDIT_DIR/session_export.json"
  fi

  (
    cd "$AUDIT_DIR"
    for name in \
      runtime_agent.md \
      runtime_launcher.sh \
      experiment_protocol.md \
      literature_manifest.json \
      run_metadata.txt \
      provider_proxy.log \
      literature_gateway.log \
      runtime_opencode_config.json \
      runtime_literature_mcp.py \
      runtime_europepmc_gateway.py \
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
