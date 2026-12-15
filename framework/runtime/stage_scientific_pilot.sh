#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
REPO_ROOT="$(cd "$HERE/../.." && pwd)"
STAGE="${1:?Provide an empty staging directory}"

VERSION="${2:-v0}"

case "$VERSION" in
  v0|v1|v2|v3|v3_ds8|v4_ds8|v4_ds8_kmer_guided) ;;
  *)
    echo "Unsupported pilot version: $VERSION" >&2
    exit 1
    ;;
esac

PROTOCOL="$REPO_ROOT/protocols/multi_agent/multiagent_pilot_${VERSION}.md"
BACKGROUND="$REPO_ROOT/background/biological_background_v1.md"

# Require the verified scientific data contract.
grep -q '^## Verified pilot data contract' "$PROTOCOL" || {
  echo "Verified data contract missing from protocol." >&2
  exit 1
}

# Never overwrite an existing staging workspace.
if [[ ! -d "$STAGE" ]] || [[ -n "$(ls -A "$STAGE")" ]]; then
  echo "Staging directory must exist and be empty." >&2
  exit 1
fi

mkdir -p \
  "$STAGE/.opencode/agents" \
  "$STAGE/protocols" \
  "$STAGE/background" \
  "$STAGE/tools"

cp "$ROOT/config/opencode.json" "$STAGE/opencode.json"
cp "$PROTOCOL" "$STAGE/protocols/"
if [[ "$VERSION" != v3_ds8 && "$VERSION" != v4_ds8 && "$VERSION" != v4_ds8_kmer_guided ]]; then
  cp "$BACKGROUND" "$STAGE/background/"
fi

# V2/V3 offline scientific literature. Staged read-only in Bubblewrap.
if [[ "$VERSION" == v2 || "$VERSION" == v3 || "$VERSION" == v3_ds8 || "$VERSION" == v4_ds8 || "$VERSION" == v4_ds8_kmer_guided ]]; then
  LIT_SOURCE="$REPO_ROOT/background/literature_v1/text"
  LIT_STAGE="$STAGE/background/literature"
  mkdir -p "$LIT_STAGE"

  cp "$LIT_SOURCE/IMR-340-0.txt" "$LIT_STAGE/"
  cp "$LIT_SOURCE/fimmu-12-640725.txt" "$LIT_STAGE/"
  cp "$LIT_SOURCE/NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper.txt" "$LIT_STAGE/"
fi

cp "$REPO_ROOT"/prompts/roles/tcr-ma-*.md \
   "$STAGE/.opencode/agents/"

cp "$REPO_ROOT/framework/tools/literature/literature_mcp.py" \
   "$STAGE/tools/literature_mcp.py"

cp "$REPO_ROOT/framework/tools/literature/europepmc_gateway.py" \
   "$STAGE/tools/europepmc_gateway.py"

python3 - "$STAGE" "$VERSION" <<'PY'
import json
import sys
from pathlib import Path

stage = Path(sys.argv[1])
version = sys.argv[2]
config = json.loads((stage / "opencode.json").read_text())

assert config["default_agent"] == "tcr-ma-coordinator"
assert "tcr_literature" in config["mcp"]["servers"]

# Preliminary per-session limits, not a global token budget.
budgets = {
    "tcr-ma-coordinator": 24,
    "tcr-ma-biology": 12,
    "tcr-ma-statistics": 24,
    "tcr-ma-reviewer": 20 if version in ("v1", "v2", "v3", "v3_ds8", "v4_ds8", "v4_ds8_kmer_guided") else 8,
}

model = "claude-agent/sonnet"

for name, steps in budgets.items():
    path = stage / ".opencode/agents" / f"{name}.md"
    text = path.read_text()

    parts = text.split("\n---\n", 1)
    if len(parts) != 2 or not parts[0].startswith("---\n"):
        raise RuntimeError(f"Invalid frontmatter: {name}")

    header, body = parts

    lines = [
        line for line in header.splitlines()
        if not line.startswith(("model:", "steps:"))
    ]

    lines.extend([
        f"model: {model}",
        f"steps: {steps}"
    ])

    path.write_text(
        "\n".join(lines) + "\n---\n" + body
    )

    print(f"{name}: {steps} steps")

print("Europe PMC: configured")
print("Dataset: will be mounted read-only by launcher")
print("Historical results: excluded")
print("Holdout: excluded")
print(f"Pilot version: {version}")
print("Scientific staging: READY")
PY
