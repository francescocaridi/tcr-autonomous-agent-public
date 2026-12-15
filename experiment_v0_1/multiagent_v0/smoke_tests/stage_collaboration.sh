#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
EXP_ROOT="$(cd "$ROOT/.." && pwd)"
STAGE="${1:?Provide a staging directory}"

# Reuse the existing, validated staging procedure.
bash "$HERE/stage_delegation.sh" "$STAGE"

mkdir -p "$STAGE/tools" "$STAGE/background"

cp "$ROOT/../../framework/config/opencode.json" "$STAGE/opencode.json"

cp "$HERE/../../../prompts/smoke_tests/collaboration_prompt.txt" \
   "$STAGE/collaboration_prompt.txt"

cp "$EXP_ROOT/../background/biological_background_v1.md" \
   "$STAGE/background/biological_background_v1.md"

cp "$EXP_ROOT/../framework/tools/literature/literature_mcp.py" \
   "$STAGE/tools/literature_mcp.py"

cp "$EXP_ROOT/../framework/tools/literature/europepmc_gateway.py" \
   "$STAGE/tools/europepmc_gateway.py"

python3 - "$STAGE" <<'PY'
import json
import re
import sys
from pathlib import Path

stage = Path(sys.argv[1])

budgets = {
    "tcr-ma-coordinator": 22,
    "tcr-ma-biology": 14,
    "tcr-ma-statistics": 12,
    "tcr-ma-reviewer": 6,
}

for name, steps in budgets.items():
    path = stage / ".opencode/agents" / f"{name}.md"
    content = path.read_text()

    updated, count = re.subn(
        r"(?m)^steps:\s*\d+\s*$",
        f"steps: {steps}",
        content,
        count=1,
    )

    if count != 1:
        raise RuntimeError(f"Missing step budget: {name}")

    path.write_text(updated)
    print(f"{name}: {steps} steps")

config = json.loads(
    (stage / "opencode.json").read_text()
)

assert "tcr_literature" in config["mcp"]["servers"]

print("Europe PMC MCP: enabled")
print("Scientific datasets: NOT staged")
print("Historical results: NOT staged")
print("Collaboration staging: READY")
PY
