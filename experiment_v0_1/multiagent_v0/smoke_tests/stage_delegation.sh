#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
STAGE="${1:?Provide a temporary staging directory}"

if [[ -d "$STAGE" ]] && [[ -n "$(ls -A "$STAGE")" ]]; then
    echo "Staging directory is not empty" >&2
    exit 1
fi

mkdir -p "$STAGE/.opencode/agents"

cp "$ROOT/../../framework/config/opencode.json" "$STAGE/opencode.json"
cp "$ROOT"/../../prompts/roles/tcr-ma-*.md \
   "$STAGE/.opencode/agents/"
cp "$ROOT/../../prompts/smoke_tests/delegation_prompt.txt" \
   "$STAGE/delegation_prompt.txt"

python3 - "$STAGE" <<'PY'
import json
import re
import sys
from pathlib import Path

stage = Path(sys.argv[1])
config_path = stage / "opencode.json"
config = json.loads(config_path.read_text())

# MCP is unrelated to this delegation-only test.
# This changes only the temporary staged copy.
config.pop("mcp", None)

config["default_agent"] = "tcr-ma-coordinator"
config_path.write_text(json.dumps(config, indent=2) + "\n")

model = "opencode/deepseek-v4.1-flash-free"

budgets = {
    "tcr-ma-coordinator": 14,
    "tcr-ma-reviewer": 8,
    "tcr-ma-biology": 6,
    "tcr-ma-statistics": 6,
}

for name, steps in budgets.items():
    path = stage / ".opencode/agents" / f"{name}.md"
    content = path.read_text()

    if not content.startswith("---\n"):
        raise RuntimeError(f"Invalid frontmatter: {name}")

    marker = re.search(
        r"(?m)^mode: (primary|subagent)$", content
    )
    if marker is None:
        raise RuntimeError(f"Missing mode: {name}")

    addition = f"\nmodel: {model}\nsteps: {steps}"
    content = (
        content[:marker.end()]
        + addition
        + content[marker.end():]
    )
    path.write_text(content)

    print(f"{name}: {steps} steps")

print("Staged model:", model)
print("Scientific datasets: not staged")
print("Europe PMC: disabled for this smoke test")
PY
