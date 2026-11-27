#!/usr/bin/env python3
import json
import sys
from pathlib import Path

root = Path(__file__).resolve().parent.parent
destination = Path(sys.argv[1]).resolve()
version = sys.argv[2] if len(sys.argv) > 2 else "v1"
if version not in ("v0", "v1", "v2", "v3"):
    raise SystemExit(f"Unsupported version: {version}")

if destination.exists():
    raise SystemExit("Destination already exists; refusing overwrite.")

destination.mkdir(parents=True)

roles = {
    "biology": ["Read", "Grep", "Glob", "Write", "Edit", "mcp__tcr_literature__literature_search"],
    "statistics": ["Read", "Grep", "Glob", "Write", "Edit", "Bash"],
    "reviewer": ["Read", "Grep", "Glob"],
}

agents = {}

def load(role):
    path = root / ".opencode/agents" / f"tcr-ma-{role}.md"
    text = path.read_text()
    if not text.startswith("---\n") or "\n---\n" not in text:
        raise RuntimeError(f"Invalid agent source: {role}")
    body = text.split("\n---\n", 1)[1]

    if version in ("v2", "v3"):
        dataset_path = (
            "/workspace/data/discovery_320/"
            if version == "v2"
            else "/workspace/data/benchmark_100/"
        )
        body += (
            f"\n\n## {version.upper()} experiment-specific context\n"
            f"Follow /workspace/protocols/multiagent_pilot_{version}.md.\n"
            "The only authorized dataset is "
            f"{dataset_path}.\n"
            f"It contains {320 if version == 'v2' else 100} balanced repertoires; "
            "sequence input is junction_aa only.\n"
            "The reserved holdout and historical results "
            "are unavailable and prohibited.\n"
            "This runtime uses Claude Code on WSL with "
            "Bubblewrap filesystem mounts.\n"
            "Do not assume legacy Docker agent resource limits "
            "or OpenCode frontmatter permissions apply.\n"
            "Respect the role-specific output boundaries "
            "specified by the current protocol.\n"
        )

    if version in ("v2", "v3") and role == "statistics":
        body += (
            f"\n\n## {version.upper()} scientific Python runtime\n"
            "For all Python scripts and library checks, invoke the "
            "dedicated interpreter explicitly through Bash.\n"
            "Example: \"$HOME/tcr_science_v2_env/bin/python\" "
            "/workspace/work/statistics/analysis.py\n"
            "Do not rely on the default python or python3 commands, "
            "which may resolve to the system interpreter.\n"
            "Create scripts using the Write tool, then execute them "
            "with a simple Bash command.\n"
            "Do not change sandbox permissions or attempt to "
            "circumvent permission denials.\n"
        )

    return body

for role, tools in roles.items():
    agents[f"tcr-ma-{role}"] = {
        "maxTurns": (
            {"biology": 20, "statistics": 48, "reviewer": 30}
            if version in ("v2", "v3")
            else {"biology": 12, "statistics": 24, "reviewer": 20}
        )[role],
        "description": f"TCR {role} scientific specialist",
        "prompt": load(role),
        "tools": tools,
    }

agents["tcr-ma-coordinator"] = {
    "description": "Coordinates scientific investigation and specialist reviews",
    "prompt": load("coordinator"),
    "tools": [
        "Read", "Grep", "Glob", "Write", "Edit",
        "Agent(tcr-ma-biology,tcr-ma-statistics,tcr-ma-reviewer)"
    ],
    "maxTurns": 72 if version == "v3" else (48 if version == "v2" else 24),
}

(destination / "agents.json").write_text(
    json.dumps(agents, indent=2) + "\n"
)

(destination / "coordinator.txt").write_text(
    load("coordinator")
)

print("Coordinator: original scientific instructions")
for name in agents:
    print(f"{name}: original scientific instructions")
print("Claude Code runtime configuration prepared.")
print("No models executed.")
