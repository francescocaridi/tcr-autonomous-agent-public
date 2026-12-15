#!/usr/bin/env python3
import json
import sys
from pathlib import Path

root = Path(__file__).resolve().parent.parent
destination = Path(sys.argv[1]).resolve()
version = sys.argv[2] if len(sys.argv) > 2 else "v1"
if version not in ("v0", "v1", "v2", "v3", "v3_ds8", "v4_ds8", "v4_ds8_kmer_guided"):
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
    path = root.parent.parent / "prompts/roles" / f"tcr-ma-{role}.md"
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


    if version in ("v3_ds8", "v4_ds8", "v4_ds8_kmer_guided"):
        if role == "biology":
            body = body.replace(
                "Use the concise biological background supplied with\n"
                "the experiment as your initial foundation.",
                "Use the available offline scientific literature and\n"
                "Europe PMC as your biological reference sources."
            )
            body = body.replace(
                "Do not rely exclusively on the initial biological\n"
                "background or your internal scientific knowledge.",
                "Do not rely exclusively on your internal scientific knowledge."
            )

        if role == "statistics":
            body = body.replace(
                "Runtime filesystem restrictions are enforced\n"
                "separately by the Docker configuration.",
                "Runtime filesystem restrictions are enforced\n"
                "by the Claude Code sandbox and Bubblewrap."
            )

        body += (
            f"\n\n## {version.split(chr(95))[0].upper()} Dataset 8 experiment-specific context\n"
            f"Follow /workspace/protocols/multiagent_pilot_{version}.md.\n"
            "The only authorized dataset is /workspace/data/ds8/.\n"
            "It contains 908 repertoires: 298 positive and 610 negative.\n"
            "Use the verified field-level data contract in the protocol.\n"
            "The complete original input must remain unchanged.\n"
            "No separate introductory biological background is supplied.\n"
            "Three offline scientific papers are available under "
            "/workspace/background/literature/.\n"
            "Other datasets, historical results and earlier holdouts "
            "are unavailable and prohibited.\n"
            "This runtime uses Claude Code on WSL with "
            "Bubblewrap filesystem mounts.\n"
            "Do not assume legacy Docker agent resource limits "
            "or OpenCode frontmatter permissions apply.\n"
            "Respect the role-specific output boundaries "
            "specified by the current protocol.\n"
        )

    if version in ("v2", "v3", "v3_ds8", "v4_ds8", "v4_ds8_kmer_guided") and role == "statistics":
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


    if version in ("v4_ds8", "v4_ds8_kmer_guided"):
        guidance = {'coordinator': 'Follow protocol section 5.1. Balance early scientific exploration with selective refinement. Compare additional work on an existing methodological family against distinct alternatives. Preserve resources for substantive execution, critical review and synthesis.', 'statistics': 'Follow protocol section 5.1. Distinguish statistical validity from sensitivity. Low power alone need not prevent a valid exploratory readout. Keep calibration proportionate and predefine appropriate fallback analyses. Respect frozen decision rules and account for adaptive selection.', 'reviewer': 'Follow protocol section 5.1. Distinguish statistical invalidity from limited sensitivity. Evaluate whether additional methodological requirements are proportionate to the scientific question and actual strength of claims.'}
        if role in guidance:
            body += "\n\n## V4 scientific exploration\n" + guidance[role] + "\n"


    if version == "v4_ds8_kmer_guided":
        body += (
            "\n\n## Shared structured scientific memory\n"
            "Follow protocol section 8.2. "
            "Use the shared scientific state to preserve "
            "continuity and avoid unnecessary duplication. "
            "Verify important claims against primary artifacts.\n"
        )

        if role == "coordinator":
            body += (
                "Maintain and update the current scientific state. "
                "Include its exact path in each delegation. "
                "Preserve inherited state files unchanged.\n"
            )
        else:
            body += (
                "Consult the current scientific state identified "
                "by the Coordinator before substantive work. "
                "Do not modify the shared state. "
                "Return findings, artifact references, limitations "
                "and unresolved issues to the Coordinator.\n"
            )

    return body

for role, tools in roles.items():
    agents[f"tcr-ma-{role}"] = {
        "maxTurns": (
            {"biology": 20, "statistics": 60 if version in ("v3_ds8", "v4_ds8", "v4_ds8_kmer_guided") else 48, "reviewer": 30}
            if version in ("v2", "v3", "v3_ds8", "v4_ds8", "v4_ds8_kmer_guided")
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
    "maxTurns": 72 if version in ("v3", "v3_ds8", "v4_ds8", "v4_ds8_kmer_guided") else (48 if version == "v2" else 24),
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
