#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV="$HOME/tcr_science_v2_env"
STATUS=0

echo "=== HOST DEPENDENCIES ==="

for CMD in git python3 docker bwrap socat timeout realpath sha256sum; do
    if command -v "$CMD" >/dev/null; then
        printf 'OK      %s\n' "$CMD"
    else
        printf 'MISSING %s\n' "$CMD"
        STATUS=1
    fi
done

if command -v rg >/dev/null; then
    echo "OK      Host ripgrep"
else
    echo "WARNING Host ripgrep not installed"
fi

echo
echo "=== SCIENTIFIC PYTHON ENVIRONMENT ==="

if [[ -x "$VENV/bin/python" ]]; then

    if "$VENV/bin/python" - "$REPO_ROOT" <<'PY'
from pathlib import Path
from importlib.metadata import version, PackageNotFoundError
import platform
import sys

root = Path(sys.argv[1]) / "environment"
expected = (root / "python-version.txt").read_text().strip()
actual = platform.python_version()

ok = actual == expected

print(f"Python: {actual} (expected {expected})")

for line in (root / "requirements-science.txt").read_text().splitlines():
    name, required = line.split("==", 1)

    try:
        installed = version(name)
    except PackageNotFoundError:
        installed = "MISSING"

    match = installed == required
    ok = ok and match

    print(
        "OK" if match else "MISMATCH",
        name, installed,
        f"(expected {required})"
    )

sys.exit(0 if ok else 1)
PY
    then
        "$VENV/bin/python" -m pip check || STATUS=1
    else
        STATUS=1
    fi

else
    echo "MISSING $VENV"
    STATUS=1
fi

echo
echo "=== CLAUDE CODE ==="

if [[ -x "$HOME/.local/bin/claude" ]]; then
    "$HOME/.local/bin/claude" --version || STATUS=1
else
    echo "MISSING Claude Code executable"
    STATUS=1
fi

if [[ -d "$HOME/.claude" && -f "$HOME/.claude.json" ]]; then
    echo "Local Claude configuration: present"
else
    echo "MISSING local Claude configuration"
    STATUS=1
fi

echo "Provider authentication not tested."

echo
echo "=== DOCKER ENGINE ==="

if SERVER=$(docker info --format '{{.ServerVersion}}' 2>&1); then
    echo "Docker engine: reachable"
    echo "Server version: $SERVER"

    echo
    echo "=== LOCAL DOCKER IMAGES ==="

    for IMAGE in \
        tcr-opencode:2.0.18 \
        tcr-opencode-ma:2.3.2-claude
    do
        if docker image inspect "$IMAGE" >/dev/null 2>&1; then
            echo "OK $IMAGE"
        else
            echo "MISSING $IMAGE"
            STATUS=1
        fi
    done
else
    echo "Docker engine: UNREACHABLE"
    printf '%s\n' "$SERVER"
    echo "Image availability could not be determined."
    STATUS=1
fi

echo
echo "=== SUMMARY ==="

if [[ "$STATUS" == 0 ]]; then
    echo "Static environment checks: PASSED"
else
    echo "Static environment checks: INCOMPLETE"
fi

echo "No containers started."
echo "No model calls made."
echo "Live sandbox and provider integration not tested."

exit "$STATUS"
