
#!/usr/bin/env python3
"""Capture OpenCode JSONL events in a host-controlled audit archive."""

import argparse
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
import re
import sys


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-root", required=True)
    parser.add_argument("--run-id", required=True)
    args = parser.parse_args()

    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,127}", args.run_id):
        parser.error("Invalid run ID")

    # Never place the independent audit archive inside the repository.
    repo_root = Path(__file__).resolve().parents[2]
    archive_root = Path(args.archive_root).expanduser().resolve()

    if archive_root == repo_root or repo_root in archive_root.parents:
        parser.error("The audit archive must be outside the repository")

    os.umask(0o077)
    archive_root.mkdir(parents=True, exist_ok=True, mode=0o700)

    run_dir = archive_root / args.run_id
    run_dir.mkdir(mode=0o700)

    events_path = run_dir / "agent_events.jsonl"
    event_count = 0
    event_types = set()
    session_ids = set()

    # Read OpenCode JSONL events from standard input.

    # Preserve the raw stream, including malformed events.
    # Validation failures must not produce a successful capture status.
    invalid_lines = []
    raw_event_count = 0

    with events_path.open("xb") as output:
        for line_number, raw in enumerate(sys.stdin.buffer, 1):
            if not raw.strip():
                continue

            raw_event_count += 1
            output.write(
                raw if raw.endswith(b"\n") else raw + b"\n"
            )

            try:
                event = json.loads(raw)

                if not isinstance(event, dict) or not isinstance(
                    event.get("type"), str
                ):
                    raise ValueError("Missing or invalid event type")

            except (ValueError, UnicodeDecodeError) as exc:
                invalid_lines.append({
                    "line": line_number,
                    "error_type": type(exc).__name__,
                })
                continue

            event_count += 1
            event_types.add(event["type"])

            for key in ("sessionID", "session_id"):
                session_id = event.get(key)
                if isinstance(session_id, str) and session_id:
                    session_ids.add(session_id)

        output.flush()
        os.fsync(output.fileno())

    validation_passed = event_count > 0 and not invalid_lines

    summary = {
        "run_id": args.run_id,
        "captured_at_utc": datetime.now(timezone.utc).isoformat(),
        "stream_validation": (
            "passed" if validation_passed else "failed"
        ),
        "raw_event_count": raw_event_count,
        "valid_event_count": event_count,
        "event_count": event_count,
        "event_types": sorted(event_types),
        "session_ids": sorted(session_ids),
        "invalid_lines": invalid_lines,
        "producer_exit_status_verified": False,
    }

    summary_path = run_dir / "capture_summary.json"
    summary_path.write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )

    # Generate checksums even when event validation fails.
    manifest_path = run_dir / "manifest.sha256"
    manifest_path.write_text(
        f"{sha256_file(events_path)}  agent_events.jsonl\n"
        f"{sha256_file(summary_path)}  capture_summary.json\n",
        encoding="utf-8",
    )

    if not validation_passed:
        print(
            "ERROR: Event stream validation failed; "
            "diagnostic artifacts preserved.",
            file=sys.stderr,
        )
        raise SystemExit(1)

    print(f"Audit capture OK: {event_count} events")
    print(f"Archive: {run_dir}")

if __name__ == "__main__":
    main()
