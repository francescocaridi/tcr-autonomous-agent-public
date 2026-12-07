#!/usr/bin/env python3

import argparse
import hashlib
import json
import re
import shutil
from pathlib import Path


def require(condition, message):
    if not condition:
        raise SystemExit(f"STOP: {message}")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_id(value):
    require(
        re.fullmatch(r"\d{8}T\d{6}Z_ma_scientific_\d+", value),
        f"invalid run or investigation ID: {value}",
    )


def inventory(directories):
    records = {}

    for group, directory in directories.items():
        require(directory.is_dir(), f"missing directory: {directory}")
        require(not directory.is_symlink(), f"symlink: {directory}")

        for path in sorted(directory.rglob("*")):
            require(not path.is_symlink(), f"symlink: {path}")

            if path.is_dir():
                continue

            require(path.is_file(), f"unsupported file: {path}")

            key = f"{group}/{path.relative_to(directory).as_posix()}"

            records[key] = {
                "size_bytes": path.stat().st_size,
                "sha256": digest(path),
            }

    return records


def session_metadata(audit, parent, investigation, version):
    directory = audit / parent

    manifest = directory / "experiment_manifest.txt"
    dataset = directory / "dataset_input.sha256"

    require(manifest.is_file(), "missing experiment manifest")
    require(dataset.is_file(), "missing dataset manifest")

    fields = {}

    for line in manifest.read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            fields[key] = value

    expected = {
        "run_id": parent,
        "investigation_id": investigation,
        "pilot_version": version,
    }

    for key, value in expected.items():
        require(fields.get(key) == value, f"unexpected {key}")

    commit = fields.get("git_commit", "")

    require(
        re.fullmatch(r"[0-9a-f]{40,64}", commit),
        "invalid recorded Git commit",
    )

    dataset_sha = digest(dataset)

    require(
        fields.get("input_dataset_manifest_sha256") == dataset_sha,
        "dataset manifest mismatch",
    )

    return {
        "run_id": parent,
        "investigation_id": investigation,
        "pilot_version": version,
        "git_commit": commit,
        "dataset_manifest_sha256": dataset_sha,
        "experiment_manifest_sha256": digest(manifest),
        "producer_exit_status": fields.get("producer_exit_status"),
    }


def directories(root, run_id):
    return {
        group: root / group / "runs" / run_id
        for group in ("work", "results")
    }


def create(args):
    metadata = session_metadata(
        args.audit, args.parent, args.investigation, args.version
    )

    records = inventory(directories(args.root, args.parent))

    require(records, "empty scientific checkpoint")

    checkpoint = {
        "schema_version": 1,
        **metadata,
        "files": records,
    }

    output = args.audit / args.parent / "ds8_checkpoint.json"

    with output.open("x") as stream:
        json.dump(checkpoint, stream, indent=2, sort_keys=True)
        stream.write("\n")

    print("Checkpoint:", output)
    print("Investigation:", args.investigation)
    print("Parent:", args.parent)
    print("Files:", len(records))
    print("Checkpoint SHA256:", digest(output))


def restore(args):
    validate_id(args.new_run)

    require(args.new_run != args.parent, "source equals destination")
    require(
        args.new_run != args.investigation,
        "cannot restore into original investigation directory",
    )

    checkpoint_path = (
        args.audit / args.parent / "ds8_checkpoint.json"
    )

    require(
        digest(checkpoint_path) == args.checkpoint_sha,
        "checkpoint manifest hash mismatch",
    )

    checkpoint = json.loads(checkpoint_path.read_text())

    require(checkpoint.get("schema_version") == 1, "unknown schema")

    metadata = session_metadata(
        args.audit, args.parent, args.investigation, args.version
    )

    for key, value in metadata.items():
        require(
            checkpoint.get(key) == value,
            f"checkpoint metadata mismatch: {key}",
        )

    require(
        checkpoint["git_commit"] == args.commit,
        "framework commit mismatch",
    )

    require(
        checkpoint["dataset_manifest_sha256"] == args.dataset_sha,
        "different dataset",
    )

    sources = directories(args.root, args.parent)
    destinations = directories(args.root, args.new_run)
    records = checkpoint["files"]

    require(records, "empty checkpoint")

    require(
        inventory(sources) == records,
        "source artifacts changed",
    )

    for directory in destinations.values():
        require(not directory.is_symlink(), "destination symlink")
        require(
            not directory.exists() or not any(directory.iterdir()),
            f"destination is not empty: {directory}",
        )

    for key, record in sorted(records.items()):
        group, relative = key.split("/", 1)
        rel = Path(relative)

        require(
            group in sources
            and not rel.is_absolute()
            and ".." not in rel.parts,
            f"invalid checkpoint path: {key}",
        )

        src = sources[group] / rel
        dst = destinations[group] / rel

        require(not dst.exists(), f"destination exists: {dst}")

        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)

        require(
            dst.stat().st_size == record["size_bytes"]
            and digest(dst) == record["sha256"],
            f"copied artifact mismatch: {key}",
        )

    provenance = {
        "kind": "ds8_scientific_continuation",
        "investigation_id": args.investigation,
        "parent_run_id": args.parent,
        "new_run_id": args.new_run,
        "checkpoint_sha256": args.checkpoint_sha,
        "dataset_manifest_sha256": args.dataset_sha,
        "git_commit": args.commit,
        "inherited_files": len(records),
        "independent_replication": False,
    }

    output = (
        destinations["results"] / "coordination"
        / f"continuation_{args.new_run}_provenance.json"
    )

    output.parent.mkdir(parents=True, exist_ok=True)

    with output.open("x") as stream:
        json.dump(provenance, stream, indent=2)
        stream.write("\n")

    print("Checkpoint restoration: PASSED")
    print("Investigation:", args.investigation)
    print("Parent:", args.parent)
    print("New run:", args.new_run)
    print("Recovered files:", len(records))


parser = argparse.ArgumentParser()

parser.add_argument("action", choices=["create", "restore"])
parser.add_argument("--root", type=Path, required=True)
parser.add_argument("--audit", type=Path, required=True)
parser.add_argument("--parent", required=True)
parser.add_argument("--investigation", required=True)

parser.add_argument(
    "--version",
    choices=("v3_ds8", "v4_ds8", "v4_ds8_kmer_guided"),
    default="v3_ds8",
)
parser.add_argument("--new-run")
parser.add_argument("--checkpoint-sha")
parser.add_argument("--commit")
parser.add_argument("--dataset-sha")

args = parser.parse_args()

validate_id(args.parent)
validate_id(args.investigation)

if args.action == "create":
    create(args)
else:
    for name in (
        "new_run", "checkpoint_sha", "commit", "dataset_sha"
    ):
        require(getattr(args, name), f"missing argument: {name}")

    restore(args)
