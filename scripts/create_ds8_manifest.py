#!/usr/bin/env python3

import argparse
import csv
import hashlib
import os
from pathlib import Path


def sha256(path):
    digest = hashlib.sha256()

    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)

    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(
        description="Generate a DS8 dataset integrity manifest."
    )
    parser.add_argument("dataset", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    dataset = args.dataset.resolve()
    output = args.output.resolve()

    if output.exists():
        parser.error("Output already exists; refusing to overwrite.")

    if output.is_relative_to(dataset):
        parser.error("The manifest must be outside the dataset.")

    metadata = dataset / "metadata.csv"

    if not metadata.is_file():
        parser.error("Missing metadata.csv")

    with metadata.open(
        encoding="utf-8-sig", newline=""
    ) as stream:
        rows = list(csv.DictReader(stream))

    names = [row["filename"] for row in rows]

    if len(names) != 908 or len(set(names)) != 908:
        parser.error("Expected 908 distinct repertoire filenames.")

    for name in names:
        if (
            Path(name).name != name
            or not name.endswith(".tsv")
            or any(c in name for c in "\r\n\\")
        ):
            parser.error(f"Invalid repertoire filename: {name!r}")

        path = dataset / name

        if not path.is_file() or path.resolve().parent != dataset:
            parser.error(f"Missing or invalid repertoire: {name}")

    if {p.name for p in dataset.glob("*.tsv")} != set(names):
        parser.error("Metadata and repertoire files do not match.")

    lines = [f"{sha256(metadata)}  metadata.csv"]

    for i, name in enumerate(sorted(names, key=os.fsencode), 1):
        lines.append(f"{sha256(dataset / name)}  ./{name}")

        if i % 100 == 0:
            print(f"Hashed {i}/908 repertoires", flush=True)

    output.parent.mkdir(parents=True, exist_ok=True)

    with output.open("x", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")

    print(f"Manifest created: {output}")
    print(f"Entries: {len(lines)}")
    print(f"Manifest SHA256: {sha256(output)}")


if __name__ == "__main__":
    main()
