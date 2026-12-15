#!/usr/bin/env python3
"""Offline regression checks for the Special Course handover."""

from pathlib import Path
import subprocess as sp
import tempfile
import hashlib
import csv
import sys

REPO = Path(__file__).resolve().parents[2]

BASELINE = "b98a9d68087db76ddc81545c94e0750368479908"

VERSIONS = (
    "v0", "v1", "v2", "v3",
    "v3_ds8", "v4_ds8", "v4_ds8_kmer_guided"
)


def run(args, cwd=REPO, **kwargs):
    return sp.run(args, cwd=cwd, check=True, **kwargs)


def snapshot(folder):
    return {
        str(p.relative_to(folder)):
            hashlib.sha256(p.read_bytes()).hexdigest()
        for p in folder.rglob("*")
        if p.is_file()
    }


def stage_all(repo, runtime, smoke, output):

    checks = {}

    for version in VERSIONS:

        stage = output / ("stage_" + version)
        stage.mkdir(parents=True)

        run([
            "bash",
            str(runtime / "stage_scientific_pilot.sh"),
            str(stage),
            version
        ], cwd=repo, stdout=sp.DEVNULL)

        checks["stage_" + version] = snapshot(stage)

        dst = output / ("claude_" + version)

        run([
            sys.executable,
            str(runtime / "prepare_claude_runtime.py"),
            str(dst),
            version
        ], cwd=repo, stdout=sp.DEVNULL)

        checks["claude_" + version] = snapshot(dst)

    for name in ("delegation", "collaboration"):

        dst = output / ("smoke_" + name)
        dst.mkdir(parents=True)

        run([
            "bash",
            str(smoke / f"stage_{name}.sh"),
            str(dst)
        ], cwd=repo, stdout=sp.DEVNULL)

        checks["smoke_" + name] = snapshot(dst)

    return checks


def test_staging(root):

    original = root / "original"
    original.mkdir()

    archive = sp.check_output([
        "git", "archive", "--format=tar",
        BASELINE, "experiment_v0_1"
    ], cwd=REPO)

    run(
        ["tar", "-xf", "-", "-C", str(original)],
        input=archive
    )

    old_ma = original / "experiment_v0_1/multiagent_v0"

    before = stage_all(
        original,
        old_ma / "infra",
        old_ma / "smoke_tests",
        root / "before"
    )

    after = stage_all(
        REPO,
        REPO / "framework/runtime",
        REPO / "tests/smoke",
        root / "after"
    )

    assert before.keys() == after.keys()

    for name in before:

        assert before[name] == after[name], name

        print(
            "IDENTICAL", name,
            len(after[name]), "files"
        )

    print("Historical staging regression: PASSED")


def test_manifest(root):

    data = root / "synthetic_dataset"
    data.mkdir()

    with (data / "metadata.csv").open("w") as stream:

        writer = csv.writer(stream)
        writer.writerow(["filename"])

        for i in range(908):

            name = f"synthetic_{i:04d}.tsv"
            writer.writerow([name])

            (data / name).write_text(
                "junction_aa\nCASSYEQYF\n"
            )

    manifest = root / "synthetic.sha256"

    command = [
        sys.executable,
        str(REPO / "scripts/create_ds8_manifest.py"),
        str(data),
        str(manifest)
    ]

    run(command, stdout=sp.DEVNULL)

    assert len(manifest.read_text().splitlines()) == 909

    run([
        "sha256sum", "--check", "--quiet",
        "--strict", str(manifest)
    ], cwd=data)

    original = manifest.read_bytes()

    repeated = sp.run(command, capture_output=True)

    assert repeated.returncode != 0
    assert manifest.read_bytes() == original

    print("Manifest integrity: PASSED")
    print("Manifest overwrite protection: PASSED")

    (data / "synthetic_0000.tsv").write_text(
        "junction_aa\nMODIFIED\n"
    )

    modified = sp.run([
        "sha256sum", "--check", "--quiet",
        "--strict", str(manifest)
    ], cwd=data, capture_output=True)

    assert modified.returncode != 0

    print("Dataset modification detection: PASSED")


def test_shell_syntax():

    count = 0

    for directory in (
        "framework", "scripts", "legacy", "tests"
    ):
        for path in sorted(
            (REPO / directory).rglob("*.sh")
        ):
            run(["bash", "-n", str(path)])
            count += 1

    print(f"Shell syntax: PASSED ({count} scripts)")


def main():

    test_shell_syntax()

    with tempfile.TemporaryDirectory(
        prefix="tcr-offline-regression-"
    ) as tmp:

        root = Path(tmp)

        test_staging(root)
        test_manifest(root)

    print("\nALL OFFLINE REGRESSION CHECKS PASSED")
    print("No real datasets accessed.")
    print("No containers started.")
    print("No models executed.")


if __name__ == "__main__":
    main()
