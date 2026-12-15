from pathlib import Path
import hashlib
import json
import subprocess as sp
import sys
import tempfile

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / 'framework/checkpoint/ds8_checkpoint.py'

PARENT = '20000101T000000Z_ma_scientific_1'
CHILD = '20000101T010000Z_ma_scientific_2'
COMMIT = 'a' * 40


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():

    with tempfile.TemporaryDirectory(
        prefix='tcr-checkpoint-test-'
    ) as tmp:

        base = Path(tmp)
        root = base / 'custom_run_storage'
        audit = base / 'audit'

        parent_audit = audit / PARENT
        parent_audit.mkdir(parents=True)

        dataset = parent_audit / 'dataset_input.sha256'
        dataset.write_text('synthetic dataset manifest\n')
        dataset_sha = sha(dataset)

        (parent_audit / 'experiment_manifest.txt').write_text(
            f'run_id={PARENT}\ninvestigation_id={PARENT}\n'
            'pilot_version=v4_ds8_kmer_guided\n'
            f'git_commit={COMMIT}\n'
            f'input_dataset_manifest_sha256={dataset_sha}\n'
            'producer_exit_status=0\n'
        )

        artifacts = {
            'work': (
                'analysis/example.py',
                b'print(42)\n'
            ),
            'results': (
                'statistics/example.json',
                b'{"synthetic": true}\n'
            ),
        }

        for group, (relative, content) in artifacts.items():

            path = root / group / 'runs' / PARENT / relative
            path.parent.mkdir(parents=True)
            path.write_bytes(content)

        common = [
            '--root', str(root),
            '--audit', str(audit),
            '--parent', PARENT,
            '--investigation', PARENT,
            '--version', 'v4_ds8_kmer_guided',
        ]

        def execute(action, extra=(), error=None):

            result = sp.run(
                [sys.executable, str(SCRIPT),
                 action, *common, *extra],
                capture_output=True,
                text=True
            )

            if error is None:
                assert result.returncode == 0, result.stderr
            else:
                assert result.returncode != 0, result.stdout
                assert error in result.stderr, result.stderr
                print('REJECTED:', error)

        execute('create')

        checkpoint = parent_audit / 'ds8_checkpoint.json'
        checkpoint_sha = sha(checkpoint)

        assert len(
            json.loads(checkpoint.read_text())['files']
        ) == 2

        print('Checkpoint creation: PASSED')

        def restore(
            commit=COMMIT,
            data_sha=dataset_sha,
            manifest_sha=checkpoint_sha,
            error=None
        ):

            execute('restore', [
                '--new-run', CHILD,
                '--commit', commit,
                '--dataset-sha', data_sha,
                '--checkpoint-sha', manifest_sha,
            ], error=error)

        restore(
            commit='b' * 40,
            error='framework commit mismatch'
        )

        restore(
            data_sha='0' * 64,
            error='different dataset'
        )

        restore(
            manifest_sha='0' * 64,
            error='checkpoint manifest hash mismatch'
        )

        relative, content = artifacts['work']

        source = root / 'work/runs' / PARENT / relative

        source.write_bytes(b'changed\n')

        restore(error='source artifacts changed')

        source.write_bytes(content)

        assert all(
            not (root / group / 'runs' / CHILD).exists()
            for group in artifacts
        )

        restore()

        for group, (relative, content) in artifacts.items():

            for run_id in (PARENT, CHILD):

                path = (
                    root / group / 'runs'
                    / run_id / relative
                )

                assert path.read_bytes() == content

        provenance = (
            root / 'results/runs' / CHILD / 'coordination'
            / f'continuation_{CHILD}_provenance.json'
        )

        record = json.loads(provenance.read_text())

        assert record['inherited_files'] == 2
        assert record['independent_replication'] is False
        assert record['parent_run_id'] == PARENT
        assert sha(checkpoint) == checkpoint_sha

        print('Restoration and provenance: PASSED')

        restore(error='destination is not empty')

    print('ALL CHECKPOINT TESTS PASSED')


if __name__ == '__main__':
    main()
