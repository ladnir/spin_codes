"""Reader-facing SPIN artifact commands. No search or benchmark is implicit."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = Path('workstreams/paper_architecture/certificates/single_sampled_ba_rm2sub')
MANIFEST_SHA = 'cd5afa44c245bc46b6c55376d5f86908c5c0d069d17b1b5669c64a28ed466786'
OLD_SELECTION = ('constructions/riffle_bchperm_transpose_bitshuffle_splitstate_preaddmul_'
                 'rm2sub_t128_s20/receipts/min_state/s19_rm2sub_selection.json')


def checked_path(name, root=ROOT):
    path = (root / name).resolve()
    if not path.is_relative_to(root.resolve()):
        raise ValueError(f'Path escapes artifact: {name}')
    return path


def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def authenticated_json(path, expected):
    if sha(path) != expected:
        raise ValueError(f'Manifest hash mismatch: {path}')
    return json.loads(path.read_text(encoding='utf-8'))


def asymptotic_entries():
    """The Scalable SPIN BA-outer certificate bundle and its frozen inputs."""
    manifest = authenticated_json(ROOT / BUNDLE / 'SINGLE_SAMPLED_BA_RM2SUB_CERTIFICATE_MANIFEST.json', MANIFEST_SHA)
    entries = [(BUNDLE / Path(e['path']).name, e['sha256']) for e in manifest['local_files']]
    entries += [(BUNDLE / 'linear_time_audit' / Path(e['path']).name, e['sha256'])
                for e in manifest['companion_linear_time_files']]
    entries += [(Path('artifact/data/asymptotic/s19_rm2sub_selection.json')
                 if e['path'] == OLD_SELECTION else Path(e['path']), e['sha256'])
                for e in manifest['frozen_dependencies']]
    if len(entries) != 31:
        raise ValueError('Expected 31 asymptotic manifest entries')
    return entries


def check_asymptotic():
    entries = asymptotic_entries()
    for name, expected in entries:
        if sha(checked_path(name)) != expected:
            raise ValueError(f'Asymptotic dependency changed: {name}')
    print('Asymptotic manifest: 31 entries authenticated; no interval replay.', flush=True)


def run(*args, cwd=ROOT):
    print('+ ' + ' '.join(map(str, args)), flush=True)
    subprocess.run(list(map(str, args)), cwd=cwd, check=True)


def quick():
    check_asymptotic()
    run(sys.executable, '-B', ROOT / 'paper/build_application_tables.py', '--check')
    print('QUICK CHECK PASSED (retained evidence, not full numerical replay)', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['quick', 'paper'])
    args = parser.parse_args()
    quick()
    if args.command == 'paper':
        (ROOT / 'output/pdf').mkdir(parents=True, exist_ok=True)
        run('latexmk', '-pdf', '-interaction=nonstopmode', '-halt-on-error',
            '-outdir=../output/pdf', '-jobname=spin_codes_draft', 'main.tex', cwd=ROOT / 'paper')
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f'Artifact check failed: {error}', file=sys.stderr)
        raise SystemExit(1)
