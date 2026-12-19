"""Regenerate one Turbo s22 endpoint from the checked-in plans. Lean checks it separately."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = {14: '64.25152', 16: '62.34042', 18: '60.36266', 20: '58.36785',
            22: '56.3691', 24: '54.36978', 26: '52.32161'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exponent', type=int, choices=EXPECTED)
    e = parser.parse_args().exponent
    plan = ROOT / 'ladder_plans' / f'g{e}'
    cache = ROOT / '.lake/turbo'
    dest = cache / 'ladder' / plan.name
    config = json.loads((plan / 'config.json').read_text())
    tail = json.loads((plan / 'tail_plan.json').read_text())
    k = 1 << e
    if (config['e'], config['K'], config['L'], config['R'], config['D']) != (
            e, k, k // 128, k // 2048, 2 * k // 10):
        raise ValueError(f'Wrong geometry in {plan}')
    q = 3
    for piece in tail:
        if piece['qlo'] != q or piece['qhi'] < q:
            raise ValueError(f'Invalid occupation range at {q}')
        q = piece['qhi'] + 1
    if q != config['L'] + 1:
        raise ValueError('Incomplete occupation coverage')

    env = dict(os.environ, TURBO_QCHUNK_EXACT=str(4 if e >= 24 else 6 if e == 22 else 30),
               TURBO_QCHUNK_MARK='40')

    def run(script, *args):
        subprocess.run([sys.executable, '-B', str(ROOT / 'scripts' / script), *args],
                       cwd=ROOT, env=env, check=True)

    dest.mkdir(parents=True, exist_ok=True)
    for name in ('config.json', 'tail_plan.json'):
        shutil.copyfile(plan / name, dest / name)
    profile = cache / 'coarse_packet_profiles.json'
    if not profile.exists():
        run('prepare_turbo_coarse_candidates.py', '--output', profile)
    run('ladder22.py', str(e), 'families', 'q1', 'q2')
    run('ladder_tail22.py', str(e), 'families', 'pairs', 'exact', 'marker', 'emit', 'endpoint')
    endpoint = ROOT / f'SpinCodes/Turbo/Generated/G{e}/Endpoint.lean'
    source = endpoint.read_text(encoding='utf-8')
    if f'theorem g{e}_endpoint' not in source or f'(-({EXPECTED[e]} : ℝ))' not in source:
        raise ValueError(f'Unexpected theorem or margin in {endpoint}')
    print(f'Generated {endpoint.relative_to(ROOT)}. Run lake build +SpinCodes.Turbo.Generated.G{e}.Endpoint to check it.')


if __name__ == '__main__':
    main()
