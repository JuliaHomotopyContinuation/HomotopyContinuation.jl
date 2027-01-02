"""Run identical interpreted parameter homotopies on two Julia projects."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent


def endgame_cases(acsv=False):
    with (HERE / 'endgame_cases.tsv').open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            if (row['suite'] == 'acsv') == acsv:
                yield row


def endgame_inputs(directory, acsv=False):
    for row in endgame_cases(acsv):
        name = row['system']
        path = directory / (name + '.jls')
        if not path.is_file():
            raise FileNotFoundError(f'Missing {path}. Run benchmarks/reference/tier_c_multistart.jl first.')
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        for version in ('v0', 'v1', 'v2'):
            yield f'{name}__{version}', digest, row['suite']


def inputs(cache, extra):
    with (HERE.parent / 'log/matched_03d4867.tsv').open() as stream:
        original = {r['system']: r['cache_sha'] for r in csv.DictReader(stream, delimiter='\t')}
    assert len(original) == 40
    for name, digest in original.items():
        path = cache / (name + '.jls')
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f'Original input changed: {name}')
    large = {p.stem: hashlib.sha256(p.read_bytes()).hexdigest() for p in extra.glob('*.jls')}
    expected = (HERE / 'large_cases.txt').read_text().splitlines()
    if set(large) != set(expected) or set(original) & set(large):
        raise ValueError('Use a directory with the six additional input files')
    ordered = sorted(original, key=lambda n: ((cache / (n+'.jls')).stat().st_size, n))
    return [(n, original[n], 'original') for n in ordered] + [
        (n, large[n], 'large') for n in sorted(large)]


def run(args, jobs):
    cases = inputs(args.cache, args.extra) if args.suite in ('routine', 'legacy') else []
    if args.suite != 'legacy':
        cases.extend(endgame_inputs(args.tier_c, args.suite == 'acsv'))
    for label, project in [('main', args.main), ('pr', args.pr)]:
        for nt in [1, 8]:
            key = (label, nt)
            stem = args.out / f'{label}{nt}'
            command = [os.getenv('JULIA', 'julia'), '--startup-file=no', '--compiled-modules=existing',
                       f'--threads={nt}', '--gcthreads=1', f'--project={project}',
                       HERE / 'extended_worker.jl', args.cache, args.extra, stem, args.tier_c]
            with stem.with_suffix('.log').open('w') as log:
                jobs[key] = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                             stderr=log, text=True, env=dict(os.environ, OPENBLAS_NUM_THREADS='1'))
    headers = [p.stdout.readline().strip().split('\t') for p in jobs.values()]
    header = headers[0]
    assert 'compile_s' in header and all(h == header for h in headers), headers
    groups = list(jobs)
    with (args.out / 'solve.tsv').open('x') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['version', 'threads', 'suite', 'accepted', *header])
        for i, (name, digest, suite) in enumerate(cases):
            def start(key):
                jobs[key].stdin.write(f'{name} {rep}\n')
                jobs[key].stdin.flush()

            def finish(key):
                for _ in range(8):
                    row = jobs[key].stdout.readline().strip().split('\t')
                    if len(row) != len(header) or row[:2] != [name, str(rep)]:
                        raise RuntimeError(f'{key} {name} {rep}: {row}. See worker log.')
                    data = dict(zip(header, row))
                    assert data['input_sha256'] == digest
                    ok = rep > 0 and float(data['compile_s']) == 0
                    writer.writerow([*key, suite, int(ok), *row])
                    stream.flush()
                    if rep == 0 or ok:
                        return
                    start(key)
                raise RuntimeError(f'Compilation did not stop for {key} {name}')

            # Only warm-up may run concurrently. Keep all retries in the raw log.
            rep = 0
            for key in groups:
                start(key)
            for key in groups:
                finish(key)
            for rep in range(1, args.reps + 1):
                order = groups[::-1] if (i + rep) % 2 else groups[:]
                k = (i + rep) % len(order)
                for key in order[k:] + order[:k]:
                    start(key)
                    finish(key)
                if suite == 'large' or rep == args.reps:
                    print(time.ctime(), name, rep, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['main', 'pr', 'cache', 'extra', 'out']:
        parser.add_argument(name, type=Path)
    parser.add_argument('--reps', type=int, default=3)
    parser.add_argument('--suite', choices=['routine', 'legacy', 'endgame', 'acsv'], default='routine')
    parser.add_argument('--tier-c', type=Path, help='Directory with the three-start Tier C files')
    args = parser.parse_args()
    if args.tier_c is None:
        args.tier_c = args.cache / 'tier_c_multistart'
    if args.reps < 1:
        parser.error('Use at least one timed repetition')
    args.out.mkdir(parents=True)
    jobs = {}
    try:
        run(args, jobs)
    finally:
        for p in jobs.values():
            try:
                p.stdin.close()
            except BrokenPipeError:
                pass
        for p in jobs.values():
            p.wait()
