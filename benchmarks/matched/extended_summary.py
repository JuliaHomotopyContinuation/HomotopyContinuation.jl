"""Summarize paired results from extended.py, weighting each case equally."""
import csv
import sys
from pathlib import Path
from statistics import geometric_mean, median

from extended import HERE, endgame_cases

ARMS = ('main1', 'main8', 'pr1', 'pr8')
RATIOS = {'gain1': ('main1', 'pr1'), 'gain8': ('main8', 'pr8'),
          'main_scaling': ('main1', 'main8'), 'pr_scaling': ('pr1', 'pr8')}


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def write(path, rows):
    with path.open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def unique(trials, key):
    values = {row[key] for row in trials}
    if len(values) != 1:
        raise ValueError(f'Expected one {key}, got {values}')
    return values.pop()


def summarize(trials):
    cases = []
    for name in dict.fromkeys(r['system'] for r in trials):
        group = [r for r in trials if r['system'] == name]
        row = dict(system=name, suite=unique(group, 'suite'), input_sha256=unique(group, 'input_sha256'))
        if 'ordered_sha256' in group[0]:
            row['ordered_sha256'] = unique(group, 'ordered_sha256')
        for key in ('paths', 'variables', 'parameters'):
            row[key] = int(unique(group, key))
        for arm in ARMS:
            samples = [r for r in group if r['version'] + r['threads'] == arm]
            assert sorted(int(r['rep']) for r in samples) == list(range(1, len(samples) + 1))
            assert all(float(r['compile_s']) == 0 for r in samples)
            for key in ('time_s', 'bytes', 'gc_s', 'first_s', 'endgame_s'):
                row[arm + '_' + key] = median(float(r[key]) for r in samples)
            for key in ('regular', 'singular', 'failed', 'retracked', 'eval_ops', 'jac_ops'):
                row[arm + '_' + key] = int(unique(samples, key))
            if 'infinity' in group[0]:
                row[arm + '_infinity'] = int(unique(samples, 'infinity'))
                for key in ('unconfirmed', 'endgame_steps', 'infinity_steps'):
                    row[arm + '_' + key] = median(int(r[key]) for r in samples)
            if 'normalized' in group[0]:
                row[arm + '_normalized'] = unique(samples, 'normalized')
            row[arm + '_endpoint_sha256'] = unique(samples, 'endpoint_sha256')
        for metric, (a, b) in RATIOS.items():
            row[metric] = row[a + '_time_s'] / row[b + '_time_s']
        cases.append(row)
    return cases


def validate(cases):
    # A missing start set must not silently improve a time or root count.
    legacy = {r['system']: r['suite'] for r in read(HERE.parent / 'log/extended_84c614a8.tsv')}
    endgame = {}
    for acsv in (False, True):
        endgame[acsv] = {f"{r['system']}__v{i}": r['suite']
                         for r in endgame_cases(acsv) for i in range(3)}
    actual = {r['system']: r['suite'] for r in cases}
    if actual not in (legacy, endgame[False], endgame[True], {**legacy, **endgame[False]}):
        raise ValueError('Incomplete or unexpected matched benchmark suite')


def aggregates(cases):
    for suite in [*dict.fromkeys(r['suite'] for r in cases), 'all']:
        rows = [r for r in cases if suite == 'all' or r['suite'] == suite]
        systems = {r['system'].split('__')[0] for r in rows}
        result = dict(suite=suite, systems=len(systems), cases=len(rows), paths=sum(r['paths'] for r in rows))
        for arm in ARMS:
            result[arm + '_s'] = sum(r[arm + '_time_s'] for r in rows)
            for key in ('regular', 'singular', 'failed', 'infinity', 'unconfirmed',
                        'endgame_s', 'endgame_steps', 'infinity_steps'):
                field = arm + '_' + key
                if field in rows[0]:
                    result[field] = sum(r[field] for r in rows)
        for metric, (a, b) in RATIOS.items():
            result[metric + '_geomean'] = geometric_mean(r[metric] for r in rows)
            result[metric + '_total'] = result[a + '_s'] / result[b + '_s']
        yield result


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    raw = [r for r in read(folder / 'solve.tsv') if r['accepted'] == '1']
    cases = summarize(raw)
    validate(cases)
    assert len(raw) == len(cases) * len(ARMS) * max(int(r['rep']) for r in raw)
    write(folder / 'cases.tsv', cases)
    write(folder / 'summary.tsv', list(aggregates(cases)))
