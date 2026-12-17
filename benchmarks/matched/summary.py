"""Read only completed, independently certified scenarios. Never impute missing modes."""
import csv
import itertools
import sys
from pathlib import Path
from statistics import median

D = Path(sys.argv[1])  # snapshot's data directory
M = ('hc-all', 'hc-none', 'v3-compiled', 'v3-interpreted')

def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))

records = {m: {} for m in M}
for m, group in records.items():
    dirs = sorted((D/m).glob('*/times.tsv'))
    for f in dirs:
        t = read(f)
        assert [int(r['rep']) for r in t] == list(range(len(t))) and len(t) >= 3
        if not (f.parent/'cert.tsv').exists():
            continue
        c = {r['rep']:r for r in read(f.parent/'cert.tsv')}
        cs = [c[f"end{r['endpoint_rep']}.jls"] for r in t]
        assert len(set(int(r['distinct']) for r in cs)) == 1, (m, f.parent.name, cs)
        assert all(int(r['paths'])==int(t[0]['paths']) for r in cs)
        times = [float(r['solve_s']) for r in t[1:]]
        cert_times = [float(r['cert_warm_s'].split(',')[i]) for i,r in enumerate(cs[1:])]
        group[f.parent.name] = dict(mode=m, system=f.parent.name, paths=int(t[0]['paths']),
            distinct=int(cs[0]['distinct']), certified=int(cs[0]['certified']), regular=int(cs[0]['regular']),
            singular=int(cs[0]['singular']), cache_sha=t[0]['cache_sha'],
            symbolic=float(t[0]['symbolic_s']), setup=float(t[0]['setup_s']), first=float(t[0]['solve_s']),
            warm_min=min(times), warm_median=median(times), warm_max=max(times),
            warm_s=','.join(map(str,times)), cert_warm_s=','.join(map(str,cert_times)))
    print(f'{m}: {len(dirs)}/40 timed, {len(group)}/40 certified, {len(list((D/m).glob("*/*.error")))} error report(s)')

rs = list(itertools.chain.from_iterable(g.values() for g in records.values()))
if rs:
    with (D/'scenario_summary.tsv').open('w') as f:
        w = csv.DictWriter(f, fieldnames=rs[0], delimiter='\t'); w.writeheader(); w.writerows(rs)

for modes in (M, ('hc-all','hc-none','v3-interpreted'), ('hc-all','v3-interpreted'), ('hc-none','v3-interpreted'), *((m,) for m in M)):
    names = sorted(set.intersection(*(set(records[m]) for m in modes)))
    print('\n', '+'.join(modes), len(names), 'certified scenarios')
    if not names: continue
    assert all(len({(records[m][n]['cache_sha'],records[m][n]['paths']) for m in modes})==1 for n in names)
    for m in modes:
        a = [records[m][n] for n in names]
        totals = [sum(t) for t in zip(*(tuple(map(float,r['warm_s'].split(','))) for r in a),strict=True)]
        certs = [sum(t) for t in zip(*(tuple(map(float,r['cert_warm_s'].split(','))) for r in a),strict=True)]
        print(f"  {m:17s} paths={sum(r['paths'] for r in a)} distinct={sum(r['distinct'] for r in a)} "
              f"symbolic={sum(r['symbolic'] for r in a):.3f} setup={sum(r['setup'] for r in a):.3f} "
              f"first={sum(r['first'] for r in a):.3f} warm_repeats=" + ','.join(f'{x:.4f}' for x in totals)
              + ' cert_repeats=' + ','.join(f'{x:.4f}' for x in certs))
