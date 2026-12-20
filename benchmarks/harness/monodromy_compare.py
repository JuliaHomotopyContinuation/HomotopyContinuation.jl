"""Compare two Julia projects on the README monodromy systems.

    python3 benchmarks/harness/monodromy_compare.py BASE_PROJECT NEW_PROJECT --output results.tsv
    python3 benchmarks/harness/monodromy_compare.py --read results.tsv

The two Julia processes keep their compiled code. Only one solves at a time.
"""
import argparse
import csv
import os
import statistics
import subprocess
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path

DRIVER = Path(__file__).with_name("monodromy_single_thread.jl")
CHECKS = (
    "system", "target", "solutions", "distinct", "status", "paths", "failures",
    "repairs", "cycles", "proofs", "arb", "discarded", "fast_hits",
    "solution_sha256", "disk_sha256",
)


def run_pair(projects, output, seed, reps):
    with ExitStack() as stack:
        stream = stack.enter_context(output.open("x", newline=""))
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        procs = {}
        for variant, project in zip(("base", "cand"), projects):
            cmd = [
                os.environ.get("JULIA", "julia"), "--threads=1", "--startup-file=no",
                "--compiled-modules=existing", f"--project={project}", str(DRIVER), "--pipe",
            ]
            procs[variant] = stack.enter_context(subprocess.Popen(
                cmd, text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                env=dict(os.environ, OPENBLAS_NUM_THREADS="1"),
            ))
        headers = [p.stdout.readline().strip().split("\t") for p in procs.values()]
        if headers[0] != headers[1] or "solution_sha256" not in headers[0]:
            raise RuntimeError("The Julia processes did not return matching headers")
        writer.writerow(["variant", *headers[0]])

        def measure(i, rep, reverse=False):
            for variant in (reversed(procs) if reverse else procs):
                p = procs[variant]
                print(i, seed, rep, file=p.stdin, flush=True)
                row = p.stdout.readline().strip().split("\t")
                if len(row) != len(headers[0]) or int(row[0]) != i:
                    raise RuntimeError(f"No valid result for {variant}, system {i}, run {rep}")
                writer.writerow([variant, *row])
                stream.flush()

        for i in range(1, 15):
            measure(i, 0)
        for i in range(1, 15):
            count = reps or (9 if i <= 4 else 5 if i <= 7 else 3)
            for rep in range(1, count + 1):
                measure(i, rep, (i + rep) % 2 == 0)
        for p in procs.values():
            p.stdin.close()
        for p in procs.values():
            if p.wait():
                raise RuntimeError("Julia failed")


def summarize(raw):
    groups = defaultdict(lambda: defaultdict(dict))
    for row in raw:
        i, rep = int(row["case"]), int(row["rep"])
        if rep == 0:
            continue
        pair = groups[i][(row["seed"], rep)]
        if row["variant"] in pair:
            raise ValueError(f"Duplicate observation for case {i}, run {rep}")
        pair[row["variant"]] = row
    if set(groups) != set(range(1, 15)):
        raise ValueError("Expected all 14 monodromy systems")
    result = []
    for i, pairs in sorted(groups.items()):
        for key, pair in pairs.items():
            if set(pair) != {"base", "cand"}:
                raise ValueError(f"Missing observation for case {i}, run {key}")
            a, b = pair["base"], pair["cand"]
            for field in CHECKS:
                if a[field] != b[field]:
                    raise ValueError(f"Mismatch for {a['system']}, run {key}, field {field}")
            if a["status"] != "complete" or a["distinct"] != a["target"] or a["solutions"] != a["target"]:
                raise ValueError(f"Incomplete solve for {a['system']}, run {key}")
        times = [statistics.median(float(p[v]["time_s"]) for p in pairs.values())
                 for v in ("base", "cand")]
        result.append((a["system"], len(pairs), *times, times[0] / times[1]))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("projects", nargs="*", type=Path)
    parser.add_argument("--read", type=Path)
    parser.add_argument("--output", type=Path, default=Path("monodromy.tsv"))
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--reps", type=int)
    args = parser.parse_args()
    if args.read is None:
        if len(args.projects) != 2 or (args.reps is not None and args.reps <= 0):
            parser.error("Supply two projects and a positive repetition count")
        run_pair(args.projects, args.output, args.seed, args.reps)
    with (args.read or args.output).open() as stream:
        rows = summarize(csv.DictReader(stream, delimiter="\t"))
    print(f"{'System':36} {'Pairs':>5} {'Base (s)':>10} {'New (s)':>10} {'Speedup':>9}")
    for name, count, t0, t1, ratio in rows:
        print(f"{name:36} {count:5} {t0:10.6f} {t1:10.6f} {ratio:8.3f}x")
    print(f"Geometric mean speedup {statistics.geometric_mean(r[-1] for r in rows):.3f}x")


if __name__ == "__main__":
    main()
