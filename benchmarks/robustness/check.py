"""Audit a completed run against its frozen reference index. Exit 1 for a finding."""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check(index, out, repeat_only=False):
    expected = defaultdict(dict)
    input_ids = {}
    for r in rows(index):
        name = r["system"]
        require(input_ids.setdefault(name, r["input_id"]) == r["input_id"], f"Mixed inputs {name}")
        data = expected[name]
        i = int(r["start"])
        require(i not in data, "Duplicate entry in reference")
        data[i] = r["proof"]
    require(expected, "Empty reference")
    summaries = {}
    totals = defaultdict(Counter)
    measures = ("starts", "regular", "matched", "wrong_root", "lost_regular", "inaccurate",
                "unproven", "unresolved", "no_reference", "changed_status", "moved", "work_changed")
    for r in rows(out / "systems.tsv"):
        key = r["system"], r["trial"]
        require(key not in summaries and key[0] in expected, f"Unexpected row {key}")
        require(r["input_id"] == input_ids[key[0]], f"Different inputs for {key}")
        summaries[key] = r
        totals[r["trial"]].update({k: int(r[k]) for k in measures})
    required = {"base", "prev", "next", "smaller", "larger", "boundary", "reordered"}
    if repeat_only:
        required = {"base", "repeat"}
    elif any(int(r["workers"]) > 1 for r in summaries.values()):
        required.add("one_worker")
    for name in expected:
        trials = set(required)
        if not repeat_only and "simple" in expected:  # The analytic suite also crosses scheduling thresholds.
            trials.update(f"first{n}" for n in (1, 7, 8, 9, 15, 16) if n < max(expected[name]))
            if name == "cubic_turn":
                trials.update(("left", "right"))
        for trial in trials:
            require((name, trial) in summaries, f"Missing {name} {trial}")
    seen = defaultdict(set)
    counts = defaultdict(Counter)
    for r in rows(out / "paths.tsv"):
        key = r["system"], r["trial"]
        i = int(r["start"])
        require(key in summaries and i not in seen[key], f"Unexpected path {key} {i}")
        proof = expected[key[0]].get(i, "unsampled")
        require(r["reference"] == proof, f"Changed coverage {key} {i}")
        require((r["verdict"] == "no_reference") == (proof != "certified"),
                f"Invalid verdict {key} {i}")
        seen[key].add(i)
        counts[key][r["verdict"]] += 1
    findings = 0
    for (name, trial), r in summaries.items():
        key = name, trial
        n = int(r["starts"])
        expected_n = int(trial[5:]) if trial.startswith("first") else max(expected[name])
        require(n == expected_n, f"Wrong number of starts for {key}")
        need = {i for i in expected[name] if i <= n}
        require(need <= seen[key], f"Missing sampled path {key}")
        for k in measures[2:9]:
            require(counts[key]["match" if k == "matched" else k] == int(r[k]),
                    f"Inconsistent {key} {k}")
        missing_root = int(r["distinct_certified"]) not in (-1, n)
        if missing_root or any(int(r[k]) for k in (
                "wrong_root", "lost_regular", "inaccurate", "unproven",
                "unresolved", "changed_status", "moved")):
            print("Review", name, trial)
            findings += 1
    proved = sum(code == "certified" for data in expected.values() for code in data.values())
    require(proved > 0, "No certified references")
    print("Certified", proved, "of", sum(map(len, expected.values())), "selected paths")
    print("trial", *measures, sep="\t")
    for trial, values in totals.items():
        print(trial, *(values[k] for k in measures), sep="\t")
    track = out / "track.tsv"
    if track.exists():
        observed = defaultdict(Counter)
        keys = set()
        for r in rows(track):
            name, i, tag = r["system"], int(r["start"]), r["options"]
            key = name, i, tag
            require(r["input_id"] == input_ids.get(name), f"Different inputs for {key}")
            require(tag in ("strict", "first_pass") and expected[name].get(i) == "certified"
                    and key not in keys, f"Unexpected scalar control {key}")
            keys.add(key)
            observed[tag][r["verdict"]] += 1
        require(len(keys) == 2 * proved, "Incomplete scalar control")
        for tag, results in observed.items():
            print("Direct tracking", tag, dict(results))
            findings += results["match"] != proved
    return int(findings > 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", action="store_true", help="check an unchanged repeat")
    parser.add_argument("index", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    raise SystemExit(check(args.index, args.out, args.repeat))
