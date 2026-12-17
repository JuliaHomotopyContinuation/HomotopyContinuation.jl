"""Measure resident memory and summarize the output of solve_distinctness.jl."""

import bisect
import csv
import ctypes
import os
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path


def resident_reader(pid):
    if sys.platform == "darwin":
        # proc_taskinfo starts with virtual size and resident size in bytes.
        proc = ctypes.CDLL("/usr/lib/libproc.dylib")
        info = (ctypes.c_uint64 * 12)()

        def mac():
            if proc.proc_pidinfo(pid, 4, 0, ctypes.byref(info), 96) == 96:
                return info[1]

        return mac
    if sys.platform == "linux":
        statm = Path(f"/proc/{pid}/statm")
        page_size = os.sysconf("SC_PAGE_SIZE")

        def linux():
            try:
                return int(statm.read_text().split()[1]) * page_size
            except FileNotFoundError:
                return None

        return linux
    return lambda: None


def summarize(rows, stamps, resident, output):
    trials = defaultdict(list)
    checks = defaultdict(list)
    sizes = {}
    for row in rows:
        if len(row) < 4:
            continue
        key = tuple(row[1:4])
        if row[0] == "solve":
            start, end = map(int, row[10:12])
            lo = bisect.bisect_left(stamps, start)
            hi = bisect.bisect_right(stamps, end)
            peak = max(resident[lo:hi], default=None)
            trials[key].append((float(row[5]), int(row[6]), float(row[9]), peak))
        elif row[0] == "retained":
            sizes[key] = int(row[4])
        elif row[0] == "check":
            checks[key].append((float(row[5]), float(row[6])))

    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(("case", "workers", "method", "runs", "solve_ms", "allocated_bytes",
                     "certify_ms", "check_us", "check_bytes", "result_bytes", "sampled_rss_bytes"))
    for key, values in trials.items():
        seconds, allocated, cert, peaks = zip(*values)
        check, temp = zip(*checks[key])
        # Do not infer the peak for solves shorter than the sampling period.
        peak = int(statistics.median(peaks)) if None not in peaks else ""
        writer.writerow((*key, len(values), round(statistics.median(seconds)*1e3, 3),
                         int(statistics.median(allocated)), round(statistics.median(cert)*1e3, 3),
                         round(statistics.median(check)*1e6, 3), int(statistics.median(temp)),
                         sizes[key], peak))


def main():
    if len(sys.argv) != 2:
        sys.exit("Supply the path of a new file for the raw benchmark data.")
    script = Path(__file__).resolve().parents[1] / "solve_distinctness.jl"
    cmd = ["julia", f"--project={script.parents[1]}", "--startup-file=no",
           "--compiled-modules=existing", "-t4", str(script)]
    stamps, resident = [], []
    with open(sys.argv[1], "x+") as raw:
        with subprocess.Popen(cmd, stdout=raw) as p:
            read = resident_reader(p.pid)
            while p.poll() is None:
                size = read()
                if size is not None:
                    stamps.append(time.monotonic_ns())
                    resident.append(size)
                time.sleep(0.001)
            if p.returncode:
                sys.exit(p.returncode)
        raw.seek(0)
        summarize(csv.reader(raw), stamps, resident, sys.stdout)


if __name__ == "__main__":
    main()
