#!/usr/bin/env python3
"""Measure wall time and peak RSS of a fixture_tool invocation.

Usage:
    python3 tests/measure_resources.py build/fixture_tool scenario /workspace \
        [--json /tmp/out.json]
For the two-logical-core budget, pin affinity externally, e.g.:
    taskset -c 0,1 python3 tests/measure_resources.py build/fixture_tool check cases/first
The tool itself is single-threaded.
"""
import os
import subprocess
import sys
import time


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    cmd = argv[1:]
    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    _pid, status, ru = os.wait4(p.pid, 0)
    wall = time.time() - t0
    rss_mib = ru.ru_maxrss / 1024.0  # ru_maxrss is KiB on Linux
    rc = os.waitstatus_to_exitcode(status)
    print(f"command: {' '.join(cmd)}")
    print(f"wall_seconds={wall:.2f}  peak_rss_mib={rss_mib:.1f}  exit={rc}")
    if rc != 0:
        sys.stderr.write(p.stderr.read().decode(errors="replace")[:4000])
    return rc


if __name__ == "__main__":
    sys.exit(main(sys.argv))
