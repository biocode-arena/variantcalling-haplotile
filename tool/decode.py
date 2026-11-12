#!/usr/bin/env python3
"""Standard-library BAM decompression and bounded-CPU caller orchestration."""
import gzip
import os
from pathlib import Path
import subprocess
import sys


def main():
    bam, reference, output, requested = sys.argv[1:]
    threads = max(1, int(requested))
    if hasattr(os, 'sched_getaffinity'):
        cpus = sorted(os.sched_getaffinity(0))
        threads = min(threads, len(cpus))
        os.sched_setaffinity(0, cpus[:threads])
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    caller = Path(__file__).resolve().with_name('caller')
    proc = subprocess.Popen([str(caller), reference, output, str(threads)], stdin=subprocess.PIPE, env=env)
    try:
        with gzip.open(bam, 'rb') as src:
            while block := src.read(4 * 1024 * 1024):
                proc.stdin.write(block)
        proc.stdin.close()
    except BrokenPipeError:
        return proc.wait() or 1
    except BaseException:
        proc.stdin.close()
        proc.wait()
        raise
    return proc.wait()


if __name__ == '__main__':
    sys.exit(main())
