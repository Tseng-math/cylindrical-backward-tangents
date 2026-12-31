#!/usr/bin/env python3
"""Generate, check and refine both Bernstein charts in a fresh build directory."""
import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from itertools import product
from pathlib import Path
from subprocess import run
from time import monotonic

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

ROOT = Path("proof")
JOBS = int(os.environ.get("JOBS", "4"))
REFINE_JOBS = int(os.environ.get("REFINE_JOBS", str(min(2, JOBS))))
if not 1 <= REFINE_JOBS <= JOBS:
    raise ValueError("Require 1 <= REFINE_JOBS <= JOBS")
CHART = {"lower": 1, "upper": 2}
BASE = {"lower": "z0-1 h1-2 h0-1 z2-1", "upper": "z0-1"}
PREFIX = {"lower": BASE["lower"] + " v0-1 v0-2", "upper": BASE["upper"]}
LOWER_FIRST = "a1-3 a2-4"
LOWER_FACE = "r0-1 a2-3 t2-0"
LOWER_LAYER = "r0-1 a2-3 r0-2 t2-0"
LOWER_LAST = "a0-1"
UPPER_FIRST = "a1-3 a0-2 z0-2 z1-2 r0-1"
UPPER_LAST = ("a1-4 a2-3 r1-2 z0-3 a1-2 a2-4 a4-6 a2-5 "
              "r0-2 r1-3 z2-3 z0-5 a6-10 a2-7 a2-6 t2-0")
AXES = "azvhrt"
SUCCESS = "19AB"
ATTEMPTS = SUCCESS + "23567"


def parallel(fn, tasks, jobs):
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(fn, *task) for task in tasks]
        for future in as_completed(futures):
            yield future.result()


def instructions(script):
    rows = []
    for part in script.split():
        a, b = map(int, part[1:].split("-"))
        rows.append((AXES.index(part[0]), a, b))
    return rows


def write_checkpoint(path, script, labels):
    rows = instructions(script)
    assert rows and labels and len(labels) == len(set(labels))
    with path.open("x") as stream:
        print(len(rows), len(labels), file=stream)
        for row in rows:
            print(*row, file=stream)
        for label in sorted(labels):
            print(*label, file=stream)


def read_checkpoint(path, script):
    data = path.read_text().splitlines()
    n, m = map(int, data[0].split())
    ops = instructions(script)
    assert 1 <= n <= len(ops) and m >= 0 and len(data) == 1 + n + m
    assert n == len(ops) or m == 0
    rows = [tuple(map(int, row.split())) for row in data[1:]]
    assert rows[:n] == ops[:n]
    labels = rows[n:]
    assert len(set(labels)) == len(labels)
    assert all(len(x) == 5 and min(x) >= 0 for x in labels)
    return labels


def seed_counts(path, lo, hi):
    """Audit every position, including the two kinds of endpoint copies."""
    rows = path.read_text().splitlines()
    assert len(rows) == hi - lo
    failed = restored = 0
    for expected, row in enumerate(rows, lo):
        a, codes = row.split()
        assert int(a) == expected and len(codes) == 2970
        samples = 0
        for z, v, h in product(range(11), range(3), range(6)):
            pos = ((z*3 + v)*6 + h)*15
            other = ((z*3 + (v if 0 < z < 10 else 0))*6 + (h if z < 10 else 0))*15
            if pos != other:
                assert codes[pos:pos+15] == "-" * 15
            else:
                assert all(c in ATTEMPTS for c in codes[pos:pos+15])
                samples += 15
                failed += sum(c not in SUCCESS for c in codes[pos:pos+15])
            restored += sum(c not in SUCCESS for c in codes[other:other+15])
        assert samples == 2535
    return failed, restored


def refine(name, stem, script, iterations, seeds, lo=0, hi=969, *,
           before="", labels=None, cache=False):
    """A checkpoint stores exactly the unresolved labels after a script prefix."""
    path = ROOT / (stem + ".chk")
    assert not path.exists()
    if labels is not None:
        if not labels:
            return []
        assert script.startswith(before + " ")
        write_checkpoint(path, before, labels)
    cmd = ROOT / (stem + ".cmd")
    cmd.write_text(script + "\n")
    binary = "ncheck" if iterations < 0 else "ncache" if cache else "nfast"
    args = ["./" + binary, ROOT / (name + ".bern"), str(CHART[name]),
            str(abs(iterations)), seeds, cmd, path, "0", str(lo), str(hi)]
    with (ROOT / (stem + ".log")).open("x") as log:
        status = run(args, stdout=log).returncode
    if status not in (0, 2):
        raise RuntimeError(f"{stem} failed with status {status}")
    # A file is absent only if all initial labels passed before refinement.
    if not path.exists():
        assert status == 0 and labels is None and seed_counts(seeds, lo, hi) == (0, 0)
        return []
    result = read_checkpoint(path, script)
    assert bool(result) == (status == 2)
    return result


def sweep(name, lo, hi):
    # These operations leave the angular index unchanged.
    stem = f"{name}.{lo}-{hi}"
    seeds = ROOT / (stem + ".txt")
    assert not seeds.exists()
    args = ["./seed", ROOT / (name + ".bern"), str(CHART[name]),
            str(lo), str(hi), "1", "72", seeds]
    with (ROOT / (stem + ".seed.log")).open("x") as log:
        run(args, check=True, stdout=log)
    failed, restored = seed_counts(seeds, lo, hi)
    fixed = name == "lower" and lo < 40
    assert not fixed or hi <= 40
    cells = refine(name, stem, BASE[name], -50 if fixed else 64, seeds, lo, hi)
    if name == "lower":
        cells = refine(name, stem + ".v", PREFIX[name], 96, seeds, lo, hi,
                       before=BASE[name], labels=cells)
    assert all(lo <= x[0] < hi for x in cells)
    return name, lo, hi, failed, restored, cells, seeds


def finish(name, lane, cells, seeds):
    """Refine groups independent in every index left fixed from here on."""
    stem = f"{name}.lane{lane}"

    def advance(prefix, extra, iters, labels, tag, cache=False):
        script = prefix + " " + extra
        result = refine(name, stem + tag, script, iters, seeds,
                        before=prefix, labels=labels, cache=cache)
        print(stem + tag, "retained", len(result))
        return script, result

    if name == "upper":
        script, left = advance(PREFIX[name], UPPER_FIRST,
                               72, cells, ".first")
        _, left = advance(script, UPPER_LAST,
                          72, left, ".last")
        return left

    # The first 153 angular labels contain no copy of vertex zero.
    # Their proof must be complete before edge a0-1 is bisected.
    face = [x for x in cells if x[0] < 153]
    layer = [x for x in cells if x[0] >= 153]
    assert len(face) + len(layer) == len(cells)
    for subset, tag in [(face, ".face"), (layer, ".layer")]:
        script, part = advance(PREFIX[name], LOWER_FIRST, 88, subset, tag)
        if subset is face:
            _, left = advance(script, LOWER_FACE, 96, part, tag + ".test")
            if left:
                raise RuntimeError(f"{stem}: {len(left)} unresolved face labels")
        else:
            script, part = advance(script, LOWER_LAYER, 96,
                                   part, tag + ".test", True)
            _, left = advance(script, LOWER_LAST, 96, part, tag + ".last", True)
    return left


def complete(name, cells, seeds):
    assert len(cells) == len(set(cells))
    lanes = [[] for _ in range(REFINE_JOBS)]
    for a, z, v, h, r in cells:
        # No subsequent subdivision changes v or h. The centred
        # chart also keeps z fixed. Keep whole radial runs together.
        key = (v + 7*h + (13*z if name == "lower" else 0)) % REFINE_JOBS
        lanes[key].append((a, z, v, h, r))
    assert sum(map(len, lanes)) == len(cells)
    tasks = [(name, i, group, seeds) for i, group in enumerate(lanes) if group]
    residual = [x for result in parallel(finish, tasks, REFINE_JOBS) for x in result]
    print(name, "final retained", len(residual))
    if residual:
        raise RuntimeError(f"{name}: unresolved labels, including {residual[:5]}")


def interpolate(gap):
    run([f"./combo{gap}", ROOT / f"lower.{gap}", ROOT / f"upper.{gap}"], check=True)
    return gap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true",
                        help="run a small subset only, without a certification claim")
    sample = parser.parse_args().smoke
    start = monotonic()
    ROOT.mkdir()
    # Check precisely the edges used below and the independence of the lanes.
    lower = " ".join([LOWER_FIRST, LOWER_LAYER, LOWER_LAST])
    upper = " ".join([UPPER_FIRST, UPPER_LAST])
    assert all(axis in (0, 4, 5) for axis, _, _ in instructions(lower))
    assert all(axis in (0, 1, 4, 5) for axis, _, _ in instructions(upper))
    assert all(axis != 0 for pre in PREFIX.values() for axis, _, _ in instructions(pre))
    for stage in (LOWER_FIRST, LOWER_FACE, LOWER_LAYER):
        assert all(axis != 0 or min(a, b) > 0 for axis, a, b in instructions(stage))
    run(["./coverage", PREFIX["lower"] + " " + lower, PREFIX["upper"] + " " + upper], check=True)
    moduli = sorted(parallel(interpolate, [(1,), (31,), (45,)], JOBS))
    assert moduli == [1, 31, 45]
    for name in CHART:
        run(["./join", ROOT / name], check=True)
    run(["./bridge", ROOT / "lower.bern", ROOT / "upper.bern", ROOT / "points.txt"], check=True)
    run([sys.executable, "-I", "tensors.py", ROOT / "points.txt"], check=True)
    tasks = [(name, lo, min(lo + 8, 969)) for lo in range(0, 969, 8) for name in CHART]
    if sample:
        tasks = [(name, lo, lo + 1) for lo in (0, 323) for name in CHART]
    coverage = {name: set() for name in CHART}
    failed = {name: 0 for name in CHART}
    restored = {name: 0 for name in CHART}
    retained = {name: [] for name in CHART}
    seed_file = {}
    for name, lo, hi, misses, copies, labels, path in parallel(sweep, tasks, JOBS):
        assert coverage[name].isdisjoint(range(lo, hi))
        coverage[name].update(range(lo, hi))
        failed[name] += misses
        restored[name] += copies
        retained[name].extend(labels)
        seed_file[name] = path
        print(name, "rows", len(coverage[name]), "initial misses", failed[name],
              "retained after first refinements", len(retained[name]),
              "elapsed seconds", round(monotonic() - start))
    if sample:
        print("Smoke test only. No chart has been certified by this run.")
        return
    for name in CHART:
        assert coverage[name] == set(range(969))
        print(name, "initial tests", len(coverage[name])*2535,
              "initial misses", failed[name], "with endpoint copies", restored[name])
        complete(name, retained[name], seed_file[name])
    print("Both retained lists are empty.")
    print("Elapsed seconds", round(monotonic() - start))


if __name__ == "__main__":
    main()
