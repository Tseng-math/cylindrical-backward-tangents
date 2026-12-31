#!/usr/bin/env python3
"""Reconstruct the two refinement tables from a retained complete run."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re

STEPS = {
    "lower": ("z0-1 h1-2 h0-1 z2-1 v0-1 v0-2 a1-3 a2-4 r0-1 a2-3 "
              "t2-0(face) r0-2 t2-0 a0-1").split(),
    "upper": ("z0-1 a1-3 a0-2 z0-2 z1-2 r0-1 a1-4 a2-3 r1-2 z0-3 a1-2 "
              "a2-4 a4-6 a2-5 r0-2 r1-3 z2-3 z0-5 a6-10 a2-7 a2-6 t2-0").split(),
}
ACTION = re.compile(
    r"([azvhrt]\d+-\d+) newV=\d+ time=\S+ mixed=(\d+) eval=(\d+) "
    r"fail=(\d+) now=(\d+) totalT=\S+"
)


def check(condition, location):
    if not condition:
        raise ValueError(f"Incomplete or inconsistent record at {location}")


def initial_rows(proof, name):
    seen = set()
    status = Counter()
    restored = 0
    for path in proof.glob(name + ".*-*.txt"):
        for line in path.read_text().splitlines():
            index, codes = line.split()
            index = int(index)
            check(index not in seen and len(codes) == 2970, path)
            seen.add(index)
            status.update(codes)
            # Restore the collapsed endpoints without reading a proof checkpoint.
            for slot, code in enumerate(codes):
                i, r = divmod(slot, 15)
                i, h = divmod(i, 6)
                z, v = divmod(i, 3)
                source = r + 15 * (0 if z == 10 else h)
                source += 90 * (3*z + (v if 0 < z < 10 else 0))
                check((code == "-") == (slot != source), path)
                restored += codes[source] not in "19AB"
    check(seen == set(range(969)), name + " direction rows")
    check(set(status) <= set("19AB23567-"), name + " status codes")
    tested = sum(status.values()) - status["-"]
    check(tested == 969 * 2535, name + " representative count")
    return tested, sum(status[c] for c in "23567"), restored


def accumulate(path, incoming, candidates, change):
    lines = path.read_text().splitlines()
    check(lines, path)
    header = re.fullmatch(r"base (\d+) starting (\d+)", lines[0])
    check(header, path)
    live, start = map(int, header.groups())
    script = path.with_suffix(".cmd").read_text().split()
    executed = 0
    for line in lines[1:]:
        if line.startswith("samples="):
            continue
        match = ACTION.fullmatch(line)
        check(match, path)
        step = match[1]
        check(start + executed < len(script) and step == script[start + executed], path)
        executed += 1
        removed, tested, failed, left = map(int, match.groups()[1:])
        check(removed <= live and failed <= tested and live - removed + failed == left, path)
        if step == "t2-0" and path.name.endswith(".face.test.log"):
            step += "(face)"
        incoming[step] += live
        candidates[step] += tested
        change[step] += failed - removed
        live = left
    checkpoint = path.with_suffix(".chk")
    if executed:
        data = checkpoint.read_text().splitlines()
        check(data, checkpoint)
        n, retained = map(int, data[0].split())
        check(n == start + executed and retained == live and len(data) == 1+n+live, checkpoint)
        check(len(set(data[n+1:])) == retained, checkpoint)
    check(not live or start + executed == len(script), path)


def report(proof, name):
    tested, missed, live = initial_rows(proof, name)
    incoming, candidates, change = Counter(), Counter(), Counter()
    for path in sorted(proof.glob(name + ".*.log")):
        if not path.name.endswith(".seed.log"):
            accumulate(path, incoming, candidates, change)
    check(set(incoming) <= set(STEPS[name]), name + " operations")
    table = []
    for step in STEPS[name]:
        if step.endswith("(face)"):
            # Only the face is retested. Its complement remains in the global count.
            check(incoming[step] <= live and incoming[step] + change[step] == 0, step)
        else:
            check(incoming[step] == live, f"{name} {step} input")
        live += change[step]
        table.append((step, candidates[step], live))
    check(live == 0, name + " final count")
    digest = sha256()
    with (proof / (name + ".bern")).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    print(f"{name}.bern  {digest.hexdigest()}")
    print(f"Initial {tested:,}   passed {tested-missed:,}   unresolved {missed:,}")
    print(f"Unresolved with endpoint copies {incoming[STEPS[name][0]]:,}")
    print("Step          Candidates     Retained")
    for step, n, m in table:
        print(f"{step:12}  {n:10,}   {m:10,}")
    print()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="the GRAM_BUILD directory")
    options = parser.parse_args()
    for name in STEPS:
        report(options.directory / "proof", name)
    print("Counts reconstructed. This summary does not recheck the matrix inequalities.")


if __name__ == "__main__":
    main()

