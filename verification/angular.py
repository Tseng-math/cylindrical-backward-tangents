#!/usr/bin/env python3
"""A small regression test of the angular compression in verification/gram."""
from fractions import Fraction
from math import gcd, prod
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

GAPS = (1, 31, 45)
MODULI = tuple(2**61 - g for g in GAPS)
PRODUCT = prod(MODULI)
WEIGHTS = [PRODUCT//p*pow(PRODUCT//p, -1, p) for p in MODULI]

# lambda denominators divide 8 and the total degree is at most 16.
RAW_DEN = 3072*5*10**7*8**16
# At the three z values, D0 times each principal curvature has denominator
# dividing 256. The plane projections have denominators dividing 5**4.
# Also allow z^4 and two boost factors whose denominators divide 5.
DIRECT_DEN = RAW_DEN*2**4*(256*625)**2*25


def reconstruct(residues, denominator):
    n = sum(x*w for x, w in zip(residues, WEIGHTS, strict=True))*denominator % PRODUCT
    if n > PRODUCT//2:
        n -= PRODUCT
    assert abs(n) < denominator*10**10
    return Fraction(n, denominator)


def to_dyadic(value):
    # Round to units of 2^-46 with ties away from zero, as in join.cpp.
    n, rem = divmod(abs(value.numerator) << 46, value.denominator)
    n += 2*rem >= value.denominator
    return -n if value < 0 else n


def check(source, work):
    assert all(gcd(p,q) == 1 for p in MODULI for q in MODULI if p < q)
    assert gcd(PRODUCT, DIRECT_DEN) == 1
    assert 2*DIRECT_DEN*10**15 < PRODUCT
    for name in ('arith.h', 'layout.h', 'rcore.h', 'bern.h', 'bern.cpp', 'shape.py',
                 'work.h', 'ray.h', 'clock.h', 'checker.h', 'qsolver.h',
                 'rapid.h', 'schur.h', 'verifycol.h'):
        shutil.copyfile(source/name, work/name)
    shutil.copyfile(Path(__file__).with_suffix('.cpp'), work/'angular.cpp')
    # Adapt only the coordinate denominator in the local copy of Plan::row.
    # This test does not generate or transform a complete simplex table.
    prefix, cut, _ = (source/'combo.cpp').read_text().partition('static void logt(')
    old = 'v.l[i] = 1 - sum;'
    assert cut and prefix.count(old) == 1
    (work/'local-plan.h').write_text(prefix.replace(old, 'v.l[i] = 1 - Z::frac(sum,8);'))

    def execute(*args, data=None):
        return subprocess.check_output(args, cwd=work, input=data, text=True).splitlines()

    compiler = os.environ.get('CXX', 'g++')
    execute(sys.executable, '-I', 'shape.py')
    residues = []
    for gap in GAPS:
        execute(compiler, '-std=c++20', '-O1', '-DGAP='+str(gap), 'angular.cpp', '-o', 'local')
        residues.append(execute('./local'))
    rows, reference = [], []
    for k, lines in enumerate(zip(*residues, strict=True)):
        values = [list(map(int, row.split())) for row in lines]
        coeffs = zip(*values, strict=True)
        if k % 4 == 0:
            row = [to_dyadic(reconstruct(x, RAW_DEN)) for x in coeffs]
            assert len(row) == 7716 and max(map(abs, row)) < 424*2**46
            rows.append(row)
        else:
            matrix = [reconstruct(x, DIRECT_DEN) for x in coeffs]
            assert len(matrix) == 990
            reference.append(matrix)
    assert len(rows) == 14 and len(reference) == 42
    execute(compiler, '-std=c++20', '-O1', '-fsanitize=undefined',
            '-fno-sanitize-recover=undefined', 'angular.cpp', 'bern.cpp', '-o', 'emit')
    data = ''.join(' '.join(map(str, row))+'\n' for row in rows)
    output = execute('./emit', data=data)
    assert len(output) == len(reference)
    for mode, chart in enumerate(('centred', 'boosted')):
        worst = Fraction(0)
        count = 0
        for i, (result, target) in enumerate(zip(output, reference, strict=True)):
            if i//3 % 2 != mode:
                continue
            norm, *values = map(int, result.split())
            assert norm == (2**18 if i%3 == 1 else 2**8)
            assert len(values) == 990
            errors = [abs(Fraction(x, 625*norm)-t*2**40)
                      for x, t in zip(values, target, strict=True)]
            count += len(errors)
            worst = max(worst, max(errors))
        # This is a local regression threshold for these contracted entries.
        assert count == 20790 and worst < (128 if mode == 0 else 512)
        print(f'{chart}: {count} entries, maximum error in units of 2^-40 = {worst}')


if __name__ == '__main__':
    if not __debug__ or len(sys.argv) != 1:
        raise SystemExit('Usage: python3 -I verification/angular.py')
    with tempfile.TemporaryDirectory() as temporary:
        check(Path(__file__).resolve().parent / 'gram', Path(temporary))
