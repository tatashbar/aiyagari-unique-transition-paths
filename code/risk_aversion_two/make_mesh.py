"""Write w1/mesh.txt and w1/mid.txt from the four paths in w1/example.txt.

At every date a mesh entry is the value, at the initial scale of its row, of
the polynomial of degree four through the four direct paths and the
stationary path, rounded to the nearest integer (units of 10^-12).
The arithmetic is exact. The files are proposals; every row is tested by
the other programs. With the argument --check nothing is written: the two
files are compared, byte for byte, with the ones that would be written.
"""
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
import sys

w1 = Path(__file__).resolve().parent / 'w1'
rows = [list(map(int, line.split())) for line in (w1/'example.txt').read_text().splitlines()]
rows.append([0]*900)
x = [row[0] for row in rows]


def weights(z):
    out = []
    for i, a in enumerate(x):
        q = Q(1)
        for j, b in enumerate(x):
            if j != i:
                q *= Q(z-b, a-b)
        out.append(q)
    return out


def path(z):
    w = weights(z)
    d = lcm(*(q.denominator for q in w))
    w = [q.numerator*(d//q.denominator) for q in w]
    return [(2*sum(a*b for a, b in zip(w, column)) + d)//(2*d) for column in zip(*rows)]


ok = True
for name, first, count in (('mesh.txt', -138400000000, 993), ('mid.txt', -138240000000, 992)):
    text = ''.join(' '.join(map(str, path(first + 320000000*i))) + '\n' for i in range(count)).encode()
    if sys.argv[1:] == ['--check']:
        same = (w1/name).read_bytes() == text
        ok &= same
        print(name, 'equal' if same else 'different')
    else:
        (w1/name).write_bytes(text)
        print(name, 'written')
sys.exit(not ok)
