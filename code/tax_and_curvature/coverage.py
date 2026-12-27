"""Exact price-domain coverage. Run python3 -B code/tax_and_curvature/coverage.py.

Inputs are the corridor witnesses, the tax fee file and the four price-grid
logs. The separate corridor tests prove the bounds used here. The radial
tests justify the reference radius. This script checks their conversion to
the domains used by the price tests, not the inequalities inside each cell.
All comparisons are rational, including those involving fractional powers.
"""
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
CODE = Path(__file__).resolve().parent
RESULTS = CODE.parents[1] / 'outputs' / 'tax_and_curvature'
alpha, beta, delta = Q('.36'), Q('.96'), Q('.08')
d = 1 - delta
eps = Q(1, 10**6)
s_lo, s_hi = 1-Q(1, 10**7), 1+Q(1, 10**7)  # s=A^(-25/16)


def corridor(g, initial_cap, initial_stock_hi, final_cap, slope):
    """Match the chain of tested ceilings and terminal date-zero tests."""
    name = 'tax_corridor.witness' if g == 1 else 'corridor.witness'
    lines = iter((CODE / name).read_text().splitlines())
    ceiling = initial_cap
    last_h = None
    for line in lines:
        if not line.strip():
            continue
        curvature, old, new, h, count = map(int, line.split())
        assert count > 0
        for _ in range(count):
            n, *row = map(int, next(lines).split())
            assert len(row) == n > 0
        if curvature != g:
            continue
        assert old == ceiling * 10**9 > new > initial_stock_hi * 10**9
        assert row[-1] == old and min(row) >= initial_stock_hi * 10**9
        ceiling, last_h = Q(new, 10**9), Q(h, 1000)
    assert ceiling == final_cap and last_h == slope and 0 < slope < 1
    # The certified update z' >= 1+h(z-1) preserves the lower bound one.
    return ceiling


def tax():
    # At date zero o(z0)=R_old with o(z)=d+m z^(-16/25).
    m = delta + (1/beta-1)/Q('.9')
    B = alpha / ((1-alpha)*m)
    assert m == Q(341, 2700) and B == Q(6075, 1364)
    lo, hi = Q('1.075'), Q('1.079')
    assert lo**16 < (m/(Q('1.04049')-d))**25
    assert hi**16 > (m/(Q('1.04044')-d))**25
    cap = corridor(1, Q('1.42'), hi, Q('1.15'), Q('.87'))
    assert 1 < lo < hi < cap

    cells = [tuple(Q(int(v), 10**6) for v in line.split())
             for line in (CODE / 'tax/fee.txt').read_text().splitlines()]
    assert len(cells) == 19
    for a, b, c, e, t, k, u, v in cells:
        assert 1 <= a < b <= cap and 1 <= c < e <= cap
        assert t > 0 and k > 0 and B*b*k + (u+v)/2 < Q('.992')
    # Include the initial interval edges and the endpoints of the full
    # domain independently of the table. Cover closed cells, including seams.
    X = sorted({1, lo, hi, cap} | {p for row in cells for p in row[:2]})
    Y = sorted({1, lo, hi, cap} | {p for row in cells for p in row[2:4]})
    for x, X1 in zip(X, X[1:]):
        for y, Y1 in zip(Y, Y[1:]):
            assert sum(a <= x < X1 <= b and c <= y < Y1 <= e
                       for a, b, c, e, *_ in cells) == 1, (x, X1, y, Y1)
    print("PASS tax: z0 in (1.075,1.079), all dates [1,1.15]^2, 19 cells")


def grid(g, method):
    path = RESULTS / f'g{g}{method}.txt'
    lines = [r for r in path.read_text().splitlines() if r.startswith('grid ')]
    assert len(lines) == 1, (path, 'expected one grid record')
    knots = list(map(int, lines[0].split()[1:]))
    assert 0 in knots and all(a < b for a, b in zip(knots, knots[1:])), path
    assert (knots[0], knots[-1]) == {2: (-35, 240), 3: (-56, 343)}[g], path
    # Reject omitted interior edges as well as incorrect endpoints.
    step = {(2, 'a'): 5, (2, 'b'): 5, (3, 'a'): 10, (3, 'b'): 8}[g, method]
    expected = [*range(knots[0], 0, step), *range(0, knots[-1], step), knots[-1]]
    assert knots == expected, (path, 'unexpected subdivision')
    return [Q(k, 1000) for k in knots]


def productivity(g, rlo, rhi, L, U, cap, h):
    # z=K/K_R, sigma=S/K_R. Reference x and rival y are in units of S.
    m = delta + (1/beta-1)
    assert m == Q(73, 600)
    # Lower and upper bounds on sigma^16 from r(sigma)=R.
    sigma_min16 = (m/(rhi-d))**25
    sigma_max16 = (m/(rlo-d))**25
    assert L**16 < sigma_min16 < sigma_max16 < U**16
    assert Q('.861') < s_lo < s_hi < Q('1.18')
    assert Q(".861")**16*Q("1.1")**25<1<Q("1.18")**16*Q(".9")**25
    assert Q(".89")<Q(".861")*L<Q("1.18")*U<Q("1.25")
    assert 1 < s_lo*L < s_hi*U < Q('1.25')  # z0=s sigma
    assert 1-eps < s_lo < s_hi < 1+eps     # x0=y0=s
    corridor(g, Q(5), Q('1.25'), cap, h)

    # Replacing 1 by x moves one (G2) or both (G3) secant endpoints
    # by at most eps. A secant is the mean derivative along its segment.
    # On p>=.94 these bounds on |w'|, |w''|, |r'|, |r''| are below one.
    # Thus each price or secant perturbation is <= eps, also at equality.
    p, c = Q('.94'), rhi-d
    assert 0 < c < Q('.12')
    assert max(alpha/p, alpha*(1-alpha)/p**2,
               c*(1-alpha)/p**2, c*(1-alpha)*(2-alpha)/p**3) < 1
    for method in 'ab':
        knots = grid(g, method)
        a, b = knots[0], knots[-1]
        assert 1+a-eps > p
        if g == 2:
            # Grid coordinate y-1. On [l,u], v=y-x is in [l-eps,u+eps].
            low, high = 1+a, 1+b
            assert a < s_lo-1 < s_hi-1 < b
        else:
            # Grid coordinate v=y-x. Intersect [x+a,x+b] over all x.
            low, high = 1+eps+a, 1-eps+b
            assert a < 0 < b   # v0=0
        # For every date 1<=z<=cap. Hence low < 1/sigma <= y
        # <= cap/sigma < high. Use the return endpoints without rounding.
        assert 0 < low < high
        assert low**16 * sigma_max16 < 1
        assert high**16 * sigma_min16 > cap**16
        axis = 'y-1' if g == 2 else 'y-x'
        print(f"PASS g{g}{method}: x0=y0=s, all dates |x-1|<=1e-6, "
              f"{axis} in [{a},{b}], {len(knots)-1} adjacent closed cells")


if __name__ == '__main__':
    tax()
    productivity(2, Q('1.03900'), Q('1.03902'), Q('1.034'), Q('1.036'),
                 Q('1.27'), Q('.920'))
    productivity(3, Q('1.03733'), Q('1.03736'), Q('1.057'), Q('1.059'),
                 Q('1.42'), Q('.935'))
