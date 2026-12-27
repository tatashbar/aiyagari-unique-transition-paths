"""Independent checks for the 900-date certificate. Run from the proof root.

Read both sets of residuals and the primary price and charge logs. Decimal
numbers and the hexadecimal price endpoints are parsed as exact rationals.
All coordinates in the mesh calculations are integers in trillionths.
"""
from fractions import Fraction as F
from pathlib import Path

R = Path("results")
DATES = (0, 4, 8, 16, 32, 64)
U = 10**12
D = 1_680_000_000
SPAN = 80_000_000
CHARGES = {1: (15088, 230), 2: (13839, 249), 3: (16907, 236), 4: (14026, 249)}
TFP = [105, 95, 110, 90]


def need(ok, where):
    if not ok:
        raise ValueError(where)


def read(path):
    for line in path.read_text(encoding="ascii").splitlines():
        if line.strip():
            yield line.split()


def dyadic(h):
    """Read a positive C++ hexfloat without floating-point conversions."""
    a, b = h.split("p")
    whole, _, frac = a.partition(".")
    return F(int(whole + frac, 16), 16**len(frac)) * F(2)**int(b)


def contains(intervals, low, high, where):
    """Closed-interval union, allowing any order and overlaps."""
    need(low < high, where)
    edge = low
    for a, b in sorted(intervals):
        need(a < b, where)
        if a <= edge < b:
            edge = b
    need(edge >= high, (where, "coverage ends at", edge, "required", high))


def read_band(k):
    data = list(read(Path("bands") / str(k)))
    need(len(data) == 98, ("dates", k))
    a, b, p = map(int, data[0])
    need(861 <= a < b <= 1180 and 0 < p < 10**9, ("band header", k))
    limits = [(1000*int(l), 1000*int(h)) for l, h in data[1:]]
    need(all(l < 0 < h for l, h in limits), ("zero price", k))
    need(all(l <= x and y <= h for (l, h), (x, y) in zip(limits, limits[1:])),
         ("nested bands", k))
    a *= 10**9
    b *= 10**9
    need(limits[0][0] <= a - U < b - U <= limits[0][1], ("start", k))
    need(limits[96][0] <= -D and D <= limits[96][1], ("tail after 899", k))
    return a, b, limits


def growth():
    # In Ramsey units z=K/K_R, all rivals satisfy .89<=z<=1.27.
    # The return derivative bound and .94 decay control the product of g.
    m, g0, beta, d = F(73, 600), F(".046"), F(".96"), F(".92")
    need(F("1.034")**16 * F(".11902")**25 < m**25
         < F("1.036")**16 * F(".119")**25, "stationary ratio")
    need(F(".861")*F("1.034") >= F(".89") and
         F("1.18")*F("1.036") <= F("1.25"), "initial Ramsey bounds")
    need(F(".965")*F("1.036") < 1 and F("1.229")*F("1.034") > F("1.27"),
         "corridor in steady-state units")
    need((beta*F(".64")*m/2)**25 < g0**25 * F(".89")**41, "growth derivative")
    need(F(".958")**25 < F(".89")**9, "minimum wage")
    intercept = F(".8")*F(".958")*(1 - g0*F(".11")/F(".06"))
    need(intercept > F(".70") and F(".70")**25 > F(".69")**25*F("1.036")**9,
         "income floor in both units")
    p = F(".03")
    need((beta/(1-p)**2-d)**25 * F("1.27")**16 < m**25, "slope")
    # z'−z <= F(z)−z−.70/B−p*r(z)*z, using the tangent to z^.36 at one.
    for z in (F(".89"), F("1.27")):
        change = ((1-p)*d-1)*z + m*(1/F(".36")-p)*(F(".64")+F(".36")*z)
        need(change - F(".70")*F(146, 675) < F(".08"), "rival increment")
    print("PASS growth bound .08, consumption floor .69 and corridor conversion")


def derivative(k, band):
    by_date = {t: [] for t in range(1, 97)}
    log = list(read(R / f"derivativeA{k}.txt"))
    need(log[-1] == ["PASS"] and ["stationary", "ok"] in log, ("derivative", k))
    for row in log:
        if row[0] == "price":
            _, t, a, b, n = row
            by_date[int(t)].append((dyadic(a), dyadic(b), int(n)))
    for t, records in by_date.items():
        need(records and all(n == len(records) for _, _, n in records),
             ("price count", k, t))
        l, h = band[2][t]
        contains([(a, b) for a, b, n in records], 1+F(l, U), 1+F(h, U),
                 ("derivative interval", k, t))
    print(f"PASS band {k} derivative intervals for 96 dates and stationary tail")


def rectangles(k, band):
    a, b, limits = band
    x, y, sizes, done = {}, {}, {}, set()
    epoch = None
    for row in read(R / f"globalA{k}.txt"):
        if row[0] == "epoch":
            epoch = int(row[1])
            need(epoch in DATES and epoch not in sizes, ("global epoch", k, epoch))
            sizes[epoch] = int(row[2])
            x[epoch], y[epoch] = [], []
        elif row[0] in ("x", "y"):
            axis, low, high = row
            (x if axis == "x" else y)[epoch].append((dyadic(low), dyadic(high)))
        elif row[0] == "date":
            need(int(row[1]) == epoch and row[2] == "max" and
                 0 <= F(row[3])+F("1e-6") < 1, ("global bound", k, row))
            done.add(epoch)
        else:
            need(row[0] == "K", ("unexpected global record", k, row))
    need(done == set(DATES), ("global epochs", k))
    count = 0
    for e in DATES:
        need(len(x[e]) == sizes[e], ("global axis size", k, e))
        l, h = limits[e]
        contains(x[e], 1+F(l, U), 1+F(h, U), ("global x", k, e))
        bottom, top = min(F(".965"), F(a, U)), F("1.229")
        if k == 3:
            bottom = max(bottom, (1-F(".11")*F(".94")**e)/F("1.036"))
            if e == 0:
                top = F(b, U) + 3*F(".08")
                need(top == F("1.164"), "band 3 upper axis")
        contains(y[e], bottom, top, ("global y", k, e))
        count += len(x[e])*len(y[e])
    print(f"PASS band {k} price axes over {count} Cartesian rectangles")


def charges(k, band):
    B, mu = (F(value, 1000) for value in CHARGES[k])
    coverage, fees, caps = [], [], {}
    reported = None
    # A/start.cpp prints 14 significant digits. Pad before comparison.
    pad = F("1e-11")
    for row in read(R / f"initialA{k}.txt"):
        if row[0] == "scale":
            _, l, through, h, fee, f = row
            need(through == "through" and fee == "fee", ("scale line", k, row))
            coverage.append((int(l)*10**9, int(h)*10**9))
            fees.append(F(f))
        elif row[0] == "epoch":
            _, t, cap, value = row
            need(cap == "cap" and int(t) not in caps, ("mean line", k, row))
            caps[int(t)] = F(value)
        else:
            need(row[0] == "B" and reported is None, ("charge line", k, row))
            reported = F(row[1])
    contains(coverage, band[0], band[1], ("initial scales", k))
    need(min(fees) > 0 and max(fees) == reported and reported+pad <= B,
         ("initial charge", k))
    need(set(caps) == set(DATES) and min(caps.values()) > 0 and
         max(caps.values())+pad <= mu, ("mean charge", k))
    for label, rho, delta in (("cells", F(".00021"), SPAN),
                              ("direct", F(".00010"), 0)):
        # Divide the boundary inequality by D^2 before comparing.
        margin = F(".3456")*(1-rho*F(U, D))-mu-B*F(delta, D)**2
        need(margin > 0, ("boundary", k, label))
        print(f"PASS band {k} {label} normalized margin {margin}")


def check_paths(bands):
    """Intersect each cell with every eligible band and certify their union."""
    specs = [("example", "direct", 4), ("mesh", "center", 993), ("mid", "mid", 992)]
    cells, origins = [], {}
    need(Path("w1/example.txt").read_text().split() ==
         Path("w3/example.txt").read_text().split(), "different direct trajectories")
    for filename, label, count in specs:
        origins[label] = []
        for index, tokens in enumerate(read(Path("w1") / (filename + ".txt"))):
            v = list(map(int, tokens))
            need(len(v) == 900 and max(map(abs, v)) <= U//5, ("path", label, index))
            s = U + v[0]
            origins[label].append(s)
            if label == "direct":
                # True direct scale is irrational and enclosed, not rounded to s.
                q = F(100, TFP[index])**25
                need(F(s-1, U)**16 < q < F(s+1, U)**16, ("direct scale", index))
            else:
                need(s == 861600000000 + 320000000*index + 160000000*(label == "mid"),
                     ("mesh scale", label, index))
            assigned = False
            for k, (a, b, lim) in bands.items():
                if label == "direct":
                    if not a <= s-1 <= s+1 <= b:
                        continue
                else:
                    if not a <= s <= b:
                        continue
                    # Only this intersection is assigned to this band.
                    cells.append((max(a, s-SPAN), min(b, s+SPAN)))
                assigned = True
                for t in range(1, 96):
                    l, h = lim[t]
                    need(l+D <= v[t] <= h-D, ("dated ball", label, index, k, t))
                # Compare dates 96...899 and all zero entries from 900 onward.
                lo, hi = lim[96]
                need(lo+D <= min(0, min(v[96:])) and max(0, max(v[96:])) <= hi-D,
                     ("tail ball", label, index, k))
            need(assigned, ("no containing band", label, index))
        need(len(origins[label]) == count, ("path count", label))
        print(f"PASS {count} {label} paths including the infinite zero tail")
    left = min(a for a, b in cells)
    right = max(b for a, b in cells)
    contains(cells, left, right, "assigned cell union")
    need(F(left, U)**16 <= F(10, 11)**25 and F(right, U)**16 >= F(10, 9)**25,
         "TFP interval")
    print(f"PASS all productivity multipliers [9/10,11/10] via s in "
          f"[{F(left,U)},{F(right,U)}]")
    return origins


def residuals(label, starts):
    bound = F(1, 10000) if label == "direct" else F(21, 100000)
    expected = set(range(len(starts)))
    seen = set()
    largest = F(0)
    # The primary program prints ten significant digits. The extra trillionth
    # covers rounding of the small positive quantities printed here.
    pad = F(1, U)
    for row in read(R / (label + "A.txt")):
        a, finite, norm, f, call, gap, c, total, r = row
        need((finite, norm, call, gap, total) == ("finite", "norm", "call", "gap", "total"),
             ("residual fields", label, a))
        j = int(a)-1
        need(j in expected and j not in seen, ("row A", label, j))
        seen.add(j)
        f, c, r = F(f), F(c), F(r)
        need(0 <= f and 0 <= c and 0 < r and r+pad < bound,
             ("residual A", label, j, r))
        need((f+pad)**2 + (F("4.4")*(c+pad))**2 < bound**2,
             ("finite plus call gap", label, j))
        largest = max(largest, r+pad)
    need(seen == expected, ("rows A", label, len(seen)))
    print(f"PASS {label} A residuals below or equal to {largest}")
    seen.clear()
    largest = 0
    for row in read(R / (label + "B.txt")):
        if row[0] != "row":
            continue
        _, j, scale, s, residual, r = row
        j, s, r = int(j), int(s), int(r)
        need(j in expected and j not in seen and scale == "s" and residual == "residual",
             ("row B", label, j))
        need(s == starts[j] and 0 <= r < U*bound, ("residual B", label, j, s, r))
        seen.add(j)
        largest = max(largest, r)
    need(seen == expected, ("rows B", label, len(seen)))
    print(f"PASS {label} B residuals below or equal to {F(largest,U)}")


def main():
    growth()
    bands = {k: read_band(k) for k in CHARGES}
    for k, band in bands.items():
        derivative(k, band)
        rectangles(k, band)
        charges(k, band)
    for label, starts in check_paths(bands).items():
        residuals(label, starts)
    print("PASS all coverage, residual and boundary checks")


if __name__ == "__main__":
    main()
