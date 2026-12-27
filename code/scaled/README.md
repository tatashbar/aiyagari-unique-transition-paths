# Uniqueness and convergence from scaled stationary assets

Run from the root of the repository:

    python3 -B code/scaled/run.py

The command needs Python 3.10 or later (standard library only) and a 64-bit g++ with C++20, static libraries and
128-bit integers. It took about nine minutes on a computer with 16 processors. It writes to `outputs/scaled/` and stops
with an error at the first failed check. Everything here is exact rational or outward-rounded integer arithmetic.

## Uniqueness for scales .838 to 1.297

| Program | What it checks |
|---|---|
| `corridor.py` | Lower and upper bounds on capital for every equilibrium |
| `domain.py`, `residual.cpp` | Consumption bounds at every wealth level on moving price paths |
| `check_claims.cpp` | The same consumption bounds again, by a different interpolation |
| `verify.cpp`, `verify_b.cpp` | The pointwise inequality; two separately written programs |
| `unique.py` | Compiles and runs these programs and writes `margins.csv` |

`budget.txt` holds the price rectangles and coefficients. `R104044.txt` and `R104049.txt` are the stationary household
bounds of Paper 2 at the two endpoint returns.

## Convergence for scales .96679 to 1.02929

| Program | What it checks |
|---|---|
| `household.py`, `stationary.py` | The stationary consumption bounds; two separately written programs |
| `gain.py`, `carry.py` | The bounds on saving at unchanged cash and on wealth along the coupling |
| `energy.cpp`, `compare.cpp` | The local charges; two separately written programs |
| `integrate.cpp`, `mean.cpp` | The averages of the charges; two separately written programs |
| `margin.py`, `boundary.py` | The final inequality on the boundary; `boundary.py` repeats it separately for the second set of charges |

`k.txt`, `G.txt`, `G81.txt` and `prop.txt` hold coefficients on bins of wealth. The files whose names start with `e` or
`l` and a number hold the price cells for dates 1 to 14 and for later dates. The coefficients were found numerically;
the proof uses only the checked inequalities.
