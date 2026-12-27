# A ten percent tax, and productivity changes at risk aversion two and three

Run from the root of the repository, after `python3 code/fetch_paper2_inputs.py`:

    python3 -B code/tax_and_curvature/run.py

The command needs Python 3.10 or later (standard library only) and a 64-bit g++ with C++17 and static libraries. It took
about seven minutes on a computer with 16 processors. It writes to `outputs/tax_and_curvature/` and stops with an error
at the first failed check. Names of single checks, such as `g2a`, can be
added to the command; the last three checks (`coverage`, `margin_a`, `margin_b`) run only in the full command.

## Files of Paper 2

Thirteen files come from the folder `code/benchmark/` of the repository of Paper 2. The program
`code/fetch_paper2_inputs.py` puts them in `code/paper2_inputs/benchmark/`. The command checks the SHA-256 value of each file before it starts.

## The tax

| Program | What it checks |
|---|---|
| `tax_corridor.cpp`, `taxcorr_b.py` | Bounds on capital for every equilibrium; two separately written programs |
| `tax/envelope.py`, `tax/independent.py` | Consumption bounds at every wealth level; two separately written programs |
| `tax/energy.cpp`, `tax/independent.cpp` | The pointwise inequality; two separately written programs |

## Risk aversion two and three

| Program | What it checks |
|---|---|
| `corridor.cpp`, `corridor_b.py` | Bounds on capital for every equilibrium; two separately written programs |
| `radial_a.py`, `radial_b.py` | The construction of one path near the stationary state |
| `g2a.py`, `g2b.py` | The comparison with any other path at risk aversion two |
| `g3a.py` with `g3a.cpp`, `g3b.py` with `g3b.cpp` | The same at risk aversion three |
| `coverage.py` | That the price cells cover every date |
| `margin_a.py`, `margin_b.py` | The size of the certified interval |

The tables in the `.txt` and `.witness` files were found numerically; the proof uses only the checked inequalities.
