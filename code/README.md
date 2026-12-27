# Programs

Run from the top folder of the repository:

    python3 code/fetch_paper2_inputs.py    # once: input files of Paper 2, about 44 MB
    python3 code/verify.py                 # everything
    python3 code/verify.py small_changes   # one group

The command needs Python 3.11 or later with assertions enabled and GNU `g++` with C++20 and static libraries. It writes
each output to `outputs/<group>/` and stops at the first failed check. The group `risk_aversion_two` writes its single logs to `code/risk_aversion_two/results/` and only its screen output to `outputs/`. The tables in the `.txt` and `.witness` files and
in `centers.json` are proposals that were found numerically. The proofs use only the inequalities that the programs
check. Without the fetched files the repository is about 26 MB, and its zip about
11 MB. Two tables of trial paths in `risk_aversion_two/w1/` (15 MB) are not stored; the command writes them. "Second" marks a separately written program that reads the same tables.

| Folder | Statement of the paper | Programs |
|---|---|---|
| `scaled/` | Theorems 4 and 5 (productivity changes at log utility, convergence) | see `scaled/README.md` |
| `dated_stages/` | Theorem 6 (repeal of a tax; second proof for productivity) | below |
| `tax_and_curvature/` | Theorem 7 (introduction of a 10 percent tax), Theorem 8 (explicit range at risk aversion two and three) | see `tax_and_curvature/README.md` |
| `risk_aversion_two/` | Theorem 9 (productivity changes of up to ten percent at risk aversion two) | see `risk_aversion_two/README.md` |
| `risk_aversion_three/` | Theorem 10 (productivity changes of one percent at risk aversion three) | see `risk_aversion_three/README.md` |
| `small_changes/` | Theorem 2, Proposition 3 | below |
| `five_state/` | Theorem 11, welfare figures of Section 16 | below |
| `paper2_inputs/` | Tables and programs of Paper 2, fetched by `fetch_paper2_inputs.py` and read by `small_changes/` and `tax_and_curvature/` | |

Theorem 3 and Propositions 1, 2 and 4 need no program.

## dated_stages

| Program | What it checks | Second |
|---|---|---|
| `capital_bounds/run.py` | Bounds on capital for every equilibrium | `capital_bounds_check.py` |
| `moving_paths/envelope.py`, `moving_paths/stages.py` | Consumption bounds and the schedule of dates | `household_check.py`, `stages_check.py` |
| `moving_paths/energy.cpp` | The pointwise inequality and its average | `energy_check.cpp` |
| `old_tax/verify_tax.py`, `old_law.py` | The stationary distribution before the repeal of a tax | `old_tax_check.py` |

The files `forced*.txt` and `cap*.txt` hold candidate stocks, `box.txt`, `low*.txt` and `high*.txt` consumption bounds,
`fee*.txt` coefficients for each price rectangle, and `t10.txt`, `t20.txt`, `t36.txt` consumption bounds under the tax.

## small_changes

| Program | What it checks | Second |
|---|---|---|
| `log.py` | Comparison with growing weights at log utility | `log_check.py` |
| `curvature.py` | The same at risk aversion two and three | `curvature_check.py` |
| `local_check.py` | The local comparison at risk aversion two to five; the first check is in Paper 2 | |

`propose_log.py` and `propose_curvature.py` are optional. They look for the tables `onek.txt`, `g2k.txt` and `g3k.txt`
numerically and need NumPy.

## five_state

| Program | What it checks | Second |
|---|---|---|
| `stationary.py` | One stationary equilibrium at every productivity | `stationary_check.py` |
| `paths.py` | The cycle, the two paths after each change, welfare | `paths_check.py` |

`search.py` repeats selected steps of the numerical search and is part of no proof. `propose.py` is optional, needs
mpmath and computes the proposed paths in `centers.json`; both checks start from these same proposals.
