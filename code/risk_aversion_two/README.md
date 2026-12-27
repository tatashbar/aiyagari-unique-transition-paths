# Productivity changes of up to ten percent at risk aversion two

These programs check the finite inequalities behind the theorem of the paper's section "Productivity changes of up to
ten percent at risk aversion two". In the annual two-state economy with risk aversion exactly two, a permanent and
unanticipated change of productivity by any factor from .90 to 1.10 is followed by exactly one equilibrium path, and
capital and the joint distribution of assets and earnings converge to the new steady state. The argument that turns the
inequalities into the theorem is in the paper. `ARITHMETIC.md` gives the rounding bounds.

## Run

From the root of the repository:

    python3 -B code/risk_aversion_two/run.py

The command compiles the C++ programs, repeats every check and stops with an error at the first one that fails. It ends
with "All checks passed." It writes its logs to the folder `results/` next to this file and does not touch the saved ones,
which are in `outputs/risk_aversion_two/`. It reads no file from `results/` that it did not write in the same run. Last
printed digits can differ between computers; the tests are inequalities. No network, no random numbers, no data from
outside.

`python3 check.py` and `python3 check_results.py`, started in this folder, repeat only the last step, the covering tests and the
margins, from the logs in `results/`.

**Requirements.** Python 3.11 or later (standard library only) with assertions enabled; a 64-bit GNU `g++` with C++17,
static libraries, 128-bit integers and a `long double` of at least 64 significand bits (x86-64). Plan for 8 GB of memory
and 1 GB of free disk space. It ran on Windows 11 with MinGW g++ 16.2.0 and Python 3.11.0.

**Time.** About one hour (62 minutes with other work running) on a computer with 16 processors. The mesh of 1,985 trial paths takes most of it.

## Inputs

These files are proposals. The programs test everything that the proof needs of them, however they were found.

| File | Content |
|---|---|
| `bands/1` to `bands/4` | The four price bands; `bands.py` writes them |
| `w1/example.txt`, `w3/example.txt` (identical) | Four trial paths of 900 dates, for the factors 1.05, .95, 1.10 and .90 |
| `w1/mesh.txt`, `w1/mid.txt` | 993 and 992 trial paths at the scales between them, 7.35 and 7.34 MB; not stored, written by `make_mesh.py` |
| `old/corridor.witness` | Bounds on earlier capital stocks. `old/corridor.cpp` produces them again and the run compares; `old/corridor_b.py` checks them |

Entries of the trial paths are deviations of capital from its new stationary value, in units of 10^-12.

The tables `mesh.txt` and `mid.txt` are not in the repository. Before the first check, `run.py` calls `make_mesh.py`, which
writes them from `example.txt` in exact arithmetic (about fifteen seconds) when they are absent. Their SHA-256 values are

    7f0ff127ec8b8d96070ff3e453f61cf10a21d9d3d0aa7ca0847eb22e548af079  w1/mesh.txt
    24e8975034a8bb2588fccaf530bd32acf589fe4fadf1ee3caabd494867c20af3  w1/mid.txt

`python3 make_mesh.py --check` compares files that are already there with the ones it would write, byte for byte.

`vnew1/trial_proposal.hpp` and `w1/trial_proposal.hpp` (identical) propose the stationary consumption tables. All
proposed tables are checked.

## Checks

| Inequality | First program | Second program | Logs |
|---|---|---|---|
| Bracket for the stationary return | `w1/stage.cpp` | `aim3/center_b.cpp` | `stationA`, `directB` |
| Dated thresholds and joint tails | `A/dynamic.cpp` | `B/dynamic_b.py`, `B/dynamic_b.cpp`, `B/law.h` | `dynamicA1`-`4`, `dynamicB1`-`4` |
| Error of the four direct trial paths | `w1/fast.cpp` | `w3/fast.cpp` | `directA`, `directB` |
| Error of the mesh of trial paths | `w1/fast.cpp` | `w3/mesh_b.py`, `w3/mesh_b.cpp` | `centerA`, `midA`, `centerB`, `midB` |
| Cost at date zero and means of the charge | `A/start.cpp` | `B/negcost.py` | `initialA1`-`4`, `initialB1`-`4` |
| Coefficients of the quadratic form at every date | `A/derivative.cpp` | `B/negative.cpp` | `derivativeA1`-`4`, `derivativeB1`-`4` |
| Bounds on capital for every equilibrium | `old/corridor.cpp` | `old/corridor_b.py` | `corridor`, `corridorB` |
| Comparison with an arbitrary other path | `A/global.cpp` | `B/global_b.cpp` | `globalA1`-`4`, `globalB1`-`4` |
| Covering of prices, dates and scales; margins | `check.py` | `check_results.py`, `B/coverage_b.py` | `coverage`, `summary`, `coverB1`-`4` |

The number 1 to 4 in the name of a log is the band. `runA` is empty when the first program for the trial paths succeeds,
`tables` is the output of `make_mesh.py`, and `times` holds the times and the software of the run. The two programs of a pair were written separately. They share the
trial paths, the bands, the weights and the generator of the proposed consumption tables; the second one also reads the
dated tables printed by the first, after it has checked that they contain its own.

## Notes

- Section signs in `ARITHMETIC.md` count the subsections of the paper's section: "§3" is the third subsection, "Measuring
  the error of a center". There, and in the logs, A and B are the first and the second program. `w3/VERIFIER.md`
  describes the second program for the trial paths.
- The line `#include <cassert>` was added in `B/global_b.cpp`, `aim3/bridge_b.cpp`, `aim3/center_b.cpp` and the two files
  `trial_proposal.hpp`. Recent versions of `g++` need it. It changes no computation.
- The stationary bounds that the proof takes from Paper 2 of the series are proved in that paper
  (https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity). The programs read no file of it.
