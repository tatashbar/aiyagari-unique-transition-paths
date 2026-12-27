# Productivity changes of one percent at risk aversion three

These programs check the finite inequalities behind the theorem of the section "Productivity changes of one percent at risk
aversion three". In the two-state annual benchmark with relative risk aversion exactly three and no tax, start from the
stationary distribution and multiply productivity permanently and without warning by a factor in [.989893, 1.010376]. Then
exactly one perfect-foresight equilibrium path exists, and capital and the joint distribution converge to the new steady
state. No rate of convergence is proved. The programs do not decide any other factor, and none of them found a second path.

Run from the root of the repository:

    python3 -B code/risk_aversion_three/run.py

The command needs Python 3.11 or later (standard library only, assertions enabled: do not use `-O`) and a 64-bit GNU `g++`
with C++17 and static libraries, on Linux or on Windows with MinGW. It reads no file from outside this folder. With `JOBS=5` allow
about 2 hours on a desktop computer with 16 processors. The environment variable `JOBS` (1 to
5, default 3) sets how many trial checks run at the same time; allow 5 GB of memory. The command writes to
`outputs/risk_aversion_three/`, prints `PASS` and the time at the end, and stops with an error at the first failed check.
To check only the saved results, which takes a few seconds:

    python3 -B code/risk_aversion_three/check_results.py
    python3 -B code/risk_aversion_three/scale_check.py

## Programs

The first and the second program of each row were written separately. They share the inputs listed below.

| What is checked | First program | Second program | Results |
|---|---|---|---|
| Stationary return and errors of the trial paths | `g1/station.cpp`, `g1/fast.cpp` | `g3/verify.cpp`, `g3/trial.h` | `stationA`, `direct`, `mesh`, `mid` |
| Consumption and wealth bounds at every date | `A/dynamic.cpp` | `B/dynamic_b.cpp`, `B/law.h` | `dynamic` |
| Costs at date zero and later | `A/start.cpp` | `B/price.py` | `initial` |
| The pointwise inequality along the line | `A/derivative.cpp` | `B/g3.cpp` | `derivative` |
| Bounds on capital for every rival | `old/corridor.cpp` | `old/corridor_b.py` | `corridor`, `corridorB` |
| Comparison of the path with every rival | `A/global_a.cpp` | `B/global_b.cpp` | `global` |
| Cover of all price pairs | `A/coverage_a.py` | `B/coverage_b.py` | `coverage` |
| Cover of all initial scales, margins | `check_results.py` | `scale_check.py` | `summary`, `scale` |

Result names end in A or B for the first and the second program, except `corridor`, `corridorB`, `summary` and `scale`.

## Inputs

- `band`: the price band. The header gives the ends of the range of initial scales in thousandths and the early cash slope in
  billionths; each further row gives the lower and upper deviation in billionths for one date.
- `g1/example.txt`, `g1/mesh.txt`, `g1/mid.txt`: proposed paths of capital, 700 deviations per row in trillionths.
- `old/corridor.witness`: proposed bounds for the rival paths. The three files in `old/` are the same as in
  `code/tax_and_curvature/`; copies are kept here so that the folder runs alone.
- `g1/build.cpp` and `g1/proposal.hpp` compute proposals for the four stationary consumption tables, and `g3/bridge.cpp`
  hands them to the second program.

All of these are proposals. The proof uses only the inequalities that the programs check. The stationary results of Paper 2
that the proof takes as given (its Section 20) are not rerun here; its own programs are in its repository. In particular the
comparison of saving at two returns on assets up to 190 is checked there by `wide.py` and `region.py`.

The notes `g1/METHODS.md`, `A/NOTES.md`, `B/NOTES.md`, `B/COMPARISON.md` and `B/ROUNDING.md` describe the inequalities and the
rounding. In them §1 to §6 are the first six subsections of the section of the paper, and "gamma" and "curvature" mean
relative risk aversion.

## Two systems

On Windows the standard header of MinGW does not bring in two declarations, so the compile line includes `cassert` and `cfenv`;
on Linux this has no effect. Temporary files go to the temporary folder of the system. The corridor file is compared as text, and
results are saved with Unix line ends. The proposals use the logarithm, the exponential and the cube root of the C library, which can
differ in the last digit between systems. The checks start from the proposals that were made on the same computer, so some
printed digits can differ from the saved results while every inequality is checked again.

## Wider changes

No theorem uses the programs in `diagnostics/`, their results `outerA`, `outerB`, `feeA*`, `feeB*` and `probe`, or the lines `outer`, `up` and `lower` in `summary` and `scale`; they show where the method stops for changes up to ten percent.
