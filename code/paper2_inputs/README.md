# Input files of Paper 2

This folder receives 26 files of Paper 2 of the series, Version 1.2, from the folders `code/annual/` and
`code/benchmark/` of https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity. They are the same
in Version 1.3. They are not repeated in this repository. To fetch them, run from the top folder:

    python3 code/fetch_paper2_inputs.py

The program checks the SHA-256 value of every file. The files hold bounds on household choices and on the stationary
distribution of the two-state benchmark, with the programs that read them. The programs in `code/small_changes/` and
`code/tax_and_curvature/` use them. They keep the licence of the repository of Paper 2 (MIT for programs, CC BY 4.0 for
the rest).
