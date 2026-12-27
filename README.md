# Uniqueness of Transition Paths in the Aiyagari Model

**Productivity Shocks and Capital Income Tax Reforms in a Heterogeneous-Agent Economy with Incomplete Markets**

Tohid Atashbar. Version 1.1, 27 December 2026. Not yet peer reviewed.
Version 1.1: DOI (to come)
DOI: https://doi.org/10.5281/zenodo.25695582 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25695583

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Uniqueness and Dynamics in the Aiyagari Model — Research Series, Paper 4. The series has four papers, all work in progress; for the most recent version of each, check its GitHub repository:

- Paper 1: [A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence), https://doi.org/10.5281/zenodo.25672721
- Paper 2: [A Unique Steady State Does Not Determine the Future in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity), https://doi.org/10.5281/zenodo.25672812
- Paper 3: [Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence), https://doi.org/10.5281/zenodo.25672814
- Paper 4 (this repository): [Uniqueness of Transition Paths in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-transition-paths), https://doi.org/10.5281/zenodo.25695582

## What this is

A paper (`paper/uniqueness_of_transition_paths_in_the_aiyagari_model.pdf`, with its LaTeX source, one file with the reference list inside), the programs behind its computer-assisted steps with the tables of proposed bounds that they verify (`code/`), and their saved outputs (`outputs/`).

Version 1.1 adds Theorems 9 and 10, on productivity changes of ordinary size at risk aversion two and three, and corrects and extends the sentences on earlier work. The theorem on the five-state economy, Theorem 9 in Version 1.0, is now Theorem 11.

## The question

Does a policy reform lead to exactly one transition path? We study perfect-foresight transitions after a permanent and unanticipated change in the Aiyagari model, with heterogeneous agents, incomplete markets and capital. In a two-state annual economy with log utility, exactly one equilibrium path starts from the old stationary distribution after a productivity change between -15.3% and +11.9%, after the repeal of a capital income tax of 10 or 20 percent, and after the introduction of a tax of exactly 10 percent. We impose no terminal condition. For productivity changes between -1.8% and +2.1% we prove convergence to the new steady state; for larger changes at log utility and for these tax reforms it is open. In the same economy exactly one path follows a productivity change of up to 10 percent in either direction at risk aversion exactly two, and of up to one percent at risk aversion exactly three. It converges to the new steady state, and we prove no rate. At risk aversion one, two and three, sufficiently small changes of productivity, or of a tax near zero, give exactly one path, which converges geometrically. In a five-state economy with extreme parameters, not a calibration, at least two paths follow a productivity increase, and an increase of 0.1 percent raises ex ante welfare on one and lowers it on the other, against the old stationary allocation. These proofs are computer-assisted. This is Paper 4 of the series "Uniqueness and Dynamics in the Aiyagari Model", which has four papers; the footnote on page 1 lists them with their repositories. The paper has not yet been peer reviewed.

## Results and their status

The annual benchmark has discount factor .96, output K^.36, depreciation .08, earnings .8 and 1.2 that stay the same with probability .9, and no borrowing. All changes are permanent and unanticipated, there is no aggregate risk, and the economy starts from its old stationary distribution.

1. **Theorem 1.** At log utility exactly one perfect-foresight equilibrium path follows (i) a multiplication of productivity by any factor in [.8467, 1.1197] at zero tax, and the path converges to the new steady state if the factor is in [.9817, 1.0218]; (ii) the repeal of a tax on net capital income of 10 or of 20 percent; (iii) the introduction of a tax of exactly 10 percent. No terminal condition is imposed. *Proved, computer-assisted.* It collects Theorems 4 to 7.
2. **Theorem 2.** At relative risk aversion one, two and three, sufficiently small changes of productivity, or of a tax near zero, have exactly one path, and it converges geometrically. No size is given. *Proved, computer-assisted.*
3. **Theorem 3.** For seventeen earnings processes, relative risk aversion from one to five and twelve specified changes, a path exists, and capital on every path has an explicit lower and upper bound. If capital converges, the limit is a stationary equilibrium. It does not say how many paths there are. *Proved.* Of the 1,020 cases at integer risk aversion, exactly one path is proved in 17, with convergence in ten of them; the other 1,003 are not decided.
4. **Theorem 4.** Exactly one path from stationary assets multiplied by any common factor in [.838, 1.297]. By a change of units (Proposition 1) this is the productivity part of Theorem 1. *Proved, computer-assisted.*
5. **Theorem 5.** Convergence for factors in [.96679, 1.02929], with an explicit bound on the distance at every date. The speed in the bound comes from the method and does not describe the economy. *Proved, computer-assisted.*
6. **Theorem 6.** The repeal of a tax, and a second, separately obtained proof for productivity factors in [.90, 1.10], with bounds on capital at every date and a bound on the error of a computed path. *Proved, computer-assisted.*
7. **Theorem 7.** The introduction of a tax of exactly 10 percent. *Proved, computer-assisted.*
8. **Theorem 8.** At relative risk aversion two and three, an explicit range of productivity changes with exactly one path. It is minute: a few parts in a billion. Convergence is not claimed. *Proved, computer-assisted.*
9. **Theorem 9.** At relative risk aversion exactly two, exactly one path follows a multiplication of productivity by any factor in [.90, 1.10] at zero tax, and capital and the joint distribution converge to the new steady state. No rate is given. *Proved, computer-assisted.*
10. **Theorem 10.** At relative risk aversion exactly three, the same conclusion for any factor in [1.016^(-16/25), .984^(-16/25)], which contains [.989893, 1.010376] and so one percent in either direction. No rate is given. Larger changes at risk aversion three are not decided. *Proved, computer-assisted.*
11. **Theorem 11.** In a five-state economy with extreme parameters the stationary equilibrium is unique at every productivity, and at least two paths follow a productivity increase of .1, 1, 5 or 10 percent. The theorem does not count all paths. *Proved, computer-assisted.*
12. **Propositions 1, 2 and 4.** A change of units; cases with one stationary equilibrium under a tax; a test that relates convergence to the changes in capital from one date to the next. *Proved.* **Proposition 3.** At most one path near the steady state after small changes, at risk aversion one to five. *Proved, computer-assisted.*
13. **Welfare** on the two paths of the five-state example (Section 16). *Certified enclosures.* The search that led to that example is *computed in floating point, not proved.*

## What is known and is used as such

The model is that of Aiyagari (1994). Light (2020) proves uniqueness of its stationary equilibrium at relative risk aversion at most one. Calvet (2001) finds a continuum of equilibria in an infinite-horizon exchange economy with income risk. Walsh and Young (2024) compute self-fulfilling paths between steady states of an Aiyagari economy. Ndiaye (2026) proves uniqueness of transitions in a continuous-time Huggett economy if aggregate consumption satisfies intertemporal gross substitutes. Höfer and Höfer (2026) prove existence, without uniqueness, in a class that includes production economies. Pröhl (2025) states uniqueness of recursive equilibria within a class of policies, and that without aggregate risk this concerns the transition from the initial distribution; Theorems 1, 2, 9 and 10 compare all perfect-foresight paths in the stated cases. Huggett (1997) shows, for Markov earnings and bounded utility with convex marginal utility, that on every equilibrium path capital rises while it is below the steady state of the economy with complete markets. The proofs take the results on the stationary equilibria of the benchmark from Paper 2 of the series and adapt arguments of Papers 2 and 3. Section 17 of the paper gives the comparisons.

## Limits

The annual benchmark is a stylized process with two earnings states and not an estimated earnings model. The results hold for its exact parameters, for permanent and unanticipated changes and for perfect foresight without aggregate shocks. Uniqueness for changes of ordinary size is proved at log utility, at risk aversion exactly two for productivity factors in [.90, 1.10], and at risk aversion exactly three for productivity factors in [.989893, 1.010376]. Nothing follows for values between these or above three, larger changes at risk aversion three are not decided, and no tax change of ordinary size is covered at risk aversion two or three. At log utility convergence is open for productivity factors outside [.9817, 1.0218] and for all three tax reforms; at risk aversion two and three convergence is proved without a rate. The introduction of a tax is proved for a rate of exactly 10 percent and for no other rate that is not sufficiently small. The neighborhood in Theorem 2 has no stated size, and the ranges of Theorem 8 are a few parts in a billion. The proofs take the stationary results of Paper 2 as given, and that paper has not been peer reviewed. The five-state economy is an example with extreme parameters and not a calibration: the discount factor is .42, depreciation is 97.2%, the capital share is about .11% and earnings in one state are close to zero. The welfare differences between its paths do not carry over to the annual economy.

## How to check

Python 3.11 or later, with assertions enabled (do not use `-O`), and GNU `g++` with C++20 and static libraries. From the top folder:

    python3 code/fetch_paper2_inputs.py
    python3 code/verify.py

The first command is needed once. It downloads 26 input files (about 44 MB) from the public repository of Paper 2, Version 1.2, and checks the SHA-256 value of each. The second command runs all checks and stops at any failed check. The group `risk_aversion_two` takes about an hour on a computer with 16 processors and needs about 8 GB of memory; the group `risk_aversion_three` takes between one and two hours; the other groups take about forty minutes together. The command needs no Python package beyond the standard library. One group can be run alone, for example `python3 code/verify.py dated_stages`. `code/README.md` lists the programs and the statement each one supports. The optional programs need the packages in `requirements.txt`. To rebuild the paper, run `pdflatex uniqueness_of_transition_paths_in_the_aiyagari_model.tex` three times in `paper/`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of three AI systems, Astra 6.3 (OpenAI), Claude Fable 5.2 and Claude Opus 5.6 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs and the programs were obtained with Astra 6.3, and the text was assembled from them with the Claude systems. The programs were run again with the Claude systems, and their outputs were compared with the saved ones. The proofs of Theorems 1 to 8 and 11, of Propositions 2 and 4 and of the welfare figures were checked separately with the Claude systems, including separately written tests that the tables cover every case and transitions computed separately in floating point. The check led to a completed existence step in the proof of Theorem 4, and short steps were written out in the proofs of Theorems 2, 3 and 5; no statement changed. The proofs of Theorems 9 and 10, added in Version 1.1, were checked in the same way, with full reruns of their programs; short steps were written out and no statement changed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Uniqueness of Transition Paths in the Aiyagari Model: Productivity Shocks and Capital Income Tax Reforms in a Heterogeneous-Agent Economy with Incomplete Markets.* Version 1.1. Zenodo. https://doi.org/10.5281/zenodo.25695582 (all versions); https://github.com/tatashbar/aiyagari-unique-transition-paths.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
