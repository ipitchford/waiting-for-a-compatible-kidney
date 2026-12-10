# Code and data for "Waiting for a compatible kidney"

Run `python3 -B run_all.py` from this folder (Python 3.10 or later, standard library only). It works in a disposable copy, recomputes every certified quantity and summary table, and compares each output with the recorded file: text and integer cells exactly, floating-point cells to a relative tolerance of 1e-9 (the last digit can differ between platforms' maths libraries). It ends with `PASS`. Options are listed at the top of `run_all.py`.

| Folder or file | Paper | What it does |
|---|---|---|
| `finite/` | Table 3; Sections 3–4 | Certified enclosures of stationary Chain means and variances (integer arithmetic at scale 2^192) and the residual tests behind them. |
| `bridges/` | Table 2 | Certified bridge thresholds for the means. |
| `deadline-ag/` | Proposition 7.5, Figure 1, Appendix A.1 | Certified finite reversals, crossing times and excess crossings; `plot.py` draws Figure 1. |
| `bridgecalc/` | Section 7, Appendix A.1 | Calculator: first bridge count winning on mean hard wait and first winning at every deadline (u = 1). |
| `simcheck/` | Section 9.1 | One-bridge simulation (C++) with recorded raw results and summaries. |
| `tiescheck/` | Section 9.2, Figure 2 | Four-policy simulation of complete hard cohorts (C++), summaries and paired differences. |
| `figure.py` | Figure 2 | Draws Figure 2 from `tiescheck/summary.csv`. |
| `graphcheck/` | Section 10 | Replay of Unpaired on the projected synthetic graphs (C++ with zlib and OpenMP; graphs rebuilt from the public archive by `extract.py`, not shipped), per-stream records in two parts, summaries and sign tables; `design.md` is the dated design. |
| `cohort/` | Section 11, Table 6 | Audit tool for a roster with outcomes under two rules; checks identity (26). |
| `check_claims.py` | throughout | Asserts headline numbers against the recomputed tables. |
| `check_proxy.py`, `check_forward.cpp` | Sections 4–5 | Independent cross-checks (`--cross-checks`). |
| `ext/` | Corollary 7.4, Remark 7.6, Section 7.2, Appendix B | Numerical extension code (NumPy, SciPy): `search.py` and `entrytie.py` (u < 1 search), `ucross.py` (tagged-arrival recursions), `density.py` (extra-bridge frequency), `magnitude.py` (size at p = 0.01), `check_ext.py` (spot checks run by `--ext`). |

The full u < 1 grids are rebuilt with `python3 -B search.py grid.jsonl` and `python3 -B entrytie.py tie.jsonl` inside `ext/` (NumPy and SciPy; about an hour on one core). The density table in the paper used `python3 -B density.py` with its default arguments.

Data: the graph replay runs on a projection of the University of Glasgow synthetic instances (Delorme et al. 2021, CC BY 4.0). The projected graphs are not redistributed: download the archive (https://doi.org/10.5525/gla.researchdata.1213), run `graphcheck/extract.py`, check the digest in `graphcheck/graphs.sha256`, then run `graphcheck/stream.cpp`; `graphcheck/README.md` gives the commands. The replay records ship as `graphcheck/runs-1.csv` and `runs-2.csv`, so the default run needs no download. See `../LICENSE.md`.
