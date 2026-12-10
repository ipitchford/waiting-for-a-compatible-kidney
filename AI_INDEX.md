# AI index: Waiting for a compatible kidney: when mean waits and deadline risks disagree

A published conjecture on chains and unpaired exchange is proved, and the mechanism with the shorter mean wait can still leave more hard-to-match patients waiting at a deadline. Version 0.1.0-candidate, DOI [10.5281/zenodo.25068400](https://doi.org/10.5281/zenodo.25068400) (concept DOI 10.5281/zenodo.25068399). Author: Anonymous. Unrefereed research candidate; internal AI-assisted checking only. Start with [manuscript.pdf](manuscript.pdf) ([source](manuscript.tex)).

## Context
A kidney exchange lets a patient with a willing but incompatible donor receive a kidney from another donor. Two published mechanisms are compared in a standard model with random compatibilities: a chain started by bridge donors (Chain), and unpaired exchange, in which a donor may give before or after the paired patient receives (Unpaired). Hard-to-match patients are compatible with a small fraction p of donors, easy-to-match patients with a fraction u; lambda is the hard-to-match share of arrivals and d the number of bridge positions. Akbarpour, Combe, He, Hiller, Shimer and Tercieux (Review of Economic Studies, 2025) proved, for u = 1, that the ratio of mean waits (Chain over Unpaired) tends to -log(1-lambda)/log(1+lambda) as p tends to 0, and conjectured the same for u < 1.

## Claims and where they are checked

| Claim | Paper location | Evidence in this package |
|---|---|---|
| Exact run representation of the Chain queue | Theorem 3.1 | written proof; certified enclosures in [code/finite/](code/finite/) |
| Limiting hard-patient wait (the heuristic of Ashlagi, Burq, Jaillet and Manshadi 2019) | Theorem 4.1, Lemmas 4.2, 4.3 | written proof; [code/check_proxy.py](code/check_proxy.py), [code/check_forward.cpp](code/check_forward.cpp) (`--cross-checks`) |
| Conjecture of Akbarpour et al. (2025): mean-wait ratio tends to -log(1-lambda)/log(1+lambda) for every fixed u and d, any tie rule | Theorem 4.4; Table 3 | written proof; certified Chain means and ratios in [code/finite/bounds.csv](code/finite/bounds.csv) |
| Joint limit and bridge thresholds for the means | Theorems 5.1, 5.2; Table 2 | [code/bridges/threshold.py](code/bridges/threshold.py), [code/bridges/thresholds.csv](code/bridges/thresholds.csv) |
| Longest-waiting priority optimal in convex order within a mechanism; limiting tails | Theorems 6.1, 6.2 | written proofs; [code/simcheck/](code/simcheck/), [code/tiescheck/](code/tiescheck/) |
| u = 1: late-deadline constants; two numbers classify every deadline; at most one crossing | Theorems 7.1, 7.2 | written proofs |
| u = 1: one extra bridge position wins at every deadline; asymptotic frequency lambda(2+lambda)/(2(1+lambda)^2) | Proposition 7.3, Corollary 7.4 | written proofs; [code/bridgecalc/](code/bridgecalc/); frequencies 0.270, 0.294, 0.277 and 0.352, 0.344, 0.345 from [code/ext/density.py](code/ext/density.py) |
| Certified finite reversal: lambda = 0.6, p = 1/4, d = 2, means 1.704228 vs 1.750846, crossings 0.46303 and 1.39020, 391.46 per 100,000 | Proposition 7.5, Figure 1, Appendix A.1 | [code/deadline-ag/](code/deadline-ag/) (certified); independent [code/ext/ucross.py](code/ext/ucross.py) |
| Size at small p: d = 59, lambda = 0.8, p = 0.01, maximum +10.31 per 100,000 | Remark 7.6 | [code/ext/magnitude.py](code/ext/magnitude.py), [code/ext/check_ext.py](code/ext/check_ext.py) |
| u < 1: imperfect easy matches raise Chain hard risk and lower Unpaired; an existing single crossing persists for u near 1 | Theorem 7.7, Proposition 7.8 | written proofs |
| u < 1: no second crossing in 1,336 settings | Section 7.2, Appendix B | NUMERICAL EVIDENCE ONLY, not proved: [code/ext/search.py](code/ext/search.py), [code/ext/entrytie.py](code/ext/entrytie.py); spot checks in [code/ext/check_ext.py](code/ext/check_ext.py); full grid not rerun at release |
| Longest-waiting priority minimises time beyond every deadline and maximises mean wait among the matched; selection identity | Theorems 8.1, 8.2 | written proofs; audit tool [code/cohort/](code/cohort/) (identity (26), Table 6) |
| Graph replay: 4,480 synthetic graphs, 35,840 paired streams; both effects in 98.54% (all entrants) and 54.12% (sensitised group) | Section 10, Tables 4-5 | [code/graphcheck/runs-1.csv](code/graphcheck/runs-1.csv) and [code/graphcheck/runs-2.csv](code/graphcheck/runs-2.csv), summaries recomputed by [code/graphcheck/summarise.py](code/graphcheck/summarise.py); sign counts asserted in [code/check_claims.py](code/check_claims.py); graphs rebuilt from the public archive by [code/graphcheck/extract.py](code/graphcheck/extract.py), digest [code/graphcheck/graphs.sha256](code/graphcheck/graphs.sha256) |
| Single crossing for general u < 1; anything about real programmes | Section 13 | NOT established; open |

Headline numbers are asserted against the recomputed tables in [code/check_claims.py](code/check_claims.py).

## Replay
From `code/`, run `python3 -B run_all.py` (Python 3.10 or later, standard library only; about two minutes). It works in a disposable copy, recomputes every certified quantity and summary table, compares text and integer cells exactly and floating-point cells to relative 1e-9, and ends with `PASS`. Options `--ext` (NumPy, SciPy) and `--cross-checks` (mpmath, a C++ compiler) add the extension spot checks and independent cross-checks; `--full` rebuilds the simulations (hours). See [code/README.md](code/README.md), [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) and [ENVIRONMENT.txt](ENVIRONMENT.txt).

## Related work
The model, the mechanisms and the conjecture are those of Akbarpour, Combe, He, Hiller, Shimer and Tercieux (2025); the Chain mechanism and the heuristic hard-patient wait are those of Ashlagi, Burq, Jaillet and Manshadi (2019). The exact representation uses a classical q-series law (Borodin and Corwin 2015; Charalambides 2024). The convex-order argument extends classical results on first-in-first-out service (Vasicek 1977; Shanthikumar and Sumita 1987; Li 1996). The graph replay uses the University of Glasgow synthetic kidney-exchange instances of Delorme, Garcia, Gondzio, Kalcsics, Manlove, Pettersson and Trimble (2021), CC BY 4.0. No priority claim is made.

## Scope and limits
All results concern stylised models (independent compatibilities, Poisson arrivals, instantaneous matching, permanent bridge positions) and synthetic graphs with artificial arrival orders; none estimates an effect on real patients, and nothing describes an actual programme or estimates transplants, survival or lives. The deadline classification and the one-bridge result require certain easy matches (u = 1) and the same longest-waiting priority in both mechanisms; single crossing for general u < 1 is open (numerical search only). Unrefereed candidate.

## Assurance
Internal AI-assisted checking only: a five-role AI-assisted review of the source draft with a verification re-review, two rounds of AI proof audit by a second system, recomputation by the lead, and a clean replay of every default check plus the extension and cross-checks at release. These are AI-assisted checks, not peer review, and the proofs are not formalised. See [REVIEW.md](REVIEW.md) and [RESEARCH_GATES.json](RESEARCH_GATES.json).

## Licences
Text, figures, recorded outputs and documentation: CC0-1.0. Code: MIT. Files derived from the Glasgow synthetic instances (code/graphcheck/instances.csv, runs-1.csv, runs-2.csv, inventory.csv, means.csv, signs.csv): CC BY 4.0, adapted from Delorme et al. (2021), https://doi.org/10.5525/gla.researchdata.1213; the projected graphs are not redistributed and are rebuilt from the public archive (code/graphcheck/extract.py; digest in code/graphcheck/graphs.sha256). Fonts embedded in the PDFs keep their own licences (licences/). See [LICENSE.md](LICENSE.md) and [licences/](licences/). Digests: [SHA256SUMS](SHA256SUMS).
