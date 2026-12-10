# Waiting for a compatible kidney: when mean waits and deadline risks disagree

Start with **manuscript.pdf**.

Version 0.1.0-candidate. DOI [10.5281/zenodo.25068400](https://doi.org/10.5281/zenodo.25068400) (all versions: [10.5281/zenodo.25068399](https://doi.org/10.5281/zenodo.25068399)).

A kidney exchange lets a patient with a willing but incompatible donor receive a kidney from another donor. Two published mechanisms are compared in a standard model with random compatibilities: a chain started by bridge donors (*Chain*), and unpaired exchange, in which a donor may give before or after the paired patient receives (*Unpaired*). Some patients are hard to match (compatible with a small fraction p of donors); others are easy to match (fraction u).

Main results:

- **A published conjecture is proved.** Akbarpour, Combe, He, Hiller, Shimer and Tercieux (Review of Economic Studies, 2025) proved that, when easy matches are certain, the ratio of mean waits (Chain over Unpaired) tends to −log(1−λ)/log(1+λ) as p → 0, where λ is the hard-to-match share, and conjectured the same when easy matches are uncertain. Theorem 4.4 proves it for every fixed easy compatibility and every fixed number of bridge positions. Theorem 4.1 also proves the limiting hard-patient wait conjectured heuristically by Ashlagi, Burq, Jaillet and Manshadi (Operations Research, 2019).
- **The mean does not settle a deadline question.** With certain easy matches and longest-waiting priority in both mechanisms, two numbers classify every deadline (Theorem 7.2). The survival curves cross at most once, and once Chain wins on mean hard wait one more bridge position wins at every deadline (Proposition 7.3). For small p that extra position is needed for an asymptotic fraction λ(2+λ)/(2(1+λ)²) of compatibility levels (Corollary 7.4). Example: with 60% hard arrivals, p = 1/4 and two bridges, Chain has the shorter mean wait but about 391 more hard patients per 100,000 still waiting at a later deadline. At realistic p the effect is small (about 10 per 100,000 at p = 0.01; Remark 7.6).
- **Imperfect easy matches.** They raise hard waiting risk under Chain and lower it under Unpaired (Theorem 7.7), and an existing single crossing persists for easy compatibility close enough to one (Proposition 7.8). A numerical search over 1,336 settings found no second crossing. The general case is open.
- **What a programme reports can reverse a comparison.** Serving the longest-waiting compatible patient minimises time beyond every deadline, but maximises the mean wait among those matched (Theorems 8.1, 8.2). A replay on 4,480 published synthetic compatibility graphs shows the two effects together in 98.5% of paired streams for all entrants, but in only 54.1% for a highly sensitised group.

**What is not claimed.** All results concern stylised models (independent compatibilities, Poisson arrivals, instantaneous matching, permanent bridge positions) and synthetic graphs with artificial arrival orders. Nothing here describes an actual programme or estimates transplants gained, survival or lives saved.

The research, proofs, computations and drafting were carried out with AI assistance. The work was internally checked but is not peer reviewed and not formalised; `REVIEW.md` records the AI-assisted checking that was done. Author: Anonymous.

## Reproduce the checks

From `code/`:

~~~sh
python3 -B run_all.py                 # standard library only; about two minutes
python3 -B run_all.py --ext           # also the u<1 search spot checks, magnitude and frequency (NumPy, SciPy)
python3 -B run_all.py --figures       # also redraw both figures (NumPy, Matplotlib)
python3 -B run_all.py --cross-checks  # independent forward check (C++) and proxy check (mpmath)
python3 -B run_all.py --full --cxx g++-16   # rebuild simulations (C++ with OpenMP; hours), and the graph replay if graphcheck/derived/graphs.gz exists
~~~

The run ends with `PASS`. See `code/README.md` for what each step checks.

To rebuild the PDF: `latexmk -pdf manuscript.tex` (it reads `figures/`).

## Files

- `manuscript.tex`, `manuscript.pdf`, `figures/`: the paper.
- `code/`: scripts, certified intervals, simulation summaries and graph-replay records. The projected Glasgow graphs are not redistributed: download the archive (https://doi.org/10.5525/gla.researchdata.1213), run `code/graphcheck/extract.py`, check the digest in `code/graphcheck/graphs.sha256`, then run `code/graphcheck/stream.cpp` (see `code/graphcheck/README.md`).
- `REVIEW.md`: the record of AI-assisted checking. It is not peer review.
- `LICENSE.md`, `licences/`: CC0 1.0 for text and figures, MIT for code, CC BY 4.0 for the adapted graph data, and font licences.
- `SHA256SUMS`: digests of every other file.
