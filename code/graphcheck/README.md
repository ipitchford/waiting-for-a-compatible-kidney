# Dynamic replay on the Glasgow test graphs

**Question.** When a fixed graph replaces exchangeable ranks, how often does the rule with a higher observed mean among matches have a lower burden of waiting beyond the threshold? Section 10 of the manuscript gives the design and results. The mathematical inequality need not hold on any particular graph.

## What was measured

One triplet uses a single file, an ordering of all retained recipients, one linked donor per recipient and shared random decision ranks. Rules are longest waiting (mode 0), uniform choice (1) and most recent (2) within group. Every group referred to as hard in filenames means the synthetic priority flag. It is an experimental convention. No transplant, follow-up time or patient event is observed. Durations measure arrival steps.

The design was written after schema inspection and before looking at these replay outcomes. Its SHA-256 is 1b44a811498bac3113e123638baacf54f75c46b7b87a828f4eaf8fc894ca5b79. It has no external timestamp. After implementation we made uniform waiting-donor selection explicit in the anonymous control too. This consumes different random words in that control and has no effect on primary cases. The file-level calculation in file_check.py was added after seeing the primary outcomes.

## Reproduce

Run from this directory. Python 3.10+ with the standard library suffices for the summaries, which read the shipped records `runs-1.csv` and `runs-2.csv` (see below):

~~~sh
python3 -B summarise.py
python3 -B file_check.py
~~~

The projected graphs that drive the simulation are not redistributed in this release. They are an exact, deterministic projection of the public Glasgow archive and can be rebuilt as follows.

1. Download the instances ZIP linked at https://doi.org/10.5525/gla.researchdata.1213 (https://researchdata.gla.ac.uk/1213/). `extract.py` refuses any file whose SHA-256 is not 1dfcd9280c37ce830686220cd4200484a79c66ae402cbaa99a6cc385592773e0.
2. Project it: `python3 -B extract.py /path/to/instances.zip derived`. This writes `derived/instances.csv` and `derived/graphs.gz`.
3. Check the result: `cmp derived/instances.csv instances.csv`, and compare the SHA-256 of the decompressed `derived/graphs.gz` with the first digest in `graphs.sha256` (for example `python3 -c "import gzip,hashlib; print(hashlib.sha256(gzip.open('derived/graphs.gz').read()).hexdigest())"`). The digest of the gz bytes themselves is also recorded; it can differ under another zlib version even when the content is identical.
4. Run the simulation. It needs GCC or a compatible compiler with C++17, 128-bit integer support and OpenMP, plus zlib headers:

~~~sh
g++ -std=c++17 -O3 -fopenmp stream.cpp -lz -o streams
OMP_NUM_THREADS=4 ./streams derived/graphs.gz > rebuilt.csv
python3 -B -c "import runs_io; assert open('rebuilt.csv','rb').read()==runs_io.joined_bytes(); print('identical')"
~~~

`../run_all.py --full` performs steps 3 and 4 automatically when `derived/graphs.gz` is present, and says plainly that it skipped the rebuild when it is absent. The release runner works in a temporary copy.

## What each file contains

* **instances.csv** records every source member in lexicographic order with its hash, counts and exclusions. An omitted matches field means no recorded edge. The analysis does not infer why it is missing. Zero indegree refers to the union of all retained paired donors before projecting to a single donor. No recipient lacks a cPRA value, and no recipient lacks a paired donor. The 1,015,560 records are synthetic records across cases. They are not presumed distinct individuals. The seven families reuse size patterns.
* **graphs.sha256** records the SHA-256 of the projected graph file `derived/graphs.gz` written by `extract.py` (decompressed content and gz bytes). That file is not shipped. It concatenates 4,480 binary graphs. A little-endian unsigned 16-bit count N precedes N recipient records in ascending numeric source ID. Each has one byte counting the thresholds reached among 0.90, 0.95 and 0.99, then one byte giving the number of linked donors, then one little-endian bit mask per donor in numeric ID order. Each mask uses ceiling(N/8) bytes. Bit i indicates an arc from this donor to recipient i, indexed from zero. We omit sources without a recipient, scores, labels, blood types and other attributes.
* **stream.cpp** seeds separate MT19937-64 streams for the arrival permutation, donor choice, common decision ranks and control edges. The base seed is 202612101700000 + 1024 × id + 16 × rep. The four offsets are zero through three. The shuffle and donor picks use integer rejection. A decision among k options maps a common unsigned 64-bit word r to floor(kr / 2^64) using a 128-bit product. This has less than 2^−64 error per option from a perfectly uniform draw. The control uses two group hit rates calculated on each selected directed graph excluding the diagonal, total successes divided by total possible directed tests for each target group. Conditional on type these replace the actual graph by fresh tests shared by waiting rank.
* **runs-1.csv, runs-2.csv** contain 161,280 arm records, split so that each file stays small: `runs-1.csv` holds graph files 0–2239 and `runs-2.csv` files 2240–4479, and each starts with the same header. Joined in order with the second header dropped, they are byte for byte the output of `./streams`; `runs_io.py` reads them this way. Variant 0 uses eight permutations, priority cPRA ≥0.95. Variants 1 and 2 switch the cut to 0.90 or 0.99. Variant 3 restricts the graph to recipients with exactly one linked donor without filling the gaps with new arrivals. Variant 4 is the rank control. Each sensitivity uses the baseline stream for replicate zero only. The equal cohort follows the first N − floor(N/2) entries for floor(N/2) subsequent arrivals each. The other two cohorts are all entrants and those with priority at the common stop. Within each cohort n counts entrants, m counts matches in the window, sm and su sum observed durations for matched and remaining patients. e4 sums max(4w − N, 0), sq sums squared durations and late counts 4w > N. Use full projected stream size N = all_n for every normalisation, including subgroups.
* **inventory.csv, means.csv, signs.csv** come from summarise.py. The seven metrics are m/n, sm/(Nm), (sm+su)/(Nn), su/(Nn), e4/(4Nn), sq/(N²n), and late/n. An empty group or zero matches supplies no relevant average. The files retain the denominators. Stream weights give each case and each order within case equal weight. Entrant weights pool the normalised sums then divide by the relevant entrant or matched denominator. Signs compare longest minus the named comparator by exact integer arithmetic. For the primary pattern use mean+_excess-. A zero sign denotes equality. The same-count and no-fewer summaries also require both strict signs. See the header for all nine sign combinations.
* **file_check.py** compares the averages of eight arm outcomes within each file using rational arithmetic. Joint signs occur in 4,478 files overall, 3,832 for the priority cohort and 4,235 with equal follow-up. All eight comparisons individually satisfy the signs in 4,120, 210 and 1,873 files respectively. Neither the file counts nor the order counts supply independent sample sizes for a population confidence interval.

The simulation verifies waiting donors equal waiting patients after each entry, and recomputes total durations and squared durations by accumulating queue size and age increments. The common-stop control checks equal counts and ordered waiting lists at every step. It also verifies the ordering of terminal unmatched time, matched time, excess and squared waits. Equal follow-up is a separate sensitivity with no such guarantee. In the main fixed-graph comparisons a benefit on one outcome can coincide with harm on another.

## Data credit

Delorme, M., Garcia, S., Gondzio, J., Kalcsics, J., Manlove, D., Pettersson, W., & Trimble, J. (2021). *Improved instance generation for kidney exchange programmes* [Data collection]. University of Glasgow. https://doi.org/10.5525/gla.researchdata.1213

The Glasgow files are licensed under Creative Commons Attribution 4.0 International, https://creativecommons.org/licenses/by/4.0/. The adapted graph inputs (`derived/graphs.gz`) are no longer redistributed; `extract.py` rebuilds them from the archive. The shipped derived files (`instances.csv` and the replay records and summaries) are distributed under the same licence. We reindexed records, removed fields and altruists, grouped probabilities, encoded edges and generated synthetic arrival orders. The original authors have not been asked to endorse this work. The archive and attribution should accompany any reuse of these adaptations in the form of the source link, licence and description of changes.
