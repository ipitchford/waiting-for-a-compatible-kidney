# Waiting times by mechanism and priority within type

## Question and model

Can a policy with a longer mean wait nevertheless have fewer hard patients still waiting at a specified late time? We compare Chain with oldest-compatible priority to Unpaired with uniform ties. We also implement both matched-priority controls. The simulation grid was chosen before these runs. The main comparison used hard share 0.5 and scaled time 8. This was an internal design choice, without external registration.

We use the theoretical independent-edge model in Akbarpour et al., *Unpaired Kidney Exchange*, §2.1, Definitions 2.2–2.3 and footnote 12, https://doi.org/10.1093/restud/rdae081 (author copy https://web.stanford.edu/~mohamwad/unpaired.pdf). Their Chain definition uses uniform ties. Oldest-compatible Chain is a variant, so the cross-rule comparison changes two policy dimensions at once. Both variants prioritise compatible H patients over E. No clinical or registry data enter these tests.

The model has rate-one Poisson arrivals, hard share 0.5 or 0.8, hard compatibility p = 0.01 or 0.001, and easy compatibility 0.5. Denote 1/p by B. Patients stay until matched. All matches at an arrival are instantaneous. The program observes pre-arrival H and E counts, and elapsed continuous time from arrival to departure for each enrolled hard patient, including zero waits.

## Generating paths

Chain has one bridge. Only a hit on the arriving patient starts a chain. Fresh donors continue among old patients until one fails. Unpaired starts without extra donors. Pre-arrival waiting donor and patient counts are equal because every arrival adds one of each and each match removes one of each. The arriving patient tries every old donor. Independently, the arriving donor tries every old patient under the priority rule. Neither can match within their own pair.

An ordered scan through m hard patients from oldest to newest gives a zero-based geometric first-success index J, with probability p(1−p)^j at j. A value of J at least m means no hard hit. The oldest-compatible process takes this index on success. For uniform ties, exchangeability makes the selected index uniform on 0 through m−1 conditional on success. A separate random stream supplies that index. The same hard-hit event and easy-hit event can therefore drive both paths, even though the identities may differ. Easy identities are unnecessary for the hard wait distribution. An easy hit has probability 1−2^(−e) for e waiting easy patients. All these choices use fresh edges only. The coupling preserves marginal laws and does not assert that the policies see the same labelled graph. Effects of patient history or correlated biological compatibility are outside this model.

The code checks at every arrival that both hard lists have the same size and reconciles counts against arrivals and matches. This is a coupling invariant, not an independent estimate of count equality. Separately, check_ranks.py sums over all edge configurations for pools up to 10 and verifies the exact geometric and conditionally uniform marginals at all three probabilities.

## Sampling and error

Each setting uses 24 independent runs. Within a run, the four policies share arrivals and type labels. The two mechanisms have independent compatibility streams and each mechanism uses a separate random stream for uniform selection. The five streams use the listed seed and offsets 1 through 4. Each run begins with empty waiting lists, discards 200B arrivals and enrols all hard arrivals during the next 3,000,000 arrival events. The simulation continues with fresh arrivals until all four copies of every enrolled patient exit. The common cohort contains 187,194,864 hard arrivals across 288,000,000 observed pair arrivals over the four settings. Every enrolled copy was resolved.

The survival estimand S(t) is the fraction of all enrolled H patients with pW strictly above t. Means and survival estimates pool enrolled individuals across runs. The count means average equal-length arrival windows. Summary standard errors are delete-one-run jackknife estimates. Difference estimates delete all four paths from the same run together. The raw file lists each run, so within-run correlations are retained. Finite-sample initialisation effects are outside the simulation error calculation. Half-window H contrasts had a maximum absolute estimate/SE of 2.48 across eight distinct processes (Chain, hard share 0.8, p=0.01). The largest absolute scaled Little residual divided by its SE was 1.90. Neither check proves equilibrium.

## Reproduction

Use a C++17 compiler and Python 3.10 or newer in this directory. The reference environment used GCC 14.2.0, Python 3.12.16, and four threads. Omitting the OpenMP flag gives a serial build. Distinct floating-point libraries can produce small changes. Optional positional arguments to the simulator set the replication count and even observation count per run.

```sh
python3 check_ranks.py
g++ -O3 -fopenmp -std=c++17 policies.cpp -o policies
OMP_NUM_THREADS=4 ./policies > raw.csv
python3 summarise.py
```

The source of each limiting comparison is the mathematical report. These expressions in summarise.py enter the output tables only after simulation. The summary.csv file gives marginal estimates with standard errors. The differences.csv file gives first policy minus second policy with paired errors. The zero row is the probability of immediate matching. The quantity p_mean_W is the scaled mean over the H cohort and Little_residual subtracts p times mean H count divided by hard share. The half_diff_H field is the first-half count mean less the second-half count mean. S1 through S12 denote the six survival thresholds.

At hard share 0.5 and p = 0.001, per 100,000 hard arrivals about 67 remain after scaled time 8 under Chain with oldest-compatible selection, versus 92 under Unpaired with uniform selection. Under the same oldest-compatible rule, Unpaired has only about 34 remaining. This distinction matters when attributing the comparison to a mechanism or a priority rule.
