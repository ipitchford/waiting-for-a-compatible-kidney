# Arrival-epoch validation

This is a direct simulation of the one-bridge Chain policy in Akbarpour et al., *Unpaired Kidney Exchange*, §2.1 and Definition 2.2, https://doi.org/10.1093/restud/rdae081 (author copy https://web.stanford.edu/~mohamwad/unpaired.pdf). It checks the theoretical two-type model. No registry records enter this experiment.

## Reproduction

Run from this directory with a C++17 compiler and Python 3.10 or newer. The reference run used GCC 14.2.0, Python 3.12.16 and five threads. OpenMP can be omitted for a serial build. Output order and seeds are independent of scheduling. Floating-point library differences can affect bit-for-bit replication.

```sh
python3 tiny_check.py
g++ -std=c++17 -O3 -fopenmp arrival.cpp -o arrival
OMP_NUM_THREADS=5 ./arrival > raw.csv
python3 summarise.py
```

The final command writes summary.csv from raw.csv. The four optional integer arguments to the executable are the replication count, arrivals times p_H, minimum observation count and burn-in times p_H. Defaults are 32, 8000, 500000 and 200. Use even observation counts. Each run uses a distinct seed shown in raw.csv. The assertions check conservation at each event and complete follow-up.

## Event model

Total arrivals follow a rate-one Poisson process. Each arrival has probability 1/2 of being hard (H), otherwise it is easy (E). Compatibility events are independent across distinct directed donor–patient pairs, with probabilities depending on patient type, p_H = 1/B and p_E = 1/10. Members of a pair cannot match one another. Waiting is unlimited. All chain steps occur instantly.

The only edge of the current bridge that can start a chain goes to the new patient. If it fails, that patient waits. If it succeeds, this patient has zero wait. Every new donor in the chain has unexposed edges to the residual pool. The chance of a hit among m patients of one type is 1 − (1 − p)^m. A donor tries H first, then E if H fails. Conditional on a hit, uniform tie-breaking and exchangeability give a uniform choice among all m members before observing edges. The program samples the identity of a selected H patient using an unbiased integer draw. Only the count of E patients matters because their individual waits are not recorded. When both searches fail the donor becomes the next bridge. The program never uses a predicted stationary distribution or limiting rate to generate matches.

As a separate check, tiny_check.py enumerates all relevant directed graphs after an arrival to pools of 0 through 3 waiting patients. It integrates over every tie and compares the exact distribution of labelled survivors against the fresh-donor procedure. Both rational parameter pairs and all 30 assignments of types pass (60 exact comparisons). This checks the distributional reduction, not the random-number generator.

## Sampling and uncertainty

Each independent run starts empty and discards max(20000,200B) arrivals. The next max(500000,8000B) pre-arrival states form the count sample. A separate time-weighted H count uses the exponential gaps ending at these arrivals. The half-window contrast is the first-half mean minus the second-half mean. These checks can detect some transients but do not prove an absence of bias from initialisation.

The H cohort contains every hard patient arriving inside this window, including immediate matches. After enrolment closes, arrivals continue normally until every enrolled patient has received a match. The tail estimates pool counts across runs and use strict thresholds W > B and W > 3B in continuous time. No wait is censored. The reported scaled mean wait averages run-specific cohort means. The scaled Little residual is p_H times (mean H wait − 2 mean H count).

For the population variance, use the grand second moment minus the mean cross-product of count means from distinct runs. Equivalently add the sample variance of run means divided by the number of runs to the naive pooled variance. This avoids subtracting a biased estimate of the squared mean under dependence within each trajectory. Standard errors use a delete-one-run jackknife on each full statistic, including the variance and pooled tails. They quantify Monte Carlo uncertainty under the assumed model only. Each raw row records one independent run. No finite-parameter estimate should be treated as an exact limit.

The full run observed 681,600,000 pre-arrival states and followed 340,807,361 hard arrivals. All resolved. At the four parameter settings, the absolute differences between time and arrival count means, half-window count means and scaled direct versus Little-law mean waits were below 1.4 respective standard errors.
