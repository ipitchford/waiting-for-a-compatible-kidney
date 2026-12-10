# How many bridge positions?

This offline calculator compares a greedy chain with **d permanent bridge positions** against Unpaired with no external donor. It reports the first integer d at which Chain improves each of three outcomes for a stationary hard arrival. All arrivals count, including patients matched immediately.

- **Entry** asks whether the patient must wait at all.
- **Mean** measures the average hard wait.
- **Every deadline** requires a strictly smaller chance of still waiting at every finite deadline, including entry.

Both mechanisms always choose the longest-waiting compatible recipient among hard patients first. The model assumes independent edges, perfect easy compatibility (u = 1), no departures and instantaneous unbounded chains. The input p is the model probability that a donor is compatible with another pair's hard recipient. The input λ is the hard share of arriving pairs. The comparison assigns no cost to bridge positions and estimates no programme or clinical outcome. Different tie rules or u below one require a different analysis.

## Run

Use Python 3.9 or newer in this directory. No packages or network access are required.

```sh
python3 bridge.py 0.8 0.01
python3 bridge.py 4/5 1/100 --csv
python3 bridge.py --grid > replay.csv
cmp replay.csv examples.csv
python3 -B -m unittest -v
```

The first two arguments are λ and p, in that order. Enter exact decimals or integer fractions of up to 54 characters, with 0 < λ < 1 and 0.0001 ≤ p < 1. Scientific notation is unsupported. The grid contains 24 illustrative parameter pairs. These deliberately span several behaviours. Their frequencies have no empirical interpretation.

| λ | p | First entry advantage | First mean advantage | First advantage at every deadline | Count with a crossing |
|---:|---:|---:|---:|---:|---:|
| 0.47 | 0.10 | 4 | 4 | 5 | 4 |
| 0.50 | 0.10 | 4 | 5 | 5 | 4 |
| 0.50 | 0.01 | 41 | 41 | 41 | None |
| 0.80 | 0.01 | 59 | 59 | 60 | 59 |

At λ = 0.8 and p = 0.01, 59 bridge positions reduce the mean hard count by about 0.137. With 59 positions a hard arrival has lower risk at short deadlines and higher risk at long deadlines. The 60th position removes the reversal. At λ = 0.5 and p = 0.10, four positions improve the chance of immediate service but the average hard wait remains higher. Five positions improve both the mean and the entire survival curve.

The crossing column gives a **bridge count**, not a time. Crossing times for two examples are certified in the separate deadline calculation. The arrival rate n cancels from the threshold comparisons. Mean hard count equals nλ times mean hard wait.

## How the certificate works

Write q = 1 − p and let w be the probability that a hard arrival must wait in Unpaired. Let B be the limit of exp(t) times its waiting probability at scaled deadline t. Define τ = B / (1 + λB/q). The paper proves the following classification under common longest-waiting priority.

| Test | Waiting probabilities for hard arrivals |
|---|---|
| qᵈ ≥ w | Chain has higher risk at every positive deadline. Entry can tie. |
| τ < qᵈ < w | Chain starts lower, crosses once, then stays higher. |
| qᵈ ≤ τ | Chain has lower risk at every finite deadline. |

The strict bounds qw < τ < w imply that at most one integer d has a crossing. From the first d with qᵈ < w, at most one more bridge suffices for every deadline. This also bounds the first strict mean advantage, by integration. Only the first entry advantage needs a separate mean comparison.

Unpaired gives the empty state weight one, the single easy state weight 1 − λ and the state with h hard patients and no easy patients weight v(h). With v(0) = 1 the weights obey

```text
v(1) = λ [1 + (1 − λ) q] / [p (1 − λ q)]
v(j) / v(j−1) = λ q^(2j−2) / [(1 − q^j) (1 − λ q^j)]  for j ≥ 2.
```

After level j ≥ 2, if an upper bound ρ on the current ratio is below one, all further ratios are at most ρ. Omitted mass is bounded above by R = v(j)ρ/(1 − ρ). The omitted hard moment is bounded by R[j + 1/(1 − ρ)]. The program divides lower moments by upper mass and upper moments by lower mass. It similarly encloses the single easy probability e, then uses w = (1 − pe)/(1 + λ) and B = 1 − p(λw + e) by stationary flow balance.

For Chain the program sums a^k/(1 − q^k) from k = 1 through 200, with a = λqᵈ at the first entry advantage. Here a < λ/(1 + λ) < 1/2. The omitted sum is at most a^201 / [p(1 − a)]. The resulting count difference subtracts Unpaired from Chain.

All interval products and ratios use exact integer arithmetic with outward rounding on a grid of step 2^−224 or exact fractions. The stationary truncation stops when its omitted moment bound is at most 2^−155 times the partial lower mass. Both the level and bridge search loops have a cap of 12,000. An unresolved interval comparison, a reached cap or invalid input causes a nonzero exit with no certificate. There is no floating-point fallback.

## Reading the CSV

The three thresholds are `entry_d`, `mean_d` and `every_d`. A `crossing_d` of `none` means there is no positive integer bridge count at which the survival curves cross. The final included hard level is `last_h`. The remaining columns carry paired outward decimal bounds (`_lo`, `_hi`) on w, B, τ, q raised to the entry count, Unpaired mean hard count, Chain mean hard count at entry advantage and their difference. The program makes its decisions before rounding for display.

The tests check an independent calculation of both stationary distributions with exact fractions and geometric remainders. They also verify the stored grid against its reported threshold inequalities and check that invalid input and an artificially shortened cap produce no result.
