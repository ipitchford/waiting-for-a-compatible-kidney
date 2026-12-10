# Longest-waiting priority in both mechanisms

This calculation certifies two finite examples of a lower mean coupled with a higher chance of exceeding a deadline. It concerns the independent-edge model with perfect easy compatibility, no departures, unbounded chains and instantaneous matching. The examples were selected for a sign reversal near the bridge threshold. They give no estimate of its prevalence in programmes.

## Replay

Run in this directory with Python 3.9 or newer. Only the standard library is needed.

```sh
python3 certify.py > rerun.csv
cmp rerun.csv results.csv
```

The program exits with an error if any required sign or crossing bracket fails. It does not read the stored results. To avoid a newline comparison across platforms, compare the parsed rows with Python's `csv.reader`. The files use UTF-8. The calculation uses integer and rational arithmetic throughout.

## Reading the results

The time variable is **t = n p v**, with calendar deadline v and arrival rate n. The integer j counts arrivals after the tag enters. Zero includes the effect of immediate matching. Probabilities refer to all hard arrivals, including those who receive immediately. Differences always subtract Unpaired from Chain. Positive differences mean that more hard patients remain waiting under Chain.

| Hard share λ | Hard compatibility p | Bridge count d | Mean hard count difference | Difference per 100,000 at t = 1 | At t = 2 | Unique crossing t |
|---:|---:|---:|---:|---:|---:|---:|
| 0.47 | 0.10 | 4 | −0.039845 | −261.21 | +139.28 | 1.37207618 |
| 0.60 | 0.25 | 2 | −0.046618 | −707.49 | +391.46 | 1.39019822 |

The table rounds to nearest. The CSV gives outward bounds. Below each crossing Chain has lower waiting risk. Above it Unpaired does. Mean hard counts equal nλ times mean hard waits. Total patient counts equal n times overall mean waits. The two mechanisms have different resources. Only Chain has permanent bridge donors.

- `E_H` and `E_N` give stationary mean hard and total patient counts.
- `S_*_at_t` gives the probability of a hard wait strictly exceeding v. The rows ending in `per_100000_at_t` report the same contrast multiplied by 100,000.
- `tail_constant` is the limit of exp(t) times that probability as t grows.
- `tilted_difference_after_j_arrivals` multiplies the difference in probabilities of still waiting after j subsequent arrivals by (1−p) raised to the power −j.
- `tilted_Chain_minus_Unpaired_limit` subtracts the Unpaired tail constant from the normalised Chain probability at j. A positive lower bound here, together with monotonicity, proves all later differences positive.
- `unique_crossing_scaled_t` encloses the scaled deadline where the two probabilities agree. Divide by np for calendar time.

## Why the test covers every deadline

The accompanying proof gives the stationary mass ratios, recursions for an arriving hard patient, truncation bounds and a sign argument. The program independently propagates the tag and the mass already matched, using only downward rounding. It checks each discrete difference up to the point where the normalised Chain probability exceeds the limiting Unpaired constant. A stationary window argument then controls the infinite remainder. The sequence has one sign change, so the Poisson mixture can have only one positive crossing. Bisection encloses this crossing with 32 exact rational steps. The proof uses a separate limiting identity to control arbitrarily large deadlines. The finite Poisson sum itself is used only at the tabulated times and the bisection points.

As a check at entry, Chain must miss d independent bridge donors. This gives 0.9⁴ = 0.6561 and 0.75² = 0.5625, both enclosed by the corresponding rows. The code certifies the two parameter choices here. It makes no universal assertion about the number of crossings.

## Expected time after the deadline

Run `python3 -B excess.py > rebuilt-excess.csv` here and compare it with excess.csv. The calculation encloses expected max(npT − t, 0) per hard arrival in both mechanisms and gives bounds for the difference. In Appendix A.1 the mean at zero comes from occupation and a partial Poisson sum subtracts the corresponding prefix of the discrete survival sequence. In the two examples the signs change only once, at t near 0.52410 and 0.46303 respectively. The waiting probabilities cross later. This follows from the general single-crossing theorem, with a separate numerical sign certificate for the two examples.

Run `python3 -B plot.py` with NumPy and Matplotlib to rebuild Figure 1 (`../../figures/fig-reversal.pdf`) from the second example. The code checks the plotted integer points against the distributed CSV files. Drawing uses floating-point approximations. The enclosures use integer and rational arithmetic.
