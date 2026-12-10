# Audit two matching policies on the same entrants

Run from this directory with Python 3.10 or later. The supplied eight entrants are invented to demonstrate how a comparison can reverse. All calculations run offline using the standard library.

~~~sh
python3 -B audit.py roster.csv outcomes.csv --stop 12 --deadline 5
python3 -B audit.py roster.csv outcomes.csv --horizon 10 --deadline 5 --json
python3 -B test_audit.py
~~~

**Example.** At the common stop A matches 4/8 entrants and B matches 6/8. Among matched entrants the mean time rises from 1.25 to 3.50. Across all entrants the mean time accrued falls from 5.50 to 4.625. The proportion accruing more than five units stays at 1/2 but the mean excess falls from 2.375 to 1.25. The overall reduction hides an increase in group E. A common ten-unit follow-up instead gives means of 5.125 and 4.75. Each comparison answers a different question.

## Input contract

* Use UTF-8 CSV with the exact headers in the two examples. Fix the roster independently before replaying either rule. Supply one row per entrant with a synthetic id, baseline group and absolute entry time. Tokens start with a letter or digit and use up to 64 ASCII letters, digits, underscores, dots or hyphens. Use one common group for an unstratified analysis.
* Supply one outcome per entrant per arm A and B. The event is matched, withdrawn or open. Time is the absolute first terminal event time or, for open, the last time known still waiting. Use the same definition of a match in both arms. A withdrawal is a competing exit. Never infer withdrawal from missing follow-up. Neither a change of centre nor a missing record establishes an exit.
* Record times in the same unit from one origin as non-negative decimals with up to 18 integer and nine fractional digits. No date parsing, imputation or rounding occurs. Choose either a common absolute stop or a positive horizon measured from each entrant's arrival. The deadline is elapsed time from entry. Events exactly at the cutoff count. Later events count as unresolved there and are flagged. An open record must cover the cutoff. An immediate match contributes zero. Entries exactly at the stop remain in the denominator and are flagged as zero windows.
* Missing rows, extra ids, duplicates, unsupported events, missing fields, impossible timing and incomplete observation cause an error before reporting. The tool cannot detect someone missing from the source roster itself. Reconcile roster size and groups against the source. Do not pass personal identifiers. Aggregate outputs can disclose small groups.

## Reading the audit

Accrued time ends at match, withdrawal or the cutoff, whichever applies first. An earlier withdrawal can reduce the mean without benefiting anyone. Always inspect the three outcome counts together. A matched-only mean conditions on different people when the policies match different subsets.

Let f be the matched fraction, m the mean among matches, T the mean accrued across all entrants and U the sum of time accrued by withdrawn and unresolved entrants divided by **all** entrants. Then T = f m + U. With Δ denoting B minus A, the exact identity is

$$ f_B\Delta m=\Delta T-\Delta U-m_A\Delta f. $$

In the common-stop example this gives 27/16 = −7/8 − (−23/8) − 5/16. It is an accounting identity. It does not identify the effect on people who would match under both policies. If either arm has no matches the conditional comparison is undefined. The change in matched time per entrant still equals ΔT − ΔU.

The deadline statistics use each accrued time W. They report the fraction with W strictly greater than d and the mean of max(W − d, 0) over **all** entrants, including withdrawals. Short windows limit what can be observed. JSON also gives the above-deadline fraction among entrants with administrative windows strictly longer than d, or null if none. These measures do not estimate uncensored time to transplant.

The text table rounds to six significant figures. JSON preserves exact rational times, fractions and changes as strings, integer event counts as numbers and undefined quantities as null. It includes conditional times by outcome, the paired outcome transition table, group summaries and each single-group omission. Omission recomputes the summary on the recorded outcomes. It does not rerun the exchange without that group. For uncertainty across simulated replays use independent replicate pairs, since participants in one exchange interact. This tool gives descriptive comparisons only.
