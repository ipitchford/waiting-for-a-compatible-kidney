# Record of AI-assisted checking

This file records how the manuscript was checked. All of the checking was AI-assisted. **It is not peer review.** No human referee has assessed the paper, and the proofs are not formalised. The file lists the objections raised and what was done about each.

## What was done

1. **Structured multi-role review of the earlier manuscript.** Two independent panels covered editor, methodology (proof rigour and reproducibility), domain (dynamic matching and kidney exchange), a cross-disciplinary perspective (transplant programme practice) and a devil's advocate. Each panel recomputed the headline numbers with its own code. No step of any proof was found to be false. The objections concerned scope (results exact only with certain easy matches), structure (the earlier release bundled a separate static audit and two notes), notation, the framing of the graph replay, missing literature and an out-of-date policy citation.
2. **Independent proof audits by a second AI system, two rounds.** Round 1 covered the exact representation, the conjecture proof (fixed easy compatibility), the late-deadline constants, the single-crossing classification and one-bridge result, the opposite-effects theorem, the rank coupling and the withdrawal formula, and asked whether single crossing extends to imperfect easy compatibility. No error was found; the auditor sketched the persistence argument now proved as Proposition 7.8. Round 2 covered the new material (Corollary 7.4, Proposition 7.8, Remark 7.6, the introduction). It confirmed both new results and found two over-broad sentences, both corrected (see below).
3. **Verification review of the revision.** A further AI review checked each first-round objection against the revised manuscript, recomputed every cell of Tables 4 and 5 from the replay records, re-read the policy text and the bibliographic records, and listed residual items, which were then fixed or are recorded below as limitations.
4. **Source checks.** The conjecture (text after Theorem 2.10 of Akbarpour et al. 2025) and the open problem (Section 4.3 of Ashlagi et al. 2019) were read in the published texts. The NHS Blood and Transplant policy POL274/12 was read at source (the earlier POL274/11.1 link no longer resolves). Bibliographic records were taken from Crossref and arXiv; one working paper that could not be retrieved automatically was removed.
5. **Clean replays.** The original verification scripts were run in a fresh copy. All certified enclosures, thresholds, crossing certificates and summary tables were reproduced. A full regeneration of the graph replay (C++, two threads) reproduced its 35,840 per-stream records byte for byte (the release ships those records in two parts and no longer redistributes the projected graphs; `code/graphcheck/README.md` gives the rebuild route); full regeneration of the two simulations reproduced all integer counts and agreed on floating-point summaries to the last one or two digits. The new runner compares floating-point cells with a declared tolerance for that reason.
6. **New numerical work.** A search for a second crossing with imperfect easy compatibility (1,191 grid settings and 145 settings tuned to the boundary between patterns) found none; it is reported as evidence, not proof. The frequency in Corollary 7.4 and the size estimate in Remark 7.6 were checked numerically, the latter independently by the second auditor.

## Objections and dispositions

### Correctness and scope

| Objection | Disposition |
|---|---|
| The deadline single-crossing results are exact only with certain easy matches; some sentences read as general. | Scope stated in the abstract, introduction and every statement. New: the "Chain worse at every deadline" case holds for every easy compatibility; Proposition 7.8 proves persistence of the other cases near certain easy matches, away from equality of the late-deadline constants; the general case is an open problem. |
| A sentence extended Corollary 7.4 to imperfect easy matches "with the same proof". | Deleted: the proof uses monotonicity in the bridge count, which is proved only with certain easy matches. |
| A sentence said both remaining patterns persist near certain easy matches. | Corrected: at equality of the late-deadline constants the "Chain better at every deadline" pattern does not persist. |
| The second-order expansion of the Chain mean is misleading when p/u is not small. | Warning added with the published-setting numbers (6.61 predicted against 4.26 exact). |
| What exactly is proved about the open comparative statics of Ashlagi et al. | The limiting versions at fixed easy compatibility are proved; finite-p statements are not claimed, and Table 3 shows a finite-p dependence on easy compatibility. |
| Several proofs were compressed. | Constants and steps expanded where needed; the second auditor checked each step. |

### Evidence and framing

| Objection | Disposition |
|---|---|
| The joint sign frequency in the replay is partly mechanical. | Marginal and joint frequencies reported for every cohort and design (Table 5). |
| The headline for all entrants hides the priority group. | Priority-group frequencies and three sensitivity designs reported (54.1%, 67.6%, 29.9%, 48.9% joint), with the independent-edge control. |
| The share over the deadline rises; match counts are not fixed in a graph. | Stated in Section 10.2. |
| The equal-follow-up cohort is the earlier-entering half and is favoured by longest-waiting priority. | Stated as a caveat. |
| No sampling interval for the replay frequencies. | Limitation stated: the files are generator instances, not a sample of programmes. |
| No Chain replay; no batched replay. | Stated as open problems. |
| Size of the effect at realistic compatibility. | Remark 7.6: at p = 0.01 the late penalty is about 10 per 100,000. |
| No real-patient inference should be implied. | Stated in the abstract, introduction and analyst section. |

### Structure and literature

| Objection | Disposition |
|---|---|
| The earlier release bundled a static batch audit, an offline viewer and two further notes. | Removed; one paper. The analyst guide is folded into Section 11. |
| Plain-language opening, notation table, conclusion. | Added. |
| First-come-first-served matching and dynamic matching literature missing. | Added with verified records. |
| Out-of-date policy citation. | Replaced by POL274/12 (effective 10 April 2026), checked at source. |
| Byte-exact comparison of floating-point outputs fails across platforms. | `code/run_all.py` compares integers exactly and floating-point values to a relative tolerance of 1e-9. |

### Recorded limitations not changed

- Some symbols are reused inside individual proofs; each is defined where used.
- The strictness arguments after Theorems 8.1 and 8.2 are brief; no headline claim depends on them.
