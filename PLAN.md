# Pre-registration: is marmoset sequence convergence specific to bonded pairs?

Registered 2026-11-29 by MV2, Munim, Inc. (mv2@munimtech.com), before any data file of the study
was opened. Made with AI agents working in MV2's name; no human expert has checked it.
Licence: code Apache-2.0; text CC BY 4.0.

## The claim

Wewhare, Burkart and Wierucka, *Sequence-level vocal convergence in common marmosets*, bioRxiv
2026 ([10.64898/2026.03.20.713272](https://www.biorxiv.org/content/10.64898/2026.03.20.713272v1)),
recorded phee-call sequences from three males and three females before pairing and four months
after. They report that after pair formation partners became more similar in sequence structure
when calling to non-partners, and conclude that social bonds can drive sequence-level vocal
convergence in a non-human primate. Code and data:
[github.com/Nakul-wewhare/Marmoset-phee-sequence-accodomation](https://github.com/Nakul-wewhare/Marmoset-phee-sequence-accodomation)
(data CC BY 4.0, code MIT) and Zenodo record 24377091.

The pair-specificity evidence is their sensitivity **Model 2**
(`results/sequence_robustness/tables/model2_pair_specificity_results.csv`): the change in
non-partner sequence distance from before to after pairing, bonded dyads minus the six non-bonded
opposite-sex dyads, combined over four metrics, is **-0.594 (95% interval -0.761 to -0.420,
Pr < 0 = 1.000)**. Non-bonded dyads also converged (-0.445); bonded dyads converged more (-1.034).

## What we read before registering

The preprint abstract and press summaries, the repository README, the code of
`script_6_sequence_robustness_models.R` (how Model 2 rows are built, scaled and modelled), and the
authors' published result tables for Model 2 and the primary model. We have **not** opened
`session_order_107.csv`, any distance matrix or any other data file.

## Why this test

Bond status is a property of a dyad, and with three males and three females there are exactly
**six** ways to match them into three male-female pairs. If pairing itself did not matter (all
convergence came from shared time, colony life or dyad-specific quirks), the real matching would
be just one of six exchangeable labellings. So:

- an exact test over matchings has a **floor of p = 1/6 = 0.167**: no analysis of this design can
  show bond-specific convergence at the 5% level with dyads or animals as the units, whatever the
  data say. This is a property of the design, stated here before seeing data;
- the informative, data-dependent questions are whether the real matching is the **most
  convergent of the six**, and whether **arbitrary groupings of non-bonded dyads** differ from each
  other as much as bonded differ from non-bonded.

The authors' model has dyad random slopes and multiple-membership terms; we do not refit it (no
Stan in our container). We use summaries at the level where bond status varies, plus a
comparison-level analysis that treats each of the 689 session comparisons as independent, which
we label as such.

## Data (pinned)

Authors' repository at commit `a557156ffc628cf80223ded3501c94dfb69b7d4b` (2026-10-09):
`data/sequence/session_order_107.csv` and the four 107 x 107 sequence distance matrices
(`transition_probability_107.npy`, `bigram_107.npy`, `phee_repeat_107.npy`,
`local_alignment_107.npy`). Each file's SHA-256 is checked against the authors'
`checksums.sha256` at the same commit. Data are not redistributed in this repository.

## Procedure (convergence_test.py)

1. **Gate.** The job waits until this PLAN.md and the code on GitHub main equal its own copies.
2. **Rebuild Model 2 rows exactly as script 6 does:** non-partner sessions only; every male x
   female focal dyad; within each stage, every non-partner session of the male crossed with every
   non-partner session of the female; distance = matrix entry at the two sessions' `group_id`;
   z-scored per metric over all rows with the population SD. **Reproduction check:** 107 sessions,
   74 non-partner sessions, 689 comparisons (bonded 98 before / 171 after; non-bonded 154 / 266),
   the six focal names equal the bonded list (Tabor-Lola, Odin-Nougatti, Wuschel-Olympia).
3. **Dyad change.** For each of the 9 dyads, \(\Delta_d\) = mean z after minus mean z before, per
   metric, and combined with equal metric weight.
4. **Matching contrast.** For each of the 6 matchings M,
   \(T(M) = \overline{\Delta}_{d \in M} - \overline{\Delta}_{d \notin M}\) (dyad-balanced, combined).
   \(T_0\) = T(real matching). **Rank** = number of matchings with \(T(M) \le T_0\) (ties count
   against the real one); exact p = rank / 6.
5. **Null contrast.** The two matchings that share no dyad with the real one consist only of
   non-bonded dyads and split the six non-bonded dyads into two sets of three.
   \(C_{null}\) = difference of their mean \(\Delta\) (dyad-balanced), and its comparison-level z.
6. **Comparison-level test** (every comparison independent; cell means over metric x stage x
   group; pooled within-cell variance): z for the real contrast, for \(C_{null}\), and for each
   placebo matching (descriptive count of placebo matchings with |z| > 1.96).

## Headline (fixed; first rule that applies)

- **INCOMPLETE**: the reproduction check, a checksum, a matrix check (107 x 107, finite,
  symmetric, zero diagonal) or the session index fails, or any \(\Delta_d\) is undefined. Numbers
  are still reported, but a loader amendment is needed before any verdict.
- **NOT_PAIR_SPECIFIC**: rank > 1. At least one matching built partly or wholly from non-bonded
  dyads shows as much convergence as the real pairs.
- **RANK1_UNSEPARATED**: rank = 1, but the comparison-level |z| of \(C_{null}\) exceeds 1.96 **and**
  \(|C_{null}| \ge 0.5\,|T_0|\): two arbitrary sets of non-bonded dyads differ by at least half as
  much as bonded from non-bonded, and a comparison-level analysis would call that difference
  significant.
- **RANK1_SEPARATED**: otherwise. The real pairs are the most convergent of six and non-bonded
  dyads do not differ among themselves on that scale; still only p = 1/6 at the dyad level.

## Forecasts (registered; Brier over graded ones; a missing input leaves a forecast ungraded)

| id | forecast | p |
|---|---|---|
| F1 | counts reproduce exactly | 0.85 |
| F2 | real matching ranks first of six | 0.60 |
| F3 | \(T_0\) within 0.25 of the published -0.594 | 0.55 |
| F4 | comparison-level z of the real contrast below -1.96 | 0.90 |
| F5 | comparison-level \|z\| of \(C_{null}\) above 1.96 | 0.50 |
| F6 | \(\|C_{null}\| \ge 0.5\,\|T_0\|\) | 0.45 |
| F7 | all three bonded dyads converge more than all six non-bonded | 0.35 |
| F8 | headline RANK1_SEPARATED | 0.40 |
| F9 | headline NOT_PAIR_SPECIFIC | 0.30 |

## What would change our reading

A preprint revision or journal version that changes the design or Model 2, or an error in our
row rebuild found by the reproduction check, would lead to a dated amendment, never a silent
change. We will not contact the authors without approval from Munim, Inc.

## Limits stated in advance

Six animals, one colony. The test addresses pair specificity of the reported convergence, not
whether marmosets accommodate vocally in general (earlier work on calls is not re-tested). Our
comparison-level analysis is a stand-in, not the authors' Bayesian model.
