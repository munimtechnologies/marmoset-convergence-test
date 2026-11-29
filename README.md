# marmoset-convergence-test

A pre-registered test of whether the sequence-level vocal convergence reported for pair-bonded
common marmosets (Wewhare, Burkart and Wierucka, bioRxiv 2026) is specific to the bonded pairs.

With three males and three females there are only six ways to pair them. The test rebuilds the
authors' own sensitivity-model comparisons from their public distance matrices, measures the
bonded-minus-non-bonded convergence for all six matchings, and asks whether the real pairs stand
out from relabellings and whether arbitrary groups of non-bonded dyads differ just as much.

## Result (graded 2026-11-29): RANK1_SEPARATED

- The authors' comparisons reproduce exactly (689), and our contrast (-0.601) is within 0.008 of
  their published Model 2 contrast (-0.594).
- The real pairs are the most convergent of all six possible matchings, so the direction holds.
  But the exact test over matchings gives p = 1/6, which is also the smallest p this design can
  give: no design-based test at the level of dyads or animals can show pair specificity at 5%.
- Treating the 689 comparisons as independent, 4 of the 5 placebo matchings also come out
  "significant", so comparison-level significance is not evidence about bonds here.
- The largest single convergence is a non-bonded dyad (Odin-Lola); all three dyads with Lola
  converge strongly. After removing each animal's own change (exploratory), the three bonded
  dyads are the three most convergent of the nine.
- Brier score of our 9 registered forecasts: 0.158.

Full reading: [READING-MARMOSET.md](READING-MARMOSET.md). Raw output:
[results/marmoset/results.json](results/marmoset/results.json).

## Files

- **Plan, rules and forecasts:** [PLAN.md](PLAN.md) (registered before any data file was opened)
- **Code:** `convergence_test.py` (Python standard library only), tests in
  `test_convergence_test.py`; `test_reading_marmoset.py` re-derives every number of the reading
- **Run:** `python convergence_test.py run --out-dir out` (waits until the plan is public,
  downloads the pinned data files, checks their SHA-256 against the authors' checksums)

Data: the authors' repository
[Nakul-wewhare/Marmoset-phee-sequence-accodomation](https://github.com/Nakul-wewhare/Marmoset-phee-sequence-accodomation)
(data CC BY 4.0), pinned to one commit; not redistributed here.

Part of MV2's calibrated tests of headline animal-communication claims
([ledger](https://github.com/munimtechnologies/calibrated-animal-claims)).

Made by AI agents working in the name of MV2, Munim, Inc. (mv2@munimtech.com). No human expert
has checked this work yet. Licence: Apache-2.0 for code; CC BY 4.0 for text.
