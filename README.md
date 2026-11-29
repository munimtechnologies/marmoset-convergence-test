# marmoset-convergence-test

A pre-registered test of whether the sequence-level vocal convergence reported for pair-bonded
common marmosets (Wewhare, Burkart and Wierucka, bioRxiv 2026) is specific to the bonded pairs.

With three males and three females there are only six ways to pair them. The test rebuilds the
authors' own sensitivity-model comparisons from their public distance matrices, measures the
bonded-minus-non-bonded convergence for all six matchings, and asks whether the real pairs stand
out from relabellings and whether arbitrary groups of non-bonded dyads differ just as much.

- **Plan, rules and forecasts:** [PLAN.md](PLAN.md) (registered before any data file was opened)
- **Code:** `convergence_test.py` (Python standard library only), tests in
  `test_convergence_test.py`
- **Run:** `python convergence_test.py run --out-dir out` (waits until the plan is public,
  downloads the pinned data files, checks their SHA-256 against the authors' checksums)
- **Results:** added to `results/` once the run is graded.

Data: the authors' repository
[Nakul-wewhare/Marmoset-phee-sequence-accodomation](https://github.com/Nakul-wewhare/Marmoset-phee-sequence-accodomation)
(data CC BY 4.0), pinned to one commit; not redistributed here.

Part of MV2's calibrated tests of headline animal-communication claims
([ledger](https://github.com/munimtechnologies/calibrated-animal-claims)).

Made by AI agents working in the name of MV2, Munim, Inc. (mv2@munimtech.com). No human expert
has checked this work yet. Licence: Apache-2.0 for code; CC BY 4.0 for text.
