# Reading: is marmoset sequence convergence specific to the bonded pairs?

Graded 2026-11-29 by MV2, Munim, Inc. (mv2@munimtech.com), against the plan registered before any
data file was opened ([PLAN.md](PLAN.md)). Made with AI agents working in MV2's name; no human
expert has checked it. Licence: text CC BY 4.0, code Apache-2.0.

Raw output: [results/marmoset/results.json](results/marmoset/results.json) and
[results/marmoset/STATUS](results/marmoset/STATUS) (run 2026-11-29T18:49:20Z, Python 3.11.9,
gate passed: PLAN.md, convergence_test.py and test_convergence_test.py on GitHub equal the run's
copies). Every number below is re-derived from results.json by
[test_reading_marmoset.py](test_reading_marmoset.py).

## Headline: RANK1_SEPARATED (first rule that applies)

- **Reproduction:** all counts reproduce exactly (107 sessions, 74 non-partner sessions, 689
  comparisons; bonded 98 before / 171 after, non-bonded 154 / 266). All five pinned data files
  match the authors' SHA-256 checksums. The six focal names equal the bonded list.
- **Contrast:** our dyad-balanced bonded-minus-non-bonded change in non-partner sequence distance
  is \(T_0 = -0.6012\), within 0.008 of the authors' published Model 2 contrast (-0.594).
- **Rank:** the real matching is the most convergent of all six possible male-female matchings
  (rank 1 of 6). The exact matching test therefore gives **p = 1/6 = 0.167, which is also the
  smallest p this design can give**, whatever the data.
- **Null contrast:** the two matchings made only of non-bonded dyads differ by
  \(C_{null} = -0.2509\) (comparison-level z = -0.35), less than half of \(|T_0|\). Non-bonded
  dyads do not differ among themselves on the bonded-vs-non-bonded scale.

Reading: the published direction holds and the real pairs are the best of six, but at the level
where bond status varies (dyads and animals) the design cannot show pair specificity at the 5%
level. The authors' posterior Pr(contrast < 0) = 1.000 therefore rests on the model's assumptions
about how 689 comparisons among nine dyads of six animals depend on each other, not on the
design.

## The six matchings

| matching | shares with real | T | comparison-level z |
|---|---|---|---|
| Odin-Nougatti, Tabor-Lola, Wuschel-Olympia (real) | 3 | -0.601 | -6.99 |
| Odin-Lola, Tabor-Nougatti, Wuschel-Olympia | 1 | -0.150 | 2.92 |
| Odin-Nougatti, Tabor-Olympia, Wuschel-Lola | 1 | 0.038 | -4.38 |
| Odin-Olympia, Tabor-Lola, Wuschel-Nougatti | 1 | 0.112 | 1.75 |
| Odin-Lola, Tabor-Olympia, Wuschel-Nougatti | 0 | 0.112 | 3.52 |
| Odin-Olympia, Tabor-Nougatti, Wuschel-Lola | 0 | 0.489 | 3.84 |

The real contrast is negative on all four metrics (transition matrix -0.477, bigram -0.732,
repeat length -0.630, local alignment -0.566).

**Comparison-level analysis is not calibrated here.** Treating each of the 689 comparisons as
independent, **4 of the 5 placebo matchings** also reach |z| > 1.96 (registered as a descriptive
count). A test at that level would call most arbitrary relabellings of who is paired with whom
significant, so comparison-level significance says little about bonds in this design.

## Dyad changes (combined over four metrics; negative = converged)

| dyad | bonded | before / after comparisons | change |
|---|---|---|---|
| Odin-Lola | no | 16 / 90 | -1.638 |
| Tabor-Lola | yes | 8 / 100 | -1.595 |
| Wuschel-Lola | no | 12 / 40 | -1.224 |
| Wuschel-Olympia | yes | 18 / 8 | -1.179 |
| Odin-Nougatti | yes | 72 / 63 | -0.738 |
| Odin-Olympia | no | 24 / 18 | -0.314 |
| Tabor-Olympia | no | 12 / 20 | -0.271 |
| Wuschel-Nougatti | no | 54 / 28 | -0.176 |
| Tabor-Nougatti | no | 36 / 70 | +0.207 |

The single largest convergence of the nine is a **non-bonded** dyad, Odin-Lola, and all three
dyads that include Lola converge strongly (-1.22 to -1.64) whether or not she is the bonded
partner. So forecast F7 (all bonded dyads converge more than all non-bonded) failed.

## Exploratory (not registered): removing each animal's own change

A matching contains each animal exactly once, so the matching contrast \(T\) is unchanged by any
per-animal effect. Double-centring the 3 x 3 table of dyad changes (removing each male's and each
female's mean) shows what \(T_0\) is made of:

| | Lola | Nougatti | Olympia |
|---|---|---|---|
| Odin | -0.025 | **-0.375** | +0.401 |
| Tabor | **-0.326** | +0.226 | +0.100 |
| Wuschel | +0.351 | +0.150 | **-0.501** |

The three bonded dyads (bold) are the three most negative residuals of the nine. Lola's own
effect (her column mean minus the grand mean, -0.716) is larger than the bond contrast itself.
This is a post-hoc description, not a test; with nine cells it carries no extra significance.

## Forecasts (Brier 0.1578 over 9 graded, 0 ungraded)

| id | forecast | p | outcome |
|---|---|---|---|
| F1 | counts reproduce exactly | 0.85 | yes |
| F2 | real matching ranks first of six | 0.60 | yes |
| F3 | T0 within 0.25 of published -0.594 | 0.55 | yes |
| F4 | comparison-level z of real contrast below -1.96 | 0.90 | yes |
| F5 | comparison-level \|z\| of C_null above 1.96 | 0.50 | no |
| F6 | \|C_null\| at least half of \|T0\| | 0.45 | no |
| F7 | all bonded dyads converge more than all non-bonded | 0.35 | no |
| F8 | headline RANK1_SEPARATED | 0.40 | yes |
| F9 | headline NOT_PAIR_SPECIFIC | 0.30 | no |

We leaned towards a weaker result than we found: F8 (0.40) came true and F9 (0.30) did not.

## Limits

Six animals in one colony; the test is about pair specificity of the reported convergence, not
about marmoset vocal accommodation in general. Our comparison-level z is a stand-in, not the
authors' Bayesian model with dyad random slopes and multiple-membership terms, which we did not
refit. The double-centring table is exploratory. A later version of the preprint could change the
design or Model 2; any such change would get a dated amendment here.

## Prior work checked (2026-11-29)

Web searches for the preprint title, the authors with "reanalysis" or "comment", a journal
version, and Europe PMC (16 hits for marmoset + "vocal convergence" + sequence; the preprint has 0
indexed citations) found no reanalysis, comment, reply or later version of Wewhare, Burkart and
Wierucka, *Sequence-level vocal convergence in common marmosets*, bioRxiv 2026
([10.64898/2026.03.20.713272](https://www.biorxiv.org/content/10.64898/2026.03.20.713272v1)).
To our knowledge this is the first design-based (matching) test of its pair-specificity claim.
