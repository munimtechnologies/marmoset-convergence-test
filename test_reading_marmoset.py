# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Re-derives every number in READING-MARMOSET.md from results/marmoset/results.json.
# Made with AI agents working in MV2's name. Standard library only.
import json
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results", "marmoset", "results.json")
STATUS = os.path.join(HERE, "results", "marmoset", "STATUS")
READING = os.path.join(HERE, "READING-MARMOSET.md")
METRICS = ["transition_matrix", "bigram", "repeat_A_len", "local_alignment"]


def load():
    if not os.path.exists(RESULTS):
        raise unittest.SkipTest("results/marmoset/results.json not present")
    with open(RESULTS, encoding="utf-8") as f:
        return json.load(f)


def mean(xs):
    xs = list(xs)
    return sum(xs) / len(xs)


class TestReadingMarmoset(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = load()
        cls.delta = {d["dyad"]: d for d in cls.r["dyad_deltas"]}

    def test_reproduction_and_provenance(self):
        r = self.r
        self.assertEqual(r["counts"], r["expected_counts"])
        self.assertEqual(r["counts"]["rows"], 689)
        self.assertEqual(r["counts"]["n_sessions"], 107)
        self.assertEqual(r["counts"]["n_nonpartner"], 74)
        self.assertTrue(r["counts_ok"])
        self.assertTrue(r["names_match_bonded_list"])
        self.assertTrue(r["session_index_ok"])
        self.assertTrue(r["provenance"]["all_match"])
        self.assertEqual(len(r["provenance"]["files"]), 5)
        for v in r["provenance"]["files"].values():
            self.assertEqual(v["sha256"], v["expected"])
        for probs in r["matrix_problems"].values():
            self.assertEqual(probs, [])
        for line in r["gate"]:
            self.assertTrue(line.endswith(" same"))

    def test_bonded_comparison_counts(self):
        bonded = [d for d in self.r["dyad_deltas"] if d["bonded"]]
        other = [d for d in self.r["dyad_deltas"] if not d["bonded"]]
        self.assertEqual(len(bonded), 3)
        self.assertEqual(len(other), 6)
        self.assertEqual(sum(d["n_before"] for d in bonded), 98)
        self.assertEqual(sum(d["n_after"] for d in bonded), 171)
        self.assertEqual(sum(d["n_before"] for d in other), 154)
        self.assertEqual(sum(d["n_after"] for d in other), 266)
        self.assertEqual(sorted(d["dyad"] for d in bonded),
                         ["Odin-Nougatti", "Tabor-Lola", "Wuschel-Olympia"])

    def test_combined_is_metric_mean(self):
        for d in self.r["dyad_deltas"]:
            self.assertAlmostEqual(d["combined"], mean(d[m] for m in METRICS), places=12)

    def test_matching_contrasts_rank_and_p(self):
        r = self.r
        self.assertEqual(len(r["matchings"]), 6)
        for m in r["matchings"]:
            inside = set(m["matching"])
            t = (mean(self.delta[k]["combined"] for k in inside)
                 - mean(v["combined"] for k, v in self.delta.items() if k not in inside))
            self.assertAlmostEqual(t, m["T"], places=12)
        real = [m for m in r["matchings"] if m["is_real"]]
        self.assertEqual(len(real), 1)
        self.assertAlmostEqual(real[0]["T"], r["T0"], places=15)
        rank = sum(1 for m in r["matchings"] if m["T"] <= r["T0"])
        self.assertEqual(rank, 1)
        self.assertEqual(r["rank"], 1)
        self.assertAlmostEqual(r["p_exact"], 1 / 6, places=15)
        self.assertAlmostEqual(r["design_floor_p"], 1 / 6, places=15)
        self.assertLess(abs(r["T0"] - r["published_T"]), 0.008)
        self.assertTrue(-0.6013 < r["T0"] < -0.6011)
        for m in METRICS:
            self.assertLess(real[0]["T_by_metric"][m], 0)

    def test_null_contrast(self):
        r = self.r
        nulls = [m for m in r["matchings"] if m["shared_with_real"] == 0]
        self.assertEqual(len(nulls), 2)
        a = mean(self.delta[k]["combined"] for k in nulls[0]["matching"])
        b = mean(self.delta[k]["combined"] for k in nulls[1]["matching"])
        self.assertAlmostEqual(abs(a - b), abs(r["C_null"]), places=12)
        self.assertTrue(-0.2510 < r["C_null"] < -0.2508)
        self.assertLess(abs(r["C_null"]), 0.5 * abs(r["T0"]))
        self.assertLess(abs(r["naive_null_z"]), 1.96)

    def test_headline_rule(self):
        r = self.r
        if r["rank"] > 1:
            expected = "NOT_PAIR_SPECIFIC"
        elif abs(r["naive_null_z"]) > 1.96 and abs(r["C_null"]) >= 0.5 * abs(r["T0"]):
            expected = "RANK1_UNSEPARATED"
        else:
            expected = "RANK1_SEPARATED"
        self.assertEqual(expected, "RANK1_SEPARATED")
        self.assertEqual(r["headline"], expected)
        if os.path.exists(STATUS):
            with open(STATUS, encoding="utf-8") as f:
                self.assertTrue(f.read().startswith("OK HEADLINE RANK1_SEPARATED rank 1 of 6"))

    def test_placebo_comparison_level_fires(self):
        r = self.r
        fires = sum(1 for m in r["matchings"]
                    if not m["is_real"] and abs(m["naive_z"]) > 1.96)
        self.assertEqual(fires, 4)
        self.assertEqual(r["placebo_naive_fires"], 4)
        self.assertLess(r["naive_real_z"], -1.96)

    def test_dyad_order_and_f7(self):
        ds = sorted(self.r["dyad_deltas"], key=lambda d: d["combined"])
        self.assertEqual(ds[0]["dyad"], "Odin-Lola")
        self.assertFalse(ds[0]["bonded"])
        self.assertEqual([d["dyad"] for d in ds[:3]],
                         ["Odin-Lola", "Tabor-Lola", "Wuschel-Lola"])
        max_bonded = max(d["combined"] for d in ds if d["bonded"])
        min_other = min(d["combined"] for d in ds if not d["bonded"])
        self.assertFalse(max_bonded < min_other)
        self.assertFalse(self.r["all_bonded_below_all_nonbonded"])

    def test_exploratory_double_centring(self):
        males = ["Odin", "Tabor", "Wuschel"]
        females = ["Lola", "Nougatti", "Olympia"]
        x = {(m, f): self.delta[m + "-" + f]["combined"] for m in males for f in females}
        grand = mean(x.values())
        row = {m: mean(x[(m, f)] for f in females) for m in males}
        col = {f: mean(x[(m, f)] for m in males) for f in females}
        res = {k: x[k] - row[k[0]] - col[k[1]] + grand for k in x}
        bonded = {("Odin", "Nougatti"), ("Tabor", "Lola"), ("Wuschel", "Olympia")}
        lowest3 = set(sorted(res, key=res.get)[:3])
        self.assertEqual(lowest3, bonded)
        contrast = mean(res[k] for k in bonded) - mean(res[k] for k in res if k not in bonded)
        self.assertAlmostEqual(contrast, self.r["T0"], places=12)
        self.assertTrue(-0.7158 < col["Lola"] - grand < -0.7156)
        self.assertGreater(abs(col["Lola"] - grand), abs(self.r["T0"]))
        expected = {("Odin", "Lola"): -0.025, ("Odin", "Nougatti"): -0.375,
                    ("Odin", "Olympia"): 0.401, ("Tabor", "Lola"): -0.326,
                    ("Tabor", "Nougatti"): 0.226, ("Tabor", "Olympia"): 0.100,
                    ("Wuschel", "Lola"): 0.351, ("Wuschel", "Nougatti"): 0.150,
                    ("Wuschel", "Olympia"): -0.501}
        for k, v in expected.items():
            self.assertLess(abs(res[k] - v), 0.0006, k)

    def test_brier(self):
        g = self.r["grade"]
        self.assertEqual(g["n_graded"], 9)
        self.assertEqual(g["n_ungraded"], 0)
        b = mean((f["p"] - (1.0 if f["outcome"] else 0.0)) ** 2 for f in g["forecasts"])
        self.assertAlmostEqual(b, g["brier"], places=12)
        self.assertAlmostEqual(b, 1.42 / 9, places=12)
        outcomes = {f["id"]: f["outcome"] for f in g["forecasts"]}
        self.assertEqual(outcomes, {"F1": True, "F2": True, "F3": True, "F4": True,
                                    "F5": False, "F6": False, "F7": False, "F8": True,
                                    "F9": False})

    def test_reading_text_matches(self):
        if not os.path.exists(READING):
            self.skipTest("READING-MARMOSET.md not present")
        with open(READING, encoding="utf-8") as f:
            text = f.read()
        for s in ["RANK1_SEPARATED", "-0.6012", "-0.2509", "p = 1/6 = 0.167",
                  "4 of the 5 placebo matchings", "Brier 0.1578", "| Odin-Lola | no | 16 / 90 | -1.638 |",
                  "no human"]:
            self.assertIn(s, text)


if __name__ == "__main__":
    unittest.main()
