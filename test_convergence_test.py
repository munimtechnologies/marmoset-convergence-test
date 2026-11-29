# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Made with AI agents working in MV2's name. MV2, Munim, Inc., mv2@munimtech.com
"""Offline unit tests for convergence_test.py (stdlib only, no network, no data)."""
import os
import struct
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convergence_test as ct  # noqa: E402


def make_npy(values, shape, descr="<f4", fortran=False):
    header = "{'descr': '%s', 'fortran_order': %s, 'shape': (%d, %d), }" % (
        descr, "True" if fortran else "False", shape[0], shape[1])
    total = 10 + len(header) + 1
    header = header + " " * ((64 - total % 64) % 64) + "\n"
    code = "f" if descr == "<f4" else "d"
    return (b"\x93NUMPY\x01\x00" + struct.pack("<H", len(header)) + header.encode("latin1")
            + struct.pack("<%d%s" % (len(values), code), *values))


CSV_HEAD = "group_id,focal ID,conspecific_ID,stage,session_number,paired_status,n_seq,pair_id,sex\n"


class TestNpy(unittest.TestCase):
    def test_c_order_float32(self):
        m = ct.parse_npy(make_npy([0, 1, 2, 3, 4, 5], (2, 3)))
        self.assertEqual(len(m), 2)
        self.assertAlmostEqual(m[1][2], 5.0)
        self.assertAlmostEqual(m[0][1], 1.0)

    def test_fortran_float64(self):
        m = ct.parse_npy(make_npy([0, 1, 2, 3, 4, 5], (2, 3), "<f8", True))
        self.assertAlmostEqual(m[1][0], 1.0)
        self.assertAlmostEqual(m[0][2], 4.0)

    def test_rejects_non_npy(self):
        with self.assertRaises(ValueError):
            ct.parse_npy(b"version https://git-lfs.github.com/spec/v1\n")

    def test_check_matrix(self):
        self.assertEqual(ct.check_matrix([[0.0, 1.0], [1.0, 0.0]], 2), [])
        self.assertTrue(ct.check_matrix([[0.0, 1.0], [2.0, 0.0]], 2))
        self.assertTrue(ct.check_matrix([[1.0, 1.0], [1.0, 0.0]], 2))
        self.assertTrue(ct.check_matrix([[0.0]], 2))


class TestSessions(unittest.TestCase):
    def test_context_column(self):
        text = CSV_HEAD + ("0,Tabor,Lola,Before,1,partner,5,p1,Male\n"
                           "1,Lola,X1,After,1,non-partner,4,p1,female\n")
        s, info = ct.load_sessions(text)
        self.assertEqual(info["context_col"], "paired_status")
        self.assertEqual(s[0]["stage"], "before")
        self.assertEqual(s[0]["sex"], "male")
        self.assertEqual(s[1]["context"], "non-partner")
        self.assertEqual(info["context_agrees_with_receiver_rule"], [2, 2])

    def test_context_derived_when_no_column(self):
        text = CSV_HEAD + ("0,Tabor,Lola,Before,1,paired,5,p1,male\n"
                           "1,Lola,Odin,After,1,paired,4,p1,female\n")
        s, info = ct.load_sessions(text)
        self.assertIsNone(info["context_col"])
        self.assertEqual(s[0]["context"], "partner")
        self.assertEqual(s[1]["context"], "non-partner")

    def test_missing_columns(self):
        with self.assertRaises(ValueError):
            ct.load_sessions("a,b\n1,2\n")


class TestDesign(unittest.TestCase):
    def setUp(self):
        self.males = sorted(m for m, _ in ct.BONDED)
        self.females = sorted(f for _, f in ct.BONDED)
        self.dyads = [(m, f) for m in self.males for f in self.females]

    def test_six_matchings_two_disjoint(self):
        ms = ct.matchings(self.males, self.females)
        self.assertEqual(len(ms), 6)
        real = set(ct.BONDED)
        self.assertEqual(sum(1 for m in ms if set(m) == real), 1)
        self.assertEqual(sum(1 for m in ms if not set(m) & real), 2)
        self.assertEqual(sum(1 for m in ms if len(set(m) & real) == 1), 3)

    def test_contrasts_sum_to_zero(self):
        deltas = {d: {"combined": 0.1 * k - 0.37} for k, d in enumerate(self.dyads)}
        ms = ct.matchings(self.males, self.females)
        total = sum(ct.contrast(deltas, set(m), self.dyads) for m in ms)
        self.assertAlmostEqual(total, 0.0, places=12)

    def test_expected_counts_add_up(self):
        e = ct.EXPECTED
        self.assertEqual(e["bonded_before"] + e["bonded_after"] + e["nonbonded_before"]
                         + e["nonbonded_after"], e["rows"])

    def test_build_rows_synthetic(self):
        s, _ = ct.synthetic(effect=0.0, per=4)
        rows, males, females, n_np = ct.build_rows(s)
        self.assertEqual(n_np, 48)
        self.assertEqual(len(rows), 9 * 2 * 16)
        c = ct.count_summary(s, rows, n_np)
        self.assertEqual(c["bonded_before"], 48)
        self.assertEqual(c["nonbonded_after"], 96)
        self.assertTrue(all(r["i"] != r["j"] for r in rows))


class TestAnalysis(unittest.TestCase):
    def test_planted_effect_ranks_first(self):
        s, m = ct.synthetic(effect=-2.0, seed=3, per=3)
        r = ct.analyse(s, m)
        self.assertEqual(r["rank"], 1)
        self.assertLess(r["T0"], 0)
        self.assertLess(r["naive_real_z"], -ct.Z_CRIT)
        self.assertTrue(r["all_bonded_below_all_nonbonded"])
        self.assertAlmostEqual(r["p_exact"], 1 / 6.0)
        self.assertEqual(r["headline"], "INCOMPLETE")  # synthetic counts differ from EXPECTED
        self.assertIsNotNone(r["C_null"])

    def test_naive_contrast_known_value(self):
        rows, z = [], {m: [] for m in ct.METRICS}
        for g, shift in (("A", -1.0), ("B", 0.0)):
            for st in ("before", "after"):
                for k in range(3):
                    rows.append({"dyad": g, "stage": st})
                    for m in ct.METRICS:
                        z[m].append((shift if st == "after" else 0.0) + 0.1 * k)
        out = ct.naive_contrast(rows, z, {"A"}, {"B"})
        self.assertAlmostEqual(out["est"], -1.0)
        self.assertLess(out["z"], 0)
        empty = ct.naive_contrast(rows, z, {"C"}, {"B"})
        self.assertIsNone(empty["z"])


class TestRules(unittest.TestCase):
    def test_headline(self):
        self.assertEqual(ct.headline(False, 1, -1.0, 0.1, 0.5), "INCOMPLETE")
        self.assertEqual(ct.headline(True, None, -1.0, 0.1, 0.5), "INCOMPLETE")
        self.assertEqual(ct.headline(True, 1, -1.0, None, None), "INCOMPLETE")
        self.assertEqual(ct.headline(True, 2, -0.5, 0.1, 0.1), "NOT_PAIR_SPECIFIC")
        self.assertEqual(ct.headline(True, 1, -1.0, 0.6, 2.5), "RANK1_UNSEPARATED")
        self.assertEqual(ct.headline(True, 1, -1.0, -0.6, -2.5), "RANK1_UNSEPARATED")
        self.assertEqual(ct.headline(True, 1, -1.0, 0.4, 2.5), "RANK1_SEPARATED")
        self.assertEqual(ct.headline(True, 1, -1.0, 0.9, 1.5), "RANK1_SEPARATED")
        self.assertEqual(ct.headline(True, 1, -1.0, 0.9, None), "RANK1_SEPARATED")

    def test_missing_inputs_are_ungraded(self):
        g = ct.grade(ct.forecast_outcomes({}))
        self.assertEqual(g["n_graded"], 0)
        self.assertIsNone(g["brier"])
        self.assertEqual(g["n_ungraded"], len(ct.FORECASTS))

    def test_grade_values(self):
        res = {"counts_ok": True, "rank": 1, "T0": -0.6, "naive_real_z": -5.0,
               "naive_null_z": 1.0, "C_null": 0.2, "all_bonded_below_all_nonbonded": False,
               "headline": "RANK1_SEPARATED"}
        o = ct.forecast_outcomes(res)
        self.assertEqual(o, {"F1": True, "F2": True, "F3": True, "F4": True, "F5": False,
                             "F6": False, "F7": False, "F8": True, "F9": False})
        g = ct.grade(o)
        self.assertEqual(g["n_graded"], 9)
        exp = sum((p - (1.0 if o[f] else 0.0)) ** 2 for f, _, p in ct.FORECASTS) / 9
        self.assertAlmostEqual(g["brier"], exp)

    def test_forecast_ids_unique_and_probabilities_valid(self):
        ids = [f for f, _, _ in ct.FORECASTS]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertTrue(all(0 < p < 1 for _, _, p in ct.FORECASTS))

    def test_pinned_sources(self):
        self.assertEqual(len(ct.PIN), 40)
        self.assertEqual(set(ct.METRIC_FILES), set(ct.METRICS))
        self.assertTrue(ct.OWN_RAW.startswith(
            "https://raw.githubusercontent.com/munimtechnologies/marmoset-convergence-test/"))


if __name__ == "__main__":
    unittest.main()
