# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Made with AI agents working in MV2's name. MV2, Munim, Inc., mv2@munimtech.com
"""Pre-registered pair-specificity test of sequence-level vocal convergence in marmosets.

Claim re-tested: Wewhare, Burkart and Wierucka (bioRxiv 2026, 10.64898/2026.03.20.713272), with
code and data at github.com/Nakul-wewhare/Marmoset-phee-sequence-accodomation (data CC BY 4.0).
Their sensitivity Model 2 reports that the three bonded male-female dyads converged in phee
sequence structure more than the six non-bonded opposite-sex dyads (combined contrast -0.594,
95% interval -0.761 to -0.420, Pr < 0 = 1.000), when each animal called to non-partners.

Bonded versus non-bonded is one of the 6 possible matchings of 3 males with 3 females. If pairing
did not matter, every matching would be equally likely to look like 'the bonded one'. This script
rebuilds the authors' Model 2 comparison table from their 107 x 107 session distance matrices,
computes the bonded-minus-non-bonded convergence contrast for all 6 matchings, and applies the
decision rules registered in PLAN.md. Stdlib only (no numpy). See PLAN.md for the rules.

Usage:
  python convergence_test.py run --out-dir OUT      (gate, download pinned data, analyse, grade)
  python convergence_test.py selftest               (synthetic data, offline)
"""
import argparse
import ast
import csv
import hashlib
import io
import itertools
import json
import math
import os
import random
import struct
import sys
import time
import urllib.request

AUTHORS_RAW = "https://raw.githubusercontent.com/Nakul-wewhare/Marmoset-phee-sequence-accodomation/"
PIN = "a557156ffc628cf80223ded3501c94dfb69b7d4b"  # authors' main, 2026-10-09 (Model 2 added)
SESSION_FILE = "data/sequence/session_order_107.csv"
CHECKSUM_FILE = "checksums.sha256"
METRICS = ["transition_matrix", "bigram", "repeat_A_len", "local_alignment"]
METRIC_FILES = {
    "transition_matrix": "data/sequence/distances/transition_probability_107.npy",
    "bigram": "data/sequence/distances/bigram_107.npy",
    "repeat_A_len": "data/sequence/distances/phee_repeat_107.npy",
    "local_alignment": "data/sequence/distances/local_alignment_107.npy",
}
BONDED = [("Tabor", "Lola"), ("Odin", "Nougatti"), ("Wuschel", "Olympia")]  # (male, female)
PUBLISHED_T = -0.594  # authors' Model 2 combined contrast (model2_pair_specificity_results.csv)
EXPECTED = {
    "n_sessions": 107,
    "n_nonpartner": 74,
    "rows": 689,
    "bonded_before": 98,
    "bonded_after": 171,
    "nonbonded_before": 154,
    "nonbonded_after": 266,
}
OWN_RAW = "https://raw.githubusercontent.com/munimtechnologies/marmoset-convergence-test/main/"
OWN = ["PLAN.md", "convergence_test.py", "test_convergence_test.py"]
Z_CRIT = 1.959963984540054
FORECASTS = [
    ("F1", "counts reproduce exactly (107 sessions, 74 non-partner, 689 comparisons, "
           "98/171/154/266)", 0.85),
    ("F2", "the real matching ranks first of six (exact p = 1/6, the design's floor)", 0.60),
    ("F3", "dyad-balanced T0 lies within 0.25 of the published Model 2 contrast -0.594", 0.55),
    ("F4", "comparison-level z for the real bonded-vs-non-bonded contrast is below -1.96", 0.90),
    ("F5", "comparison-level |z| for the null contrast between the two all-non-bonded matchings "
           "exceeds 1.96", 0.50),
    ("F6", "|C_null| is at least half of |T0|", 0.45),
    ("F7", "all three bonded dyads converge more than all six non-bonded dyads", 0.35),
    ("F8", "headline is RANK1_SEPARATED", 0.40),
    ("F9", "headline is NOT_PAIR_SPECIFIC", 0.30),
]


# ----------------------------------------------------------------------------- input parsing
def parse_npy(blob):
    """Parse a 2-D little-endian float32/float64 .npy file into a list of row lists."""
    if blob[:6] != b"\x93NUMPY":
        raise ValueError("not an .npy file (first bytes %r)" % blob[:20])
    major = blob[6]
    if major == 1:
        hlen = struct.unpack("<H", blob[8:10])[0]
        start = 10
    else:
        hlen = struct.unpack("<I", blob[8:12])[0]
        start = 12
    header = ast.literal_eval(blob[start:start + hlen].decode("latin1").strip())
    descr, fortran, shape = header["descr"], header["fortran_order"], tuple(header["shape"])
    codes = {"<f4": ("f", 4), "<f8": ("d", 8)}
    if descr not in codes:
        raise ValueError("unsupported dtype %s" % descr)
    if len(shape) != 2:
        raise ValueError("expected a 2-D array, got shape %s" % (shape,))
    code, size = codes[descr]
    nr, nc = shape
    n = nr * nc
    body = blob[start + hlen:start + hlen + n * size]
    if len(body) != n * size:
        raise ValueError("truncated .npy body")
    flat = struct.unpack("<%d%s" % (n, code), body)
    if fortran:
        return [[flat[j * nr + i] for j in range(nc)] for i in range(nr)]
    return [list(flat[i * nc:(i + 1) * nc]) for i in range(nr)]


def check_matrix(mat, n):
    """Same checks as the authors' script: n x n, finite, symmetric, zero diagonal (1e-6)."""
    problems = []
    if len(mat) != n or any(len(r) != n for r in mat):
        return ["shape is not %d x %d" % (n, n)]
    for i in range(n):
        if abs(mat[i][i]) > 1e-6:
            problems.append("diagonal %d = %g" % (i, mat[i][i]))
            break
    for i in range(n):
        for j in range(i + 1, n):
            a, b = mat[i][j], mat[j][i]
            if not (math.isfinite(a) and math.isfinite(b)):
                problems.append("non-finite at %d,%d" % (i, j))
                return problems
            if abs(a - b) > 1e-6 * max(1.0, abs(a)):
                problems.append("asymmetric at %d,%d" % (i, j))
                return problems
    return problems


def _clean(v):
    return (v or "").strip()


def load_sessions(text):
    """Read session_order_107.csv. Returns (sessions, info). Each session: idx, focal, receiver,
    stage ('before'/'after'), context ('partner'/'non-partner'), sex ('male'/'female')."""
    reader = csv.DictReader(io.StringIO(text.lstrip("﻿")))
    raw = [{_clean(k): _clean(v) for k, v in r.items() if k is not None} for r in reader]
    cols = list(raw[0].keys()) if raw else []
    info = {"columns": cols}
    focal_col = "focal ID" if "focal ID" in cols else next(
        (c for c in cols if c.lower().replace("_", " ") in ("focal id", "focal")), None)
    recv_col = "conspecific_ID" if "conspecific_ID" in cols else next(
        (c for c in cols if c.lower().startswith("conspecific")), None)
    ctx_col = None
    for cand in ["paired_status", "context"] + cols:
        if cand not in cols:
            continue
        vals = {r[cand].lower() for r in raw}
        if vals and vals <= {"partner", "non-partner"} and len(vals) == 2:
            ctx_col = cand
            break
    info.update({"focal_col": focal_col, "receiver_col": recv_col, "context_col": ctx_col})
    missing = [c for c, v in (("group_id", "group_id" in cols), ("focal", focal_col),
                              ("stage", "stage" in cols), ("sex", "sex" in cols)) if not v]
    if missing:
        raise ValueError("session file lacks columns %s (has %s)" % (missing, cols))
    partner_of = {}
    for m, f in BONDED:
        partner_of[m] = f
        partner_of[f] = m
    sessions, agree, n_cmp = [], 0, 0
    for r in raw:
        focal = r[focal_col]
        receiver = r[recv_col] if recv_col else ""
        derived = "partner" if partner_of.get(focal) == receiver else "non-partner"
        ctx = r[ctx_col].lower() if ctx_col else derived
        if ctx_col and recv_col:
            n_cmp += 1
            agree += int(ctx == derived)
        sessions.append({"idx": int(float(r["group_id"])), "focal": focal, "receiver": receiver,
                         "stage": r["stage"].lower(), "context": ctx, "sex": r["sex"].lower()})
    info["context_method"] = ("column " + ctx_col) if ctx_col else "derived from receiver"
    info["context_agrees_with_receiver_rule"] = [agree, n_cmp]
    return sessions, info


# ----------------------------------------------------------------------------- Model 2 table
def build_rows(sessions):
    """Rebuild the authors' Model 2 comparisons: non-partner sessions only; every male x female
    focal dyad; within each stage, all of the male's sessions crossed with all of the female's."""
    bonded = set(BONDED)
    npart = [s for s in sessions if s["context"] == "non-partner"]
    males = sorted({s["focal"] for s in sessions if s["sex"] == "male"})
    females = sorted({s["focal"] for s in sessions if s["sex"] == "female"})
    rows = []
    for m in males:
        for f in females:
            for st in ("before", "after"):
                left = [s for s in npart if s["focal"] == m and s["stage"] == st]
                right = [s for s in npart if s["focal"] == f and s["stage"] == st]
                for a in left:
                    for b in right:
                        rows.append({"dyad": (m, f), "stage": st, "bonded": (m, f) in bonded,
                                     "i": a["idx"], "j": b["idx"]})
    return rows, males, females, len(npart)


def count_summary(sessions, rows, n_np):
    c = {"n_sessions": len(sessions), "n_nonpartner": n_np, "rows": len(rows)}
    for b in (True, False):
        for st in ("before", "after"):
            key = ("bonded_" if b else "nonbonded_") + st
            c[key] = sum(1 for r in rows if r["bonded"] == b and r["stage"] == st)
    return c


def zscores(rows, matrices):
    """Per metric, z-score the distances over all rows (population SD), as the authors do."""
    z = {}
    for m in METRICS:
        d = [matrices[m][r["i"]][r["j"]] for r in rows]
        mu = sum(d) / len(d)
        sd = math.sqrt(sum((x - mu) ** 2 for x in d) / len(d))
        z[m] = [(x - mu) / sd if sd > 0 else 0.0 for x in d]
    return z


def _mean(xs):
    return sum(xs) / len(xs) if xs else None


def dyad_deltas(rows, z, dyads):
    """Delta_d = mean z after - mean z before, per metric and combined (equal metric weight)."""
    out = {}
    for d in dyads:
        per = {}
        for m in METRICS:
            a = [z[m][k] for k, r in enumerate(rows) if r["dyad"] == d and r["stage"] == "after"]
            b = [z[m][k] for k, r in enumerate(rows) if r["dyad"] == d and r["stage"] == "before"]
            per[m] = (_mean(a) - _mean(b)) if a and b else None
        vals = list(per.values())
        per["combined"] = _mean(vals) if all(v is not None for v in vals) else None
        out[d] = per
    return out


def matchings(males, females):
    return [tuple(zip(males, p)) for p in itertools.permutations(females)]


def contrast(deltas, match, dyads, key="combined"):
    inside = [deltas[d][key] for d in dyads if d in match]
    outside = [deltas[d][key] for d in dyads if d not in match]
    if any(v is None for v in inside + outside) or not inside or not outside:
        return None
    return _mean(inside) - _mean(outside)


def naive_contrast(rows, z, group_a, group_b):
    """Comparison-level test treating every comparison as independent: cell means over
    metric x stage x group, est = mean over metrics of (after-before)_A - (after-before)_B,
    SE from the pooled within-cell variance."""
    cells = {}
    for k, r in enumerate(rows):
        g = "A" if r["dyad"] in group_a else ("B" if r["dyad"] in group_b else None)
        if g is None:
            continue
        for m in METRICS:
            cells.setdefault((m, r["stage"], g), []).append(z[m][k])
    need = [(m, st, g) for m in METRICS for st in ("before", "after") for g in ("A", "B")]
    if any(len(cells.get(c, [])) < 2 for c in need):
        return {"est": None, "se": None, "z": None}
    means = {c: _mean(cells[c]) for c in need}
    n_tot = sum(len(cells[c]) for c in need)
    ss = sum(sum((x - means[c]) ** 2 for x in cells[c]) for c in need)
    s2 = ss / (n_tot - len(need))
    w = 1.0 / len(METRICS)
    est = sum(w * ((means[(m, "after", "A")] - means[(m, "before", "A")])
                   - (means[(m, "after", "B")] - means[(m, "before", "B")])) for m in METRICS)
    var = s2 * sum(w * w / len(cells[c]) for c in need)
    se = math.sqrt(var)
    return {"est": est, "se": se, "z": est / se if se > 0 else None}


# ----------------------------------------------------------------------------- decision rules
def headline(counts_ok, rank, t0, c_null, z_null):
    """Registered rules (PLAN.md, section 'Headline')."""
    if not counts_ok or rank is None or t0 is None or c_null is None:
        return "INCOMPLETE"
    if rank > 1:
        return "NOT_PAIR_SPECIFIC"
    if z_null is not None and c_null is not None and abs(z_null) > Z_CRIT \
            and abs(c_null) >= 0.5 * abs(t0):
        return "RANK1_UNSEPARATED"
    return "RANK1_SEPARATED"


def forecast_outcomes(res):
    """Outcome per forecast: True/False, or None when an input is missing (ungraded)."""
    t0, rank, hl = res.get("T0"), res.get("rank"), res.get("headline")
    zr, zn, cn = res.get("naive_real_z"), res.get("naive_null_z"), res.get("C_null")
    counts_ok = res.get("counts_ok")
    allb = res.get("all_bonded_below_all_nonbonded")
    return {
        "F1": counts_ok,
        "F2": None if rank is None else rank == 1,
        "F3": None if t0 is None else abs(t0 - PUBLISHED_T) <= 0.25,
        "F4": None if zr is None else zr < -Z_CRIT,
        "F5": None if zn is None else abs(zn) > Z_CRIT,
        "F6": None if (cn is None or t0 is None) else abs(cn) >= 0.5 * abs(t0),
        "F7": allb,
        "F8": None if hl in (None, "INCOMPLETE") else hl == "RANK1_SEPARATED",
        "F9": None if hl in (None, "INCOMPLETE") else hl == "NOT_PAIR_SPECIFIC",
    }


def grade(outcomes):
    rows, sq = [], []
    for fid, text, p in FORECASTS:
        o = outcomes.get(fid)
        rows.append({"id": fid, "forecast": text, "p": p,
                     "outcome": None if o is None else bool(o)})
        if o is not None:
            sq.append((p - (1.0 if o else 0.0)) ** 2)
    return {"forecasts": rows, "brier": (sum(sq) / len(sq)) if sq else None,
            "n_graded": len(sq), "n_ungraded": len(FORECASTS) - len(sq)}


# ----------------------------------------------------------------------------- analysis
def _key(d):
    return "%s-%s" % d


def analyse(sessions, matrices):
    rows, males, females, n_np = build_rows(sessions)
    counts = count_summary(sessions, rows, n_np)
    counts_ok = all(counts.get(k) == v for k, v in EXPECTED.items())
    names_ok = sorted(males) == sorted(m for m, _ in BONDED) and \
        sorted(females) == sorted(f for _, f in BONDED)
    res = {"counts": counts, "expected_counts": EXPECTED, "counts_ok": counts_ok and names_ok,
           "males": males, "females": females, "names_match_bonded_list": names_ok}
    if not rows or not names_ok:
        res["headline"] = "INCOMPLETE"
        return res
    z = zscores(rows, matrices)
    dyads = [(m, f) for m in males for f in females]
    deltas = dyad_deltas(rows, z, dyads)
    real = tuple(BONDED)
    real_set = set(real)
    allm = matchings(males, females)
    table = []
    for mt in allm:
        mset = set(mt)
        rest = set(dyads) - mset
        nv = naive_contrast(rows, z, mset, rest)
        table.append({"matching": [_key(d) for d in mt], "is_real": mset == real_set,
                      "shared_with_real": len(mset & real_set),
                      "T": contrast(deltas, mset, dyads),
                      "T_by_metric": {m: contrast(deltas, mset, dyads, m) for m in METRICS},
                      "naive_est": nv["est"], "naive_z": nv["z"]})
    t0 = next(r["T"] for r in table if r["is_real"])
    ts = [r["T"] for r in table]
    rank = None if (t0 is None or any(t is None for t in ts)) else \
        sum(1 for t in ts if t <= t0 + 1e-12)
    disjoint = [set(mt) for mt in allm if not (set(mt) & real_set)]
    c_null = z_null = None
    if len(disjoint) == 2:
        a, b = disjoint
        da = [deltas[d]["combined"] for d in a]
        db = [deltas[d]["combined"] for d in b]
        if all(v is not None for v in da + db):
            c_null = _mean(da) - _mean(db)
        z_null = naive_contrast(rows, z, a, b)["z"]
    naive_real = naive_contrast(rows, z, real_set, set(dyads) - real_set)
    bvals = [deltas[d]["combined"] for d in real]
    nvals = [deltas[d]["combined"] for d in dyads if d not in real_set]
    allb = None
    if all(v is not None for v in bvals + nvals):
        allb = max(bvals) < min(nvals)
    res.update({
        "dyad_deltas": [{"dyad": _key(d), "bonded": d in real_set,
                         "n_before": sum(1 for r in rows if r["dyad"] == d and r["stage"] == "before"),
                         "n_after": sum(1 for r in rows if r["dyad"] == d and r["stage"] == "after"),
                         **{k: v for k, v in deltas[d].items()}} for d in dyads],
        "matchings": table,
        "T0": t0,
        "rank": rank,
        "p_exact": None if rank is None else rank / float(len(allm)),
        "design_floor_p": 1.0 / len(allm),
        "C_null": c_null,
        "naive_null_z": z_null,
        "naive_real_est": naive_real["est"],
        "naive_real_z": naive_real["z"],
        "placebo_naive_fires": sum(1 for r in table if not r["is_real"] and r["naive_z"] is not None
                                   and abs(r["naive_z"]) > Z_CRIT),
        "all_bonded_below_all_nonbonded": allb,
        "published_T": PUBLISHED_T,
    })
    res["headline"] = headline(res["counts_ok"], rank, t0, c_null, z_null)
    return res


# ----------------------------------------------------------------------------- run (network)
def _norm(blob):
    return blob.replace(b"\r\n", b"\n")


def _sha(blob):
    return hashlib.sha256(blob).hexdigest()


def fetch(url):
    req = urllib.request.Request(url, headers={"User-Agent": "research-job/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()


def gate(here, minutes=80):
    """Wait until PLAN.md and the code on GitHub main equal the local copies."""
    deadline = time.time() + minutes * 60
    while True:
        ok, lines = True, []
        for name in OWN:
            with open(os.path.join(here, name), "rb") as fh:
                lm = _sha(_norm(fh.read()))
            try:
                rm = _sha(_norm(fetch(OWN_RAW + name + "?t=%d" % int(time.time()))))
            except Exception as exc:  # noqa: BLE001
                lines.append("%s local %s remote fetch failed: %s" % (name, lm, exc))
                ok = False
                continue
            lines.append("%s local %s remote %s %s" % (name, lm, rm,
                                                         "same" if lm == rm else "DIFFERENT"))
            ok = ok and lm == rm
        print("\n".join(lines), flush=True)
        if ok:
            return True, lines
        if time.time() > deadline:
            print("GATE_STOP: plan not public after %d min; no data opened" % minutes, flush=True)
            return False, lines
        print("gate waiting (retry in 5 min)", flush=True)
        time.sleep(300)


def download(out_dir):
    prov = {"pin": PIN, "files": {}}
    sums = {}
    for line in fetch(AUTHORS_RAW + PIN + "/" + CHECKSUM_FILE).decode("utf-8", "replace").splitlines():
        parts = line.strip().split()
        if len(parts) >= 2:
            sums[parts[-1].lstrip("*").lstrip("./")] = parts[0].lower()
    blobs = {}
    for path in [SESSION_FILE] + [METRIC_FILES[m] for m in METRICS]:
        blob = fetch(AUTHORS_RAW + PIN + "/" + path)
        got = _sha(blob)
        exp = sums.get(path)
        ok = exp is not None and (got == exp or _sha(_norm(blob)) == exp)
        prov["files"][path] = {"sha256": got, "expected": exp, "match": ok, "bytes": len(blob)}
        blobs[path] = blob
    prov["all_match"] = all(v["match"] for v in prov["files"].values())
    return blobs, prov


def run(out_dir):
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out_dir, exist_ok=True)
    ok, gate_lines = gate(here)
    if not ok:
        with open(os.path.join(out_dir, "STATUS"), "w") as fh:
            fh.write("GATE_STOP\n")
        return 1
    blobs, prov = download(out_dir)
    sessions, info = load_sessions(blobs[SESSION_FILE].decode("utf-8-sig"))
    matrices, mat_problems = {}, {}
    for m in METRICS:
        matrices[m] = parse_npy(blobs[METRIC_FILES[m]])
        mat_problems[m] = check_matrix(matrices[m], EXPECTED["n_sessions"])
    res = analyse(sessions, matrices)
    idx_ok = sorted(s["idx"] for s in sessions) == list(range(EXPECTED["n_sessions"]))
    res["session_index_ok"] = idx_ok
    if not prov["all_match"] or any(mat_problems.values()) or not idx_ok:
        res["headline"] = "INCOMPLETE"
        res["incomplete_reason"] = "checksum, matrix or session-index check failed"
    res["provenance"] = prov
    res["session_file_info"] = info
    res["matrix_problems"] = mat_problems
    res["gate"] = gate_lines
    res["grade"] = grade(forecast_outcomes(res))
    res["utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    res["python"] = sys.version.split()[0]
    with open(os.path.join(out_dir, "results.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    line = "HEADLINE %s rank %s of 6 T0 %s C_null %s z_null %s brier %s" % (
        res["headline"], res.get("rank"), _fmt(res.get("T0")), _fmt(res.get("C_null")),
        _fmt(res.get("naive_null_z")), _fmt(res["grade"]["brier"]))
    print(line, flush=True)
    with open(os.path.join(out_dir, "STATUS"), "w") as fh:
        fh.write("OK " + line + "\n")
    return 0


def _fmt(v):
    return "NA" if v is None else "%.4f" % v


# ----------------------------------------------------------------------------- synthetic data
def synthetic(effect=-1.0, seed=1, per=4):
    """Six animals, sessions before/after, partner and non-partner contexts; a planted extra
    convergence `effect` for bonded dyads after pairing. Returns (sessions, matrices)."""
    rng = random.Random(seed)
    sessions, idx = [], 0
    males = [m for m, _ in BONDED]
    females = [f for _, f in BONDED]
    partner = {m: f for m, f in BONDED}
    partner.update({f: m for m, f in BONDED})
    for animal in males + females:
        sex = "male" if animal in males else "female"
        for st in ("before", "after"):
            for ctx in ("partner", "non-partner"):
                for _ in range(per):
                    recv = partner[animal] if ctx == "partner" else "Stranger"
                    sessions.append({"idx": idx, "focal": animal, "receiver": recv, "stage": st,
                                     "context": ctx, "sex": sex})
                    idx += 1
    n = idx
    mats = {}
    for mi, m in enumerate(METRICS):
        mat = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                a, b = sessions[i], sessions[j]
                d = 2.0 + rng.gauss(0, 0.3)
                pair = (a["focal"], b["focal"]) in partner.items() or \
                    (b["focal"], a["focal"]) in partner.items()
                if pair and a["stage"] == b["stage"] == "after":
                    d += effect * 0.5
                mat[i][j] = mat[j][i] = abs(d)
        mats[m] = mat
    return sessions, mats


def selftest():
    s, m = synthetic(effect=-2.0)
    r = analyse(s, m)
    print("selftest planted effect: rank", r["rank"], "T0 %.3f" % r["T0"], r["headline"])
    s0, m0 = synthetic(effect=0.0, seed=7)
    r0 = analyse(s0, m0)
    print("selftest null: rank", r0["rank"], "T0 %.3f" % r0["T0"], r0["headline"])
    return 0 if r["rank"] == 1 else 1


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd")
    p = sub.add_parser("run")
    p.add_argument("--out-dir", required=True)
    sub.add_parser("selftest")
    a = ap.parse_args(argv)
    if a.cmd == "run":
        return run(a.out_dir)
    if a.cmd == "selftest":
        return selftest()
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
