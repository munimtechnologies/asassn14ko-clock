# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Checks the graded precession-wobble result (GRADING-precession.md) against the job's own output.

Standard library only. Recomputes the outcome class, the modulation limits f95 and the r_p
mapping from results/precession-v0.1.0/precession_results.json with the frozen rules of
AMENDMENT-2026-11-27-precession.md, checks limits.csv agrees with the JSON, and (when
results/v0.1.0/results.json is present) the cross-check of the 29 flare times the job skipped.
Run: python -m unittest -v test_precession_grade
"""
import csv
import json
import math
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results", "precession-v0.1.0")
FAP_DETECT, FAP_HINT = 0.01, 0.05
OSC_PER_RP = 6.5


def load():
    with open(os.path.join(RES, "precession_results.json")) as fh:
        return json.load(fh)


class TestPrecessionGrade(unittest.TestCase):
    def setUp(self):
        self.r = load()

    def test_outcome_class(self):
        fap = self.r["fap"]
        want = "WOBBLE_DETECTED" if fap < FAP_DETECT else ("WOBBLE_HINT" if fap < FAP_HINT else "NO_WOBBLE")
        self.assertEqual(self.r["outcome"], want)
        self.assertEqual(want, "NO_WOBBLE")

    def test_fap_is_a_simulation_count(self):
        # (hits + 1) / (nsim + 1) with nsim = 2000: 700 / 2001
        k = self.r["fap"] * (self.r["nsim_fap"] + 1)
        self.assertAlmostEqual(k, round(k), places=6)
        self.assertEqual(round(k), 700)
        # jackknife uses max(200, nsim // 2) = 1000 simulations: 537 / 1001
        kj = self.r["jackknife_drop_n23"]["fap"] * 1001
        self.assertAlmostEqual(kj, round(kj), places=6)
        self.assertEqual(round(kj), 537)

    def test_f95_arithmetic(self):
        b = self.r["base"]
        pdp = abs(b["Pdot"]) * b["P_days"]
        self.assertAlmostEqual(b["Pdot"], 2.0 * b["c"] / b["P_days"], places=12)
        for lim in self.r["limits"]:
            f = lim["K95"] * (2.0 * math.pi / lim["N"]) ** 2 / pdp
            self.assertAlmostEqual(lim["f95"], f, places=9)
            self.assertAlmostEqual(lim["rp_over_2rt"], lim["N"] / OSC_PER_RP, places=12)
            self.assertGreater(lim["K95"], lim["K_obs"])

    def test_no_n_star(self):
        n_star = None
        for lim in sorted(self.r["limits"], key=lambda x: -x["N"]):
            if lim["f95"] < 1.0:
                n_star = lim["N"]
            else:
                break
        self.assertIsNone(n_star)
        self.assertIsNone(self.r["N_star_f_below_1"])
        self.assertTrue(all(l["f95"] > 1.0 for l in self.r["limits"]))

    def test_grading_text_numbers(self):
        # the f = 1 wobble amplitudes quoted in GRADING-precession.md
        b = self.r["base"]
        pdp = abs(b["Pdot"]) * b["P_days"]
        self.assertAlmostEqual(pdp * (13 / (2 * math.pi)) ** 2, 0.93, places=2)
        self.assertAlmostEqual(pdp * (20 / (2 * math.pi)) ** 2, 2.20, places=2)
        f = {l["N"]: l["f95"] for l in self.r["limits"]}
        self.assertTrue(1.6 < min(f[n] for n in (13.0, 16.0, 20.0, 25.0, 30.0)))
        self.assertTrue(max(f[n] for n in (13.0, 16.0, 20.0, 25.0, 30.0)) < 2.2)
        self.assertTrue(5.0 < min(f[n] for n in (6.0, 8.0, 10.0)))

    def test_limits_csv_matches_json(self):
        with open(os.path.join(RES, "limits.csv"), newline="") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(len(rows), len(self.r["limits"]))
        for row, lim in zip(rows, self.r["limits"]):
            self.assertAlmostEqual(float(row["N_orbits"]), lim["N"], places=6)
            self.assertAlmostEqual(float(row["K95_days"]), lim["K95"], places=3)
            self.assertAlmostEqual(float(row["f95"]), lim["f95"], places=3)

    def test_crosscheck_timings(self):
        rj_path = os.path.join(HERE, "results", "v0.1.0", "results.json")
        tim_path = os.path.join(HERE, "timings_29.csv")
        if not (os.path.exists(rj_path) and os.path.exists(tim_path)):
            self.skipTest("results/v0.1.0/results.json or timings_29.csv not present")
        with open(rj_path) as fh:
            rj = json.load(fh)
        ref = {int(e["n"]): float(e["t"]) for e in rj["graded"]["t2_full_baseline"]["residuals_steady"]}
        with open(tim_path, newline="") as fh:
            tim = {int(r["n"]): float(r["t_mjd"]) for r in csv.DictReader(fh)}
        self.assertEqual(len(tim), 29)
        self.assertEqual(set(ref), set(tim))
        for n, t in tim.items():
            self.assertAlmostEqual(ref[n], t, places=6)


if __name__ == "__main__":
    unittest.main()
