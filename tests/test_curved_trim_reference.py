"""Checks of the independent trim reference tool itself."""
import importlib.util
import json
import math
import struct
import subprocess
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / "tools" / "curved_trim_transition_reference.py"
DUMPS = ROOT / "docs" / "evidence" / "curved-trim-correspondence-dump-v3"
spec = importlib.util.spec_from_file_location("trim_reference", TOOL)
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)
sys.path.insert(0, str(ROOT / "tools"))
import u_edge_knotted_reference as uref  # noqa: E402
import mixed_axis_reference as mref  # noqa: E402


class Angle(unittest.TestCase):
    def test_known_angles_are_bounded_from_above(self):
        self.assertEqual(ref.angle_upper_deg([F(1), 0, 0], [F(3), 0, 0]), 0)
        # tan(45) = 1 bounds 45 degrees by 180 / pi.
        x = ref.angle_upper_deg([F(1), 0, 0], [F(1), F(1), 0])
        self.assertTrue(45 < x < F(573, 10))
        self.assertEqual(ref.angle_upper_deg([F(1), 0, 0], [0, F(1), 0]), 90)
        # Unoriented tangent planes: antiparallel normals agree.
        self.assertEqual(ref.angle_upper_deg([F(1), 0, 0], [F(-2), 0, 0]), 0)

    def test_sine_is_not_an_upper_bound_near_the_gate(self):
        # Rational rotation just above 0.1 degree: tan(t/2) = h.
        h = F(math.tan(math.radians(0.1) / 2)) * (1 + F(1, 10**7))
        c, s = (1 - h * h) / (1 + h * h), 2 * h / (1 + h * h)
        sine_deg = float(s) * 180 / math.pi
        self.assertLess(sine_deg, 0.1)
        upper = ref.angle_upper_deg([F(1), 0, 0], [c, s, 0])
        self.assertGreater(upper, F(1, 10))
        self.assertLess(upper, F(1000003, 10**7))

    def test_tiny_angle_is_not_rounded_away(self):
        x = ref.angle_upper_deg([F(1), 0, 0], [F(1), F(1, 10**30), 0])
        self.assertGreaterEqual(x * ref.PI_LOWER, 180 * F(1, 10**30))


class Arithmetic(unittest.TestCase):
    def test_root_encloses(self):
        for x in [F(0), F(4), F(2), F(1, 3), F(10**40 + 1), F(1, 10**40)]:
            lo, hi = ref.root(x)
            self.assertTrue(lo * lo <= x <= hi * hi and hi - lo <= F(1, ref.SCALE))

    def test_basis_partition_and_derivatives(self):
        k = [F(0)] * 3 + [F(1, 3)] + [F(1)] * 3
        for t in [F(0), F(1, 7), F(1, 3), F(1)]:
            self.assertEqual(sum(ref.basis(2, k, t, 0).values()), 1)
            self.assertEqual(sum(ref.basis(2, k, t, 1).values()), 0)
        # f(t) = t has Greville coefficients and derivative one.
        g = [(k[i + 1] + k[i + 2]) / 2 for i in range(4)]
        for t in [F(1, 5), F(4, 5)]:
            self.assertEqual(sum(c * g[i] for i, c in ref.basis(2, k, t, 0).items()), t)
            self.assertEqual(sum(c * g[i] for i, c in ref.basis(2, k, t, 1).items()), 1)

    def test_printed_values_round_up(self):
        for x in [F(1, 3), F(2, 3), F(1, 10), F(10**20 + 1, 3)]:
            self.assertGreaterEqual(F(ref.up(x)), x)

    def test_printed_decimal_is_an_upper_bound_even_if_the_double_is_exact(self):
        # The double nearest 0.1 exceeds the decimal 0.1 that repr prints.
        x = F(0.1)
        self.assertLess(F(repr(0.1)), x)
        self.assertGreaterEqual(F(ref.up(x)), x)
        values = [F(1.2781666885546517e-12), F(5e-324), F(1, 10**330), F(math.nextafter(1, 0))]
        values += [F(k, 997) * F(10) ** e for k in range(1, 60) for e in (-300, -29, -8, 0, 17)]
        values += [F(float(v)) for v in values if float(v)]
        for v in values:
            shown = ref.up(v)
            self.assertGreaterEqual(F(shown), v)
            # Useful, not merely safe: within a few units in the last place.
            self.assertLessEqual(F(shown), v * (1 + F(1, 10**15)) + F(1, 10**323))
        self.assertEqual(ref.up(F(0)), "0")

    def test_unrepresentable_bounds_are_refused(self):
        for x in [F(10) ** 400, F(sys.float_info.max) * (1 + F(1, 2**60))]:
            with self.assertRaises(OverflowError):
                ref.up(x)
        with self.assertRaises(ValueError):
            ref.up(F(-1, 3))


class Retained(unittest.TestCase):
    def test_retained_dumps_reproduce_the_report(self):
        dumps = sorted(str(p) for p in DUMPS.glob("*.json"))
        self.assertGreaterEqual(len(dumps), 5)
        r = subprocess.run(
            [sys.executable, str(TOOL), "--points", "16", *dumps], capture_output=True, text=True
        )
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(json.loads(r.stdout)["ok"])

    def test_retained_report_prints_only_upper_bounds(self):
        # Recompute every metric exactly and compare the stored decimals.
        report = json.loads((DUMPS.parent / "curved-trim-correspondence-reference-v3.json").read_text())
        self.assertEqual(report["schema"], 3)
        stored = {(e["case"], e["end"]): e for e in report["edges"]}
        keys = ["position_upper_mm", "angle_upper_deg", "shape_gap_upper_per_mm"]
        seen = 0
        for path in sorted(DUMPS.glob("*.json")):
            for case in json.loads(path.read_text()):
                for s in [case["surface"]] + [e["support"] for e in case["edges"]]:
                    ref.load(s)
                for e in case["edges"]:
                    row = stored.pop((case["name"], e["end"]))
                    exact = ref.residuals(case, e, row["points"] - 1)
                    for key, x in zip(keys, exact):
                        self.assertGreaterEqual(F(row[key]), x)
                        seen += 1
        self.assertFalse(stored)
        self.assertGreaterEqual(seen, 120)

    def test_segmented_side_dumps_cover_edges_and_reproduce_the_report(self):
        root = DUMPS.parent / "corresponded-side-dump-v1"
        report = json.loads((DUMPS.parent / "corresponded-side-reference-v1.json").read_text())
        rows = iter(report["edges"])
        keys = ["position_upper_mm", "angle_upper_deg", "shape_gap_upper_per_mm"]
        records = 0
        for path in sorted(root.glob("*.json")):
            for case in json.loads(path.read_text()):
                reached = {}
                for s in [case["surface"]] + [e["support"] for e in case["edges"]]:
                    ref.load(s)
                for e in case["edges"]:
                    a, b = ref.vec(e["interval"])
                    self.assertEqual(reached.get(e["end"], 0), a)
                    self.assertLess(a, b)
                    reached[e["end"]] = b
                    row = next(rows)
                    self.assertEqual((row["case"], row["end"]), (case["name"], e["end"]))
                    fresh = ref.audit(case, e, 12)
                    self.assertTrue(fresh["bounds_dominate"] and row["bounds_dominate"])
                    # Every fourth published row is recomputed in full.
                    if records % 4 == 0:
                        for key, x in zip(keys, ref.residuals(case, e, row["points"] - 1)):
                            self.assertGreaterEqual(F(row[key]), x)
                    records += 1
                self.assertEqual(set(reached.values()), {F(1)})
        self.assertIsNone(next(rows, None))
        self.assertGreaterEqual(records, 40)

    def test_mixed_order_neighbor_dumps_reproduce_the_report(self):
        root = DUMPS.parent / "neighbor-side-dump-v1"
        report = json.loads((DUMPS.parent / "neighbor-side-reference-v1.json").read_text())
        rows = iter(report["edges"])
        mixed = set()
        for path in sorted(root.glob("*.json")):
            for case in json.loads(path.read_text()):
                for s in [case["surface"]] + [e["support"] for e in case["edges"]]:
                    ref.load(s)
                for e in case["edges"]:
                    self.assertTrue(e["one_sided"])
                    row = next(rows)
                    self.assertEqual((row["case"], row["order"]), (case["name"], e["order"]))
                    self.assertTrue(row["bounds_dominate"])
                    self.assertTrue(ref.audit(case, e, 12)["bounds_dominate"])
                    if e["order"] == 1 and "[2, 1], [1, 2]" in case["name"]:
                        # Not smoother than asked: curvature really differs.
                        self.assertGreater(float(row["shape_gap_upper_per_mm"]), 1e-3)
                for end in (0, 1):
                    mixed.add(tuple(e["order"] for e in case["edges"] if e["end"] == end))
        self.assertIsNone(next(rows, None))
        self.assertTrue({(2, 1), (1, 2), (2, 0), (0, 1), (1, 1)} <= mixed)

    def test_junction_side_matters_for_a_g2_record(self):
        case = json.loads(
            (DUMPS.parent / "neighbor-side-dump-v1" / "mixed.json").read_text()
        )[0]
        e = case["edges"][0]
        self.assertEqual((e["order"], e["one_sided"]), (2, True))
        ref.load(case["surface"])
        ref.load(e["support"])
        self.assertTrue(ref.audit(case, e, 8)["bounds_dominate"])
        e["one_sided"] = False
        self.assertFalse(ref.audit(case, e, 8)["bounds_dominate"])

    def test_knotted_side_dump_reproduces_the_report_and_its_lines(self):
        case_list = json.loads(
            (DUMPS.parent / "knotted-side-dump-v1" / "genuine.json").read_text()
        )
        report = json.loads((DUMPS.parent / "knotted-side-reference-v1.json").read_text())
        rows, lines = iter(report["edges"]), iter(report["lines"])
        for case in case_list:
            for s in [case["surface"]] + [e["support"] for e in case["edges"]]:
                ref.load(s)
            # Four different faces, each with one inner knot of its own.
            self.assertEqual({len(e["support"]["U"]) for e in case["edges"]}, {9})
            for e in case["edges"]:
                row = next(rows)
                self.assertEqual((row["case"], row["order"]), (case["name"], e["order"]))
                self.assertTrue(row["bounds_dominate"])
            for n in case["lines"]:
                self.assertEqual(next(lines), ref.audit_line(case, n, 16))
        self.assertIsNone(next(rows, None))
        self.assertIsNone(next(lines, None))
        # Claiming one derivative more at the C1 junction line is detected.
        case, n = case_list[0], case_list[0]["lines"][2]
        self.assertEqual(n["continuity"], 1)
        n["continuity"] = 2
        self.assertFalse(ref.audit_line(case, n, 4)["derivatives_equal"])

    def test_u_edge_dump_and_its_alterations(self):
        folder = DUMPS.parent / "u-edge-knotted-dump-v1"
        report = json.loads((DUMPS.parent / "u-edge-knotted-reference-v1.json").read_text())
        self.assertTrue(report["ok"])
        cases = [c for p in sorted(folder.glob("*.json")) for c in json.loads(p.read_text())]
        self.assertEqual(len(report["edges"]), sum(len(c["edges"]) for c in cases))
        orders = {(e["edge"], e["order"]) for e in report["edges"]}
        self.assertEqual(orders, {("U", 0), ("U", 1), ("U", 2), ("V", 1)})
        # One case has asymmetric domains of the candidate and of every face.
        case = next(c for c in cases if "asymmetric" in c["name"])
        ref.load(case["candidate"])
        ends = [[case["candidate"][k][i] for i in (0, -1)] for k in "UV"]
        self.assertEqual(ends, [[3, F(7, 2)], [-2, 6]])
        for e in case["edges"]:
            ref.load(e["support"])
            s = e["support"]
            self.assertEqual([s["U"][0], s["U"][-1], s["V"][0], s["V"][-1]], [2, 6, -1, -F(3, 4)])
        text = json.dumps(next(c for c in cases if c["name"].startswith("unequal [[")))
        edges, lines, rails = uref.audit(json.loads(text), 4)
        self.assertTrue(rails["ok"] and all(e["bounds_dominate"] for e in edges))
        self.assertTrue(all(n["derivatives_equal"] for n in lines))
        # Read as a V edge, the same record does not match its face.
        case = json.loads(text)
        del case["edges"][0]["edge"]
        self.assertFalse(uref.audit(case, 4)[0][0]["bounds_dominate"])
        # A locked boundary moved by 1e-6 mm, far from both corners.
        case = json.loads(text)
        s = case["candidate"]
        ref.load(s)
        nu = len(s["U"]) - s["pu"] - 1
        k = 3 * (nu * ((len(s["V"]) - s["pv"] - 1) // 2)) + 2
        z = struct.unpack(">d", bytes.fromhex(s["poles"][k]))[0]
        s["poles"][k] = struct.pack(">d", z + 1e-6).hex()
        self.assertFalse(uref.audit(case, 1)[2]["ok"])

    def test_mixed_axis_dump_and_its_alterations(self):
        folder = ROOT / "docs/evidence/mixed-axis-dump-v1"
        names = ["compatible", "exchanged", "lower_offsets", "near_gate", "near_knots", "orders", "redundant", "refused", "three_sources"]
        self.assertEqual(sorted(p.stem for p in folder.iterdir()), names)
        report = json.loads((ROOT / "docs/evidence/mixed-axis-reference-v1.json").read_text())
        self.assertTrue(report["ok"])
        counts = {k: len(v) for k, v in report.items() if isinstance(v, list)}
        self.assertEqual(
            counts, {
                "edges": 80,
                "lines": 40,
                "rails": 10,
                "corners": 40,
                "weights": 10,
                "budgets": 10,
                "line_spreads": 10,
                "refusals": 7,
            },

        )
        for e in report["edges"]:
            if e["order"] >= 1:
                self.assertLess(float(e["angle_upper_deg"]), 0.1)
            if e["order"] == 2:
                self.assertLess(float(e["shape_gap_upper_per_mm"]), 1e-7)

        def fresh(name="compatible"):
            return json.loads((folder / f"{name}.json").read_text())

        one = mref.report(fresh(), 2)
        self.assertTrue(one["ok"])
        retained = [c for c in report["corners"] if c["case"] == "compatible"]
        self.assertEqual(one["corners"], retained)
        # One pole next to two edges moves by 1e-7 mm: the (1, 1) twist pole.
        case = fresh()
        n = len(case[0]["surface"]["ku"]) - case[0]["surface"]["pu"] - 1
        k = 3 * (n + 1) + 2
        value = struct.unpack(">d", bytes.fromhex(case[0]["surface"]["poles"][k]))[0]
        case[0]["surface"]["poles"][k] = struct.pack(">d", value + 1e-7).hex()
        two = mref.report(case, 2)
        self.assertEqual([c["ok"] for c in two["corners"]], [False, True, True, True])
        # A weight that no longer continues the candidate.
        case = fresh()
        k = case[0]["surface"]["weights"]
        value = struct.unpack(">d", bytes.fromhex(k[5 * n + 5]))[0]
        k[5 * n + 5] = struct.pack(">d", value * (1 + 1e-10)).hex()
        self.assertFalse(mref.report(case, 2)["weights"][0]["ok"])
        # The term of the deciding pole alone, as reported before, is wrong.
        case = fresh("lower_offsets")
        self.assertTrue(mref.report(case, 2)["ok"])
        for c, x in zip(case, [r for r in report["refusals"] if "lower" in r["case"]]):
            self.assertGreater(x["own_pole_term_mm"], 1.5 * x["gap_mm"][1])
            c["refused"]["gap_mm"] = x["own_pole_term_mm"]
            self.assertFalse(mref.report([c], 2)["ok"])
        # A short span that is not counted.
        case = fresh("near_knots")
        k = case[0]["surface"]["kv"]
        value = struct.unpack(">d", bytes.fromhex(k[10]))[0]
        k[10] = struct.pack(">d", math.nextafter(value, 9.0)).hex()
        ref_report = mref.report(case, 2)
        self.assertFalse(ref_report["budgets"][0]["ok"])
        # The distance from the line's name, as reported before, is half of it.
        case = fresh("three_sources")
        for c, x in zip(case, [r for r in report["line_spreads"] if r["spread"] > 1e-12]):
            self.assertEqual(c["name"], x["case"])
            self.assertAlmostEqual(x["spread"], 1.6e-12, delta=1e-15)
            self.assertAlmostEqual(x["from_line_name"], 0.8e-12, delta=1e-15)
            for s in [c["candidate"]] + [e["support"] for e in c["edges"]]:
                ref.load(s)
            self.assertTrue(mref.line_spread(c)["ok"])
            c["line_spread"] = x["from_line_name"]
            self.assertFalse(mref.line_spread(c)["ok"])
        # A refusal without its contradiction is not accepted.
        case = fresh("refused")[1]
        case["edges"] = [e for e in case["edges"] if e.get("edge") != "U"]
        self.assertFalse(mref.report([case], 2)["ok"])

    def test_a_shifted_break_in_a_dump_is_detected(self):
        path = DUMPS.parent / "corresponded-side-dump-v1" / "segments.json"
        case = json.loads(path.read_text())[0]
        e = case["edges"][0]
        e["interval"][1] = struct.pack(">d", 0.5 + 1e-6).hex()
        ref.load(case["surface"])
        ref.load(e["support"])
        self.assertFalse(ref.audit(case, e, 8)["bounds_dominate"])

    def test_a_wrong_map_in_a_dump_is_detected(self):
        case = json.loads((DUMPS / "plane.json").read_text())[0]
        e = case["edges"][0]
        e["phi_weights"][1] = e["phi_weights"][0]
        ref.load(case["surface"])
        ref.load(e["support"])
        out = ref.audit(case, e, 8)
        self.assertFalse(out["bounds_dominate"])
        self.assertGreater(float(out["position_upper_mm"]), 1.0)


if __name__ == "__main__":
    unittest.main()
