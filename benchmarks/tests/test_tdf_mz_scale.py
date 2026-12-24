import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tdf_mz_scale"))
import run

try:
    import summarize
except ModuleNotFoundError:
    summarize = None


class PlanTests(unittest.TestCase):
    def test_runs_already_seen_are_left_out(self):
        text = (run.HERE / "runs.json").read_text()
        self.assertNotIn("5min_50ng_Condition_A_REP1", text.replace("250pg", ""))
        self.assertNotIn("12p5ng", text)

    def test_only_the_scale_differs_between_arms(self):
        for name in ("pro_k562", "ultra2_dia_5min", "lfq_pro2"):
            left, right = (run.config(run.entry(run.plan(), name), scale, 15, Path("f"), [Path("d")])
                           for scale in ("linear", "calibrated"))
            self.assertEqual(left.pop("bruker_config"), {"mz_scale": "linear"})
            self.assertEqual(right.pop("bruker_config"), {"mz_scale": "calibrated"})
            self.assertEqual(left, right)


@unittest.skipIf(summarize is None, "needs numpy and pyarrow")
class RuleTests(unittest.TestCase):
    def test_a_loss_needs_two_percent_or_an_interval_below_zero(self):
        self.assertTrue(summarize.is_loss(10000, 9799, [-300, 10]))
        self.assertTrue(summarize.is_loss(10000, 9949, [-90, -1]))
        self.assertFalse(summarize.is_loss(10000, 9949, [-90, 1]))
        self.assertFalse(summarize.is_loss(10000, 9950, [-90, -1]))

    def test_one_loss_at_one_window_fails(self):
        good = {w: (10000, 10100, [1, 200]) for w in (20, 15, 10)}
        rule = summarize.psm_rule({"a": good, "b": {**good, 15: (10000, 9920, [-150, -50])}}, [20, 15, 10])
        self.assertFalse(rule["condition_1"])
        self.assertTrue(rule["condition_2"])
        self.assertEqual(rule["losses"], [("b", 15)])

    def test_small_runs_do_not_decide(self):
        good, small = {20: (9000, 9100, [0, 1])}, {20: (4999, 1, [-9, -8])}
        self.assertEqual(summarize.psm_rule({"a": good, "b": small}, [20])["deciding"], ["a"])

    def test_interval_is_zero_for_equal_searches_and_positive_for_a_better_one(self):
        rng = summarize.np.random.default_rng(1)
        decoy = summarize.np.arange(3000) % 4 == 0
        table = {"scannr": [str(i) for i in range(3000)], "is_decoy": decoy}
        poor = {**table, "sage_discriminant_score": rng.normal(summarize.np.where(decoy, 0, 2), 1)}
        good = {**table, "sage_discriminant_score": rng.normal(summarize.np.where(decoy, 0, 5), 1)}
        self.assertEqual(summarize.paired_interval(poor, poor, 50, 1), [0, 0])
        self.assertGreater(summarize.paired_interval(poor, good, 50, 1)[0], 0)

    def test_quantification_of_exact_ratios(self):
        values = {("HUMAN", str(i), None): [100.0 + i, 200.0 + 2 * i, 100.0 + i, 100.0 + i] for i in range(9)}
        values |= {("YEAST", str(i), None): [50.0, 100.0, 25.0, 25.0] for i in range(5)}
        result = summarize.quantification(values, 2, {"HUMAN": 0, "YEAST": -1})
        self.assertAlmostEqual(result["ratio_error"], 0)
        self.assertAlmostEqual(result["cv"], 0)

    def test_complete_needs_every_file_one_species_and_one_percent(self):
        row = {"proteins": "HUMAN_sp|A", "is_decoy": False, "q_value": 0.01, "intensity": 2.0, "charge": None}
        rows = [{**row, "peptide": "A", "filename": f} for f in "xy"]
        rows += [{**row, "peptide": "B", "filename": "x"}]
        rows += [{**row, "peptide": "C", "filename": f, "proteins": "HUMAN_sp|A;YEAST_sp|B"} for f in "xy"]
        rows += [{**row, "peptide": "D", "filename": f, "q_value": 0.02} for f in "xy"]
        self.assertEqual(list(summarize.complete(rows, ["x", "y"])), [("HUMAN", "A", None)])


if __name__ == "__main__":
    unittest.main()
