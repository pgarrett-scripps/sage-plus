import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "lfq_window"


def load(name):
    spec = importlib.util.spec_from_file_location(f"lfq_window_{name}", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


run = load("run")
RUNS = json.loads((HERE / "runs.json").read_text())
try:
    summarize = load("summarize")
except ModuleNotFoundError:
    summarize = None


class PlanTests(unittest.TestCase):
    def test_only_the_lfq_settings_differ_between_arms(self):
        for name, data in (RUNS["deciding"] | RUNS["reported"]).items():
            left, right = (run.config(data, arm, Path("f"), Path("e"), [Path("d")])
                           for arm in ({}, {"ppm_tolerance": 7}))
            self.assertEqual(left.pop("quant")["lfq_settings"], {"mbr": True}, name)
            self.assertEqual(right.pop("quant")["lfq_settings"], {"mbr": True, "ppm_tolerance": 7})
            self.assertEqual(left, right)

    def test_tuning_runs_do_not_decide(self):
        self.assertNotIn("Ultra2", json.dumps(RUNS["deciding"]))

    def test_fasta_holds_only_the_species_of_the_sample(self):
        with tempfile.TemporaryDirectory() as folder:
            source, target = Path(folder, "in"), Path(folder, "out")
            source.write_text(">sp|A|A_HUMAN x_YEAST\nAAA\n>sp|B|B_YEAST\nCCC\nDDD\n>sp|C|C_ECOLI\nEEE\n")
            run.species_fasta(source, ["HUMAN", "ECOLI"], target)
            self.assertEqual(target.read_text(), ">sp|A|A_HUMAN x_YEAST\nAAA\n>sp|C|C_ECOLI\nEEE\n")


def rows(species, count, intensity, file, confirmed=True, start=0, q=0.001):
    return [{"key": (species, f"P{species}{i}", None), "filename": file, "intensity": intensity,
             "ms2_confirmed": confirmed, "extraction_q_value": q} for i in range(start, start + count)]


@unittest.skipIf(summarize is None, "needs numpy and pyarrow")
class RuleTests(unittest.TestCase):
    data = {"A": ["a1", "a2"], "B": ["b1", "b2"], "ecoli": ["e"], "species": ["HUMAN", "YEAST", "ECOLI"],
            "expected_log2_b_over_a": {"HUMAN": 0, "YEAST": -1, "ECOLI": 2}}
    bootstrap = {"replicates": 200, "seed": 1}

    def mixture(self, count, start=0, yeast=0.5):
        found = []
        for species, factor in (("HUMAN", 1), ("YEAST", yeast), ("ECOLI", 4)):
            for file in "a1", "a2", "b1", "b2":
                found += rows(species, count, 8.0 * (factor if file[0] == "b" else 1), file, start=start)
        return found

    def test_species(self):
        self.assertEqual(summarize.species_of("sp|A|A_HUMAN;sp|B|B_HUMAN"), "HUMAN")
        self.assertIsNone(summarize.species_of("sp|A|A_HUMAN;sp|B|B_ARATH"))

    def test_equal_arms_pass_with_no_error(self):
        found = self.mixture(500)
        cell = summarize.compare(self.data, found, found, self.bootstrap)
        self.assertEqual(cell["complete"], [1500, 1500])
        self.assertAlmostEqual(cell["common"][1]["ratio_error"], 0)
        self.assertTrue(all(cell["checks"].values()))

    def test_a_loss_and_a_wrong_gain_are_seen(self):
        cell = summarize.compare(self.data, self.mixture(500), self.mixture(480), self.bootstrap)
        self.assertFalse(cell["checks"]["1"])
        wrong = self.mixture(500) + self.mixture(100, start=500, yeast=2)
        cell = summarize.compare(self.data, self.mixture(500), wrong, self.bootstrap)
        self.assertEqual(cell["gained"]["precursors"], 300)
        self.assertFalse(cell["checks"]["4"])

    def test_false_transfers(self):
        base = self.mixture(500) + rows("HUMAN", 50, 1.0, "e", confirmed=False)
        more = base + rows("HUMAN", 20, 1.0, "e", confirmed=False, start=50, q=0.5)
        cell = summarize.compare(self.data, base, more, self.bootstrap)
        self.assertEqual(cell["false_transfers"]["q_value"]["share"], [0.05, 0.07])
        self.assertEqual(cell["false_transfers"]["extraction_q_value"]["share"], [0.05, 0.05])
        self.assertFalse(cell["checks"]["5"])
        self.assertEqual([summarize.transfer_limit(x) for x in (0.01, 0.08, 0.4)], [0.005, 0.008, 0.01])

    def test_a_saturated_set_is_not_usable(self):
        full = self.mixture(500) + rows("HUMAN", 500, 1.0, "e", confirmed=False)
        full += rows("YEAST", 500, 1.0, "e", confirmed=False)
        cell = summarize.compare(self.data, full, full, self.bootstrap)
        self.assertIsNone(cell["false_transfers"]["decided_by"])
        self.assertNotIn("5", cell["checks"])

    def test_verdict_needs_every_set_and_three_usable(self):
        good = {"complete": [2000, 2100], "checks": {"1": True, "3": True, "5": True, "6": True}}
        sets = {name: {"wide": good} for name in RUNS["deciding"]}
        self.assertTrue(summarize.verdict(RUNS, sets, "wide")["passes_1_to_6"])
        blind = good | {"checks": {"1": True, "3": True, "6": True}}
        tof_only = {n: {"wide": good if RUNS["deciding"][n]["analyzer"] == "tof" else blind} for n in RUNS["deciding"]}
        self.assertFalse(summarize.verdict(RUNS, tof_only, "wide")["passes_1_to_6"])
        self.assertFalse(summarize.verdict(RUNS, sets | {"fusion": {"wide": None}}, "wide")["passes_1_to_6"])
        del sets["astral"]
        self.assertFalse(summarize.verdict(RUNS, sets, "wide")["passes_1_to_6"])


if __name__ == "__main__":
    unittest.main()
