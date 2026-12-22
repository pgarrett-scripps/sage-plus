import json
import sys
import tempfile
import unittest
from pathlib import Path

DIRECTORY = Path(__file__).resolve().parents[1] / "peak_picking"
sys.path.insert(0, str(DIRECTORY))
import run

try:
    import numpy as np
    import summarize
except ModuleNotFoundError:
    np = None

PROTOCOL = run.load_protocol(DIRECTORY / "protocol.json")


class ProtocolTests(unittest.TestCase):
    def test_one_tuning_dataset_and_two_held_out(self):
        roles = sorted(d["role"] for d in PROTOCOL["datasets"].values())
        self.assertEqual(roles, ["held_out", "held_out", "tuning"])

    def test_a_tuning_arm_cannot_reach_held_out_data(self):
        protocol = json.loads(json.dumps(PROTOCOL))
        protocol["arms"]["candidate"] = {"converter": "msconvert", "picker": "x", "status": "tuning"}
        for name, data in protocol["datasets"].items():
            self.assertEqual("candidate" in run.arms_for(protocol, name), data["role"] == "tuning")
        protocol["arms"]["candidate"]["status"] = "fixed"
        for name in protocol["datasets"]:
            self.assertIn("candidate", run.arms_for(protocol, name))

    def load(self, **grid):
        protocol = json.loads((DIRECTORY / "protocol.json").read_text())
        protocol["grids"]["gaussian"].update(grid)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "protocol.json"
            path.write_text(json.dumps(protocol))
            return run.load_protocol(path)

    def test_a_grid_is_tuned_whole_and_then_fixed_at_one_setting(self):
        setting = {"snr": 1, "valley": 0.9, "intensity": "area"}
        arms = self.load(status="tuning", selected=None)["arms"]
        self.assertEqual(sum(name.startswith("gaussian") for name in arms), 18)
        self.assertEqual(arms["gaussian_snr1_valley0.9_intensityarea"]["picker"],
                         "peakPicking gaussian snr=1 valley=0.9 intensity=area msLevel=2-")
        fixed = self.load(status="fixed", selected=setting)
        self.assertIn("gaussian_snr1_valley0.9_intensityarea", run.arms_for(fixed, "qe_hek293"))
        self.assertEqual(sum(name.startswith("gaussian") for name in fixed["arms"]), 1)
        with self.assertRaises(ValueError):
            self.load(status="fixed", selected=None)
        with self.assertRaises(ValueError):
            self.load(status="fixed", selected={**setting, "snr": 2})

    def test_stored_centroids_run_only_where_the_file_has_them(self):
        having = [d for d in PROTOCOL["datasets"] if "stored_centroids" in run.arms_for(PROTOCOL, d)]
        self.assertEqual(having, ["qe_hek293"])

    def test_the_picker_is_the_first_filter(self):
        for arm in PROTOCOL["arms"].values():
            command = run.convert_command(arm, ["msLevel 2-"], Path("/d/a b.raw"), Path("/o"), "a_b.mzML", Path("/m"))
            filters = [command[i + 1] for i, word in enumerate(command) if word == "--filter"]
            self.assertEqual(filters, [arm["picker"], "msLevel 2-"])


@unittest.skipIf(np is None, "needs numpy: uv run --with numpy python -m unittest")
class SummaryTests(unittest.TestCase):
    def test_accepted_matches_a_hand_worked_threshold(self):
        score = np.array([5.0, 4.0, 3.0, 2.0, 1.0])
        decoy = np.array([False, False, False, True, False])
        self.assertEqual(summarize.accepted(score, decoy, 0.34), 3)
        self.assertEqual(summarize.accepted(score, decoy, 0.5), 4)
        self.assertEqual(summarize.accepted(score, decoy, 0.01), 0)

    def test_a_tied_decoy_counts_against_its_whole_group(self):
        score = np.array([2.0, 1.0, 1.0])
        self.assertEqual(summarize.accepted(score, np.array([False, False, True]), 0.99), 0)

    def arm(self, scores, decoys):
        spectra = [str(i) for i in range(len(scores))]
        table = {"filename": ["f"] * len(scores), "scannr": spectra, "sage_discriminant_score": scores,
                 "is_decoy": decoys, "peptide": spectra}
        return summarize.Arm(table, {("f", key): i for i, key in enumerate(spectra)})

    def test_bootstrap_is_zero_for_identical_arms_and_positive_for_a_better_one(self):
        rng = np.random.default_rng(1)
        decoys = np.arange(2000) % 4 == 0
        poor = rng.normal(np.where(decoys, 0, 2), 1)
        good = rng.normal(np.where(decoys, 0, 5), 1)
        same = summarize.paired_bootstrap(self.arm(poor, decoys), self.arm(poor, decoys), 2000, 0.01, 50, 1)
        self.assertEqual(same, {"psms": [0, 0], "peptides": [0, 0]})
        better = summarize.paired_bootstrap(self.arm(poor, decoys), self.arm(good, decoys), 2000, 0.01, 50, 1)
        self.assertGreater(better["psms"][0], 0)
        self.assertGreater(better["peptides"][0], 0)

    def test_arms_with_different_spectra_or_precursors_are_refused(self):
        left = {"a": (500.0, 3, True), "b": (600.0, 3, True)}
        summarize.check_same_spectra(left, {"a": (500.0, 9, True), "b": (600.0, 1, True)})
        for other in ({"a": (500.0, 3, True)}, {"a": (500.0, 3, True), "b": (600.5, 3, True)}):
            with self.assertRaises(ValueError):
                summarize.check_same_spectra(left, other)
        with self.assertRaises(ValueError):
            summarize.check_same_spectra({}, {})

    def test_spectra_reads_ids_precursors_and_profile_state(self):
        text = """<spectrum index="0" id="scan=1" defaultArrayLength="7">
<cvParam accession="MS:1000127" name="centroid spectrum" value=""/>
<cvParam accession="MS:1000744" name="selected ion m/z" value="500.25"/>
</spectrum>
<spectrum index="1" id="scan=2" defaultArrayLength="9">
<cvParam accession="MS:1000128" name="profile spectrum" value=""/>
</spectrum>
"""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "x.mzML"
            path.write_text(text)
            self.assertEqual(summarize.spectra(path), {"scan=1": (500.25, 7, True), "scan=2": (0.0, 9, False)})


if __name__ == "__main__":
    unittest.main()
