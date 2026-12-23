import json
import sys
import tempfile
import unittest
from pathlib import Path

DIRECTORY = Path(__file__).resolve().parents[1] / "peak_picking_v2"
sys.path.insert(0, str(DIRECTORY))
import run_v2

PROTOCOL = run_v2.load(DIRECTORY / "protocol.json", DIRECTORY / "datasets.json")


class ProtocolV2Tests(unittest.TestCase):
    def test_every_family_has_a_role_set(self):
        roles = {}
        for d in PROTOCOL["datasets"].values():
            roles.setdefault(d["family"], set()).add(d["role"])
        self.assertEqual(roles["sciex_tof"], {"tuning", "held_out"})
        self.assertEqual(roles["waters_tof"], {"tuning", "held_out"})
        self.assertEqual(roles["orbitrap"], {"tuning", "held_out"})
        self.assertEqual(roles["bruker_qtof"], {"report_only"})

    def test_tuning_arms_stay_on_tuning_data(self):
        for name, data in PROTOCOL["datasets"].items():
            arms = run_v2.arms_for(PROTOCOL, name)
            tuning = [a for a in arms if PROTOCOL["arms"][a]["status"] == "tuning"]
            self.assertEqual(bool(tuning), data["role"] == "tuning", name)
            self.assertIn("local_maximum", arms)

    def test_stored_centroids_only_for_orbitrap(self):
        for name, data in PROTOCOL["datasets"].items():
            self.assertEqual("stored_centroids" in run_v2.arms_for(PROTOCOL, name),
                             data["family"] == "orbitrap", name)

    def test_cwt_grid_expands(self):
        cwt = [a for a in PROTOCOL["arms"] if a.startswith("cwt_paper_")]
        self.assertEqual(len(cwt), 12)
        self.assertIn("peakSpace=0.01", PROTOCOL["arms"]["cwt_paper_snr1_peakSpace0.01_centroidtrue"]["picker"])

    def test_multiplicity_count(self):
        self.assertEqual(PROTOCOL["multiplicity"]["tests"], 42)

    def test_entrapment_database(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "a.fasta").write_text(">sp|P1|A_HUMAN x\nPEPTIDEK\n")
            (d / "e.fasta").write_text(">sp|Q9|B_ARATH y\nKEDITPEP\n>plain\nAAAK\n")
            out = run_v2.database({"a": d / "a.fasta", "arabidopsis": d / "e.fasta"}, "a", d)
            text = out.read_text()
            self.assertIn(">sp|P1|A_HUMAN x", text)
            self.assertIn(">sp|ENTRAP_Q9|B_ARATH y", text)
            self.assertIn(">ENTRAP_plain", text)


    def test_selected_by_family_reaches_its_own_family_only(self):
        protocol = json.loads((DIRECTORY / "protocol.json").read_text())
        grid = protocol["grids"]["segment"]
        grid["selected_by_family"] = {"orbitrap": {"merge": 0.5, "snr": 0, "minSamples": 3},
                                      "sciex_tof": {"merge": 0.5, "snr": 0, "minSamples": 1}}
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "protocol.json"
            p.write_text(json.dumps(protocol))
            loaded = run_v2.load(p, DIRECTORY / "datasets.json")
        qe = run_v2.arms_for(loaded, "qe_heldout")
        sciex = run_v2.arms_for(loaded, "sciex6600_heldout")
        waters = run_v2.arms_for(loaded, "synaptxs_heldout")
        self.assertIn("segment_merge0.5_snr0_minSamples3", qe)
        self.assertNotIn("segment_merge0.5_snr0_minSamples1", qe)
        self.assertIn("segment_merge0.5_snr0_minSamples1", sciex)
        self.assertFalse([a for a in waters if a.startswith("segment")])
        tuning = run_v2.arms_for(loaded, "qe_tuning")
        self.assertEqual(len([a for a in tuning if a.startswith("segment")]), 12)


    def test_fast_mad_bootstrap_equals_the_expanded_form(self):
        import numpy as np
        import adoption
        rng = np.random.default_rng(7)
        for trial in range(30):
            n = int(rng.integers(1, 60))
            groups = [np.round(rng.normal(0, 3, int(rng.integers(1, 12))), int(rng.integers(0, 3)))
                      for _ in range(n)]
            slow = adoption.mad_and_se_slow(groups, 50, np.random.default_rng(trial))
            fast = adoption.mad_and_se(groups, 50, np.random.default_rng(trial))
            self.assertTrue(slow == fast or (np.isnan(slow[1]) and np.isnan(fast[1])), (trial, slow, fast))


if __name__ == "__main__":
    unittest.main()
