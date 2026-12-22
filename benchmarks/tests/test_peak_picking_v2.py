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


if __name__ == "__main__":
    unittest.main()
