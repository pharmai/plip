"""Direct mmCIF visualization failure and endpoint tests."""

import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path


FIXTURE = (
    Path(__file__).resolve().parent / "cif" / "plip-synthetic.cif"
)
ROOT = Path(__file__).resolve().parents[2]
HAS_PYMOL = importlib.util.find_spec("pymol") is not None


@unittest.skipUnless(HAS_PYMOL, "PyMOL is not installed")
class TestDirectCifVisualizationSafety(unittest.TestCase):
    def run_child(self, script, *args):
        return subprocess.run(
            [sys.executable, "-c", script, *map(str, args)],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=60,
        )

    def test_mapping_failure_raises_and_writes_no_session(self):
        self.assertTrue(FIXTURE.is_file(), f"Missing fixture: {FIXTURE}")

        script = """
import sys
from plip.visualization import visualize
from plip import plipcmd

real_map = visualize._map_cif_atoms

def map_with_mismatch(input_atoms, pymol_atoms, *args, **kwargs):
    altered = list(input_atoms)
    atom_id, symbol, coords = altered[0]
    altered[0] = (
        atom_id, symbol, (coords[0] + 10000, coords[1], coords[2])
    )
    return real_map(altered, pymol_atoms, *args, **kwargs)

visualize._map_cif_atoms = map_with_mismatch
sys.argv = [
    "plip", "-f", sys.argv[1], "-y", "--maxthreads", "1",
    "-o", sys.argv[2],
]

try:
    plipcmd.main()
except ValueError as exc:
    if "0 PyMOL coordinate-and-element matches" in str(exc):
        print("EXPECTED_MAPPING_FAILURE", flush=True)
    else:
        raise
"""

        with tempfile.TemporaryDirectory(prefix="plip_cif_failure_") as tmp:
            result = self.run_child(script, FIXTURE, tmp)
            output = result.stdout + "\n" + result.stderr

            self.assertIn(
                "EXPECTED_MAPPING_FAILURE", output,
                f"Expected mapping exception was not caught:\n{output}",
            )
            self.assertFalse(
                list(Path(tmp).glob("*.pse")),
                "A session was written despite the mapping failure",
            )

    def test_drawn_hbond_endpoints_match_xml_report(self):
        self.assertTrue(FIXTURE.is_file(), f"Missing fixture: {FIXTURE}")

        # Observe selections at the moment PLIP asks PyMOL to draw each
        # hydrogen bond; still call the real PyMOL distance function.
        script = 'import json\nimport sys\nfrom pymol import cmd\nfrom plip import plipcmd\n\nfixture_path, output_dir, record_path = sys.argv[1:4]\nreal_distance = cmd.distance\ndrawn = []\n\ndef record_distance(name, selection1, selection2, *args, **kwargs):\n    if name == "HBonds":\n        left = [atom.id for atom in cmd.get_model(selection1).atom]\n        right = [atom.id for atom in cmd.get_model(selection2).atom]\n        drawn.append([left, right])\n    return real_distance(name, selection1, selection2, *args, **kwargs)\n\ncmd.distance = record_distance\nsys.argv = [\n    "plip", "-f", fixture_path, "-x", "-y",\n    "--maxthreads", "1", "-o", output_dir,\n]\nplipcmd.main()\n\nwith open(record_path, "w") as handle:\n    json.dump(drawn, handle)\n'

        with tempfile.TemporaryDirectory(prefix="plip_cif_endpoints_") as tmp:
            outdir = Path(tmp)
            recorded = outdir / "drawn-hbonds.json"
            result = self.run_child(script, FIXTURE, outdir, recorded)
            output = result.stdout + "\n" + result.stderr

            self.assertEqual(result.returncode, 0, output)
            self.assertTrue(recorded.is_file(), f"No endpoint record:\n{output}")

            xml_path = outdir / f"{FIXTURE.stem}_report.xml"
            self.assertTrue(xml_path.is_file(), f"No XML report:\n{output}")
            sessions = list(outdir.glob("*.pse"))
            self.assertEqual(len(sessions), 1, f"Sessions: {sessions}")
            self.assertGreater(sessions[0].stat().st_size, 0)

            root = ET.parse(xml_path).getroot()
            bonds = root.findall(".//hydrogen_bond")
            self.assertTrue(bonds, "No hydrogen bonds in XML report")

            reported_pairs = []
            for bond in bonds:
                donor = bond.findtext("donoridx")
                acceptor = bond.findtext("acceptoridx")
                self.assertIsNotNone(donor, ET.tostring(bond, encoding="unicode"))
                self.assertIsNotNone(acceptor, ET.tostring(bond, encoding="unicode"))
                reported_pairs.append(tuple(sorted((int(donor), int(acceptor)))))

            drawn_pairs = []
            for left, right in json.loads(recorded.read_text()):
                self.assertEqual(len(left), 1, f"First endpoint: {left}")
                self.assertEqual(len(right), 1, f"Second endpoint: {right}")
                drawn_pairs.append(tuple(sorted((left[0], right[0]))))

            self.assertEqual(
                Counter(drawn_pairs),
                Counter(reported_pairs),
                "Drawn hydrogen-bond endpoints differ from the XML report",
            )


if __name__ == "__main__":
    unittest.main()
