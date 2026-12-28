"""End-to-end chain-selection regression using the 1COS mmCIF fixture."""

import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from openbabel import pybel


ROOT = Path(__file__).resolve().parents[2]
CIF = ROOT / "plip" / "test" / "cif" / "1COS.cif"

# Open Babel identifiers observed for this fixture, not author numbering.
SEQUENCE = (
    "GLU TRP GLU ALA LEU GLU LYS LYS LEU ALA ALA LEU GLU SER "
    "LYS LEU GLN ALA LEU GLU LYS LYS LEU GLU ALA LEU GLU HIS GLY"
).split()
EXPECTED_MEMBERS = {
    f"{name}:B:{number}"
    for number, name in enumerate(SEQUENCE, start=2)
}


class DirectCif1COSChainsTests(unittest.TestCase):
    def run_plip(self, chains):
        with tempfile.TemporaryDirectory(prefix="plip_1cos_") as tmp:
            result = subprocess.run(
                [
                    sys.executable, "-m", "plip.plipcmd",
                    "-f", str(CIF),
                    "--chains", chains,
                    "-x", "-t",
                    "-o", tmp,
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=180,
            )
            output = f"STDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
            self.assertEqual(result.returncode, 0, output)

            xml_path = Path(tmp) / "1COS_report.xml"
            txt_path = Path(tmp) / "1COS_report.txt"
            self.assertTrue(xml_path.is_file(), f"Missing XML report\n{output}")
            self.assertTrue(txt_path.is_file(), f"Missing text report\n{output}")
            return ET.parse(xml_path).getroot()

    def check_report(self, report, receptor_chains, obmol):
        self.assertEqual(report.findtext("filetype"), "MCIF")
        sites = report.findall("bindingsite")
        self.assertEqual(len(sites), 1)
        site = sites[0]

        self.assertEqual(site.findtext("identifiers/ligtype"), "PEPTIDE")
        self.assertEqual(site.findtext("identifiers/chain"), "B")

        members = [
            member.text
            for member in site.findall("identifiers/members/member")
        ]
        self.assertEqual(len(members), len(EXPECTED_MEMBERS))
        self.assertEqual(set(members), EXPECTED_MEMBERS)

        # Inspect every reported interaction, not just interacting_chains.
        interactions = site.find("interactions")
        self.assertIsNotNone(interactions)

        # The uploaded 1COS reports contain no metal complexes. Metal
        # interactions have different partner semantics and need their own test.
        self.assertFalse(interactions.findall("metal_complexes/metal_complex"))

        for section in interactions:
            for interaction in section:
                with self.subTest(
                    section=section.tag,
                    interaction=interaction.attrib.get("id"),
                ):
                    self.assertIn(
                        interaction.findtext("reschain"), receptor_chains
                    )
                    self.assertEqual(
                        interaction.findtext("reschain_lig"), "B"
                    )

        contacts = interactions.findall(
            "hydrophobic_interactions/hydrophobic_interaction"
        )
        self.assertTrue(contacts, "Expected hydrophobic contacts")

        pairs = set()
        for contact in contacts:
            pair = (
                int(contact.findtext("protcarbonidx")),
                int(contact.findtext("ligcarbonidx")),
            )
            pairs.add(pair)

            # Check reported Open Babel IDs against a fresh input read.
            for index_tag, chain_tag, number_tag, coords_tag in (
                ("protcarbonidx", "reschain", "resnr", "protcoo"),
                ("ligcarbonidx", "reschain_lig", "resnr_lig", "ligcoo"),
            ):
                atom_id = int(contact.findtext(index_tag))
                self.assertGreater(atom_id, 0)
                self.assertLessEqual(atom_id, obmol.NumAtoms())
                atom = obmol.GetAtom(atom_id)
                self.assertIsNotNone(atom)
                self.assertEqual(atom.GetAtomicNum(), 6)

                residue = atom.GetResidue()
                self.assertIsNotNone(residue)
                self.assertEqual(residue.GetChain(), contact.findtext(chain_tag))
                self.assertEqual(
                    residue.GetNum(), int(contact.findtext(number_tag))
                )

                coords = contact.find(coords_tag)
                self.assertIsNotNone(coords)
                for actual, axis in zip(
                    (atom.GetX(), atom.GetY(), atom.GetZ()),
                    ("x", "y", "z"),
                ):
                    self.assertAlmostEqual(
                        actual, float(coords.findtext(axis)), delta=0.002
                    )

        self.assertEqual(
            {contact.findtext("reschain") for contact in contacts},
            receptor_chains,
        )
        self.assertEqual(len(pairs), len(contacts), "Duplicate contact pairs")
        return pairs

    def test_receptor_selection_and_combined_contacts(self):
        self.assertTrue(CIF.is_file(), f"Missing fixture: {CIF}")

        reports = {
            "A": self.run_plip("[[A], [B]]"),
            "C": self.run_plip("[[C], [B]]"),
            "AC": self.run_plip("[[A, C], [B]]"),
        }

        # These IDs are Open Babel input indices, not necessarily CIF atom IDs.
        molecule = next(pybel.readfile("mcif", str(CIF)))
        obmol = molecule.OBMol

        pairs_a = self.check_report(reports["A"], {"A"}, obmol)
        pairs_c = self.check_report(reports["C"], {"C"}, obmol)
        pairs_ac = self.check_report(reports["AC"], {"A", "C"}, obmol)

        self.assertEqual(pairs_ac, pairs_a | pairs_c)


if __name__ == "__main__":
    unittest.main()
