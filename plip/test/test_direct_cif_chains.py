"""Integration tests for experimental direct-mmCIF chain selection."""

import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from openbabel import pybel


ROOT = Path(__file__).resolve().parents[2]
CIF = ROOT / "plip" / "test" / "cif" / "1BE9.cif"


class DirectCifChainsTests(unittest.TestCase):
    def run_plip(self, *selection):
        with tempfile.TemporaryDirectory() as tmp:
            result = subprocess.run(
                [
                    sys.executable, "-m", "plip.plipcmd",
                    "-f", str(CIF),
                    *selection,
                    "-x", "-t",
                    "-o", tmp,
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=180,
            )
            self.assertEqual(
                result.returncode,
                0,
                f"PLIP failed:\nSTDOUT:\n{result.stdout}"
                f"\nSTDERR:\n{result.stderr}",
            )

            xml_path = Path(tmp) / "1BE9_report.xml"
            txt_path = Path(tmp) / "1BE9_report.txt"
            self.assertTrue(xml_path.is_file(), "Missing XML report")
            self.assertTrue(txt_path.is_file(), "Missing text report")

            return ET.parse(xml_path).getroot()

    def test_chain_pair_matches_peptide_selection(self):
        self.assertTrue(CIF.is_file(), f"Missing fixture: {CIF}")

        chains_report = self.run_plip("--chains", "[[A], [B]]")
        peptide_report = self.run_plip("--peptides", "B")

        self.assertEqual(chains_report.findtext("filetype"), "MCIF")

        chains_sites = chains_report.findall("bindingsite")
        peptide_sites = peptide_report.findall("bindingsite")
        self.assertEqual(len(chains_sites), 1)
        self.assertEqual(len(peptide_sites), 1)

        chain_site = chains_sites[0]
        peptide_site = peptide_sites[0]

        expected_members = {
            "LYS:B:1", "GLN:B:2", "THR:B:3",
            "SER:B:4", "VAL:B:5",
        }

        def members(site):
            return {
                member.text
                for member in site.findall("identifiers/members/member")
            }

        self.assertEqual(members(chain_site), expected_members)
        self.assertEqual(members(chain_site), members(peptide_site))

        def hydrophobic_contacts(site):
            return site.findall(
                "interactions/hydrophobic_interactions/"
                "hydrophobic_interaction"
            )

        contacts = hydrophobic_contacts(chain_site)
        self.assertTrue(contacts, "Expected hydrophobic contacts")

        # Read the input independently to check the reported Open Babel IDs.
        molecule = next(pybel.readfile("mcif", str(CIF)))
        obmol = molecule.OBMol

        for contact in contacts:
            self.assertEqual(contact.findtext("reschain"), "A")
            self.assertEqual(contact.findtext("reschain_lig"), "B")

            for index_tag, chain, coords_tag in (
                ("protcarbonidx", "A", "protcoo"),
                ("ligcarbonidx", "B", "ligcoo"),
            ):
                atom_id = int(contact.findtext(index_tag))
                atom = obmol.GetAtom(atom_id)
                self.assertIsNotNone(atom, f"Missing input atom {atom_id}")
                self.assertEqual(atom.GetAtomicNum(), 6)

                residue = atom.GetResidue()
                self.assertIsNotNone(residue)
                self.assertEqual(residue.GetChain(), chain)

                reported = contact.find(coords_tag)
                self.assertIsNotNone(reported)
                for actual, axis in zip(
                    (atom.GetX(), atom.GetY(), atom.GetZ()),
                    ("x", "y", "z"),
                ):
                    self.assertAlmostEqual(
                        actual,
                        float(reported.findtext(axis)),
                        delta=0.002,
                    )

        def contact_ids(site):
            return {
                (
                    int(c.findtext("protcarbonidx")),
                    int(c.findtext("ligcarbonidx")),
                )
                for c in hydrophobic_contacts(site)
            }

        self.assertEqual(contact_ids(chain_site), contact_ids(peptide_site))


if __name__ == "__main__":
    unittest.main()

