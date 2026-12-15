"""Tests for direct Open Babel CIF CLI and report integration."""

import os
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

from plip import plipcmd


class TestDirectCifDispatch(unittest.TestCase):
    def setUp(self):
        settings = patch.multiple(
            plipcmd.config,
            MAXTHREADS=1,
            PYMOL=False,
            PICS=False,
            XML=False,
            TXT=False,
        )
        settings.start()
        self.addCleanup(settings.stop)

        complex_patch = patch.object(plipcmd, "PDBComplex")
        self.complex_class = complex_patch.start()
        self.addCleanup(complex_patch.stop)

        self.mol = self.complex_class.return_value
        self.mol.ligands = []
        self.mol.interaction_sets = {}

        folder_patch = patch.object(plipcmd, "create_folder_if_not_exists")
        folder_patch.start()
        self.addCleanup(folder_patch.stop)

    def test_cif_uses_direct_loader(self):
        plipcmd.process_pdb("model.cif", "/tmp")
        self.mol.load_mmcif_openbabel.assert_called_once_with("model.cif")
        self.mol.load_pdb.assert_not_called()

    def test_mmcif_extension_is_case_insensitive(self):
        plipcmd.process_pdb("model.MMCIF", "/tmp")
        self.mol.load_mmcif_openbabel.assert_called_once_with("model.MMCIF")
        self.mol.load_pdb.assert_not_called()

    def test_pdb_still_uses_pdb_loader(self):
        plipcmd.process_pdb("model.pdb", "/tmp")
        self.mol.load_pdb.assert_called_once_with(
            "model.pdb", as_string=False
        )
        self.mol.load_mmcif_openbabel.assert_not_called()

    def test_stdin_still_uses_pdb_loader(self):
        plipcmd.process_pdb("content", "/tmp", as_string=True)
        self.mol.load_pdb.assert_called_once_with(
            "content", as_string=True
        )
        self.mol.load_mmcif_openbabel.assert_not_called()

    def test_cif_visualization_is_allowed(self):
        plipcmd.config.PYMOL = True
        # With no interaction sets, no visualization is generated, but
        # the direct loader must no longer be rejected.
        plipcmd.process_pdb("model.cif", "/tmp")
        self.mol.load_mmcif_openbabel.assert_called_once_with("model.cif")
        self.mol.load_pdb.assert_not_called()


class TestDirectCifReports(unittest.TestCase):
    def test_cli_writes_labeled_reports(self):
        value = os.environ.get("PLIP_COMPLEX_CIF")
        if not value:
            self.skipTest("Set PLIP_COMPLEX_CIF to the local model.cif")
        cif = Path(value).resolve()
        self.assertTrue(cif.is_file(), f"Fixture not found: {cif}")

        with tempfile.TemporaryDirectory(prefix="plip_cif_cli_") as tmp:
            result = subprocess.run(
                [
                    sys.executable, "-m", "plip.plipcmd",
                    "-f", str(cif), "-x", "-t", "-o", tmp,
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(
                result.returncode, 0,
                f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
            )

            prefix = cif.stem + "_report"
            xml_path = Path(tmp) / (prefix + ".xml")
            txt_path = Path(tmp) / (prefix + ".txt")
            self.assertTrue(xml_path.is_file(), "XML report not produced")
            self.assertTrue(txt_path.is_file(), "TXT report not produced")

            root = ET.parse(xml_path).getroot()
            self.assertEqual(root.findtext("filetype"), "MCIF")
            self.assertEqual(root.findtext("source_file"), str(cif))
            self.assertEqual(root.findtext("model"), "unknown")
            self.assertIn("Open Babel", root.findtext("identifier_scheme"))
            self.assertEqual(
                root.find("covlinkages").get("status"),
                "not_independently_validated",
            )
            self.assertIsNone(root.find("pdbfile"))
            self.assertIsNone(root.find("pdbfixes"))

            sites = root.findall("bindingsite")
            self.assertTrue(sites, "No binding sites in report")
            self.assertEqual(
                sites[0].findtext("identifiers/hetid"), "LIG_AH"
            )
            self.assertIsNotNone(
                sites[0].find("mappings/smiles_to_openbabel")
            )
            self.assertIsNone(sites[0].find("mappings/smiles_to_pdb"))

            text = txt_path.read_text()
            self.assertIn("Experimental direct mmCIF", text)
            self.assertIn("Open Babel", text)
            self.assertNotIn("Analysis was done on model 1.", text)


if __name__ == "__main__":
    unittest.main()
