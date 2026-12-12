import io
import tempfile
import unittest
from argparse import ArgumentParser
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, call, patch

from plip import plipcmd
from plip.basic import config


class PlipCmdRegressionTests(unittest.TestCase):
    def setUp(self):
        # Restore the global configuration after each test.
        config_patch = patch.multiple(
            config,
            RAWSTRING=False,
            OUTPATH="/output/",
            BASEPATH=None,
            MAXTHREADS=4,
            XML=True,
            TXT=False,
            PICS=False,
            PYMOL=False,
            STDOUT=False,
            COMPRESS=False,
            OUTPUTFILENAME="custom",
        )
        config_patch.start()
        self.addCleanup(config_patch.stop)

    def test_remove_duplicates_preserves_order(self):
        result = plipcmd.remove_duplicates(["b.pdb", "a.pdb", "b.pdb"])
        self.assertEqual(result, ["b.pdb", "a.pdb"])

    def test_mixed_stdin_and_file_batches(self):
        with tempfile.TemporaryDirectory() as directory:
            pdb_file = Path(directory) / "input.pdb"
            pdb_file.write_text("file content", encoding="utf-8")
            filename = str(pdb_file)

            for inputs in (["-", filename], [filename, "-"]):
                with self.subTest(inputs=inputs):
                    molecules = []

                    def make_molecule():
                        mol = SimpleNamespace(
                            ligands=[],
                            interaction_sets={},
                            pymol_name="stdin",
                            load_pdb=Mock(),
                        )
                        molecules.append(mol)
                        return mol

                    with (
                        patch("sys.stdin", io.StringIO("stdin content")),
                        patch.object(plipcmd, "PDBComplex", side_effect=make_molecule),
                        patch.object(plipcmd, "StructureReport") as report,
                        patch.object(plipcmd, "create_folder_if_not_exists"),
                    ):
                        plipcmd.run_analysis(inputs, None)

                    expected_loads = [
                        call(
                            "stdin content" if item == "-" else item,
                            as_string=(item == "-"),
                        )
                        for item in inputs
                    ]
                    self.assertEqual(
                        [mol.load_pdb.call_args for mol in molecules],
                        expected_loads,
                    )
                    self.assertEqual(
                        report.call_args_list,
                        [
                            call(molecules[0], outputprefix="custom_0"),
                            call(molecules[1], outputprefix="custom_1"),
                        ],
                    )
                    self.assertEqual(report.return_value.write_xml.call_count, 2)

    def test_single_stdin_has_no_batch_suffix(self):
        with (
            patch("sys.stdin", io.StringIO("stdin content")),
            patch.object(plipcmd, "process_pdb") as process,
        ):
            plipcmd.run_analysis(["-"], None)

        process.assert_called_once_with(
            "stdin content",
            config.OUTPATH,
            as_string=True,
            batch_idx=None,
        )

    def test_processing_does_not_change_maxthreads(self):
        mol = SimpleNamespace(
            ligands=[],
            interaction_sets={},
            load_pdb=Mock(),
        )
        with (
            patch.object(config, "XML", False),
            patch.object(plipcmd, "PDBComplex", return_value=mol),
            patch.object(plipcmd, "create_folder_if_not_exists"),
        ):
            plipcmd.process_pdb("input.pdb", config.OUTPATH)

        self.assertEqual(config.MAXTHREADS, 4)

    def test_report_extension_warnings(self):
        parser = ArgumentParser()
        cases = [
            # compress, name, warning expected
            (False, "report.xml", False),
            (False, "report.txt", False),
            (False, "report.xml.gz", True),
            (True, "report.xml.gz", False),
            (True, "report.xml", True),
        ]

        for compress, name, warning_expected in cases:
            with self.subTest(compress=compress, name=name):
                with (
                    patch.object(config, "COMPRESS", compress),
                    patch.object(plipcmd.logger, "warning") as warning,
                ):
                    self.assertEqual(
                        plipcmd.parse_report_filename(parser, name),
                        "report",
                    )
                    self.assertEqual(warning.called, warning_expected)


if __name__ == "__main__":
    unittest.main()

