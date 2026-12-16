import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from plip import plipcmd
from plip.basic import config


class BatchReportCollisionTests(unittest.TestCase):
    def setUp(self):
        config_patch = patch.multiple(
            config,
            OUTPATH="./",
            BASEPATH=None,
            RAWSTRING=False,
            XML=True,
            TXT=False,
            STDOUT=False,
            OUTPUTFILENAME=None,
        )
        config_patch.start()
        self.addCleanup(config_patch.stop)

        self.tempdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tempdir.cleanup)
        root = Path(self.tempdir.name)

        (root / "a").mkdir()
        (root / "b").mkdir()

        self.first = root / "a" / "model.pdb"
        self.same_name = root / "b" / "model.pdb"
        self.other_name = root / "b" / "other.pdb"

        for path in (self.first, self.same_name, self.other_name):
            path.write_text("PDB content", encoding="utf-8")

    def test_duplicate_default_report_names_are_rejected(self):
        with (
            patch.object(plipcmd.logger, "error") as error,
            patch.object(plipcmd, "process_pdb") as process,
        ):
            with self.assertRaises(SystemExit) as exc:
                plipcmd.run_analysis(
                    [str(self.first), str(self.same_name)], None
                )

        self.assertEqual(exc.exception.code, 1)
        self.assertIn("model", str(error.call_args))
        process.assert_not_called()

    def test_different_default_report_names_are_processed(self):
        with patch.object(plipcmd, "process_pdb") as process:
            plipcmd.run_analysis(
                [str(self.first), str(self.other_name)], None
            )

        self.assertEqual(process.call_count, 2)

    def test_custom_report_name_allows_duplicate_basenames(self):
        with (
            patch.object(config, "OUTPUTFILENAME", "report"),
            patch.object(plipcmd, "process_pdb") as process,
        ):
            plipcmd.run_analysis(
                [str(self.first), str(self.same_name)], None
            )

        self.assertEqual(process.call_count, 2)
        self.assertEqual(process.call_args_list[0].kwargs["batch_idx"], 0)
        self.assertEqual(process.call_args_list[1].kwargs["batch_idx"], 1)


if __name__ == "__main__":
    unittest.main()

