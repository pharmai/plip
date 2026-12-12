import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from plip import plipcmd
from plip.basic import config


class CliInputFileTests(unittest.TestCase):
    def setUp(self):
        config_patch = patch.multiple(
            config,
            OUTPATH="/output/",
            BASEPATH=None,
        )
        config_patch.start()
        self.addCleanup(config_patch.stop)

    def test_missing_file_reports_error(self):
        with tempfile.TemporaryDirectory() as directory:
            filename = str(Path(directory) / "missing.pdb")

            with (
                patch.object(plipcmd.logger, "error") as error,
                patch.object(plipcmd, "process_pdb") as process,
            ):
                with self.assertRaises(SystemExit) as exc:
                    plipcmd.run_analysis([filename], None)

            self.assertEqual(exc.exception.code, 1)
            self.assertIn(filename, str(error.call_args))
            process.assert_not_called()

    def test_empty_file_reports_error(self):
        with tempfile.TemporaryDirectory() as directory:
            filename = Path(directory) / "empty.pdb"
            filename.touch()

            with (
                patch.object(plipcmd.logger, "error") as error,
                patch.object(plipcmd, "process_pdb") as process,
            ):
                with self.assertRaises(SystemExit) as exc:
                    plipcmd.run_analysis([str(filename)], None)

            self.assertEqual(exc.exception.code, 1)
            self.assertIn(str(filename), str(error.call_args))
            process.assert_not_called()

    def test_filesystem_error_is_reported(self):
        with (
            patch.object(
                plipcmd.os.path,
                "getsize",
                side_effect=PermissionError("permission denied"),
            ),
            patch.object(plipcmd.logger, "error") as error,
            patch.object(plipcmd, "process_pdb") as process,
        ):
            with self.assertRaises(SystemExit) as exc:
                plipcmd.run_analysis(["input.pdb"], None)

        self.assertEqual(exc.exception.code, 1)
        self.assertIn("input.pdb", str(error.call_args))
        process.assert_not_called()

    def test_nonempty_file_is_processed(self):
        with tempfile.TemporaryDirectory() as directory:
            filename = Path(directory) / "input.pdb"
            filename.write_text("PDB content", encoding="utf-8")

            with patch.object(plipcmd, "process_pdb") as process:
                plipcmd.run_analysis([str(filename)], None)

            process.assert_called_once_with(
                str(filename),
                config.OUTPATH,
                as_string=False,
                batch_idx=None,
            )


if __name__ == "__main__":
    unittest.main()

