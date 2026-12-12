import io
import unittest
from contextlib import redirect_stderr
from unittest.mock import patch

from plip import plipcmd
from plip.basic import config


class CliArgumentValidationTests(unittest.TestCase):
    def run_cli(self, *args):
        stderr = io.StringIO()

        # main() modifies module-level configuration; restore it afterward.
        with (
            patch.dict(vars(config), {}),
            patch("sys.argv", ["plip", "-f", "input.pdb", *args]),
            patch.object(plipcmd, "run_analysis") as run_analysis,
            redirect_stderr(stderr),
        ):
            try:
                plipcmd.main()
            except SystemExit as exc:
                return exc.code, stderr.getvalue(), run_analysis.called

            return 0, stderr.getvalue(), run_analysis.called

    def test_positive_integers_are_accepted(self):
        for option in ("--model", "--maxthreads"):
            with self.subTest(option=option):
                code, _, called = self.run_cli(option, "2")
                self.assertEqual(code, 0)
                self.assertTrue(called)

    def test_zero_and_negative_integers_are_rejected(self):
        for option in ("--model", "--maxthreads"):
            for value in ("0", "-1"):
                with self.subTest(option=option, value=value):
                    code, stderr, called = self.run_cli(option, value)
                    self.assertEqual(code, 2)
                    self.assertIn("positive integer", stderr)
                    self.assertFalse(called)

    def test_finite_threshold_is_accepted(self):
        code, _, called = self.run_cli("--aromatic_planarity", "5")
        self.assertEqual(code, 0)
        self.assertTrue(called)

    def test_non_finite_thresholds_are_rejected(self):
        for value in ("nan", "inf", "-inf"):
            with self.subTest(value=value):
                code, stderr, called = self.run_cli(
                    f"--aromatic_planarity={value}"
                )
                self.assertEqual(code, 2)
                self.assertIn("finite", stderr)
                self.assertFalse(called)


if __name__ == "__main__":
    unittest.main()

