import io
import unittest
from contextlib import redirect_stderr
from unittest.mock import patch

from plip import plipcmd
from plip.basic import config


class CliRegionsTests(unittest.TestCase):
    def run_cli(self, regions):
        stderr = io.StringIO()
        old_log_level = plipcmd.logger.level

        try:
            with (
                patch.dict(vars(config), {}),
                patch(
                    "sys.argv",
                    ["plip", "-f", "input.pdb", "--regions", regions],
                ),
                patch.object(plipcmd, "run_analysis") as run_analysis,
                redirect_stderr(stderr),
            ):
                try:
                    plipcmd.main()
                except SystemExit as exc:
                    return exc.code, stderr.getvalue(), run_analysis.called, None

                return 0, stderr.getvalue(), run_analysis.called, config.REGIONS
        finally:
            plipcmd.logger.setLevel(old_log_level)

    def test_valid_regions(self):
        cases = [
            (
                "({A: 1-3, 5}, {B: 7-8})",
                [({"A": [1, 2, 3, 5]}, {"B": [7, 8]})],
            ),
            (
                "({A: 2})",
                [({"A": [2]}, None)],
            ),
            (
                "({A: 2}, {})",
                [({"A": [2]}, {})],
            ),
            (
                "[({A: 1}), ({B: 5}, {C: 6})]",
                [({"A": [1]}, None), ({"B": [5]}, {"C": [6]})],
            ),
        ]

        for value, expected in cases:
            with self.subTest(value=value):
                code, _, called, regions = self.run_cli(value)
                self.assertEqual(code, 0)
                self.assertTrue(called)
                self.assertEqual(regions, expected)

    def test_invalid_regions(self):
        cases = [
            "",
            "[]",
            "()",
            "({})",
            "({A: 5-2})",
            "({A: 1-})",
            "({A: -1})",
            "({A: 1,, 2})",
            "({A: 1}, {B: 2}, {C: 3})",
        ]

        for value in cases:
            with self.subTest(value=value):
                code, stderr, called, _ = self.run_cli(value)
                self.assertEqual(code, 2)
                self.assertIn("--regions", stderr)
                self.assertFalse(called)


if __name__ == "__main__":
    unittest.main()

