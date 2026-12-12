import io
import unittest
from contextlib import redirect_stderr
from unittest.mock import patch

from plip import plipcmd
from plip.basic import config


class CliChainsTests(unittest.TestCase):
    def run_cli(self, chains):
        stderr = io.StringIO()
        old_log_level = plipcmd.logger.level

        try:
            with (
                patch.dict(vars(config), {}),
                patch("sys.argv", ["plip", "-f", "input.pdb", "--chains", chains]),
                patch.object(plipcmd, "run_analysis") as run_analysis,
                redirect_stderr(stderr),
            ):
                try:
                    plipcmd.main()
                except SystemExit as exc:
                    return exc.code, stderr.getvalue(), run_analysis.called, None

                return 0, stderr.getvalue(), run_analysis.called, config.CHAINS
        finally:
            plipcmd.logger.setLevel(old_log_level)

    def test_valid_chain_groups(self):
        cases = [
            ("[[A], [B, C]]", [["A"], ["B", "C"]]),
            ("[['A'], ['B']]", [["A"], ["B"]]),
            ("[[], [B]]", [[], ["B"]]),
        ]

        for value, expected in cases:
            with self.subTest(value=value):
                code, _, called, chains = self.run_cli(value)
                self.assertEqual(code, 0)
                self.assertTrue(called)
                self.assertEqual(chains, expected)

    def test_invalid_chain_groups(self):
        cases = [
            "",
            "[]",
            "[[A]]",
            "[[A], [B], [C]]",
            "[A, B]",
            "([A], [B])",
            "[[A], [[]]]",
            "[[A], ['']]",
        ]

        for value in cases:
            with self.subTest(value=value):
                code, stderr, called, _ = self.run_cli(value)
                self.assertEqual(code, 2)
                self.assertIn("--chains", stderr)
                self.assertFalse(called)


if __name__ == "__main__":
    unittest.main()

