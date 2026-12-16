import io
import unittest
from argparse import ArgumentParser
from contextlib import redirect_stderr
from unittest.mock import patch

from plip import plipcmd
from plip.basic import config


class ReportNameTests(unittest.TestCase):
    def test_valid_report_name(self):
        parser = ArgumentParser()

        with patch.object(config, "COMPRESS", False):
            self.assertEqual(
                plipcmd.parse_report_filename(parser, "report.xml"),
                "report",
            )

    def test_empty_prefix_is_rejected(self):
        parser = ArgumentParser()

        for name in (".xml", ".txt.gz", "."):
            with self.subTest(name=name):
                stderr = io.StringIO()
                with redirect_stderr(stderr):
                    with self.assertRaises(SystemExit) as exc:
                        plipcmd.parse_report_filename(parser, name)

                self.assertEqual(exc.exception.code, 2)
                self.assertIn("report name", stderr.getvalue().lower())


if __name__ == "__main__":
    unittest.main()

