import unittest

from plip.test.helpers import pdb_path

from plip.exchange.report import BindingSiteReport
from plip.structure.preparation import PDBComplex

try:
    import docutils.core
except ImportError:
    docutils = None


class TxtReportTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        pdb_complex = PDBComplex()
        pdb_complex.load_pdb(pdb_path('1vsn.pdb'))
        pdb_complex.analyze()
        site = pdb_complex.interaction_sets['NFT:A:283']
        cls.lines = '\n'.join(BindingSiteReport(site).generate_txt()).split('\n')

    def test_section_title_followed_by_blank_line(self) -> None:
        """rST needs a blank line between a section title and its table (#139)"""
        titles = [i for i, line in enumerate(self.lines) if line.startswith('**')]
        self.assertGreater(len(titles), 1)
        for i in titles:
            self.assertEqual(self.lines[i + 1], '', self.lines[i])
            self.assertTrue(self.lines[i + 2].startswith('+-'), self.lines[i])

    @unittest.skipIf(docutils is None, 'docutils is not installed')
    def test_tables_parse_as_rst(self) -> None:
        doctree = docutils.core.publish_doctree('\n'.join(self.lines), settings_overrides={'report_level': 5})
        tables = list(doctree.findall(lambda node: node.tagname == 'table'))
        self.assertEqual(len(tables), sum(line.startswith('**') for line in self.lines))
