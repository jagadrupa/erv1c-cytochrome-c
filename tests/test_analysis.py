import sys
import unittest
from pathlib import Path
from decimal import Decimal
from collections import Counter
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'code'))
from analyse import read, sensitivity, audit
from archive import measure
from compare import changes


class ReportTests(unittest.TestCase):
    def setUp(self):
        self.rows = read('data/final_round.csv')
        self.pairs = list(sensitivity(self.rows))

    def test_original(self):
        rows = read('models.csv')
        self.assertEqual([r[2] for r in changes(rows)], list(map(Decimal, ['-1.885','-2.702','0.493'])))
        for broken in (rows[:-1], rows + rows[:1]):
            with self.assertRaises(ValueError):
                list(changes(broken))

    def test_sensitivity(self):
        self.assertEqual(Counter(r['group'] for r in self.pairs), {'G1':2, 'G5':3, 'G6':2})
        self.assertTrue(all(r['delta_haddock'] < 0 for r in self.pairs))
        self.assertEqual(sum(r['delta_distance_A'] < 0 for r in self.pairs), 3)
        self.assertEqual(sum(r['selected'] for r in self.pairs), 3)

    def test_selections(self):
        counts = Counter(r['shorter_gaps'] for r in read('data/results/selections.csv'))
        self.assertEqual(counts, {'0':2, '1':6, '2':4})

    def test_sources(self):
        fields = [(r['group'],r['field']) for r in read('data/results/discrepancies.csv')]
        self.assertEqual(fields, [('G5','haddock'), ('G6','atoms')])

    def test_archive(self):
        archive = read('data/archive.csv')
        self.assertEqual(len(archive), 35)
        checks = list(audit(self.rows,archive))
        self.assertEqual(sum(bool(r['compatible_files']) for r in checks), 5)
        self.assertEqual(sum(bool(r['compatible_files']) for r in audit(read('models.csv'),archive)), 1)
        self.assertTrue(all(r['files_checked'] == 9 for r in checks))

    def test_distance_and_missing_labels(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d)/'dummy.pdb'
            f.write_text('ATOM      1  C2  FAD A   1       0.000   0.000   0.000\n'
                         'HETATM    2  C3C HEC B   2       3.000   4.000   0.000\n')
            self.assertEqual(measure(f)[3:5], ['5.0000000',''])
