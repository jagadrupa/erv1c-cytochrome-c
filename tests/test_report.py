"""Cross-check counts and numerical claims used in the public report."""
from collections import Counter
import csv
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]


def rows(name):
    with (ROOT / 'data' / (name + '.csv')).open() as stream:
        return list(csv.DictReader(stream))


class ManuscriptTests(unittest.TestCase):
    def test_rounds(self):
        early=rows('earlier_rounds')
        self.assertEqual(Counter((r['form'],r['round']) for r in early),
                         {('WT','1'):14,('WT','2'):10,('variant','1'):18,('variant','2'):9})
        self.assertEqual([(r['group'],r['cluster']) for r in early if float(r['printed_gap_A'])<0],
                         [('G4','7')])
        self.assertEqual(Counter(r['form'] for r in rows('final_round')),{'WT':9,'variant':7})

    def test_selected_are_shortest(self):
        variants=[r for r in rows('final_round') if r['form']=='variant']
        for group in ('G1','G5','G6'):
            cluster=[r for r in variants if r['group']==group]
            self.assertEqual(min(cluster,key=lambda r:float(r['distance_A']))['selected'],'1')

    def test_range_without_earlier_export(self):
        poses=rows('results/orientations')
        angles=[float(r['angle_deg']) for r in poses if 'M_HD2' not in r['export']]
        self.assertEqual((min(angles),max(angles)),(23.486,87.737))
        self.assertAlmostEqual(max(abs(float(r['terminal_ring_deg'])-float(r['angle_deg']))
                                   for r in poses),.968)
