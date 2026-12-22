"""Public checks using the published matrix, geometry and measurements."""
import csv
import json
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def rows(name):
    with (ROOT / 'data/results' / (name + '.csv')).open() as stream:
        return list(csv.DictReader(stream))


def normal(ring):
    _, u, v = ring
    n = [u[i-2]*v[i-1]-v[i-2]*u[i-1] for i in range(3)]
    return [x/math.hypot(*n) for x in n]


class StructureTests(unittest.TestCase):
    def test_contacts(self):
        matrix = rows('contact_checks')
        self.assertEqual(len(matrix), 9)
        self.assertEqual(sum(int(r['observations']) for r in matrix), 129)
        for r,model in zip(matrix,rows('orientations')):
            self.assertEqual(r.pop('report'),model['contact_report'])
            total = r.pop('observations')
            self.assertEqual(len(r),20)
            self.assertEqual([k for k,v in r.items() if v==total],[model['export']])

    def test_viewer(self):
        data = (ROOT/'docs/poses.js').read_text()
        poses = json.loads(data.removeprefix('const poses = ').strip().removesuffix(';'))
        self.assertEqual(len(poses),9)
        for p,row in zip(poses,rows('orientations')):
            self.assertEqual(p['file'],row['export'])
            self.assertEqual(p['compatible'],row['printed_gap_match']=='1')
            self.assertEqual(len(p['traces']),3)
            a,b = normal(p['rings'][0]),normal(p['rings'][2])
            angle = math.degrees(math.acos(abs(sum(x*y for x,y in zip(a,b)))))
            self.assertAlmostEqual(angle,float(row['angle_deg']),delta=.02)

    def test_selection(self):
        ordered = sorted(rows('orientations'),key=lambda r:float(r['angle_deg']))
        self.assertEqual([r['printed_gap_match'] for r in ordered],['0']*6+['1']*3)
        self.assertEqual(len(rows('numbered_angles')),18)
        for row in ordered:
            for field in ('porphyrin_deg','terminal_ring_deg'):
                self.assertLess(abs(float(row[field])-float(row['angle_deg'])),1)
