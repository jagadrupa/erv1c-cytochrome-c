"""Measure archived ring orientations and build coarse display traces. No docking."""
from pathlib import Path
import math
import csv
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FAD = 'N1 C2 N3 C4 C4X N5 C5X C6 C7 C8 C9 C9A N10 C10'.split()
HAEM = 'NA NB NC ND'.split()
PORPH = HAEM + [f'C{i}{r}' for r in 'ABCD' for i in '1234H']
# Contact-report names, corresponding export, label for display.
FILES = [
    ('w_9_3','HD3/9_6.pdb','G1'),
    ('m_9_3','M_HD2/9_3.pdb','G1'),
    ('w_1_7','HD3/1_7.pdb','G2'),
    ('w_2_1','HD3/2_1.pdb','G3'),
    ('w_8_1','HD3/8_1.pdb','G4'),
    ('w_10_1','HD3/10_1.pdb','G5'),
    ('m_10_6','MD3/10_6.pdb','G5'),
    ('w_11_3','HD3/11_3.pdb','G6'),
    ('m_11_10','MD3/11_10.pdb','G6'),
]


def read(path):
    atoms = {}
    for line in path.read_text().splitlines():
        if line.startswith(('ATOM  ', 'HETATM')):
            key = line[21], int(line[22:26]), line[12:16].strip()
            atoms[key] = np.array([float(line[i:i+8]) for i in (30,38,46)])
    return atoms


def fingerprint(path):
    rows = []
    for line in path.read_text().splitlines():
        p = line.split()
        if len(p)==9 and p[2]=='A' and p[6]=='B' and not p[3].startswith('H') and not p[7].startswith('H'):
            rows.append((('A',int(p[0]),p[3]),('B',int(p[4]),p[7]),float(p[8])))
    return rows


def matches(atoms, rows):
    return sum(a in atoms and b in atoms and abs(math.dist(atoms[a],atoms[b])-d)<=.005
               for a,b,d in rows)


def normal(points):
    return np.linalg.svd(points-points.mean(axis=0),full_matrices=False)[2][-1]


def angle(u,v):
    return float(np.degrees(np.arccos(np.clip(abs(u@v),0,1))))


def unit(v):
    return v / np.linalg.norm(v)


def ring(points):
    center = points.mean(axis=0)
    z = normal(points)
    y = unit(np.cross(z,points[0]-center))
    return np.array([center, np.cross(y,z), y])


def measure(atoms):
    def points(chain,number,names):
        return np.array([atoms[chain,number,n] for n in names])
    haem = points('A',118,HAEM)
    porph = points('A',118,PORPH)
    flavins = [points('B',i,FAD) for i in (201,1201)]
    flavins.sort(key=lambda f:math.dist(f.mean(axis=0),haem.mean(axis=0)))
    f = flavins[0]
    values = [angle(normal(f),normal(haem)),angle(normal(f),normal(porph)),
              angle(normal(f[[0,1,2,3,4,13]]),normal(haem))]
    return values, [ring(x) for x in [*flavins,haem]]


def trace(atoms):
    result=[]
    for chain,offset in [('B',0),('B',1000),('A',0)]:
        coords=np.array([v for (c,i,n),v in sorted(atoms.items()) if c==chain and
                         offset-10<=i<offset+200 and n=='CA'])
        if len(coords) not in (105,108):
            raise ValueError(f'Unexpected trace length {len(coords)}')
        # Low-pass smoothing and decimation. Display only, never used for measurements.
        smoothed=(coords[:-2]+2*coords[1:-1]+coords[2:])/4
        result.append(np.vstack([coords[0],smoothed[::2],coords[-1]]))
    return result


def build(root):
    paths = [p for d in ('HD3','MD3') for p in (root/d).glob('[0-9]*_*.pdb') if '(' not in p.name]
    paths += [root/'M_HD2/9_3.pdb',root/'HD2/W_G1_C6']
    pool = {str(p.relative_to(root)):read(p) for p in sorted(paths)}
    if len(pool)!=20:
        raise ValueError('Expected 20 full candidate files')
    rows, models, scores = [], [], []
    with (ROOT/'data/results/coordinate_checks.csv').open() as stream:
        checked = {(r['group'],r['form'],r['cluster']):r['compatible_files'].split('|')
                   for r in csv.DictReader(stream)}
    with (ROOT/'data/final_round.csv').open() as stream:
        selected = {(r['group'],r['form']):r['cluster'] for r in csv.DictReader(stream)
                    if r['selected']=='1'}
    with (ROOT/'data/results/numbered_angles.csv').open('w',newline='') as stream:
        out=csv.writer(stream,lineterminator='\n')
        out.writerow(['export','angle_deg','porphyrin_deg','terminal_ring_deg'])
        for key,atoms in pool.items():
            if key.split('/')[0] in ('HD3','MD3'):
                out.writerow([key,*['%.3f'%v for v in measure(atoms)[0]]])
    for name,file,group in FILES:
        ref = fingerprint(root/'bonds'/(name+'.txt'))
        counts = {k:matches(atoms,ref) for k,atoms in pool.items()}
        if not ref or counts[file]!=len(ref) or list(counts.values()).count(len(ref))!=1:
            raise ValueError(f'Non-unique contact match for {name}')
        scores.append([name,len(ref),*counts.values()])
        atoms=pool[file]
        values,rings=measure(atoms)
        form='WT' if name[0]=='w' else 'variant'
        compatible = Path(file).name in checked[group,form,selected[group,form]] and file.startswith(('MD3/','HD3/'))
        rows.append([group,form,name,file,len(ref),int(compatible),*['%.3f'%v for v in values]])
        models.append(dict(group=group,form=form,file=file,report=name,count=len(ref),compatible=compatible,
                           angles=np.round(values,3).tolist(),
                           traces=[c.round(1).tolist() for c in trace(atoms)],
                           rings=[r.round(4).tolist() for r in rings]))
    for name,header,body in [('orientations',['group','form','contact_report','export','matches','printed_gap_match','angle_deg','porphyrin_deg','terminal_ring_deg'],rows),
                             ('contact_checks',['report','observations',*pool.keys()],scores)]:
        with (ROOT/'data/results'/f'{name}.csv').open('w',newline='') as stream:
            out=csv.writer(stream,lineterminator='\n')
            out.writerow(header)
            out.writerows(body)
    (ROOT/'docs/poses.js').write_text('const poses = '+json.dumps(models,separators=(',',':'))+';\n')


if __name__=='__main__':
    build(Path(sys.argv[1]))
