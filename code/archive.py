"""Read only the atom labels reported in dissertation Tables 4, 7 and 8."""
from pathlib import Path
import math
import hashlib
import csv
import sys

PAIRS = [('C2','C3C'),('C2','C3D'),('C2','C2D'),('N3','C2D'),('N3','CHD'),('C2','C4C')]

def measure(path):
    atoms = {}
    for line in path.read_text().splitlines():
        if line[:6].strip() not in ('ATOM','HETATM'):
            continue
        res, atom = line[17:20], line[12:16].strip()
        if res not in ('FAD','HEC'):
            continue
        xyz = tuple(float(line[i:i+8]) for i in (30,38,46))
        atoms.setdefault((res,atom),[]).append(xyz)
    def gap(a,b):
        values = [math.dist(x,y) for x in atoms.get(('FAD',a),[]) for y in atoms.get(('HEC',b),[])]
        return f'{min(values):.7f}' if values else ''
    return [path.parent.name, path.name, hashlib.sha256(path.read_bytes()).hexdigest()] + [gap(*p) for p in PAIRS]

if __name__ == '__main__':
    root = Path(sys.argv[1])
    paths = sorted(p for folder in ('HD3','MD3') for p in (root/folder).glob('[0-9]*_*.pdb'))
    if len(paths) != 34:
        raise SystemExit('Expected 34 numbered coordinate exports')
    paths.append(root/'HD2'/'W_G1_C6')
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['folder','file','sha256'] + ['_'.join(pair) for pair in PAIRS])
    writer.writerows(map(measure,paths))
