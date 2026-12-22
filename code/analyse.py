"""Reconcile dissertation tables, then test sensitivity to cluster choice."""
from decimal import Decimal as D
from itertools import product
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from compare import metrics

OUT = ROOT / 'data/results'


def read(name):
    with (ROOT / name).open(newline='') as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with (OUT / name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def sensitivity(rows):
    for group in sorted({r['group'] for r in rows}):
        wt, variants = [[r for r in rows if r['group'] == group and r['form'] == form]
                        for form in ('WT', 'variant')]
        for w, v in product(wt, variants):
            result = dict(group=group, wt=w['cluster'], variant=v['cluster'],
                          selected=int(w['selected'] == v['selected'] == '1'))
            for field in metrics:
                result['delta_' + field] = D(v[field]) - D(w[field])
            yield result


def audit(rows, archive):
    # Search all labelled files in each collection. Do not equate group numbers
    # with file prefixes, or use an alternative atom pair to rescue a mismatch.
    for row in rows:
        folder = 'HD3' if row['form'] == 'WT' else 'MD3'
        candidates = [s for s in archive if s['folder'] == folder and s[row['atoms']]]
        target = D(row['distance_A'])
        hits = [s['file'] for s in candidates if abs(D(s[row['atoms']]) - target) <= D('0.0005')]
        yield {**{k: row[k] for k in ('group','form','cluster','atoms','distance_A')},
               'files_checked':len(candidates), 'compatible_files':'|'.join(hits)}


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    rows = read('data/final_round.csv')
    key = lambda r: (r['group'], r['form'], r['cluster'])
    if len(set(map(key, rows))) != 16 or len(rows) != 16:
        raise ValueError('Expected 16 distinct final-round rows')
    paired = list(sensitivity(rows))
    write('pairs.csv', paired)
    write('coordinate_checks.csv', list(audit(rows, read('data/archive.csv'))))
    selected = {key(r): r for r in rows if r['selected']=='1'}
    # Keep the offline viewer and the public table tied to the same selection.
    representatives = {f"{g} {form}": row for (g, form, _), row in sorted(selected.items())}
    if len(representatives) != 9 or len(selected) != 9:
        raise ValueError("Expected one selected cluster per group and form")
    (ROOT / 'docs/docking.js').write_text(
        'const docking = ' + json.dumps(representatives, indent=2) + ';\n')
    table = ['| Group | Form | Cluster | HADDOCK score | Gap (Å) | FAD / haem | ΔG (kcal/mol) |',
             '|---|---|---:|---:|---:|---|---:|']
    for row in representatives.values():
        fields = [row['group'], row['form'], row['cluster'], row['haddock'], row['distance_A'],
                  row['atoms'].replace('_', ' / '), row['predicted_dG_kcal_mol']]
        table.append('| ' + ' | '.join(fields).replace('-', '−') + ' |')
    readme = ROOT / 'README.md'
    start, end = '<!-- docking:start -->', '<!-- docking:end -->'
    before, body = readme.read_text().split(start)
    _, after = body.split(end)
    readme.write_text(before + start + '\n' + '\n'.join(table) + '\n' + end + after)
    differences = []
    for r in read('models.csv'):
        source = selected[key(r)]
        for field in metrics + ('reported_spread','atoms'):
            if source[field] != r[field]:
                differences.append(dict(group=r['group'], form=r['form'], field=field,
                                        final_round=source[field], table8=r[field]))
    write('discrepancies.csv', differences)
    options = [[p for p in paired if p['group']==g] for g in sorted({p['group'] for p in paired})]
    combinations = []
    for triple in product(*options):
        record = {p['group'] + '_variant':p['variant'] for p in triple}
        record['shorter_gaps'] = sum(p['delta_distance_A'] < 0 for p in triple)
        record['lower_scores'] = sum(p['delta_haddock'] < 0 for p in triple)
        combinations.append(record)
    write('selections.csv', combinations)
    print(f'{len(paired)} within-group pairs, {len(combinations)} selections, {len(differences)} conflicting fields')


if __name__ == '__main__':
    main()
