"""Compare new local runs with the published sweep and check the main controls."""
import csv
from pathlib import Path
import numpy as np

here = Path(__file__).resolve().parent
with (here/'results/density.csv').open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == len(set(r['A'] for r in rows)) == 12
for row in rows:
    actual = np.loadtxt(here/'work'/('density-'+row['A'])/'output.txt')
    np.testing.assert_allclose(actual, [float(v) for k,v in row.items() if k!='set'], atol=1e-6,rtol=0)
    if row['set']=='dev':
        path = here/'work'/('steer-'+row['A'])/'steering.csv'
        if path.exists():
            old = np.genfromtxt(path,delimiter=',',names=True)
            np.testing.assert_allclose(old['control'],actual[1],atol=1e-7,rtol=0)
test = [r for r in rows if r['set']=='test']
assert len(test)==8
for key in ['baseline','diag05','full05']:
    a = np.array([float(r[key]) for r in test])
    b = np.array([float(r['full05']) for r in test])
    print(key,'mean',a.mean(),'passes',sum(a<.25),'full wins',sum(b<a),'mean relative gain',np.mean(1-b/a))
