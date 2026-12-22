from pathlib import Path
import numpy as np

print('set,A,baseline,full025,diag025,full05,diag05,full1,diag1,full2,diag2')
test = []
for d in ['1.75','1.8','1.85','1.9','1.95','2.0','2.02','2.03','2.05','2.1','2.15','2.2']:
    row = np.loadtxt(Path('work')/('density-'+d)/'output.txt')
    assert len(row)==10 and row[0]==float(d) and np.all(np.isfinite(row)) and min(row)>0
    dev = d in ['1.8','1.9','2.0','2.1']
    if not dev:
        test.append(row)
    print('dev' if dev else 'test', *row,sep=',')
