"""Check recorded diagnostics against the offline runs. Execute after run.py."""
from pathlib import Path
import numpy as np
import re, sys

base=Path(__file__).resolve().parent
work=base/'work'
def check():
    recorded=(base/'results/h4-validation.txt').read_text()
    actual=(work/'check/output.txt').read_text()
    def numbers(t):
        return [float(i) for i in re.findall(r'[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?',t)]
    a=numbers(recorded)
    np.testing.assert_allclose(numbers(actual)[:len(a)],a,atol=.002,rtol=1e-4)
    print("H4 archived residuals verified")
def geometry():
    for mode,ds in [('late',['1.2','1.4','1.8']),('early',['1.2','1.4','1.7','1.8','1.9'])]:
        total=np.zeros(4,dtype=int)
        for d in ds:
            folder=work/f'{mode}-{d}'
            a=np.loadtxt(folder/'moderate.csv',delimiter=',',skiprows=1)
            f=np.loadtxt(folder/'moderate.fid.csv',delimiter=',',skiprows=1)
            assert a.shape==(100,9) and f.shape==(100,3)
            assert (a[:,1]==120).all()
            control=float((folder/'output.txt').read_text().split('HF11,HF11pre,seed')[1].split()[1])
            measured=a[:,4]
            total += [sum(f[:,0]>f[:,2]),sum(measured<a[:,8]),sum(measured<control),sum(measured<.25)]
            print(mode,d,'median error',np.median(measured),'control',control)
        print('Overlap wins, energy wins vs random, wins vs classical, passes:',total)
        np.testing.assert_array_equal(total,[271,134,0,201] if mode=='late' else [444,251,0,404])
if __name__=='__main__':
    check()
    if '--geometry' in sys.argv:geometry()
