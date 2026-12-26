"""Rebuild Task 96–98 panels using only the present checkout."""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

root = Path(__file__).resolve().parent
screen = '1.8 1.9 2.0 2.1'.split()
previous = '1.75 1.85 1.95 2.02 2.03 2.05 2.15 2.2'.split()
fresh = '1.92 1.98 2.01 2.025 2.04 2.08'.split()

def run(d):
    w = root/'work'/('spin-'+d)
    w.mkdir(parents=True,exist_ok=True)
    env = dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',EARLY='0',PANEL=f'h8_{d}.npz')
    def call(script,*args,out=None):
        subprocess.run([sys.executable,root/script,*args],cwd=w,env=env,check=True,stdout=out)
    call('scaling/prepare.py','8',d)
    with (w/'controls.txt').open('w') as f:
        call('native/density.py',out=f)
    if d in screen:
        with (w/'screen.txt').open('w') as f:
            for script in ['sparse_spin','block','masks']:
                call('native/'+script+'.py',out=f)
    else:
        call('native/sample_spin.py','100','fresh' if d in fresh else 'previous')
        if d in fresh:
            call('native/stress_spin.py')
            call('native/check_spin.py')

if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(run,screen+previous+fresh))
    subprocess.run([sys.executable,root/'spin_report.py'],cwd=root,check=True)
