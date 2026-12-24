"""Offline reproduction of Tasks 101 and 102. Launch from research/forging."""
from pathlib import Path
import os,sys,subprocess
root=Path(__file__).resolve().parent
w=root/'work'/'large'
w.mkdir(exist_ok=True,parents=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def call(name,n,arg=None,out=None,spacing="2.08"):
    args=[sys.executable,root/'scaling'/(name+'.py'),str(n),spacing]
    if arg is not None: args.append(str(arg))
    subprocess.run(args,env=env,cwd=w,stdout=out,check=True)

if __name__=='__main__':
    for n in (8,10,12):
        call('large_setup',n)
        call('large_check',n)
        call('large',n,'ref')
        with (w/f'{n}.cases').open('w') as f:
            call('large_cases',n,out=f)
    for spacing in ('1.98','2.18'):
        call('large_setup',10,spacing=spacing)
        call('large',10,'ref',spacing=spacing)
        with (w/f'transfer{spacing}').open('w') as f:
            call('transfer_large',10,out=f,spacing=spacing)
    call('damping_scan',10)
    for part in range(3):
        with (w/f'trial{part}').open('w') as f:
            call('large_measure',10,part,f)
    subprocess.run([sys.executable,root/'large_report.py'],check=True)
