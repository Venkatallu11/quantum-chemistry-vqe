"""Rebuild the 2.08 A development case, five repeat and three new cases."""
from spin_run import root, fresh, os, subprocess, sys, ThreadPoolExecutor
spacings=fresh+['2.12','2.18','2.25']

def run(d):
    w=root/'work'/('response-'+d)
    w.mkdir(exist_ok=True,parents=True)
    env=dict(os.environ,PANEL=f'h8_{d}.npz',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',EARLY='0')
    def call(script,*args):
        subprocess.run([sys.executable,root/script,*args],env=env,cwd=w,check=True)
    call('scaling/prepare.py','8',d)
    call('native/task100.py')
    call('native/check_response.py')

if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(run,spacings))
    subprocess.run([sys.executable,root/'response_report.py'],check=True)
