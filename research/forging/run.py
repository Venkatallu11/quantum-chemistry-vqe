"""Stage only the files needed by each offline experiment in a separate work folder."""
import os, sys, shutil, subprocess, argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
repo=root.parents[1]/'vqe'
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',EARLY='0',PANEL='h8_1.6.npz')
inputs=['task49_gc_hard_group_hw_submission_results.json','task59_h4_gc_no_frame_fit.partial.json',
        'task73_hw_counts.json','task80_sim_ideal_counts.json','task80_sim_forte-1_counts.json',
        'task82_hw_chi2_residual_breakdown_results.json']
def run(tag):
    w=root/'work'/tag
    w.mkdir(parents=True,exist_ok=True)
    def stage(folder,*files):
        for p in files or folder.glob('*.py'):
            shutil.copy2(folder/p,w)
    def call(*args):
        with (w/'output.txt').open('a') as out:
            subprocess.run([sys.executable,*args],cwd=w,env=local,stdout=out,check=True)
    local=env.copy()
    (w/'output.txt').write_text('')
    if tag in ['check','h4']:
        stage(root/'h4')
        stage(repo,'chem.py',*inputs)
        for file in ['validate','compare','audit']:
            call(file+'.py')
        call('blind.py','1.0','--plan')
        if tag=='h4':
            for file in ['experiment','validation','task86','controls','transfer']:
                call(file+'.py')
            for d in [.8,.9,1.,1.1,1.2,1.4,1.6,2.]:
                call('sim.py',str(d))
    elif tag=='scaling':
        stage(root/'scaling')
        for n,d in [('4','1.0'),('6','1.0'),('6','1.6'),('8','1.0'),('8','1.6')]:
            call('scale.py',n,d)
            if n!='4':
                call('prepare.py',n,d)
                call('test89.py',f'h{n}_{d}.npz')
        for f in ['control.py','interference.py']:
            call(f,'h8_1.6.npz')
        call('stats.py')
    else:
        stage(root/'scaling','chem.py','prepare.py')
        stage(root/'native','core.py')
        d=tag.split('-')[-1] if '-' in tag else '1.6'
        local.update(EARLY=str(int(tag.startswith(('early','steer')))),PANEL=f'h8_{d}.npz')
        call('prepare.py','8',d)
        if tag.startswith('density-'):
            stage(root/'native','density.py')
            call('density.py')
        elif tag=='interference':
            stage(root/tag)
            call('circuit.py')
            call('verify.py')
            for model in ['read','gate','moderate','stress']:
                for script in ['benchmark.py','adaptive.py']:
                    call(script,model)
                    if model in ['moderate','stress']:
                        call(script,model,'--held')
            for f in ['stats.py','adaptive_stats.py','report.py']:
                call(f)
        else:
            stage(root/'native')
            for model in (['ideal','read','light','moderate','stress'] if tag=='native' else ['moderate']):
                call('native.py',model)
                if tag.startswith('steer'):
                    call('steer.py',model)
                    call('filter_spin.py',model)
                    continue
                call('trials.py',model,'100')
                call('fidelity.py',model)
            if tag=='native':
                call('stats.py')
                call('verify.py')
    print(tag,w/'output.txt',flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('task',choices=['check','h4','scaling','interference','native','geometry','steer','density'])
    task=parser.parse_args().task
    if task=='density':
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(run,['density-'+d for d in ['1.75','1.8','1.85','1.9','1.95','2.0','2.02','2.03','2.05','2.1','2.15','2.2']]))
        subprocess.run([sys.executable,root/'density_report.py'],cwd=root,check=True)
    elif task=='steer':
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(run,['steer-'+d for d in ['1.8','1.9','2.0','2.1']]))
        run_report = root/'steering_report.py'
        subprocess.run([sys.executable,run_report],cwd=root,check=True)
    elif task=='geometry':
        tags=['late-'+d for d in ['1.2','1.4','1.8']]+['early-'+d for d in ['1.2','1.4','1.7','1.8','1.9']]
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(run,tags))
    else:
        run(task)
