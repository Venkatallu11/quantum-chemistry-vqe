"""Transfer without retuning at neighboring H10 spacings."""
from large import n,d,run,np
assert n==10
ref,residual=np.loadtxt(f'ref{n}_{d}.txt')
assert residual<1e-8
for rank,beta,steps in [(-1,.5,16),(8,.5,11),(n,.5,11),(n,.45,16)]:
    for k,e,r in run(rank,steps,beta):
        if k in [11,16]:
            assert e>=ref-1e-8
            print(d,rank,beta,k,e,ref,residual,(e-ref)*627.509,flush=True)
