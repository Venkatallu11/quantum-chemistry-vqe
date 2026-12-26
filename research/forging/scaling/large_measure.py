"""H10 partial spin sensitivity. Adaptive choice uses only sampled populations."""
from large import np,n,d,b,m,run
assert n==10
mask=np.bitwise_xor.outer(b,b)
keys=[x for x in range(1<<n) if x.bit_count()==4 and (x&0xaaa).bit_count()%2==0]
I,J=np.array([np.where(np.triu(mask==x,1)) for x in keys]).transpose(1,0,2)
assert I.shape==(110,60)
def make(mode,seed):
    history=[]
    def update(C,k):
        if mode=='full':return C@C.T
        if k==0:return np.diag(np.eye(1,m)[0])
        rng=np.random.default_rng([102,seed,k])
        pop=.98*np.sum(C*C,axis=1)+.02/m
        size=3376 if mode=='pop' else 944
        obs=rng.multinomial(size,pop)/size
        P=np.diag(obs)
        if mode!='pop':
            order=np.argsort(-np.sum(obs[I]*obs[J],axis=1),kind='stable')[:38]
            i,j=I[order],J[order]
            mass=(pop[i]+pop[j])/2
            cross=.98*np.einsum('ij,ij->i',C[i.ravel()],C[j.ravel()]).reshape(i.shape)
            probs=np.column_stack([mass+cross,mass-cross,1-2*mass.sum(axis=1)])
            assert probs.min()>-1e-10
            counts=rng.multinomial(64,np.maximum(probs,0))
            est=(counts[:,:60]-counts[:,60:120])/128
            sq=obs[i]*obs[j]
            est*=sq/np.maximum(sq+(obs[i]+obs[j])/256,1e-15)
            bound=np.sqrt(sq)
            est=np.clip(est,-bound,bound)
            if mode=='random':est*=rng.choice([-1,1],size=i.shape)
            P[i,j]=P[j,i]=est
        if k<3:return P
        history.append(P)
        return np.mean(history,axis=0)
    return update

if __name__=='__main__':
    import sys
    ref=np.loadtxt(f'ref{n}_{d}.txt')[0]
    for seed in range(int(sys.argv[3]),24,3):
        values=[]
        for mode in ('bounded','pop','random'):
            e=list(run(n,11,.45,make(mode,seed)))[-1][1]
            values.append((e-ref)*627.509)
        print(seed,*values,flush=True)
