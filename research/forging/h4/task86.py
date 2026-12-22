from experiment import *
from multiprocessing import Pool
def solve(Q):
    # Paired determinants, then symmetry-allowed couplings to dominant pair.
    D=np.array([np.kron(q,q) for q in Q])
    e,w=np.linalg.eigh(D@H@D.T)
    lead=np.argmax(abs(w[:,0]))
    sectors=(Q**2@odd)>.5
    S=np.array([(np.kron(q,Q[lead])+np.kron(Q[lead],q))/np.sqrt(2)
                for i,q in enumerate(Q) if i!=lead and sectors[i]==sectors[lead]])
    B=np.vstack([D,S])
    assert np.allclose(B@B.T,np.eye(len(B)))
    f,u=np.linalg.eigh(B@H@B.T)
    # add a single normalized residual direction to this subspace
    psi=u[:,0]@B
    r=H@psi-f[0]*psi
    if np.linalg.norm(r)<1e-10:return np.array([e[0],f[0],f[0]])
    T=np.vstack([B,r/np.linalg.norm(r)])
    return np.array([e[0],f[0],np.linalg.eigvalsh(T@H@T.T)[0]])
def score(c):
    x=symmetry(c,'raw')
    return np.r_[energy(x),(solve(x[:6])-ev[0])*627.509]
print('hardware',score(hw),'classical',(solve(I)-ev[0])*627.509,flush=True)
def simulator():
    # Joint eigenspaces of each commuting Pauli family on full four-qubit space.
    M=np.array([reduce(np.kron,map(pa.get,l)) for l in labels])
    X=np.zeros((21,16));X[:,b]=R@U.T
    probs=np.zeros((21,4,16))
    for k in range(4):
        for a in np.unique(A[k],axis=0):
            Y=X.astype(complex)
            for j in np.flatnonzero(a):Y=(Y+a[j]*Y@M[j])/2
            bins=(A[k]==a).all(1)
            probs[:,k,bins]=(abs(Y)**2).sum(1)[:,None]/bins.sum()
    assert np.allclose(probs.sum(2),1)
    assert np.allclose(observe(probs),pred(R@U.T))
    return probs
def draw(item):
    kind,seed=item
    rng=np.random.default_rng(seed)
    if kind=='hw':
        n=hw.sum(2)
        return score(rng.multinomial(n,hw/n[:,:,None]))
    return score(rng.multinomial(1100,panels[kind])[:,:,:16])
if __name__=='__main__':
    panels={'local':simulator()}
    data=load('task59*.json')['done']
    for backend in ['forte-1','aria-1']:
        panels[backend]=np.array([[[q.get(f'{i:05b}',0) for i in range(32)] for q in data[backend+'|'+n]['counts']] for n in names])/20000
        assert np.allclose(panels[backend].sum(2),1)
    with Pool(5) as pool:
        for i,kind in enumerate(['hw',*panels]):
            z=np.array(pool.map(draw,[(kind,860000+i*1000+j) for j in range(500)]))
            np.savetxt('t86_'+kind+'.csv',z,delimiter=',',header='task85,paired,dominant_cross,plus_residual')
            print(kind)
            summary(z)
