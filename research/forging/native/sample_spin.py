"""Task 97. Ideal pair-basis sampling of a reduced spin state."""
import csv
import sys
from masks import delta, same, dist
from sparse_spin import np, m, d, solve

keep = same & (dist==4)
pairs = [np.where((delta==x)&np.triu(keep,1)) for x in np.unique(delta[keep])]
assert len(pairs)==38 and all(len(i)==18 and len(set([*i,*j]))==36 for i,j in pairs)
i,j = (np.stack(t) for t in zip(*pairs))
a,b = i.ravel(),j.ravel()

def exact(C,k):
    P = np.diag(np.sum(C*C,axis=1))
    P[a,b] = P[b,a] = np.einsum('ij,ij->i',C[a],C[b])
    return P

def sample(C,k,mode,seed,scale=1,noise=0):
    if k==0:
        return exact(C,k)  # known HF initializer
    rng = np.random.default_rng([97,seed,k])
    pop = (1-noise)*np.sum(C*C,axis=1)+noise/m
    shots = (3376 if mode=='allpop' else 944)*scale
    P = np.diag(rng.multinomial(shots,pop)/shots)
    if mode in ('allpop','pop'):
        return P
    # Sum and difference basis probabilities. Unpaired outcomes are pooled.
    mass = (pop[i]+pop[j])*.5
    cross = (1-noise)*np.einsum('ij,ij->i',C[a],C[b]).reshape(i.shape)
    probs = np.column_stack([mass+cross,mass-cross,1-2*mass.sum(axis=1)])
    assert probs.min()>-1e-12
    n = 64*scale
    counts = rng.multinomial(n,np.maximum(probs,0))
    est = (counts[:,:18]-counts[:,18:36])/(2*n)
    if mode in ('bounded','bounded_random'):
        obs = P.diagonal()
        bound2 = obs[i]*obs[j]
        var = (obs[i]+obs[j])/(4*n)
        est *= bound2 / np.maximum(bound2+var,1e-15)
        bound = np.sqrt(bound2)
        est = np.clip(est,-bound,bound)
    if mode in ('random','bounded_random'):
        est *= rng.choice([-1,1],size=est.shape)
    P[i,j] = P[j,i] = est
    return P

def filtered(mode,seed,weight=.75,noise=0):
    history = []
    def update(C,k):
        p = sample(C,k,mode,seed,noise=noise)
        if k<3:
            return p
        history.append(p)
        return np.mean(history,axis=0)
    return solve(update,weight)

if __name__=='__main__':
    target = solve(exact,.75)
    assert abs(target-solve(lambda C,k:(C@C.T)*(keep|np.eye(m,dtype=bool)),.75))<1e-8
    print(float(d),target)
    fresh = sys.argv[2]=='fresh'
    modes = ['measured','random','pop','allpop','bounded','bounded_random']
    smooth = ['measured','random','allpop','bounded','bounded_random'] if fresh else []
    start = 5000 if fresh else 0
    with open('panel.csv','w') as f:
        w = csv.writer(f)
        w.writerow(['seed','exact',*modes,*['avg_'+s for s in smooth]])
        for seed in range(start,start+int(sys.argv[1])):
            w.writerow([seed,target,*[solve(lambda C,k:sample(C,k,mode,seed),.75) for mode in modes],
                        *[filtered(mode,seed) for mode in smooth]])
