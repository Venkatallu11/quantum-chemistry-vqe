import numpy as np
from sparse_spin import solve, m, d

def block(C, size):
    pop = np.sum(C*C,axis=1)
    ix = np.argsort(-pop)[:size]
    p = np.diag(pop)
    p[np.ix_(ix,ix)] = C[ix]@C[ix].T
    return p

if __name__=='__main__':
    for size in [2,4,6,8,12,16,24,32]:
        print(d,size,*[round(solve(lambda C,k:block(C,size),w),6) for w in [.5,.75,1,1.5]])
