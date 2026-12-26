from core import b,parity
from sparse_spin import solve,m,d,np
delta=b[:,None]^b
dist=np.array([i.bit_count() for i in range(256)])[delta]
same=parity[:,None]==parity
if __name__=='__main__':
    for mask in [dist==2,dist==4,dist==6,dist<=4,dist!=4]:
        keep=(mask & same)|np.eye(m,dtype=bool)
        print(d,len(np.unique(delta[keep])),int((keep.sum()-m)/2),*[round(solve(lambda C,k:(C@C.T)*keep,w),6) for w in [.5,.75,1]])
def families():
    from itertools import combinations
    for pairs in [[129,66,36,24],[3,12,48,192],[9,6,144,96],[17,34,68,136]]:
        yield [x|y for x,y in combinations(pairs,2)]
    for t in range(1,8):
        yield [x for x in range(256) if x.bit_count()==4 and x.bit_count()==(x&sum(1<<i for i in range(8) if (x>>(i^t))&1)).bit_count()]
if __name__=='__main__':
    for family in families():
        keep=np.isin(delta,[0,*family])
        print(d,family,*[round(solve(lambda C,k:(C@C.T)*keep,w),6) for w in [.5,.75,1]])
