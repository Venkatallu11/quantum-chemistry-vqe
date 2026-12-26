from trials import *
def overlap(y):
    vec=build(y)
    return (vec@seed)**2/(vec@vec)
scores=[]
for rep in range(1000,1100):
    y,rng=trial(rep)
    scores.append([overlap(y),overlap(abs(y)),overlap(y*rng.choice([-1,1],y.shape))])
v=np.array(scores)
np.savetxt(name+'.fid.csv',v,delimiter=',',header='measured,positive,random')
print(name,'fidelity',np.median(v,0),sum(v[:,0]>v[:,2]))
