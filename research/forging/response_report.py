"""Report paired gains by spacing. Intervals cover simulation seeds only."""
import csv
import sys
import numpy as np
from response_run import spacings,root
writer=csv.writer(sys.stdout,lineterminator='\n')
writer.writerow('spacing method mean median passes wins_vs_off gain_vs_off lo95 hi95'.split())
idx=np.random.default_rng(100).integers(100,size=(10000,100))
for d in spacings:
    t=np.genfromtxt(root/'work'/('response-'+d)/'response.csv',delimiter=',',names=True)
    assert np.array_equal(t['seed'],np.arange(10100,10200))
    assert (t['base15']<=t['base12']+1e-8).all() and (t['base12']<=t['base11']+1e-8).all()
    for name in t.dtype.names[1:]:
        a=t[name]
        assert np.isfinite(a).all() and min(a)>-1e-7
        gain=t['off']-a
        lo,hi=np.quantile(gain[idx].mean(axis=1),[.025,.975])
        fixed=name in ('base11','base12','base15','off','full','rank8','rank8full')
        writer.writerow([d,name,round(a.mean(),8),round(np.median(a),8),
                         int(a[0]<.25) if fixed else sum(a<.25),
                         '' if fixed else sum(gain>0),round(gain.mean(),8),
                         '' if fixed else round(lo,8),'' if fixed else round(hi,8)])
