import sys,runpy,numpy as np
for distance in [.8,.9,1.,1.1,1.2,1.4,1.6,2.]:
 sys.argv=['blind.py',str(distance)]
 d=runpy.run_path('blind.py')
 print('error kcal/mol', (d['estimate']-np.linalg.eigvalsh(d['H'])[0])*627.509)
