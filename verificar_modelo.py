import itertools
from pathlib import Path
import pandas as pd
import numpy as np
from modelo_pfr import solve, ejecutar, rate
p=dict(T0=673.15,P0=141855.,F=800.,s=.1,o=.11,L=.02,D=12.,RB=256.,EPS=.303,DP=.00635,a=1.)
r,profiles=ejecutar(p)
for b,x,t,dp in [('s',71.221596,889.824909,28.583536),('h',.828894,675.725897,20.064758)]:
    row=r[r.base==b].iloc[0]
    assert abs(row.X_pct-x)<.0001 and abs(row.Tsal_K-t)<.001 and abs(row.DeltaP_Pa-dp)<.001
    assert row.res_elemental_max<1e-6 and row.res_energia_pct<.01
    print(b, row[['X_pct','Tsal_K','DeltaP_Pa','W99_kg']].to_dict())
    assert np.isfinite(profiles[b].to_numpy()).all()
assert np.isclose(rate(750,np.array([.14,.154,.01]),'s'),3600*rate(750,np.array([.14,.154,.01]),'h'))
dw=pd.read_csv(Path(__file__).with_name('resultados_dwsim.csv')); assert len(dw)==8
assert set(dw.base)=={'s','h'}
d=[solve(T0=t,s=s,o=.11,a=a,base=b) for t,s,a,b in itertools.product([673.15,753.15,833.15],[.08,.10,.12],[1.,.1,.01],['s','h'])]
assert len(d)==54 and sum(x['dominio_completo'] for x in d)==15
assert all(x['base']=='h' for x in d if x['dominio_completo'])
print('54 escenarios; 15 sin excursiones térmicas detectadas, todos Hh. Pruebas del motor aprobadas.')
