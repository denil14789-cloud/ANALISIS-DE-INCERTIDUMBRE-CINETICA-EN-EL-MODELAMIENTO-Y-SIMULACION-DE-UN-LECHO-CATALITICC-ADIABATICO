"""Motor matemático adaptado de PFR_final.py del suplemento del manuscrito Grupo 5.
No sustituye el cuaderno original ni ejecuta DWSIM. Importar desde app.py.
Se conservan las funciones científicas y se parametrizan la geometría y alimentación.
Se omiten las rutinas del suplemento que dependían de archivos DWSIM originales.
"""
import itertools
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
ATM=101325.; R=8.314; P0=141855.; AREA=np.pi*12**2/4; RB=256.; EPS=.303; DP=.00635
NU=np.array([-1.,-.5,1.,0.]); MW=np.array([64.066,31.998,80.063,28.014])/1000
A=np.array([30.178,23.995,35.634,26.159]); B=np.array([42.452,17.507,71.722,6.615])*1e-3; C=np.array([-18.218,-6.628,-31.539,-2.889])*1e-6
CHEM=np.array([[33406,-516.38,10.524,1.3143e-5,-6.1535e-8],[29061.62,-1470.897,11.10778,-1.28484e-3,3.183122e-7],[32986,-404.97,11.171,-8.7925e-5,-8.9809e-9],[29103.63,-2305.946,11.31935,-1.00557e-3,1.706099e-7]])
MAT=np.array([[1,0,1,0],[2,2,3,0],[0,0,0,2]])
def cp(T,chem=False):
    if chem:
        a,b,c,d,e=CHEM.T; return (a+np.exp(b/T+c+d*T+e*T*T))/1000
    return A+B*T+C*T*T
def hs(T,chem=False,ref=298.15):
    if chem: return np.array([quad(lambda u: cp(u,True)[i],ref,T)[0] for i in range(4)])
    return A*(T-ref)+B*(T*T-ref*ref)/2+C*(T**3-ref**3)/3
DH298=-98787.5+NU@hs(298.15,ref=700.)
def dh(T,chem=False,dh298=DH298): return dh298+NU@hs(T,chem)
def k(T): return np.exp([12.16-5473/T,-9.953+8619/T,-71.745+52596/T,-10.68+11300/T])
def rate(T,p,base='s',a=1.):
    if base not in ('s','h'): raise ValueError('Base temporal no admisible')
    s,o,t=p[:3]; k1,k2,k3,kp=k(T)
    return a*(1000 if base=='s' else 1000/3600)*k1*(s*o-t*np.sqrt(max(o,0))/kp)/(22.414*(1+k2*s+k3*t)**2)
def feed(s,o,F=800.):
    if not (np.isfinite([s,o,F]).all() and F>0 and s>0 and o>0 and s+o<1): raise ValueError('Composición no admisible')
    return F*np.array([s,o,0,1-s-o])
def equilibrium(f,T0,P=P0,chem=False,dh298=DH298):
    def xi(T):
        def residual(x):
            fi=f+NU*x; s,o,t=(fi/fi.sum()*P/ATM)[:3]; return t-k(T)[3]*s*np.sqrt(max(o,0))
        return brentq(residual,0,min(f[0],2*f[1]),xtol=1e-12)
    def energy(T): return (f+NU*xi(T))@hs(T,chem)-f@hs(T0,chem)+xi(T)*dh298
    T=brentq(energy,T0,1300,xtol=1e-8); return xi(T)/f[0],T
def solve(T0=673.15,s=.10,o=.11,L=.02,a=1.,base='s',chem=False,dh298=DH298,muadj=False,method='LSODA',rtol=1e-9,max_step=np.inf,keep=False,audit=False,F=800.,P0=P0,D=12.,RB=RB,EPS=EPS,DP=DP):
    if not np.isfinite([F,P0,D,RB,EPS,DP]).all() or min(F,P0,D,RB,DP)<=0 or not 0<EPS<1: raise ValueError('Geometría o alimentación inválida')
    AREA=np.pi*D**2/4
    if not np.isfinite([L,T0,a,rtol]).all() or L<=0 or T0<=0 or a<=0 or rtol<=0 or max_step<=0 or np.isnan(max_step) or base not in ('s','h'): raise ValueError('Entrada no admisible')
    f=feed(s,o,F); xe,te=equilibrium(f,T0,P=P0,chem=chem,dh298=dh298)
    def rhs(z,v):
        x,T,pa=v; P=pa*ATM; fi=f+NU*f[0]*x; y=fi/fi.sum(); r=rate(T,y*pa,base,a); dx=r*RB*AREA/f[0]
        u=fi.sum()*R*T/(P*AREA); rho=P*(y@MW)/(R*T); mu=(3.3777e-5*(T/733)**.6495 if muadj else 3.3e-5*(T/733)**.7)
        dp=-(150*mu*u*(1-EPS)**2/(DP**2*EPS**3)+1.75*rho*u*u*(1-EPS)/(DP*EPS**3))
        return [dx,-dh(T,chem,dh298)*f[0]*dx/(fi@cp(T,chem)),dp/ATM]
    def peak(z,v): return rhs(z,v)[1]
    peak.direction=-1
    def w99(z,v): return v[0]-.99*xe
    w99.direction=1
    def w50(z,v): return v[0]-.5*xe
    w50.direction=1
    sol=solve_ivp(rhs,(0,L),[0,T0,P0/ATM],method=method,rtol=rtol,atol=rtol/100,max_step=max_step,dense_output=True,events=(peak,w99,w50))
    if not sol.success: raise RuntimeError(sol.message)
    z=np.unique(np.r_[0,np.geomspace(max(1e-14,L*1e-10),L,501),sol.t,*sol.t_events]); x,t,pa=sol.sol(z); fi=f[:,None]+NU[:,None]*f[0]*x; p=pa*ATM
    if not np.isfinite([x,t,pa]).all() or fi.min() < -1e-6 or p.min()<=0 or t.min()<=0: raise RuntimeError('Estados no admisibles')
    im=np.argmax(t); f1=fi[:,-1]; pp=f1/f1.sum()*pa[-1]; Q=pp[2]/(pp[0]*np.sqrt(pp[1])); mass=lambda idx: float(sol.t_events[idx][0]*RB*AREA) if len(sol.t_events[idx]) else np.nan
    res={'T0_K':T0,'SO2_pct':s*100,'O2_pct':o*100,'L_m':L,'a':a,'base':base,'X_pct':x[-1]*100,'Xeq_ad_pct':xe*100,'Tsal_K':t[-1],'Tmax_K':t[im],'zTmax_mm':z[im]*1000,'DeltaP_Pa':P0-p[-1],'W50_kg':mass(2),'W99_kg':mass(1),'dominio_completo':bool(t.min()>=693.15 and t.max()<=863.15),'cumple_873_688':bool(T0>=688.15 and t[im]<=873.15),'cumple_893_688':bool(T0>=688.15 and t[im]<=893.15),'cumple_893_698':bool(T0>=698.15 and t[im]<=893.15),'Q_Kp':Q/k(t[-1])[3],'res_elemental_max':max(abs(MAT@(f1-f))),'res_energia_kW':(f1@hs(t[-1],chem)-f@hs(T0,chem)+x[-1]*f[0]*dh298)/1000,'nfev':sol.nfev}
    for i,n in enumerate(['SO2','O2','SO3','N2']):res[n+'_sal_mol_s']=f1[i]
    if audit:
        # Quadrature of the reconstructed rate on each adaptive interval;
        # independent numerical integration, not an independent physical model.
        def integrand(zz):
            xx,tt,pp=sol.sol(zz); ff=f+NU*f[0]*xx
            return rate(tt,ff/ff.sum()*pp,base,a)*RB*AREA
        integral=sum(quad(integrand,lo,hi,epsabs=1e-10,epsrel=1e-8)[0] for lo,hi in zip(sol.t[:-1],sol.t[1:]))
        res.update(Avance_integrado_mol_s=integral,Avance_salida_mol_s=f[0]*x[-1],Residuo_integral_mol_s=integral-f[0]*x[-1])
        for index,label,frac in [(1,'W99',.99),(2,'W50',.5)]:
            res[label+'_error_evento']=float(abs(sol.sol(sol.t_events[index][0])[0]-frac*xe)) if len(sol.t_events[index]) else np.nan
    if keep:
        return res,pd.DataFrame({'z_m':z,'W_kg':z*RB*AREA,'X_pct':100*x,'T_K':t,'P_Pa':p,'r_mol_kg_s':[rate(T,fi[:,i]/fi[:,i].sum()*pa[i],base,a) for i,T in enumerate(t)],**{n+'_mol_s':fi[i] for i,n in enumerate(['SO2','O2','SO3','N2'])}})
    return res
def boundary(s,o,limit,base='s',a=1.,lo=600.,hi=900.):
    fun=lambda T: solve(T,s,o,a=a,base=base)['Tmax_K']-limit
    fl,fh=fun(lo),fun(hi); root=lo if fl==0 else hi if fh==0 else brentq(fun,lo,hi,xtol=1e-6) if fl*fh<0 else np.nan
    return {'SO2_pct':s*100,'O2_pct':o*100,'base':base,'a':a,'limite_K':limit,'lo_K':lo,'hi_K':hi,'f_lo_K':fl,'f_hi_K':fh,'raiz_K':root,'fuera_barrido':bool(np.isfinite(root) and root<673.15)}
def bypass(T,s=.10,o=.11):
    if not 523.15<=T<=793.15: return np.nan
    f=feed(s,o); phi=(f@(hs(793.15)-hs(T)))/(f@(hs(793.15)-hs(523.15)))
    if not -1e-12<=phi<=1+1e-12: raise RuntimeError('Bypass fuera de [0,1]')
    return float(phi)
def metrics(a,b,x1,x2,cols,region='total'):
    # Uniform axial grid, and a separate near-inlet grid for the steep front.
    end=min(x1[-1],x2[-1]); end=min(end,.0002) if region=='entrada' else end
    z=np.linspace(0,end,2001); out=[]
    for name,ca,cb in cols:
        va=np.interp(z,x1,a[ca]); vb=np.interp(z,x2,b[cb]); diff=va-vb
        out.append(dict(region=region,variable=name,MAE=np.mean(abs(diff)),RMSE=np.sqrt(np.mean(diff**2)),max_abs=max(abs(diff)),sesgo=np.mean(diff)))
    return out




def ejecutar(entradas, hipotesis='Ambas', metodo='LSODA'):
    if not 600 <= entradas['T0'] <= 900: raise ValueError('Temperatura de entrada: 600–900 K (rango de interfaz).')
    if not 0 < entradas['s'] < 1 or not 0 < entradas['o'] < 1 or entradas['s']+entradas['o']>=1: raise ValueError('Composición inválida.')
    if not 0.0001 <= entradas['L'] <= 2: raise ValueError('Longitud de interfaz: 0,0001–2 m.')
    if not 0 < entradas['a'] <= 1: raise ValueError('Actividad: mayor que cero y hasta 1.')
    bases={'Ambas':('s','h'),'Por segundo':('s',),'Por hora':('h',)}[hipotesis]
    filas=[]; perfiles={}
    for b in bases:
        r,p=solve(**entradas,base=b,method=metodo,keep=True)
        calor=abs(entradas['F']*entradas['s']*r['X_pct']/100*DH298/1000)
        r['res_energia_pct']=100*abs(r['res_energia_kW'])/calor if calor else np.nan
        r['margen_873_K']=873.15-r['Tmax_K']; r['margen_893_K']=893.15-r['Tmax_K']
        filas.append(r); perfiles[b]=p
    return pd.DataFrame(filas),perfiles

