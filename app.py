from pathlib import Path
import io, json, zipfile, itertools
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st
from modelo_pfr import ejecutar, solve, DH298

st.set_page_config(page_title='SO₂-PFR Simulator | UNAC',page_icon='⚗️',layout='wide')
BASE=dict(T0=673.15,P0=141855.,F=800.,s=.10,o=.11,L=.02,D=12.,RB=256.,EPS=.303,DP=.00635,a=1.)
LABEL={'s':'Hₛ — por segundo','h':'Hₕ — por hora'}
TITLE='ANALISIS DE INCERTIDUMBRE CINETICA EN EL MODELAMIENTO Y SIMULACION DE UN LECHO CATALITICO ADIABATICO DE OXIDACION DE SO2 A SO3 MEDIANTE PYTHON Y DWSIM.'
st.title('SO₂-PFR Simulator')
st.caption('Universidad Nacional del Callao · Facultad de Ingeniería Química')
st.write(TITLE)
st.caption('Raymundo Máximo del Carmen Carranza Noriega · Yande Zamira Lazo Maza · Jemima Mendoza Rosario · Denilson Esmith Espinoza Contreras')
st.warning('Modelo de investigación computacional. No es una base validada de dimensionamiento industrial. El factor 3600 no resuelve toda la incertidumbre cinética.')
@st.cache_data(show_spinner=False)
def simular(p,h,m): return ejecutar(p,h,m)
@st.cache_data(show_spinner=False)
def matriz_articulo():
    return pd.DataFrame([solve(T0=t,s=s,o=.11,a=a,base=b) for t,s,a,b in itertools.product([673.15,753.15,833.15],[.08,.10,.12],[1.,.1,.01],['s','h'])])
@st.cache_data(show_spinner=False)
def barrido(p,k,factor,lo,hi,n,method):
    rows=[]
    for v,b in itertools.product(np.linspace(lo,hi,n),('s','h')):
        kw=dict(p); kw[k]=v*factor
        rows.append(dict(valor=v,**solve(**kw,base=b,method=method)))
    return pd.DataFrame(rows)
def tabla(df):
    d=df.copy()
    if 'base' in d: d['base']=d['base'].map(LABEL)
    return d

def figura(perfiles,log):
    fig,axs=plt.subplots(2,2,figsize=(11,7),constrained_layout=True)
    for ax,(k,label) in zip(axs.flat,[('X_pct','Conversión SO₂ (%)'),('T_K','Temperatura (K)'),('P_Pa','Presión (Pa)'),('r_mol_kg_s','Velocidad neta (mol/kg/s)')]):
        for b,p in perfiles.items():
            d=p[p.z_m>0] if log else p
            ax.plot(d.z_m*1000,d[k],label=LABEL[b])
        if log: ax.set_xscale('log')
        if k=='T_K':
            ax.axhspan(693.15,863.15,color='green',alpha=.10,label='Intervalo de ajuste'); ax.axhline(873.15,color='orange',ls='--',label='Criterio 873,15 K'); ax.axhline(893.15,color='red',ls=':',label='Criterio 893,15 K')
        ax.set(xlabel='Posición axial (mm)',ylabel=label); ax.grid(alpha=.2); ax.legend(fontsize=8)
    return fig

def guardar_figura(z,n,fig):
    buf=io.BytesIO(); fig.savefig(buf,format='png',dpi=180,bbox_inches='tight'); z.writestr(n,buf.getvalue()); plt.close(fig)

with st.sidebar:
    st.header('Condiciones de operación')
    with st.form('parametros'):
        T=st.number_input('Temperatura de entrada (K)',600.,900.,673.15,step=1.,format='%.2f')
        P=st.number_input('Presión (Pa)',min_value=1000.,max_value=2e6,value=141855.,step=100.)
        F=st.number_input('Flujo molar total (mol/s)',min_value=1.,max_value=5000.,value=800.,step=10.)
        s=st.number_input('SO₂ (% molar)',5.,15.,10.,step=.5)
        o=st.number_input('O₂ (% molar)',5.,20.,11.,step=.5)
        L=st.number_input('Longitud del lecho (m)',.0001,2.,.02,step=.001,format='%.4f')
        D=st.number_input('Diámetro (m)',min_value=.1,max_value=30.,value=12.)
        rb=st.number_input('Densidad aparente (kg/m³)',min_value=1.,max_value=2000.,value=256.)
        eps=st.number_input('Porosidad',.05,.95,.303,step=.001,format='%.3f')
        dp=st.number_input('Diámetro de partícula (m)',.0001,.1,.00635,step=.0001,format='%.5f')
        a=st.number_input('Actividad catalítica',.01,1.,1.,step=.01)
        h=st.selectbox('Hipótesis cinética',['Ambas','Por segundo','Por hora'])
        m=st.selectbox('Integrador',['LSODA','Radau','BDF'])
        submitted=st.form_submit_button('Ejecutar simulación',type='primary')
    st.caption('Los límites del formulario son controles informáticos, no límites certificados de operación.')
if submitted:
    p=dict(T0=T,P0=P,F=F,s=s/100,o=o/100,L=L,D=D,RB=rb,EPS=eps,DP=dp,a=a)
    try:
        with st.spinner('Integrando balances…'): result=simular(p,h,m)
        st.session_state.update(p=p,h=h,m=m,result=result)
        for key in ['sens','sens_var']: st.session_state.pop(key,None)
    except Exception as e: st.error(f'No se completó la simulación: {e}. Se conservan los últimos resultados válidos.')
if 'result' not in st.session_state:
    st.session_state.update(p=BASE.copy(),h='Ambas',m='LSODA',result=simular(BASE,'Ambas','LSODA'))
p=st.session_state.p; summary,profiles=st.session_state.result
st.caption(f"Resultados vigentes: T₀ = {p['T0']:.2f} K · P₀ = {p['P0']:.0f} Pa · L = {p['L']:.5f} m · {st.session_state.m}. Para actualizar, pulse Ejecutar simulación.")
tabs=st.tabs(['Resultados','Modelo matemático','DWSIM','Sensibilidad','54 escenarios','Descargas y ayuda'])
with tabs[0]:
    st.subheader('Resultados calculados')
    st.write(f"N₂: {100*(1-p['s']-p['o']):.2f} % · Masa del lecho: {np.pi*p['D']**2/4*p['L']*p['RB']:.4f} kg")
    for _,r in summary.iterrows():
        st.markdown('**'+LABEL[r.base]+'**'); c=st.columns(4)
        c[0].metric('Conversión',f'{r.X_pct:.3f} %'); c[1].metric('T salida',f'{r.Tsal_K:.2f} K'); c[2].metric('Caída de presión',f'{r.DeltaP_Pa:.3f} Pa'); c[3].metric('T máxima detectada',f'{r.Tmax_K:.2f} K')
        if not r.dominio_completo: st.warning('Se detectaron temperaturas fuera del intervalo de ajuste cinético (693,15–863,15 K).')
        if p['L']/p['DP']<10: st.caption('Lecho corto respecto al diámetro de partícula: interpretar con cautela la hipótesis de medio continuo.')
    cols=['base','X_pct','Tsal_K','Tmax_K','DeltaP_Pa','W50_kg','W99_kg','Q_Kp','res_elemental_max','res_energia_pct','margen_873_K','margen_893_K']
    st.dataframe(tabla(summary[cols]),hide_index=True)
    st.caption('W₉₉: masa para alcanzar el 99 % de la conversión de equilibrio adiabático. Un valor vacío significa que no se detectó el cruce dentro del lecho.')
    log=st.checkbox('Eje axial logarítmico',value=False)
    fig=figura(profiles,log); st.pyplot(fig); plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,4))
    for b,d in profiles.items():
        for n in ['SO2','O2','SO3','N2']: ax.plot(d.z_m*1000,d[n+'_mol_s'],label=f'{n} ({b})')
    ax.set(xlabel='Posición axial (mm)',ylabel='Flujo molar (mol/s)'); ax.legend(ncol=2); ax.grid(alpha=.2); st.pyplot(fig); plt.close(fig)
with tabs[1]:
    st.subheader('Fundamento del modelo')
    st.latex(r'SO_2+\frac12 O_2\rightleftharpoons SO_3')
    st.latex(r'A=\pi D^2/4,\quad W=\rho_b AL')
    st.latex(r'\frac{dX}{dz}=\frac{a(-r_{SO_2})\rho_b A}{F_{SO_2,0}}')
    st.latex(r'\frac{dT}{dz}=\frac{[-\Delta H_r(T)]F_{SO_2,0}(dX/dz)}{\sum_i F_i C_{p,i}(T)}')
    st.latex(r'-\frac{dP}{dz}=\frac{150\mu(1-\varepsilon)^2u}{d_p^2\varepsilon^3}+\frac{1.75\rho u^2(1-\varepsilon)}{d_p\varepsilon^3}')
    st.latex(r'r_C=\frac{k_1[p_{SO_2}p_{O_2}-p_{SO_3}\sqrt{p_{O_2}}/K_p]}{22.414(1+K_2p_{SO_2}+K_3p_{SO_3})^2}')
    st.latex(r'-r_{SO_2}=1000 f_t r_C,\quad f_t=1\;(H_s),\quad f_t=1/3600\;(H_h)')
    st.write('Presiones parciales en atm para la cinética; presión de entrada en Pa. El factor de actividad se aplica una sola vez. Capacidades caloríficas polinómicas y entalpía corregida por Kirchhoff. Se conserva el divisor 22,414 bajo la convención del artículo.')
    st.write('Integración con SciPy solve_ivp; equilibrio con Brent. El modelo no resuelve explícitamente las resistencias de transporte gas–sólido ni la difusión intraparticular.')
with tabs[2]:
    st.subheader('Comparación con DWSIM 10.2.15.0')
    st.info('Comparación independiente del formulario: caso base fijo del artículo (673,15 K, 141 855 Pa, 800 mol/s, 10 % SO₂, 11 % O₂, L = 0,02 m). No se ejecuta DWSIM desde esta aplicación.')
    step=st.selectbox('Paso fraccionario de volumen dV (adimensional)',[.002,.001,.0005,.0001],index=1,format_func=lambda x:f'{x:g}')
    dw=pd.read_csv(Path(__file__).with_name('resultados_dwsim.csv'))
    py,_=simular(BASE,'Ambas','LSODA'); rows=[]
    for b in ('s','h'):
        r=py[py.base==b].iloc[0]; d=dw[(dw.base==b)&np.isclose(dw.paso,step)].iloc[0]
        for name,k,dk in [('Conversión (%)','X_pct','X_pct'),('Temperatura salida (K)','Tsal_K','Tsal_K'),('Caída de presión del perfil (Pa)','DeltaP_Pa','DeltaP_perfil_Pa')]:
            delta=r[k]-d[dk]; rows.append(dict(base=b,Variable=name,Python=r[k],DWSIM=d[dk],Diferencia=delta,**{'Diferencia relativa (%)':100*delta/abs(d[dk])}))
    comp=pd.DataFrame(rows); st.dataframe(tabla(comp),hide_index=True)
    st.caption('Para conversión, la diferencia absoluta se expresa en puntos porcentuales. La concordancia entre programas no constituye validación experimental ni demuestra convergencia axial.')
with tabs[3]:
    st.subheader('Sensibilidad: un factor a la vez')
    options={'Temperatura (K)':('T0',1.,600.,900.,673.15,833.15),'SO₂ (%)':('s',.01,5.,15.,8.,12.),'O₂ (%)':('o',.01,5.,20.,8.,14.),'Longitud (m)':('L',1.,.0001,2.,.0001,.5),'Actividad':('a',1.,.01,1.,.01,1.)}
    variable=st.selectbox('Variable',list(options)); k,factor,low,high,dlo,dhi=options[variable]
    with st.form('sens_'+k):
        lo=st.number_input('Mínimo',low,high,dlo,format='%.4f'); hi=st.number_input('Máximo',low,high,dhi,format='%.4f'); n=st.slider('Puntos',2,20,5); go=st.form_submit_button('Calcular sensibilidad')
    if go:
        try:
            if not lo<hi: raise ValueError('El mínimo debe ser menor que el máximo.')
            with st.spinner('Calculando escenarios…'): st.session_state.sens=barrido(p,k,factor,lo,hi,n,st.session_state.m)
            st.session_state.sens_var=variable
        except Exception as e: st.error(str(e))
    if 'sens' in st.session_state:
        d=st.session_state.sens; name=st.session_state.sens_var; st.caption('Último barrido calculado: '+name); st.dataframe(tabla(d[['valor','base','X_pct','Tmax_K','DeltaP_Pa']]),hide_index=True)
        fig,axs=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
        for b,g in d.groupby('base'):
            for ax,col,y in zip(axs,['X_pct','Tmax_K'],['Conversión (%)','T máxima (K)']): ax.plot(g.valor,g[col],marker='o',label=LABEL[b]); ax.set(xlabel=name,ylabel=y); ax.legend(); ax.grid(alpha=.2)
        st.pyplot(fig); plt.close(fig)
with tabs[4]:
    st.subheader('Matriz combinada del artículo')
    st.write('54 escenarios fijos: 3 temperaturas × 3 fracciones de SO₂ × 3 actividades × 2 bases temporales. Las demás entradas corresponden al caso base, no al formulario lateral.')
    if st.button('Calcular los 54 escenarios'):
        try:
            with st.spinner('Integrando 54 escenarios…'): st.session_state.matriz=matriz_articulo()
        except Exception as e: st.error(str(e))
    if 'matriz' in st.session_state:
        d=st.session_state.matriz; st.metric('Sin excursiones térmicas detectadas',f'{int(d.dominio_completo.sum())} / {len(d)}'); st.dataframe(tabla(d[['T0_K','SO2_pct','a','base','X_pct','Tmax_K','dominio_completo']]),hide_index=True)
        st.caption('Clasificación según puntos evaluados; no certifica todos los extremos continuos ni la validez física integral.')
with tabs[5]:
    st.subheader('Exportar resultados')
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
        z.writestr('entradas.json',json.dumps(dict(parametros=p,hipotesis=st.session_state.h,integrador=st.session_state.m),indent=2))
        z.writestr('resumen.csv',summary.to_csv(index=False))
        for b,d in profiles.items(): z.writestr(f'perfil_{b}.csv',d.to_csv(index=False))
        z.writestr('comparacion_dwsim_caso_base.csv',comp.to_csv(index=False))
        guardar_figura(z,'perfiles_axiales.png',figura(profiles,False))
        if 'sens' in st.session_state: z.writestr('sensibilidad.csv',st.session_state.sens.assign(variable=st.session_state.sens_var).to_csv(index=False))
        if 'matriz' in st.session_state: z.writestr('matriz_54.csv',st.session_state.matriz.to_csv(index=False))
    st.download_button('Descargar resultados ZIP',buf.getvalue(),'Resultados_SO2_PFR.zip','application/zip')
    st.markdown('**Uso:** modifique los parámetros en el panel lateral, pulse Ejecutar simulación, consulte los perfiles y descargue los resultados. Las pestañas de sensibilidad y matriz requieren sus propios botones. DWSIM utiliza resultados archivados del caso base.')
    st.markdown('**Referencia:** Articulo_SO2_PFR_vf4.pdf, Grupo 5, UNAC. Cuaderno original y reproducción complementaria del Anexo F. Aplicación adaptada del cuaderno SO2_PFR_Colab_v2.')
