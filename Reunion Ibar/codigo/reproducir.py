"""Reproduce con datos publicados los resultados principales de los cuatro articulos.
Uso: python reproducir.py   (necesita numpy, scipy, pandas/csv, matplotlib, astropy)
Datos: vales_tabla2.csv = Tabla 2 de Villanueva et al. 2017 (arXiv:1705.09826)."""
import csv, os
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import odr, stats
from scipy.integrate import quad
from astropy.cosmology import FlatLambdaCDM
import astropy.units as u
AQUI=os.path.dirname(os.path.abspath(__file__)); FIG=os.path.join(AQUI,'..','figuras')
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10,'axes.grid':True,'grid.alpha':.25,
  'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False})
AZ,NA,VE,GR='#1f4e79','#c55a11','#2e7d5b','#8a8a8a'
cos=FlatLambdaCDM(H0=70,Om0=.3); DL=lambda z: cos.luminosity_distance(z).value
rng=np.random.default_rng(1)
def f(x):
    try: return float(x)
    except: return np.nan
R=list(csv.DictReader(open(os.path.join(AQUI,'vales_tabla2.csv'))))
C={k:np.array([f(r[k]) for r in R]) for k in R[0] if k not in('det','morf')}
det=np.array([r['det'] for r in R]); mor=np.array([r['morf'] for r in R])
si=det=='si'; merger=np.array([m.startswith('M') for m in mor]); bd=si&~merger
def ols(x,y):
    r=stats.linregress(x,y); return r.slope,r.stderr,r.intercept,r.intercept_stderr,np.std(y-r.slope*x-r.intercept,ddof=2)
def ortog(x,y,ex,ey):
    m=odr.ODR(odr.RealData(x,y,ex,ey),odr.Model(lambda B,x:B[0]*x+B[1]),beta0=[1,0]).run(); return m.beta,m.sd_beta

print('=== 1. VALES I ===')
L=3.25e7*C['SCO']*C['nu_obs']**-2*DL(C['z'])**2*(1+C['z'])**-3/1e10
q=L[si]/C['LCO10'][si]; print('L\'CO recalculada/tabla: mediana %.3f, rango %.3f-%.3f'%(np.median(q),q.min(),q.max()))
x,y=np.log10(C['LCO10'][bd]*1e10),C['logLIR'][bd]; ex=C['e_LCO10'][bd]/C['LCO10'][bd]/np.log(10)
print('N B/D detectadas',bd.sum(),' M',(si&merger).sum())
print('Ec.3 LIR-LCO  OLS: m=%.2f±%.2f b=%.2f±%.2f disp=%.2f'%ols(x,y)); ajL=ols(x,y)
b=ortog(x,y,np.hypot(ex,.1),np.hypot(C['e_logLIR'][bd],.1)); print('   ortogonal m=%.2f±%.2f b=%.2f'%(b[0][0],b[1][0],b[0][1]))
xs,ys=C['logMH2'][bd],np.log10(C['SFR'][bd]); print('Ec.4 SFR-MH2  OLS: m=%.2f±%.2f b=%.2f±%.2f disp=%.2f'%ols(xs,ys))
print('SFR/(1e-10 LIR): mediana %.3f'%np.median(C['SFR']/(1e-10*10**C['logLIR'])))
con=~np.isnan(C['SFE']); S=C['SFE']
print('SFE: con dato %d; >4.32: %d mediana %.2f; <=4.32: %d mediana %.2f; global 49: %.2f; global B/D %.2f'%(con.sum(),(con&(S>4.32)).sum(),np.median(S[con&(S>4.32)]),(con&(S<=4.32)).sum(),np.median(S[con&(S<=4.32)]),np.median(S[si]),np.median(S[bd])))
inter=si&(S>4.32); print('  detectadas con SFE>4.32: %d, de ellas mergers %d'%(inter.sum(),(inter&merger).sum()), ' no-mergers todos con SFE>4.32:',(con&(S>4.32)&~merger).sum(),' det:',det[con&(S>4.32)&~merger])
res=~np.isnan(C['R_kpc']); print('KS 21 resueltas: OLS m=%.2f±%.2f b=%.2f±%.2f disp=%.2f'%ols(C['Sgas'][res],C['SSFR'][res]))
# recalculo de densidades superficiales, gas molecular solo
A=2*np.pi*(C['R_kpc'][res])**2
s_m=C['logMH2'][res]-np.log10(A*1e6); s_s=np.log10(C['SFR'][res]/A)
print('  SFR/area vs tabla: dif media %.2f'%np.mean(s_s-C['SSFR'][res]),'  MH2/area - tabla(gas total): %.2f'%np.mean(s_m-C['Sgas'][res]))
print('  KS molecular recalculada: m=%.2f±%.2f b=%.2f±%.2f disp=%.2f'%ols(s_m,s_s))
sfe=lambda l: .19*(l-11.45)-8.26-.41*np.arctan(-4.84*(l-11.45))
for l in(10.5,11,11.45,12,12.5): print('  Ec.7 logLIR=%.2f -> tau=%.2f Gyr'%(l,10**-sfe(l)/1e9))
fg=10**C['logMH2']/(10**C['logMH2']+10**C['logMstar']); print('f_H2 rango (det) %.2f-%.2f'%(fg[si].min(),fg[si].max()))
fig,a=plt.subplots(1,2,figsize=(7.6,3.3))
a[0].errorbar(x,y,xerr=ex,fmt='o',ms=4,color=AZ,lw=.7,label='bulbo/disco (44)')
m=si&merger; a[0].plot(np.log10(C['LCO10'][m]*1e10),C['logLIR'][m],'D',mfc='none',color=NA,label='fusiones (5)')
m=det=='baja'; a[0].plot(np.log10(C['LCO10'][m]*1e10),C['logLIR'][m],'*',color=GR,label='baja señal (12)')
g=np.linspace(8.2,10.4,9); a[0].plot(g,.95*g+2.0,'k-',lw=1.2,label='Ec. (3) del artículo'); a[0].plot(g,ajL[0]*g+ajL[2],'--',color=VE,label='mi ajuste OLS')
a[0].set(xlabel=r"$\log L'_{\rm CO}$ [K km s$^{-1}$ pc$^2$]",ylabel=r'$\log L_{\rm IR}$ [$L_\odot$]'); a[0].legend(fontsize=7)
g=np.linspace(10,12.3,200); a[1].fill_between(g,sfe(g)+9-.5,sfe(g)+9+.5,color=AZ,alpha=.12); a[1].plot(g,sfe(g)+9,color='k',label='Ec. (7) $\\pm$0,5 dex')
for mk,s,c,l in((bd,'o',AZ,'bulbo/disco'),(si&merger,'D',NA,'fusiones'),(det=='baja','*',GR,'baja señal')): a[1].plot(C['logLIR'][mk],np.log10(S[mk]),s,ms=4 if s!='*' else 6,mfc='none' if s=='D' else c,color=c,label=l)
a[1].set(xlabel=r'$\log L_{\rm IR}$ [$L_\odot$]',ylabel=r'$\log$ SFE [Gyr$^{-1}$]'); a[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG+'/vales.pdf'); plt.close()

print('\n=== 2. Ibar+2010 ===')
ln=np.log(1400/610); s14,s61=6.,15.
for al in(-.75,-1.,-.05): print('alpha=%.2f -> p=%.2f'%(al,1-2*al))
print('error de la media .29/sqrt(28)=%.3f'%(.29/np.sqrt(28)))
def sig(S,al=-.75): S6=S*(610/1400)**al; return np.hypot(s14/S,s61/S6)/ln
for S0 in(40,60,100,150): print('S14=%d uJy: S610=%.0f, sigma_alpha=%.2f, alpha max detectable=%.2f'%(S0,S0*(610/1400)**-.75,sig(S0),np.log(S0/45)/ln))
# Monte Carlo: dispersion de alpha debida solo al ruido
S0=40*(1-rng.random(200000))**(-1/1.3); S0=S0[S0<400]
for intr in(0,.2):
    al=rng.normal(-.75,intr,S0.size); S6=S0*(610/1400)**al
    o1=S0+rng.normal(0,s14,S0.size); o6=S6+rng.normal(0,s61,S0.size); k=(o1>40)&(o6>45)
    ao=np.log(o1[k]/o6[k])/ln; print('MC dispersion intrinseca %.2f -> observada %.2f, media %.2f'%(intr,ao.std(),ao.mean()))
fig,a=plt.subplots(figsize=(5.4,3.2)); g=np.geomspace(30,400,200)
a.fill_between(g,-.75-.29,-.75+.29,color=GR,alpha=.2,label=r'media $\pm$ dispersión publicadas'); a.axhline(-.75,color='k',lw=1)
a.plot(g,-.75+sig(g),color=AZ,label=r'$-0{,}75\pm\sigma_\alpha$ (solo ruido)'); a.plot(g,-.75-sig(g),color=AZ)
a.plot(g,np.log(g/45)/ln,'--',color=NA,label=r'límite por detectar a 610 MHz'); a.axvline(40,ls=':',color='k',lw=1); a.text(41,.43,r'corte 40 $\mu$Jy',fontsize=8)
a.set(xscale='log',ylim=(-1.8,.6),xlabel=r'$S_{1400}$ [$\mu$Jy]',ylabel=r'$\alpha^{1400}_{610}$'); a.set_xticks([40,60,100,200,400],['40','60','100','200','400']); a.minorticks_off(); a.legend(fontsize=7,loc='lower right')
fig.tight_layout(); fig.savefig(FIG+'/ibar2010.pdf'); plt.close()

print('\n=== 3. Orellana+2020 ===')
print('Ec1+Ec2: coef 2.35/.95=%.2f, 1/.95=%.2f, cte=%.2f'%(2.35/.95,1/.95,(12.85-28.6)/.95),' Ec.3(VALES) en W: %.2f'%(2.0+np.log10(3.828e26)))
xi=lambda lL,z: 2.47*(1+z)**-.12+1.05*lL-16.5
dxi=1.05
def phi(LL,z,aL=2.1):
    l=LL/(1+z)**aL/1.95e19; return 22.9e-3*l**(1-.84)*np.exp(-.5/.94**2*np.log10(1+l)**2)
def rho(z,lo=9,hi=11,aco=3.6):
    def g(lm):
        lL=(lm-np.log10(aco)-2.47*(1+z)**-.12+16.5)/1.05; return 10**lm*phi(10**lL,z)/dxi
    return quad(g,lo,hi)[0]
for z in(.05,.2,.5,.8,1.1,1.5): print('z=%.2f rho(9-11)=%.2e  rho(7-12.5)=%.2e'%(z,rho(z),rho(z,7,12.5)))
print('crecimiento z=.05->1.5: %.1f (9-11), %.1f (7-12.5)'%(rho(1.5)/rho(.05),rho(1.5,7,12.5)/rho(.05,7,12.5)))

print('\n=== 4. Cornil-Baiotto+2026 ===')
z=2.7768; print('escala kpc/arcsec: %.2f ; nu_obs CO(3-2)=%.3f GHz; 98.8 GHz -> %.0f um reposo'%(cos.kpc_proper_per_arcmin(z).value/60,345.796/(1+z),299792.458/98.8/(1+z)))
ci=np.cos(np.radians(70)); A=np.pi*1600**2
print('Sigma_mol=(1/2)M cos i/A = %.0f Msun/pc2 ; Sigma_SFR=%.2f ; tau=%.2f Gyr; fgas=%.2f'%(.5*5e10*ci/A,.5*47*ci/(A/1e6),5e10/47/1e9,5/9))
Lco=5e10/3.0*.56; Sdv=Lco/(3.25e7*91.558**-2*DL(z)**2*(1+z)**-3); print('L\'CO(3-2) intrinseca=%.2e -> flujo intrinseco %.3f Jy km/s; x19.3 = %.1f'%(Lco,Sdv,Sdv*19.3))
co=np.array([[2.3,2.0,1.18],[2.0,2.1,.95],[2.2,2.3,.94],[1.8,1.5,1.17],[1.4,1.6,.89],[1.4,.5,2.56]]); du=np.array([[2.0,2.3,.85],[1.9,2.3,.82],[2.0,2.2,.9],[1.3,1.5,.84],[1.7,1.6,1.09]])
print('tau medio CO %.2f, polvo %.2f'%(co[:,2].mean(),du[:,2].mean()))
for n,T in(('CO sin 6',co[:5]),('polvo',du),('todos sin 6',np.vstack([co[:5],du]))): print('k',n,'%.2f±%.2f'%ols(np.log10(T[:,0]),np.log10(T[:,1]))[:2])
for lam in(300,200):
    for dx in(700,800,900): ts=5*(dx/lam)**2; print('lambda=%d dx=%d: tau_sf=%.1f  t_CO=%.1f Myr'%(lam,dx,ts,ts-5+1.5))
# comparacion con VALES
for s in(1300,2300): print('KS de VALES (1.26,-3.6) en Sigma=%d -> %.1f Msun/yr/kpc2'%(s,10**(1.26*np.log10(s)-3.6)))
# juguete diagrama diapason
n=1500; P=rng.uniform(0,10,(n,2)); fase=rng.uniform(0,1,n); tc,ts,to=20.,5.,1.5; T=tc+ts-to
gas=fase*T<tc; est=fase*T>tc-to; ap=np.geomspace(.1,4,14)
def rama(sel):
    out=[]
    for d in ap:
        g=s=0
        for c in P[sel]:
            if np.all((c>2)&(c<8)):
                k=np.hypot(*(P-c).T)<d/2; g+=(gas&k).sum(); s+=(est&k).sum()
        out.append(g/max(s,1)/(gas.sum()/est.sum()))
    return np.array(out)
fig,a=plt.subplots(1,2,figsize=(7.6,3.1)); k=(P<4).all(1)
a[0].plot(*P[k&gas&~est].T,'o',ms=3.5,color=AZ,label='solo gas'); a[0].plot(*P[k&est&~gas].T,'*',ms=6,color=NA,label='solo estrellas'); a[0].plot(*P[k&est&gas].T,'s',ms=4,color=VE,label='ambos')
a[0].set(xlabel='x [kpc]',ylabel='y [kpc]',aspect='equal'); a[0].legend(fontsize=7,loc='upper left',bbox_to_anchor=(1,1)); a[0].grid(False)
a[1].loglog(ap,rama(gas),'o-',ms=4,color=AZ,label='centrado en gas'); a[1].loglog(ap,rama(est),'o-',ms=4,color=NA,label='centrado en estrellas'); a[1].axhline(1,color='k',lw=1)
a[1].set(xlabel='diámetro de apertura [kpc]',ylabel='gas/estrellas (relativo)'); a[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG+'/diapason.pdf'); plt.close()

print('\n=== 5. Prueba piloto de la idea ===')
# Tabla 1 de Orellana+2020: id, [S3,e],[S6,e],[S10,e],[S15,e] en uJy, alpha, e
J={324931:((3,510,57),(15,138,30)),543473:((6,291,22),(10,170,11),(15,154,20)),491545:((6,347,46),(10,213,18),(15,164,23)),15049:((6,93,9),(10,12,14),(15,63,17)),
319660:((6,192,28),(10,150,16),(15,134,25)),323772:((6,629,27),),278874:((6,68,11),),346900:((6,174,15),),600656:((15,45,17),),210543:((3,235,32),),378002:((3,391,47),),216973:((3,740,38),)}
AL={324931:(-.81,.10),543473:(-.71,.10),491545:(-.82,.13),15049:(-.58,.21),319660:(-.40,.16)}
ids=[int(v) for v in C['gama_id']]; out=[]
for g,fl in J.items():
    i=ids.index(g); z=C['z'][i]; al,eal=AL.get(g,(-.7,.3)); nu=np.array([v[0] for v in fl],float); S0=np.array([v[1] for v in fl],float); e=np.array([v[2] for v in fl],float)
    w=(S0/e)**2; ls=np.sum(w*(np.log10(S0)+al*np.log10(1.4/nu)))/w.sum()    # S a 1.4 GHz observado
    nup=10**(np.sum(w*np.log10(nu))/w.sum())
    lL=np.log10(4*np.pi*(DL(z)*3.0857e22)**2*10**ls*1e-32)-(1+al)*np.log10(1+z)
    el=np.hypot(np.log10(nup/1.4*(1+z))*eal,1/np.sqrt(w.sum())/np.log(10))
    lCO=np.log10(C['LCO10'][i]*1e10); lIR=C['logLIR'][i]
    qir=lIR+26.583-12.574-lL; pl=.61*lIR+.36*lL-5.4
    # exceso de radio: L14 observada menos la esperada
    dCO=lL-(lCO-2.47*(1+z)**-.12+16.5)/1.05; dIR=lL-(.96*lIR+11.98)
    out.append((g,z,al,eal,g in AL,lL,el,lCO,lIR,qir,dCO,dIR,lCO-pl)); print('%d z=%.3f alpha=%.2f logL1.4=%.2f±%.2f logLCO=%.2f logLIR=%.2f qIR=%.2f exceso(CO)=%+.2f exceso(IR)=%+.2f resid plano=%+.2f %s'%(out[-1][0],z,al,lL,el,lCO,lIR,qir,dCO,dIR,lCO-pl,mor[i]))
O=np.array([[float(v) for v in o] for o in out]); me=O[:,4]==1
print('medias: exceso CO %.2f (disp %.2f), exceso IR %.2f (disp %.2f), plano %.2f (disp %.2f)'%(O[:,10].mean(),O[:,10].std(ddof=1),O[:,11].mean(),O[:,11].std(ddof=1),O[:,12].mean(),O[:,12].std(ddof=1)))
print('Spearman alpha-exceso(CO), n=5:',stats.spearmanr(O[me,2],O[me,10]),' IR:',stats.spearmanr(O[me,2],O[me,11]))
for n in(5,30,60,100):
    r=.4; k=stats.norm.cdf(np.arctanh(r)*np.sqrt(max(n-3,1))-1.96); print('potencia para detectar r=0.4 con n=%d: %.2f'%(n,k))
fig,a=plt.subplots(1,2,figsize=(7.6,3.2)); g=np.linspace(21.8,24,9)
a[0].plot(g,2.47*(1.2)**-.12+1.05*g-16.5,'k-',label='Ec. (3) a $z=0{,}2$'); a[0].fill_between(g,2.47*(1.2)**-.12+1.05*g-16.5-.36,2.47*(1.2)**-.12+1.05*g-16.5+.36,color=GR,alpha=.2)
for mk,c,l in((me,AZ,r'$\alpha$ medido (5)'),(~me,GR,r'$\alpha=-0{,}7$ supuesto (7)')): a[0].errorbar(O[mk,5],O[mk,7],xerr=O[mk,6],fmt='o',ms=4,color=c,label=l)
a[0].set(xlabel=r'$\log L_{1.4}$ [W Hz$^{-1}$]',ylabel=r"$\log L'_{\rm CO}$",ylim=(9,10.7),xlim=(21.8,24)); a[0].legend(fontsize=7,loc='lower right')
figp,ap_=fig,a

print('\n=== 5b. Correlacion inducida por la extrapolacion ===')
# Rehacer el exceso con alpha comun (-0.7) para las 5 galaxias: si la tendencia baja, era artefacto
def exceso(g,al):
    i=ids.index(g); z=C['z'][i]; fl=J[g]; nu=np.array([v[0] for v in fl],float); S0=np.array([v[1] for v in fl],float); e=np.array([v[2] for v in fl],float); w=(S0/e)**2
    ls=np.sum(w*(np.log10(S0)+al*np.log10(1.4/nu)))/w.sum(); lL=np.log10(4*np.pi*(DL(z)*3.0857e22)**2*10**ls*1e-32)-(1+al)*np.log10(1+z)
    return lL-(np.log10(C['LCO10'][i]*1e10)-2.47*(1+z)**-.12+16.5)/1.05
a5=np.array([AL[g][0] for g in AL]); e5=np.array([AL[g][1] for g in AL])
prop=np.array([exceso(g,AL[g][0]) for g in AL]); com=np.array([exceso(g,-.7) for g in AL])
print('alpha',a5,'\npropio',prop.round(2),'\ncomun ',com.round(2)); print('pendiente propia %.2f ; con alpha comun %.2f'%(np.polyfit(a5,prop,1)[0],np.polyfit(a5,com,1)[0]))
print('rho comun',stats.spearmanr(a5,com)[0], ' pendiente artificial d(exceso)/d(alpha)=', round(exceso(491545,-.2)-exceso(491545,-1.2),2))
a=ap_
a[1].errorbar(O[me,2],O[me,10],xerr=O[me,3],yerr=O[me,6],fmt='o',ms=5,color=AZ,label=r'con el $\alpha$ de cada galaxia')
a[1].plot(a5,com,'o',ms=7,mfc='none',color=NA,label=r'con $\alpha=-0{,}7$ para todas'); a[1].axhline(0,color='k',lw=1)
g=np.array([-.9,-.3]); a[1].plot(g,np.polyval(np.polyfit(a5,prop,1),g),color=AZ,lw=1); a[1].plot(g,np.polyval(np.polyfit(a5,com,1),g),'--',color=NA,lw=1)
a[1].set(xlabel=r'$\alpha$ (Tabla 1)',ylabel=r'exceso de radio $\Delta_{\rm CO}$ [dex]',ylim=(-.5,.75)); a[1].legend(fontsize=7,loc='upper right')
figp.tight_layout(); figp.savefig(FIG+'/piloto.pdf'); plt.close(figp)
print('S1.4 esperado [mJy]:',{g:round(float(np.mean([v[1]*(1.4/v[0])**AL.get(g,(-.7,0))[0] for v in fl]))/1e3,2) for g,fl in J.items()})
print('fraccion termica para alpha=-0.40 (sinc -0.8, ff -0.1): %.2f'%((.8-.4)/.7))
print('dispersion intrinseca Ibar ~ %.2f'%np.sqrt(.29**2-.18**2))
print('\n=== filas KS ==='); 
for i in np.where(res)[0]: 
    Ar=np.pi*C['R_kpc'][i]**2; print(int(C['gama_id'][i]),'SSFR tabla %.1f  SFR/(pi R^2) %.2f | Sgas tabla %.1f MH2/(pi R2) %.2f'%(C['SSFR'][i],np.log10(C['SFR'][i]/Ar),C['Sgas'][i],C['logMH2'][i]-np.log10(Ar*1e6)))
T=np.vstack([co[:5],du]); X,Y=np.log10(T[:,0]),np.log10(T[:,1]); b=ortog(X,Y,np.full(10,.11),np.full(10,.11)); print('k ortogonal todos sin 6: %.2f±%.2f'%(b[0][0],b[1][0]))
m=si&merger; print('mergers SFE con alphaCO 4.6:',(S[m]*.8/4.6).round(2))
