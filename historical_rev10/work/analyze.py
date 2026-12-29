import numpy as np, pandas as pd, openpyxl, glob, json
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from pathlib import Path
plt.rcParams.update({'font.size':10,'axes.labelsize':10,'axes.titlesize':10,'figure.dpi':150,'savefig.dpi':250,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
d=Path('work')
w=openpyxl.load_workbook(glob.glob('*.xlsx')[0],data_only=True,read_only=True)
a=np.array([r for r in list(w.active.values)[3:] if all(isinstance(v,(int,float)) for v in r)])
t=(a[:,0]-a[0,0])*1e9; z=a[:,2]; T0=125.8808; phase=-.197448
def ode(tt,s): return s[1], -.2*s[1]+s[0]-s[0]**3+.28*np.cos(1.2*tt+phase)
s=solve_ivp(ode,[0,t[-1]/T0],[.99576,0],t_eval=t/T0,rtol=1e-10,atol=1e-12).y
v=4+4*s[0]; vb=4+4*np.tanh(2*s[0])
# same 0/8 nominal scales; fit two-parameter logistic and four-parameter two-stage
def single(p): return 8*expit((p[0]-t)/p[1])
def two(p): return 4*expit((p[0]-t)/p[1])+4*expit((p[2]-t)/p[3])
p1=least_squares(lambda p:single(p)-z,[1200,60],bounds=([0,1],[1998,1000]),ftol=1e-12,gtol=1e-12,xtol=1e-12).x
p2=least_squares(lambda p:two(p)-z,[1000,20,1250,20],bounds=([0,1,0,1],[1998,1000,1998,1000]),ftol=1e-12,gtol=1e-12,xtol=1e-12).x
# least squares hard step optimal exact discrete grid of possible change points
idx=np.argmin([np.sum((8*(np.arange(len(t))<i)-z)**2) for i in range(len(t)+1)])
step=8*(np.arange(len(t))<idx)
# measured transition mask fixed to 10–90% nominal rails
mask=(z>.8)&(z<7.2)
def scores(v):
 e=z-v; return dict(rmse=float(np.sqrt(np.mean(e**2))),r2=float(1-np.sum(e**2)/np.sum((z-z.mean())**2)),mae=float(np.mean(abs(e))),maxabs=float(np.max(abs(e))),transition_rmse=float(np.sqrt(np.mean(e[mask]**2))),rail_rmse=float(np.sqrt(np.mean(e[~mask]**2))))
pred={'Duffing linear':v,'Duffing bounded':vb,'Hard step':step,'Single sigmoid':single(p1),'Two sigmoids':two(p2)}
res={k:scores(u) for k,u in pred.items()}
# both channels with same directly scored model, no channel complement assumed
res['CH1 direct same output']={'rmse':float(np.sqrt(np.mean((a[:,1]-v)**2))),'r2':float(1-np.sum((a[:,1]-v)**2)/np.sum((a[:,1]-a[:,1].mean())**2))}
print(res,p1,p2,idx,mask.sum(),v.min(),v.max(),(v<0).sum(),(v>8).sum())
res.update(p1=p1.tolist(),p2=p2.tolist(),step_ns=float(t[idx]),n_transition=int(mask.sum()),n_rail=int((~mask).sum()),vmin=float(min(v)),vmax=float(max(v)),outside=int(np.sum((v<0)|(v>8))),sample_count=len(t))
# parameter map error, at fixed prior phase/scale/initial condition, no refit
m=pd.read_csv(d/'map.csv'); dd=m.delta.to_numpy(); gg=m.gamma.to_numpy()
x=np.full(len(m),.99576); y=np.zeros(len(m)); se=(4+4*x-z[0])**2
h=1/T0
def accel(x,y,c):return -dd*y+x-x*x*x+gg*c
for i in range(len(t)-1):
 c1=np.cos(1.2*i*h+phase); c2=np.cos(1.2*(i+.5)*h+phase); c3=np.cos(1.2*(i+1)*h+phase)
 k1x=y;k1y=accel(x,y,c1)
 k2x=y+h*k1y/2;k2y=accel(x+h*k1x/2,y+h*k1y/2,c2)
 k3x=y+h*k2y/2;k3y=accel(x+h*k2x/2,y+h*k2y/2,c2)
 k4x=y+h*k3y;k4y=accel(x+h*k3x,y+h*k3y,c3)
 x+=h*(k1x+2*k2x+2*k3x+k4x)/6;y+=h*(k1y+2*k2y+2*k3y+k4y)/6
 se+=(4+4*x-z[i+1])**2
m['rmse']=np.sqrt(se/len(t));m.to_csv(d/'map_with_error.csv',index=False)
i=m.rmse.idxmin(); pos=m.lambda1>0.01; ii=m.loc[pos,'rmse'].idxmin(); res['map_min']=m.loc[i].to_dict();res['map_pos_min']=m.loc[ii].to_dict();res['map_counts']={'positive':int(pos.sum()),'negative':int((m.lambda1<-.01).sum()),'nearzero':int((abs(m.lambda1)<=.01).sum())}
print(res['map_min'],res['map_pos_min'],res['map_counts'])
# figures
fig,axs=plt.subplots(3,1,figsize=(7.0,6.1),sharex=True,layout='constrained')
axs[0].plot(t/1000,a[:,1],label='CH1',lw=1,color='#54728a');axs[0].plot(t/1000,z,label='CH2 (fit target)',lw=1,color='#176b4c');axs[0].plot(t/1000,a[:,3],label='CH3',lw=.8,color='#c18a34',alpha=.8);axs[0].plot(t/1000,a[:,4],label='CH4',lw=.8,color='#816a9d',alpha=.8);axs[0].legend(ncol=4,loc='upper center',fontsize=8);axs[0].set_ylabel('Measured (V)');axs[0].set_title('(a) Four-channel capture P4; node assignments not verified',loc='left')
axs[1].plot(t/1000,z,label='Measured CH2',color='#176b4c',lw=1.2);axs[1].plot(t/1000,v,label='Duffing',color='#c15f23',lw=1.3);axs[1].plot(t/1000,two(p2),label='Two sigmoids',color='#4477aa',ls='--',lw=1.4);axs[1].legend(ncol=3,fontsize=8);axs[1].set_ylabel('Voltage (V)');axs[1].set_title('(b) Calibrated and fitted models',loc='left')
axs[2].plot(t/1000,z-v,label='Duffing residual',color='#c15f23',lw=1.1);axs[2].plot(t/1000,z-two(p2),label='Two-sigmoid residual',color='#4477aa',lw=.9);axs[2].axhline(0,color='.3',lw=.7);axs[2].legend(fontsize=8,ncol=2);axs[2].set_ylabel('Measured − model (V)');axs[2].set_xlabel('Time from first sample (μs)');axs[2].set_title('(c) Residuals',loc='left')
fig.savefig(d/'overlay.png');plt.close(fig)
b=pd.read_csv(d/'bif.csv');bb=b.drop_duplicates('gamma')
fig,axs=plt.subplots(2,1,figsize=(7,4.4),sharex=True,layout='constrained',height_ratios=[1.7,1])
axs[0].scatter(b.gamma,b.x,s=.15,color='#233f5a',rasterized=True);axs[0].set_ylabel('Poincaré x');axs[0].set_title('(a) Stroboscopic bifurcation sweep',loc='left')
axs[1].plot(bb.gamma,bb.lambda1,color='#176b4c',lw=.8);axs[1].axhline(0,color='black',lw=.7);axs[1].set_ylabel('Largest exponent');axs[1].set_title('(b) Finite-time conditional Lyapunov exponent',loc='left');axs[1].set_xlabel('Forcing amplitude γ')
for ax in axs: ax.axvline(.28,color='#c04f2b',ls='--',lw=1)
fig.savefig(d/'bifurcation.png');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(7.6,3.5),layout='constrained')
G=np.unique(m.gamma); D=np.unique(m.delta); L=m.lambda1.to_numpy().reshape(len(D),len(G)); E=m.rmse.to_numpy().reshape(len(D),len(G))
im=axs[0].pcolormesh(G,D,L,shading='nearest',cmap='RdBu_r',norm=TwoSlopeNorm(vmin=L.min(),vcenter=0,vmax=L.max()));fig.colorbar(im,ax=axs[0],label='λ₁ / normalized time');axs[0].set_title('(a) Conditional exponent')
im=axs[1].pcolormesh(G,D,E,shading='nearest',cmap='viridis_r');fig.colorbar(im,ax=axs[1],label='CH2 RMSE (V)');axs[1].contour(G,D,L,levels=[.01],colors='white',linewidths=.45);axs[1].set_title('(b) Fixed-calibration error')
for ax in axs:
 ax.plot(.28,.2,'*',ms=12,mec='black',mew=.9,mfc='#ffe162');ax.set_xlabel('Forcing γ');ax.set_ylabel('Damping δ')
fig.savefig(d/'map.png');plt.close(fig)
cv=pd.read_csv(d/'convergence.csv');print(cv.to_string(index=False));res['convergence']=cv.to_dict('records');res['bif_operating']=bb.loc[np.isclose(bb.gamma,.28),['lambda1','lambda2']].iloc[0].to_dict()
# phase portrait newly computed after transient; fixed step not necessary for image
sol=solve_ivp(lambda tau,s:(s[1],-.2*s[1]+s[0]-s[0]**3+.28*np.cos(1.2*tau)),[0,600*2*np.pi/1.2],[.99576,0],rtol=1e-9,atol=1e-11,dense_output=True,method='DOP853')
per=2*np.pi/1.2; path=sol.sol(np.linspace(580*per,600*per,10000)); pts=sol.sol(np.arange(301,601)*per)
fig,axs=plt.subplots(1,2,figsize=(7,3.1),layout='constrained')
axs[0].plot(path[0],path[1],lw=.6,color='#24557c');axs[1].scatter(pts[0],pts[1],s=6,color='#24557c')
for ax,title in zip(axs,['(a) Phase portrait','(b) Poincaré samples']):ax.set(xlabel='x',ylabel='y = dx/dτ',title=title)
fig.savefig(d/'phase.png');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(7,3),layout='constrained')
xx=np.linspace(-1.6,1.6,400);axs[0].plot(xx,-.5*xx**2+.25*xx**4,color='#24557c');axs[0].scatter([-1,0,1],[-.25,0,-.25],color=['#176b4c','#c15f23','#176b4c']);axs[0].set(xlabel='Normalized x',ylabel='U(x)',title='(a) Unforced double-well potential')
axs[1].plot(t/1000,z,label='Measured CH2',lw=.9,color='#176b4c');axs[1].plot(t/1000,vb,label='Bounded observation',lw=1.1,color='#7253a1');axs[1].plot(t/1000,v,label='Linear observation',lw=.8,color='#c15f23',alpha=.7);axs[1].set(xlabel='Time (μs)',ylabel='Voltage (V)',title='(b) Effect of bounded observation');axs[1].legend(fontsize=7)
fig.savefig(d/'potential_bounded.png');plt.close(fig)
json.dump(res,open(d/'results.json','w'),indent=2)
pd.DataFrame({'time_ns':t,'CH1':a[:,1],'CH2':z,'CH3':a[:,3],'CH4':a[:,4],**pred}).to_csv(d/'P4_comparison.csv',index=False)
