from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.special import expit
from scipy.optimize import least_squares, minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':12,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'figure.dpi':180})
base=Path(__file__).parent
raw=[]
for f,ch in zip(sorted((base.parent/'upload').glob('*.csv')),[1,2,1]):
 a=np.genfromtxt(f,delimiter=',',skip_header=2)
 a=a[np.isfinite(a).all(axis=1)]
 raw.append(a)
 assert len(a)==1999 and np.allclose(np.diff(a[:,0]),1e-9,rtol=1e-7,atol=0)
t=np.rint((raw[0][:,0]-raw[0][0,0])*1e9) # exact verified 1 ns grid
chans=[1,2,1]; Y=np.array([a[:,c] for a,c in zip(raw,chans)])
T=125.8808; phase=-.197448
def integrate(d=.20,g=.28):
 def fun(t,z): 
  x,y=z
  return y,x-x**3-d*y+g*np.cos(1.2*t+phase)
 sol=solve_ivp(fun,(0,t[-1]/T),[.99576,0],t_eval=t/T,rtol=1e-10,atol=1e-12,method='RK45')
 assert sol.success
 return sol.y[0]
x=integrate(); lin=4+4*x; bound=4+4*np.tanh(2*x)
def rmse(a,b):return np.sqrt(np.mean((a-b)**2))
def score(a,b,band):
 e=a-b
 return dict(RMSE=rmse(a,b),R2=1-np.dot(e,e)/np.dot(a-a.mean(),a-a.mean()),MAE=np.mean(abs(e)),MaxAE=np.max(abs(e)),BandRMSE=rmse(a[band],b[band]),OtherRMSE=rmse(a[~band],b[~band]))
scores=[]; params=[]; companions=[]; results=[]
for j,(y,c,a) in enumerate(zip(Y,chans,raw)):
 label=f'P{j+1} CH{c}'
 band=(y>.8)&(y<7.2)
 def gate(e,tau):
  return np.where(t<e,8,4-4/np.sqrt(1+9999*np.exp(np.clip(-2*(t-e)/tau,-745,700))))
 def gatefit(e):
  z=minimize_scalar(lambda tau:rmse(y,gate(e,tau))**2,bounds=(1,1000),method='bounded',options={'xatol':1e-9})
  return z.fun,e,z.x
 g=min(gatefit(e) for e in np.arange(0,t[-1]+.1,5))
 g=min(gatefit(e) for e in range(max(0,int(g[1])-5),min(1998,int(g[1])+5)+1))
 _,e,tau=g
 def s1(p):return 8*expit((p[0]-t)/p[1])
 def s2(p):return 4*expit((p[0]-t)/p[1])+4*expit((p[2]-t)/p[3])
 opt1=min([least_squares(lambda p:s1(p)-y,[cc,ww],bounds=([0,1],[t[-1],1000]),ftol=1e-12,xtol=1e-12,gtol=1e-12) for cc in [800,1150,1500] for ww in [30,100,300]], key=lambda q:q.cost)
 opt2=min([least_squares(lambda p:s2(p)-y,[cc,ww,dd,vv],bounds=([0,1,0,1],[t[-1],1000,t[-1],1000]),ftol=1e-12,xtol=1e-12,gtol=1e-12) for cc,dd in [(950,1300),(800,1500),(1150,1150),(1000,1250)] for ww in [20,80,180] for vv in [20,80,180]],key=lambda q:q.cost)
 q=opt2.x
 if q[0]>q[2]:q=q[[2,3,0,1]]
 # event sample is first low sample; include t=t_event on low side
 hs=min((rmse(y,np.where(t<ev,8,0)),ev) for ev in t)[1]
 preds={'Duffing affine':lin,'Duffing bounded':bound,'Hard step':np.where(t<hs,8,0),'Gated cubic':gate(e,tau),'Single sigmoid':s1(opt1.x),'Two-stage sigmoid':s2(q)}
 for name,v in preds.items():scores.append(dict(Record=label,Model=name,**score(y,v,band)))
 params.append(dict(Record=label,N=len(y),BandN=band.sum(),OtherN=(~band).sum(),Gate_ns=e,Tau_ns=tau,Single_c=opt1.x[0],Single_w=opt1.x[1],Double_c1=q[0],Double_w1=q[1],Double_c2=q[2],Double_w2=q[3],Step_ns=hs,Initial_median=np.median(y[:100]),Shoulder_median=np.median(y[1100:1200]),Final_median=np.median(y[-100:])))
 other=a[:,3-c]; bandother=(other>.8)&(other<7.2)
 companions.append(dict(Record=label,Companion=f'CH{3-c}',Direct_RMSE=rmse(other,lin),Direct_R2=score(other,lin,bandother)['R2'],Complement_RMSE=rmse(other,8-lin),Complement_R2=score(other,8-lin,bandother)['R2'],Measured_complement_RMSE=rmse(y+other,np.full(len(y),8))))
 results.append(preds)
 pd.DataFrame({'time_ns':t,**{f'CH{k}':a[:,k] for k in range(1,5)},**preds,'IntermediateBand':band}).to_csv(base/f'waveforms_P{j+1}.csv',index=False)
s=pd.DataFrame(scores); p=pd.DataFrame(params); c=pd.DataFrame(companions)
for name,df in [('model_metrics',s),('fit_parameters',p),('companion_metrics',c)]:
 df.to_csv(base/f'{name}.csv',index=False)
 print(name,'\n',df.to_string(index=False))
print('range',lin.min(),lin.max(),'outside',np.count_nonzero((lin<0)|(lin>8)))
# Recompute each grid waveform using sample-step RK4 for all pairs. Check minima with RK45 below.
grid=pd.read_csv(base/'lyap_grid.csv'); d=grid.delta.to_numpy(); g=grid.gamma.to_numpy()
xx=np.full(len(d),.99576); yy=np.zeros(len(d))
sse=np.zeros((3,len(d)))
h=1/T
def accel(xx,yy,cs):return xx-xx**3-d*yy+g*cs
for k in range(len(t)):
 v=4+4*xx; sse+=(Y[:,k,None]-v[None,:])**2
 if k==len(t)-1:break
 q0=np.cos(1.2*k*h+phase); qm=np.cos(1.2*(k+.5)*h+phase); q1=np.cos(1.2*(k+1)*h+phase)
 a=yy; b=accel(xx,yy,q0)
 cc=yy+h/2*b; dd=accel(xx+h/2*a,yy+h/2*b,qm)
 ee=yy+h/2*dd; ff=accel(xx+h/2*cc,yy+h/2*dd,qm)
 gg=yy+h*ff; hh=accel(xx+h*ee,yy+h*ff,q1)
 xx+=h/6*(a+2*cc+2*ee+gg); yy+=h/6*(b+2*dd+2*ff+hh)
for j in range(3):
 col=f'RMSE_P{j+1}'
 grid[col]=np.sqrt(sse[j]/len(t))
 idx=grid[col].idxmin(); r=grid.loc[idx]
 chk=rmse(Y[j],4+4*integrate(r.delta,r.gamma))
 print('grid min',j,r.to_dict(),'RK45',chk,'diff',r[col]-chk)
print('grid counts',sum(grid.lambda1>.01),sum(grid.lambda1<-.01),sum(abs(grid.lambda1)<=.01),'contraction',np.max(abs(grid.lambda1+grid.lambda2+grid.delta)))
print('nominal grid',grid[(grid.delta==.2)&(grid.gamma==.28)].to_string(index=False))
grid.to_csv(base/'parameter_grid.csv',index=False)
# figures with compact publication-oriented panel labeling
fig,axs=plt.subplots(2,2,figsize=(9.5,7.3),layout='constrained')
D=d.reshape(46,56); G=g.reshape(46,56); L=grid.lambda1.to_numpy().reshape(46,56)
for i,ax in enumerate(axs.flat):
 if i==0:
  im=ax.pcolormesh(G,D,L,cmap='RdBu_r',shading='nearest',vmin=-.25,vmax=.25); title='(a) Conditional Lyapunov exponent'; unit='λ₁ (normalized time⁻¹)'
 else:
  v=grid[f'RMSE_P{i}'].to_numpy().reshape(46,56)
  im=ax.pcolormesh(G,D,v,cmap='viridis_r',shading='nearest'); title=f'({chr(97+i)}) {p.Record[i-1]}: waveform RMSE'; unit='RMSE (V)'
  ax.contour(G,D,L,levels=[.01],colors='white',linewidths=.65)
  r=grid.loc[grid[f'RMSE_P{i}'].idxmin()]
  ax.scatter(r.gamma,r.delta,marker='o',facecolors='none',edgecolors='black',s=55,linewidths=1.1)
 ax.scatter(.28,.20,marker='*',s=100,c='#ffab20',edgecolor='black',linewidth=.6)
 ax.set(xlabel='Forcing amplitude γ',ylabel='Damping δ',title=title)
 fig.colorbar(im,ax=ax,label=unit,shrink=.9)
fig.savefig(base/'figure4.png',dpi=240);plt.close(fig)
fig,axs=plt.subplots(3,3,figsize=(11,8.5),sharex=True,layout='constrained')
for j,(a,y,pr) in enumerate(zip(raw,Y,results)):
 ax=axs[j,0]
 for k in range(1,5):ax.plot(t/1000,a[:,k],lw=.8,label=f'CH{k}')
 ax.set_ylabel(f'P{j+1}  Voltage (V)')
 if j==0:ax.legend(ncol=2,fontsize=10,loc='center left')
 ax=axs[j,1]; ax.plot(t/1000,y,color='black',lw=.8,label='Measured');ax.plot(t/1000,lin,color='#1f77b4',lw=1.15,label='Duffing');ax.plot(t/1000,pr['Two-stage sigmoid'],color='#d95f02',ls='--',lw=1.15,label='Two-stage sigmoid')
 if j==0:ax.legend(fontsize=10,loc='lower left')
 ax=axs[j,2]; ax.axhline(0,color='gray',lw=.6);ax.plot(t/1000,y-lin,lw=.9,color='#1f77b4',label='Duffing');ax.plot(t/1000,y-pr['Two-stage sigmoid'],lw=.8,color='#d95f02',label='Two-stage sigmoid');ax.set_ylabel('Residual (V)')
for ax,title in zip(axs[0],['(a) All measured channels','(b) Scored output vs. models','(c) Measured − model']):ax.set_title(title)
for ax in axs[-1]:ax.set_xlabel('Elapsed time (µs)')
fig.savefig(base/'figure5.png',dpi=240);plt.close(fig)
fig,axs=plt.subplots(2,2,figsize=(9.5,6.6),layout='constrained')
u=np.linspace(-1.55,1.55,400);ax=axs[0,0];ax.plot(u,-u**2/2+u**4/4,color='#1f77b4');ax.scatter([-1,1],[-.25,-.25],color='#1f77b4',label='Stable');ax.scatter(0,0,color='#d95f02',label='Saddle');ax.set(xlabel='x',ylabel='U(x)',title='(a) Unforced potential');ax.legend(fontsize=10)
for j,ax in enumerate(axs.flat[1:]):
 ax.axhline(0,color='gray',lw=.5);ax.axhline(8,color='gray',lw=.5)
 ax.plot(t/1000,Y[j],color='black',lw=.8,label='Measured')
 ax.plot(t/1000,lin,color='#1f77b4',lw=1,label='Affine')
 ax.plot(t/1000,bound,color='#d95f02',lw=1,label='Bounded')
 ax.set(xlabel='Elapsed time (µs)',ylabel='Voltage (V)',title=f'({chr(98+j)}) {p.Record[j]}')
 if j==0:ax.legend(fontsize=10,loc='lower left')
fig.savefig(base/'figure6.png',dpi=240);plt.close(fig)
