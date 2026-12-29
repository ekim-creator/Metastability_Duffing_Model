import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
VDD=5.; VT=1.; KN=200.; KP=100.; CO=5.; CI=2.; RISE=1.; TIME=120.
# Currents in microamps, time in ns and capacitance in pF.
def mos(d,s,g,k,vth=VT):
    if d<s: return -mos(s,d,g,k,vth)
    u=max(g-s-vth,0.); w=min(d-s,u)
    return k*(u*w-0.5*w*w)
def pmos(v,g):
    return mos(VDD-v,0.,VDD-g,KP)
def gate(v,h,opp,inp):
    # upper NMOS (feedback), lower NMOS (external input)
    top=mos(v,h,opp,KN)
    bot=mos(h,0.,inp,KN)
    return (0.001*(pmos(v,opp)+pmos(v,inp)-top)/CO,0.001*(top-bot)/CI)
def rhs(t,Y,dt=None):
    q,qb,h,hb=Y
    if dt is None: s=r=VDD
    else:
        s=VDD*np.clip((t-(TIME+dt/2)+RISE/2)/RISE,0,1)
        r=VDD*np.clip((t-(TIME-dt/2)+RISE/2)/RISE,0,1)
    a,c=gate(q,h,qb,s)
    b,d=gate(qb,hb,q,r)
    return np.array([a,b,c,d])
def eq(y):
    q,h=y
    return rhs(0,[q,q,h,h])[[0,2]]
eqv=root(eq,[2.5,0.8]).x
Y0=np.array([eqv[0],eqv[0],eqv[1],eqv[1]])
jac=np.column_stack([(rhs(0,Y0+np.eye(4)[j]*1e-5)-rhs(0,Y0-np.eye(4)[j]*1e-5))/(2e-5) for j in range(4)])
eig=np.linalg.eigvals(jac); print('eq',eqv,'J',jac,'eig ns^-1',eig,'tau',1/max(eig))
def sim(delta,step=0.5,rtol=1e-9,atol=1e-11):
    t_rel=TIME+abs(delta)/2+RISE/2
    tt=np.arange(0,t_rel+1000.0001,0.25)
    sol=solve_ivp(lambda t,Y:rhs(t,Y,delta),(0,tt[-1]),[5,5,4,4],t_eval=tt,method='RK45',rtol=rtol,atol=atol,max_step=step)
    assert sol.success
    q,qb=sol.y[:2]
    good=(((q>=4.5)&(qb<=0.5))|((qb>=4.5)&(q<=0.5)))&(tt>=t_rel)
    # valid opposite rails for 10 ns or more
    window=41
    i=np.flatnonzero(np.convolve(good.astype(int),np.ones(window,dtype=int),'valid')==window)
    tr=tt[i[0]]-t_rel if len(i) else np.nan
    return tt-TIME,sol.y,tr, int(q[-1]>qb[-1]) if len(i) else None
off=np.array([.001,.003,.01,.03,.1,.3,1,3,10,30,100])
runs={float(d):sim(float(d)) for d in np.r_[-off[::-1],0,off]}
for d in [-100,-10,-1,-.1,-.01,-.001,0,.001,.01,.1,1,10,100]:
 print(d,runs[float(d)][2:])
a=np.array([runs[d][2] for d in off]); use=off<=.1
print('log slope',np.polyfit(np.log(off[use]),a[use],1))
print('step convergence',[(d,sim(d,step=.25,rtol=1e-10,atol=1e-12)[2],runs[d][2]) for d in [-.001,.001,-1.,1.]])
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':240})
fig,ax=plt.subplots(1,2,figsize=(8.3,3.25),layout='constrained')
for d,col in [(-1,'#356c9d'),(-.01,'#0a917d'),(0,'#555555'),(.01,'#cc7730'),(1,'#993a67')]:
 t,y,tr,state=runs[d]; ax[0].plot(t,y[0],label=f'{d:g} ns',color=col,linewidth=1.5)
ax[0].set(xlim=(-20,500),ylim=(-.1,5.15),xlabel='Time relative to release midpoint (ns)',ylabel='Q (V)',title='(a) Output trajectories')
ax[0].legend(title='Δt',fontsize=8,loc='center right'); ax[0].grid(alpha=.18)
ax[1].semilogx(off,[runs[d][2] for d in off],'o-',label='Δt > 0',color='#cc7730',ms=4)
ax[1].semilogx(off,[runs[-d][2] for d in off],'x--',label='Δt < 0',color='#356c9d',ms=5)
ax[1].set(xlabel='Magnitude of release offset |Δt| (ns)',ylabel='Resolution interval (ns)',title='(b) Timing sensitivity');ax[1].grid(alpha=.2,which='both');ax[1].legend(fontsize=8)
fig.savefig('work/latch_timing.png',dpi=300);plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(8.3,3.2),layout='constrained')
for d,col in [(-1,'#356c9d'),(-.01,'#0a917d'),(.01,'#cc7730'),(1,'#993a67')]:
 t,Y,_,_=runs[d]; use=t>=abs(d)/2+RISE/2
 q,qb=Y[:2, use]; ts=t[use]
 derivative=np.array([rhs(ti+TIME,yi,d) for ti,yi in zip(ts,Y[:,use].T)])
 x=(q-qb)/5; z=(q+qb)/10; dx=(derivative[:,0]-derivative[:,1])/5; ax[0].plot(x,z,label=f'{d:g} ns',color=col,lw=1.5);ax[1].plot(x,dx,color=col,lw=1.5)
ax[0].scatter([0],[eqv[0]/5],color='k',s=22,label='Saddle',zorder=5)
ax[0].set(xlabel='Differential state x',ylabel='Common-mode state z',title='(a) State-space projection');ax[0].legend(fontsize=8);ax[0].grid(alpha=.2)
ax[1].scatter([0],[0],color='k',s=22,zorder=5);ax[1].set(xlabel='Differential state x',ylabel='dx/dt (ns⁻¹)',title='(b) Differential phase projection');ax[1].grid(alpha=.2)
fig.savefig('work/latch_phase.png',dpi=300);plt.close(fig)
