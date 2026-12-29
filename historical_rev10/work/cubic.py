import pandas as pd,numpy as np,json
from scipy.optimize import minimize_scalar
a=pd.read_csv('work/P4_comparison.csv');t=a.time_ns.to_numpy();z=a.CH2.to_numpy();mask=(z>.8)&(z<7.2)
# Clock-event gate is estimated from CH2, not independently observed.
# Unresolved state x=-0.01 imposed immediately at gate; dx/dt=(x-x^3)/tau_m.
def wave(i,tm):
 u=np.maximum(t-t[i],0); x=-1/np.sqrt(1+(1/.01**2-1)*np.exp(-2*u/tm));return np.where(t<t[i],8,4+4*x)
def opt(i):
 r=minimize_scalar(lambda l:np.mean((wave(i,np.exp(l))-z)**2),bounds=(np.log(1),np.log(1000)),method='bounded')
 return r.fun,i,np.exp(r.x)
best=min(opt(i) for i in range(0,len(t),5));best=min(opt(i) for i in range(max(0,best[1]-5),min(len(t),best[1]+6)))
_,i,tm=best; v=wave(i,tm);e=z-v
s=dict(rmse=float(np.sqrt(np.mean(e**2))),r2=float(1-np.sum(e**2)/np.sum((z-z.mean())**2)),mae=float(np.mean(abs(e))),maxabs=float(np.max(abs(e))),transition_rmse=float(np.sqrt(np.mean(e[mask]**2))),rail_rmse=float(np.sqrt(np.mean(e[~mask]**2))),gate_ns=float(t[i]),tm_ns=float(tm))
p='work/results.json';r=json.load(open(p));r['Gated cubic']=s;json.dump(r,open(p,'w'),indent=2);a['Gated cubic']=v;a.to_csv('work/P4_comparison.csv',index=False);print(s)
