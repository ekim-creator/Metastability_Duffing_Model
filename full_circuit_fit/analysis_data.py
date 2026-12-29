import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
a=pd.read_excel('cd4007_circuit_Metastable1a.xlsx',header=None,skiprows=1).to_numpy(float)
def pair(i,j):
 b=np.concatenate([a[:,i:i+2],a[:,j:j+2]])
 return b[np.isfinite(b).all(axis=1)]
q=pair(0,3); n=pair(6,9)
print(q.shape,n.shape,np.array_equal(q[:,0],n[:,0]), q[[0,-1],0])
assert np.array_equal(q[:,0],n[:,0])
t=(q[:,0]-.0276843)*1e9; d=np.abs(q[:,1]-n[:,1]); cm=(q[:,1]+n[:,1])/2
m=(t>=0)&(t<=1400)
k=(t>=600)&(t<=700)
def fit(k):
 x=t[k]; y=np.log(d[k]); b,c=np.polyfit(x,y,1); return len(x),1/b,1-np.sum((y-b*x-c)**2)/np.sum((y-y.mean())**2),b,c
print('samples',m.sum(), 'fit',fit(k))
for lo,hi in [(570,700),(610,745),(540,700),(570,655)]:
 print(lo,hi,fit((t>=lo)&(t<=hi)))
print('common-mode',cm[k], 'data', np.c_[t[k],q[k,1],n[k,1],d[k],np.log(d[k])])
print('omega',2*np.pi/10.025e-6,'normalized',2*np.pi/10.025e-6*125.8808e-9,'tau if clock',1.2/(2*np.pi/10.025e-6)/.90498756*1e9)
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(1,2,figsize=(8.7,3.6),constrained_layout=True)
ax=axs[0]; ax.plot(t[m],q[m,1],'.-',ms=2,color='#16538e',label='Q2'); ax.plot(t[m],n[m,1],'.-',ms=2,color='#b04a20',label='Q2N');ax.axvspan(t[k].min(),t[k].max(),color='#aebfdb',alpha=.28,label='Fit interval');ax.set(xlabel='Time relative to 27.6843 ms (ns)',ylabel='Voltage (V)',title='(a) Exported output samples');ax.legend(fontsize=8);ax.grid(alpha=.2)
ax=axs[1]; _,tau,r2,b,c=fit(k); z=(t>=540)&(t<=745); ax.scatter(t[z],np.log(d[z]),c='#999999',s=22,label='Neighboring samples');ax.scatter(t[k],np.log(d[k]),color='#16538e',s=30,label='Fit samples',zorder=4); xx=np.linspace(t[k].min(),t[k].max());ax.plot(xx,b*xx+c,'--',color='#b04a20',label=f'Fit: τ = {tau:.2f} ns');ax.set(xlabel='Relative time (ns)',ylabel='ln(|Q2 − Q2N| / 1 V)',title='(b) Local exponential growth');ax.grid(alpha=.2);ax.legend(fontsize=8);fig.savefig('numeric_fit.png',dpi=330)
