from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
b=Path(__file__).parent
fig,ax=plt.subplots(figsize=(9.5,2.9),layout='constrained')
ax.set(xlim=(0,10),ylim=(0,3));ax.axis('off')
def box(x,y,w,h,txt):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.025,rounding_size=.05',facecolor='#f0f4f7',edgecolor='#35566b',lw=1.3))
 ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=12)
def arrow(x1,y1,x2,y2):
 ax.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle='->',lw=1.5,color='#35566b',shrinkA=0,shrinkB=0))
box(.12,1.78,2.25,.73,'Data source D')
box(.12,.65,2.25,.73,'Clock source CLK')
box(3.45,.72,2.85,1.76,'CD4007-based\npositive-edge D flip-flop')
box(7.55,.72,2.33,1.76,'Oscilloscope\nrecords P1–P3')
arrow(2.37,2.145,3.45,2.145);arrow(2.37,1.015,3.45,1.015);arrow(4.875,2.76,4.875,2.48);ax.text(4.875,2.80,'Supply / bias',ha='center',fontsize=11)
arrow(6.3,1.6,7.55,1.6);ax.text(6.925,1.75,'Probed nodes',ha='center',fontsize=10)
ax.text(5,.22,'Functional representation only; transistor topology and probe assignments require confirmation.',ha='center',fontsize=10,color='#444')
fig.savefig(b/'figure1.png',dpi=240)
