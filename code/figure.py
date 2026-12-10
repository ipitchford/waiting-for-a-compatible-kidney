"""Create the manuscript comparison from analytic survival laws and run summaries."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
base=Path(__file__).parent
data=list(csv.DictReader((base/'tiescheck/summary.csv').open()))
fig,(ax,bar)=plt.subplots(1,2,figsize=(10.6,3.68),gridspec_kw={'width_ratios':[1.13,1]})
ink='#252133'; prune='#76355C'; pine='#007970';gold='#AD601F'
names=['Chain_uniform','Chain_oldest','Unpaired_uniform','Unpaired_oldest']
cols=[prune,prune,pine,pine]
t=np.linspace(0,9,501)
for axis in (ax,bar):
    axis.spines[:].set_visible(False)
    axis.tick_params(axis='both',color='white',labelcolor=ink,labelsize=10,length=0,pad=6)
    axis.set_axisbelow(True)
    axis.grid(axis='y' if axis==ax else 'x',color='#E9E6EA',lw=.8)
ax.set_title('A   Probability of still waiting',loc='left',pad=14,color=ink,fontsize=13,weight='bold')
for n,c in zip(names,cols):
    a=.5 if n.startswith('Chain') else 1/3
    y=2*a/(a+(1-a)*np.exp(t)) if n.endswith('oldest') else 2*a*np.exp(a*t/np.log1p(-a))
    ax.semilogy(t,y,color=c,linestyle='-' if n.endswith('oldest') else (0,(3,2)),lw=2.1)
ax.set_xlim(0,9.05);ax.set_ylim(0.00009,1.1)
ax.set_yticks([1,.1,.01,.001,.0001],['100%','10%','1%','0.1%','0.01%'])
ax.minorticks_off();ax.set_xticks([0,2,4,6,8]);ax.set_xlabel('Scaled time since arrival,  n p T',fontsize=10.5,labelpad=7,color=ink)
t0=6.163671167
cross=2/(1+np.exp(t0))
ax.scatter([t0],[cross],s=45,c=gold,zorder=5,edgecolor='white')
ax.annotate('Crossing at 6.16',xy=(t0,cross),xytext=(.33,.0006),arrowprops={'arrowstyle':'-','color':gold,'lw':1.15},fontsize=10.5,color=gold)
bar.set_title('B   Still waiting at scaled time 8',pad=14,loc='left',weight='bold',color=ink,fontsize=13)
bar.set_xlim(-10,365);bar.set_ylim(-.5,3.8);bar.set_yticks([])
for i,(n,c) in enumerate(zip(names,cols)):
    row=next(x for x in data if x['hard_share']=='0.5' and x['p_H']=='0.001' and x['metric']=='S8' and x['policy']==n)
    val=1e5*float(row['estimate']);se=1e5*float(row['se'])
    y=3-i
    bar.plot([0,val],[y,y],c=c,lw=2.4,linestyle='-' if n.endswith('oldest') else (0,(3,2)))
    bar.errorbar([val],[y],xerr=[1.96*se],fmt='o',capsize=3,color=c,ms=4)
    bar.text(0,y+.22,n.replace('_oldest',' · longest wait').replace('_uniform',' · uniform draw'),fontsize=10.5,color=c)
    bar.text(val+12,y,f'{val:.1f}',va='center',fontsize=10.5,color=ink,weight='bold')
bar.set_xticks([0,100,200,300]);bar.set_xlabel('Hard patients per 100,000 hard arrivals',fontsize=10.5,labelpad=7,color=ink)
fig.subplots_adjust(left=.071,right=.978,bottom=.17,top=.866,wspace=.20)
out=base.resolve().parent/'figures'; out.mkdir(exist_ok=True)
fig.savefig(out/'fig-waits.pdf',metadata={'CreationDate':None})

