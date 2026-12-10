"""Two objectives. Curves use midpoint evaluations for illustration."""
from certify import chains, unpaired, CASES, SCALE
from excess import area_series
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import csv
root=Path(__file__).resolve().parent
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':10})
lam,p,d,*_=CASES[1]
C,U=chains(lam,p,d),unpaired(lam,p)
t=np.linspace(0,4.5,451)
def means(model):
    prob=np.array([(a+b)/(2*SCALE) for a,b in model[3]])
    area=np.array([float((a+b)/2) for a,b in area_series(model[3],model[0],p,lam)])
    rate=t/float(p);w=np.exp(-rate)
    a=np.zeros_like(t);b=a.copy()
    for k,(x,y) in enumerate(zip(prob,area)):
        a+=w*x;b+=w*y;w=w*rate/(k+1)
    return np.array([a,b])
diff=means(C)-means(U)
def parse(name,key):
    rows=[r for r in csv.DictReader(open(root/name)) if r['lambda']=='3/5' and r['quantity']==key]
    return [(float(r['lower'])+float(r['upper']))/2 for r in rows]
pts=parse('results.csv','difference_per_100000_at_t')
acc=parse('excess.csv','scaled_excess_C_minus_U')
assert max(abs(diff[0,100*i]*1e5-pts[i]) for i in range(5))<.00001
assert max(abs(diff[1,100*i]-acc[i]) for i in range(5))<1e-9
x=parse('results.csv','unique_crossing_scaled_t')[0]
y=parse('excess.csv','unique_excess_crossing')[0]
ink='#282133'; plum='#783864'; green='#006f66'; gold='#965211'
fig,(ax,bx)=plt.subplots(1,2,figsize=(10.35,3.45))
for k,a in enumerate([ax,bx]):
    a.spines[:].set_visible(False)
    a.tick_params(length=0,pad=5,labelcolor=ink)
    a.grid(axis='y',lw=.7,color='#e1dce4')
    a.set_axisbelow(True)
    a.axvspan(y,x,color='#f9e9cf',lw=0)
    a.axhline(0,color='#827989',lw=1)
    a.set_xlim(-.02,4.48)
    a.set_xticks(range(5))
    a.set_xlabel('Scaled deadline,  t = npv',labelpad=7,color=ink,fontsize=10.7)
    a.set_title(['A    More people waiting?' ,'B    More time beyond the deadline?'][k],loc='left',color=ink,fontsize=12.4,pad=23,weight='bold')
    a.text(0,1.034,['Difference per 100,000 hard arrivals','Difference in scaled time per hard arrival'][k],transform=a.transAxes,fontsize=10.4,color=ink)
    col=[plum,green][k]
    a.plot(t,diff[k]*[100000,1][k],lw=2.4,color=col)
    a.scatter(range(5),[pts,acc][k][:5],s=28,color=col,zorder=4,edgecolor='white',lw=.7)
    a.scatter([x,y][k],0,color=gold,edgecolor='white',zorder=5,s=45)
    a.annotate(['Crossing at 1.390','Crossing at 0.463'][k],([x,y][k],0),xytext=[(1.8,-2250),(1.25,-.0088)][k],color=gold,fontsize=10.6,arrowprops={'arrowstyle':'-','color':gold})
ax.set_ylim(-6210,1100);ax.set_yticks([-6000,-4000,-2000,0,1000],['−6,000','−4,000','−2,000','0','+1,000'])
bx.set_ylim(-.0207,.0125);bx.set_yticks([-.02,-.01,0,.01],['−0.02','−0.01','0','+0.01'])
fig.subplots_adjust(left=.079,right=.99,bottom=.179,top=.80,wspace=.225)
out=root.parent.parent/'figures'; out.mkdir(exist_ok=True)
fig.savefig(out/'fig-reversal.pdf',metadata={'CreationDate':None})
