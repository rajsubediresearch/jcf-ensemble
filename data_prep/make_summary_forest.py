"""Figure 1 of docs/results_report.md: WIS ratio JCF lambda=0 / lambda=1 with 95% DM-HAC CIs.
Usage (from repo root):  python3 data_prep/make_summary_forest.py results results/summary_forest.png
Also writes results/summary_forest.csv next to the figure."""
import sys, math, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, out = sys.argv[1], sys.argv[2]
ds=[('flu','NHSN flu','Seasonal'),('ili_nat','ILI national','Seasonal'),('ili_r2','ILI Region 2','Seasonal'),('ili_r6','ILI Region 6','Seasonal'),('ili_r10','ILI Region 10','Seasonal'),
    ('mpox_us','Mpox USA','Single wave'),('measles_jal','Measles Jalisco','Single wave'),('ebola_sl','Ebola Sierra Leone','Single wave'),
    ('covid','COVID-19 (90-day)','Irregular multi-wave'),('covid42','COVID-19 (42-day)','Irregular multi-wave')]
shift={'covid':7,'covid42':7}
def ci(d,L):
    d=np.asarray(d); n=len(d); dbar=d.mean(); e=d-dbar; lrv=e@e/n
    for j in range(1,min(L,n-1)+1): lrv+=2*(1-j/(L+1))*(e[j:]@e[:-j])/n
    k=L+1; hln=math.sqrt((n+1-2*k+k*(k-1)/n)/n); se=math.sqrt(lrv/n)/hln; t=stats.t.ppf(0.975,n-1)
    return math.exp(dbar), math.exp(dbar-t*se), math.exp(dbar+t*se)
rows=[]
for k,lab,reg in ds:
    for tag,mode in [('','Models only'),('_withbase','Models + baselines')]:
        T=pd.read_csv(f'{src}/{k}{tag}_scores.csv'); T=T[T.has_prev==1]; H=T.h.max(); s=shift.get(k,1); n=T.window.nunique()
        L=max(math.ceil(H/s)-1, math.floor(4*(n/100)**(2/9)))
        P=T[T.h==H].pivot_table(index='window',columns='method',values='WIS').sort_index()
        r,lo,hi=ci(np.log(P['JCF-lam000']/P['JCF-lam100']).values,L)
        rows.append((k,lab,reg,mode,r,lo,hi,n,H))
R=pd.DataFrame(rows,columns=['key','label','regime','mode','ratio','lo','hi','n','H'])
R.to_csv(out.replace('.png','.csv'),index=False)
print(R.round(3).to_string(index=False))
# ---- plot
surf='#fcfcfb'; ink='#0b0b0b'; ink2='#52514e'; grid='#e4e3df'
col={'Models only':'#2a78d6','Models + baselines':'#eb6834'}
mk={'Models only':'o','Models + baselines':'s'}
fig,ax=plt.subplots(figsize=(8.2,6.2),dpi=200); fig.patch.set_facecolor(surf); ax.set_facecolor(surf)
ypos={}; y=0; regs=[]
for reg in ['Seasonal','Single wave','Irregular multi-wave']:
    labs=[l for k,l,r in ds if r==reg]
    regs.append((reg,y))
    for l in labs: ypos[l]=y; y+=1
    y+=0.8
for mode,off in [('Models only',-0.17),('Models + baselines',0.17)]:
    X=R[R['mode']==mode]
    yy=[ypos[l]+off for l in X.label]
    ax.hlines(yy,X.lo,X.hi,color=col[mode],lw=2)
    ax.plot(X.ratio,yy,mk[mode],ms=7,color=col[mode],mec=surf,mew=1.5,label=mode,zorder=3)
ax.axvline(1,color=ink2,lw=1,ls=(0,(3,3)),zorder=0)
ax.set_yticks(list(ypos.values())); ax.set_yticklabels(list(ypos.keys()),color=ink,fontsize=10)
ax.invert_yaxis()
yb,yt=ax.get_ylim(); ax.set_ylim(yb+0.8,yt)
for reg,y0 in regs:
    ax.text(0.655,y0-0.62,reg.upper(),fontsize=8.5,color=ink2,fontweight='bold',va='center')
ax.set_xscale('log'); ax.set_xlim(0.65,1.2)
tk=[0.7,0.8,0.9,1.0,1.1,1.2]; ax.set_xticks(tk); ax.set_xticklabels([f'{t:.1f}' for t in tk],color=ink2); ax.minorticks_off()
ax.set_xlabel('WIS ratio, JCF λ = 0 vs λ = 1 (longest horizon; geometric mean, 95% CI)',color=ink2,fontsize=9.5)
ax.grid(axis='x',color=grid,lw=0.8); ax.set_axisbelow(True)
for s_ in ['top','right','left']: ax.spines[s_].set_visible(False)
ax.spines['bottom'].set_color(grid); ax.tick_params(axis='y',length=0); ax.tick_params(axis='x',colors=ink2)
ax.text(0.665,ax.get_ylim()[0]-0.25,'← forecast-skill weighting better',fontsize=8.5,color=ink2,va='bottom')
ax.text(1.19,ax.get_ylim()[0]-0.25,'calibration weighting better →',fontsize=8.5,color=ink2,va='bottom',ha='right')
ax.legend(loc='lower right',bbox_to_anchor=(1.0,1.0),ncol=2,frameon=False,fontsize=9.5,labelcolor=ink)
ax.set_title('Where weighting by recent forecast skill helps',loc='left',fontsize=12.5,color=ink,pad=26,fontweight='bold')
fig.tight_layout(); fig.savefig(out,facecolor=surf)
