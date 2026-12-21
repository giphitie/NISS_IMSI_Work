# =============================================================================
#  05_paper_figures.py  --  the simulation figures of the paper and supplement -> figures/
#
#  Use:  python3 scripts/05_paper_figures.py        (from the simulation folder, after 04_paper_numbers.R)
#  In:   results/{main,dmlsy,smalleffect}/estimates_statewide.csv.gz, results/paper/*.csv
#  Needs: Python 3 with pandas, numpy, matplotlib.
#  Boxplots: box = interquartile range, line = median, whiskers = 2.5th and 97.5th percentiles
#  (the empirical 95% interval over the 200 replications); no outliers drawn.
#  Figures (file -> paper):
#    sim_main_relerr            main text: statewide relative error, WV-realistic, jump + slope, 4 panel sizes
#    sim_main_county_relerr     main text: county relative error, 19 x 49 and 55 x 120
#    sim_supp_relerr_*          supplement: jump only, slope only, other dependence settings
#    sim_supp_zscore            supplement: estimate / SE with no effect (false alarms)
#    sim_county_heat_*          supplement: per-county false alarms, power, coverage
#    sim_supp_power_small       supplement: power with a jump of -0.10 vs -0.03
#  (sim_county_maps: scripts/06_county_maps.R; sim_map_alpha = results/main/map_alpha.pdf from 03_collect.R)
# =============================================================================
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
if not os.path.exists("R/sim_core.R"): raise SystemExit("Run from the simulation folder.")
os.makedirs("figures", exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"xtick.labelsize":11,"ytick.labelsize":11,"axes.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,
  "axes.edgecolor":"#888","xtick.color":"#444","ytick.color":"#222","axes.titlesize":12})
DMLK = "DMLsy"                                   # the paper's DML: season as sin/cos month + year (R/dml_sy.R)
rd = lambda run: pd.read_csv(f"results/{run}/estimates_statewide.csv.gz", keep_default_na=False, na_values=[""],
                             usecols=["cell","K","Tm","dep","shape","key","rep","est","se","lo","hi","truth"])
S = pd.concat([rd("main"), rd("dmlsy")], ignore_index=True); S = S[S.cell <= 80]
S["P"] = S.K.astype(str) + "x" + S.Tm.astype(str)
T = pd.read_csv("results/paper/statewide_summary.csv", keep_default_na=False, na_values=[""])
M = pd.read_csv("results/paper/county_by_county.csv")
COL = {"RD":"#257de0","DML":"#00b894","CF":"#f2a600","CFm":"#b07d00"}
V = [("RD_paper","RD, pooled","RD"),("RD_countyFE","RD + county FE","RD"),
     (DMLK,"DML","DML"),(DMLK+"_clC","DML, fitted by county","DML"),(DMLK+"_clT","DML, fitted by month","DML"),(DMLK+"_cl2","DML, fitted two-way","DML"),
     ("CF","Causal forest","CF"),("CF_clT","CF, fitted by month","CFm")]
VZ = [("RD_paper","RD, pooled","RD"),("RD_countyFE","RD + county FE, SE by month","RD"),("RD_countyFE_clC","RD + county FE, SE by county","RD"),
      (DMLK,"DML","DML"),(DMLK+"_seT","DML, SE by month","DML"),(DMLK+"_clC","DML, fitted by county","DML"),(DMLK+"_clT","DML, fitted by month","DML"),(DMLK+"_cl2","DML, fitted two-way","DML"),
      ("CF","Causal forest","CF"),("CF_seT","CF, SE by month","CF"),("CF_clT","CF, fitted by month","CFm")]
SZ = [("19x49","19×49"),("19x120","19×120"),("55x49","55×49"),("55x120","55×120")]
DEPL = {"wv_realistic":"WV-realistic","spatial":"spatially correlated errors","independent":"independent counties","spatiotemporal":"spatio-temporal"}
def ypos(V):
  y={}; cur=0; prev=None
  for k,_,f in V:
    fam=f[:2]
    if prev is not None and fam!=prev: cur+=0.6
    y[k]=cur; cur+=1; prev=fam
  return y
def q(x):
  x=np.asarray(x,float); x=x[np.isfinite(x)]; p=np.percentile(x,[2.5,25,50,75,97.5]); return dict(lo=p[0],q1=p[1],med=p[2],q3=p[3],hi=p[4],n=len(x))
def box(ax,y,s,col,h=0.6):
  ax.plot([s["lo"],s["q1"]],[y,y],color="#555",lw=0.9,zorder=2); ax.plot([s["q3"],s["hi"]],[y,y],color="#555",lw=0.9,zorder=2)
  for v in (s["lo"],s["hi"]): ax.plot([v,v],[y-h*0.3,y+h*0.3],color="#555",lw=0.9,zorder=2)
  ax.add_patch(plt.Rectangle((s["q1"],y-h/2),s["q3"]-s["q1"],h,facecolor=col,alpha=.6,edgecolor="#333",lw=0.7,zorder=3))
  ax.plot([s["med"],s["med"]],[y-h/2,y+h/2],color="#111",lw=1.4,zorder=4)
def sub(dep,sh,P,k): return S[(S.dep==dep)&(S["shape"]==sh)&(S.P==P)&(S.key==k)]
rel=lambda d: 100*(d.est-d.truth)/d.truth
def save(fig,name,dpi):
  fig.savefig(f"figures/{name}.pdf",bbox_inches="tight",metadata={"CreationDate":None}); fig.savefig(f"figures/{name}.png",dpi=dpi,bbox_inches="tight"); plt.close(fig)
def fig_sizes(dep,sh,fname,xl=(-300,360),title=None):
  yy=ypos(V); fig,axs=plt.subplots(1,4,figsize=(12,5.0),sharey=True)
  for ax,(P,pl) in zip(axs,SZ):
    ax.axvline(0,color="#888",lw=1,zorder=1)
    for k,l,f in V:
      d=sub(dep,sh,P,k)
      if len(d)==0: ax.text(0,yy[k],"not run",ha="center",va="center",fontsize=9.5,color="#999"); continue
      if d.truth.abs().max()<1e-12: ax.text(0,yy[k],"no target",ha="center",va="center",fontsize=9.5,color="#999"); continue
      s=q(rel(d)); box(ax,yy[k],s,COL[f])
    ax.set_title(pl,fontsize=12.5); ax.set_xlim(*xl); ax.set_xlabel("Relative error (%)"); ax.grid(axis="x",color="#eee",lw=.7,zorder=0)
  axs[0].set_yticks([yy[k] for k,_,_ in V]); axs[0].set_yticklabels([l for _,l,_ in V],fontsize=11.5); axs[0].set_ylim(max(yy.values())+0.7,-0.7)
  for a in axs[1:]: a.tick_params(axis="y",labelleft=False)
  if title: fig.suptitle(title,fontsize=13,x=0.55)
  fig.tight_layout(); save(fig,fname,110)
# main figure + supplement versions
fig_sizes("wv_realistic","mixed","sim_main_relerr")
fig_sizes("wv_realistic","jump","sim_supp_relerr_jump",title="Jump only, WV-realistic")
fig_sizes("wv_realistic","slope","sim_supp_relerr_slope",xl=(-450,450),title="Slope only, WV-realistic")
for dep in ["spatial","independent","spatiotemporal"]:
  fig_sizes(dep,"mixed",f"sim_supp_relerr_{dep}",title=f"Jump + slope, {DEPL[dep]}")
# z-scores with no effect (supplementary measure)
yy=ypos(VZ); fig,axs=plt.subplots(1,4,figsize=(12.5,6.2),sharey=True)
for ax,(dep,P,tt) in zip(axs,[("wv_realistic","19x49","WV-realistic, 19×49"),("wv_realistic","55x120","WV-realistic, 55×120"),
                               ("spatial","19x49","Spatial errors, 19×49"),("spatial","55x120","Spatial errors, 55×120")]):
  ax.axvspan(-1.96,1.96,color="#f1f1f1",zorder=0); ax.axvline(0,color="#888",lw=1)
  for k,l,f in VZ:
    d=sub(dep,"null",P,k)
    if len(d)==0: ax.text(0,yy[k],"not run",ha="center",va="center",fontsize=9.5,color="#999"); continue
    z=d.est/d.se; s=q(z); box(ax,yy[k],s,COL[f]); fa=100*np.mean(np.abs(z)>1.96)
    ax.text(4.6,yy[k],f"{fa:.0f}",ha="right",va="center",fontsize=10,color="#c0392b" if fa>7.5 else "#333")
  ax.set_title(tt,fontsize=12); ax.set_xlim(-4.7,4.7); ax.set_xlabel("Estimate / SE, no effect"); ax.text(4.6,-0.85,"FA %",ha="right",fontsize=10)
axs[0].set_yticks([yy[k] for k,_,_ in VZ]); axs[0].set_yticklabels([l for _,l,_ in VZ],fontsize=11); axs[0].set_ylim(max(yy.values())+0.7,-0.9)
for a in axs[1:]: a.tick_params(axis="y",labelleft=False)
fig.tight_layout(); save(fig,"sim_supp_zscore",110)
# ---------------- county: relative error by county, per method, 19x49 above 55x120 (study counties) ----------------
CK=[("RD","RD","RD"),(DMLK,"DML","DML"),("CF","Causal forest","CF"),("CF_clT","CF, fitted by month","CFm")]
order=M[(M.key=="CF")&(M.P=="19x49")].sort_values("truth").county.tolist()     # counties sorted by their CF truth
fig,axs=plt.subplots(1,4,figsize=(13,9.5),sharey=True)
XL={"RD":(-1500,1500),DMLK:(-900,900),"CF":(-420,420),"CF_clT":(-420,420)}
for ax,(k,lab,f) in zip(axs,CK):
  ax.axvline(0,color="#888",lw=1)
  for i,cn in enumerate(order):
    for P,off in [("19x49",-0.2),("55x120",0.2)]:
      x=M[(M.key==k)&(M.P==P)&(M.county==cn)]
      if len(x)==0: continue
      s={c:100*x[c].iloc[0] for c in ["lo","q1","med","q3","hi"]}
      ax.plot([s["lo"],s["q1"]],[i+off]*2,color="#555",lw=0.8); ax.plot([s["q3"],s["hi"]],[i+off]*2,color="#555",lw=0.8)
      ax.add_patch(plt.Rectangle((s["q1"],i+off-0.17),s["q3"]-s["q1"],0.34,facecolor=COL[f],alpha=0.65 if P=="19x49" else 0.22,
                                 edgecolor="#333",lw=0.6,hatch=None if P=="19x49" else "////",zorder=3))
      ax.plot([s["med"]]*2,[i+off-0.17,i+off+0.17],color="#111",lw=1.2,zorder=4)
  ax.set_xlim(*XL[k]); ax.set_xticks({"RD":[-1000,0,1000]}.get(k,[-800,-400,0,400,800] if k.startswith("DML") else [-300,0,300])); ax.set_title(lab,fontsize=12.5); ax.set_xlabel("Relative error (%)"); ax.grid(axis="x",color="#eee",lw=.7)
  if k=="RD": ax.text(0.98,0.005,"whiskers clipped",transform=ax.transAxes,ha="right",va="bottom",fontsize=9,color="#777")
axs[0].set_yticks(range(len(order))); axs[0].set_yticklabels(order,fontsize=11); axs[0].set_ylim(len(order)-0.4,-0.6)
for a in axs[1:]: a.tick_params(axis="y",labelleft=False)
fig.legend(handles=[Patch(facecolor="#999",alpha=.65,edgecolor="#333",label="19 counties × 49 months"),
                    Patch(facecolor="#999",alpha=.22,edgecolor="#333",hatch="////",label="55 counties × 120 months")],
           loc="upper center",ncol=2,frameon=False,fontsize=11.5,bbox_to_anchor=(0.55,1.015))
fig.tight_layout(rect=(0,0,1,0.96)); save(fig,"sim_main_county_relerr",105)
# ---------------- heat tables: per county false alarms (no effect), power and coverage (jump + slope) ----------------
for P in ["19x49","55x120"]:
  m=M[M.P==P]; cols=[("fa","False alarms"),("power","Power"),("cov","Coverage")]
  fig,ax=plt.subplots(figsize=(12.5,8)); ax.set_xlim(0,len(CK)*3); ax.set_ylim(len(order),0)
  for j,(k,meth,_) in enumerate(CK):
    for c,(v,vl) in enumerate(cols):
      for i,cn in enumerate(order):
        val=100*m[(m.key==k)&(m.county==cn)][v].iloc[0]
        if v=="fa": t=min(abs(val-5)/15,1); fc=(1,1-0.7*t,1-0.7*t)
        elif v=="cov": t=min(abs(val-95)/15,1); fc=(1,1-0.7*t,1-0.7*t)
        else: t=min(val/60,1); fc=(1-0.75*t,1-0.45*t,1)
        ax.add_patch(plt.Rectangle((j*3+c,i),1,1,facecolor=fc,edgecolor="white",lw=1))
        ax.text(j*3+c+0.5,i+0.5,f"{val:.0f}",ha="center",va="center",fontsize=10,color="#222")
    ax.text(j*3+1.5,-0.9,meth,ha="center",fontsize=12,weight="bold")
    for c,(v,vl) in enumerate(cols): ax.text(j*3+c+0.5,-0.25,vl,ha="center",fontsize=9.5,color="#444")
    if j: ax.axvline(j*3,color="#333",lw=1.2)
  ax.set_yticks(np.arange(len(order))+0.5); ax.set_yticklabels(order,fontsize=11); ax.set_xticks([])
  for s in ["top","right","bottom","left"]: ax.spines[s].set_visible(False)
  ax.tick_params(length=0)
  fig.text(0.5,0.02,"Per county, %: false alarms with no effect (target 5), power and coverage with jump + slope (target 95). Red = far from target; blue = higher power.",ha="center",fontsize=10,color="#555")
  fig.tight_layout(rect=(0,0.04,1,0.95)); save(fig,f"sim_county_heat_{P}",105)
# ---------------- power: jump -0.10 (main run) vs -0.03 (small-jump run), WV-realistic ----------------
SZ4=["19x49","19x120","55x49","55x120"]; XL4=["19×49","19×120","55×49","55×120"]
L=[("RD_countyFE","RD + county FE","#257de0","-","o"),(DMLK,"DML","#00b894","-","^"),
   ("CF","CF","#f2a600","-","D"),("CF_seT","CF, SE by month","#f2a600","--","D"),("CF_clT","CF, fitted by month","#9a6a00",":","v")]
fig,axs=plt.subplots(1,2,figsize=(11,4.8),sharey=True)
for ax,(sh,tt) in zip(axs,[("jump","Jump $\\alpha_0=-0.10$"),("jump03","Jump $\\alpha_0=-0.03$")]):
  ax.axhline(5,color="#888",lw=1,ls="--"); ax.text(3.15,5,"5%",va="center",fontsize=10,color="#666")
  for k,lab,col,ls,mk in L:
    y=[100*T[(T.key==k)&(T.dep=="wv_realistic")&(T["shape"]==sh)&(T.P==p)].rej.iloc[0] for p in SZ4]
    ax.plot(range(4),y,ls=ls,color=col,marker=mk,ms=5,lw=1.8,label=lab,mfc="white" if ls!="-" else col)
  ax.set_xticks(range(4)); ax.set_xticklabels(XL4); ax.set_ylim(0,102); ax.set_title(tt,fontsize=12.5); ax.grid(axis="y",color="#eee")
axs[0].set_ylabel("Power (%)"); axs[1].legend(loc="upper left",fontsize=10.5,frameon=False)
fig.text(0.5,-0.03,"WV-realistic setting, 200 replications per point. Power of CF fitted by month reflects its upward bias.",ha="center",fontsize=10,color="#555")
fig.tight_layout(); save(fig,"sim_supp_power_small",110)
print("Figures written to figures/")
