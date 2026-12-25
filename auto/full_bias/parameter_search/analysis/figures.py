"""Regenerate figures and the table from the individual block statistics."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import FuncFormatter
from summarize import ROOT, blocks, data, export, prefixes, read_signals, pd, np

BLUE, TEAL, RED, INK = "#245095", "#007c78", "#bb5420", "#172e46"
mpl.rcParams.update({
    "font.size": 10.5, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#a7b5c3",
    "xtick.color": INK, "ytick.color": INK, "axes.titleweight":"bold",
    "axes.titlecolor": INK, "axes.spines.top":False, "axes.spines.right":False,
    "figure.facecolor":"white", "savefig.facecolor":"white", "mathtext.fontset":"dejavusans"
})
P = [.005,.01,.02,.03,.04,.05,.06,.08,.10,.125,.15,.20,.25,.30,.40,.50,.60,.70]
B = [.01,.02,.03,.04,.05,.06,.07,.08,.09,.095,.099]
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

def write(fig, name):
    fig.savefig(FIG / f"{name}.png", dpi=175, bbox_inches="tight", pad_inches=.18)
    plt.close(fig)

def grid(r):
    q = r[(r.stage=="pilot") & (r.tau==.15) & (r.M<=4) & r.p.isin(P) & r.beta.isin(B)].copy()
    q["magnitude"] = q.bsr.abs()
    q["runs"] = np.maximum(q.R05, q.R30)
    grp = q.groupby(["M","p","beta"])
    assert grp.size().eq(2).all() and grp.ngroups==len(P)*len(B)*2
    d = grp[["magnitude","se","runs"]].max()
    d.loc[grp.runs.count()<2,"runs"]=np.nan
    d["low"] = grp.support.min().fillna(0)<5
    fig, axes = plt.subplots(2,3,figsize=(14,10),sharex=True,sharey=True)
    fig.subplots_adjust(hspace=.24,wspace=.12,top=.895,bottom=.235)
    fig.text(.105,.971,"Drive and coupling screen",fontsize=19,weight="bold")
    fig.text(.105,.936,r"4,096 weighted paths per cell    /    $\tau_{\rm dd}=0.15$    /    $dt=0.005$    /    Larger value across bin widths 2 and 3",fontsize=11)
    cols = [("magnitude","Estimated |BSR|",.03,100,"viridis_r",[.03,.1,.3,1,3,10,30,100]),
            ("se","Pilot standard error",.03,100,"viridis_r",[.03,.1,.3,1,3,10,30,100]),
            ("runs","Ordinary trajectories needed",1e4,1e12,"magma_r",[1e4,1e6,1e8,1e10,1e12])]
    for j,(k,title,lo,hi,cmap,ticks) in enumerate(cols):
        for i,M in enumerate([2,4]):
            a=axes[i,j]
            mat=d.loc[M][k].unstack().reindex(index=P,columns=B)
            cm=mpl.colormaps[cmap].copy()
            cm.set_bad("#dae0e6")
            im=a.imshow(mat,aspect="auto",origin="lower",norm=LogNorm(lo,hi),cmap=cm,interpolation="nearest")
            a.set_title(f"{M} atoms   ·   {title}",fontsize=11.3,loc="left",pad=7)
            a.set_yticks(range(len(P)),[f"{x:g}" for x in P],fontsize=8.5)
            a.set_xticks(range(len(B)),[f"{x:g}" for x in B],rotation=45,ha="right",fontsize=9)
            a.set_xticks(np.arange(.5,len(B)-.5),minor=True)
            a.set_yticks(np.arange(.5,len(P)-.5),minor=True)
            a.tick_params(which="both",length=0)
            a.grid(which="minor",color="white",alpha=.25,lw=.6)
            y,x=np.where(d.loc[M].low.unstack().reindex(index=P,columns=B))
            a.scatter(x,y,s=8,facecolors="none",edgecolors="white",linewidth=.65)
            if j==0: a.set_ylabel(r"$P_{\rm in}/\Gamma_{\rm tot}$")
            if i==1: a.set_xlabel(r"Coupling $\beta$")
        pos=axes[1,j].get_position()
        cb=fig.colorbar(im,cax=fig.add_axes([pos.x0,.137,pos.width,.014]),orientation="horizontal",ticks=ticks,extend="both")
        if j<2: cb.ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f"{x:g}"))
        cb.ax.tick_params(labelsize=9)
    fig.text(.105,.067,"White circles mark cells where fewer than five effective records support a variance estimate. Gray cells lack a loss-rate estimate.",fontsize=10)
    fig.text(.105,.044,"Trajectory forecasts target SE ≤ 0.05 and 30 histories with a lost triple. They do not test the BSR limit. Use the independent runs for selection.",fontsize=10)
    write(fig,"screen")

def signal_scan():
    q=read_signals()
    q=q[(q.beta==.0999)&(q.p<=.30)&(q.M<=4)].copy()
    q["scaled"]=1e3*q.S/q.p**3
    fig,axes=plt.subplots(1,2,figsize=(11.8,4.8))
    fig.subplots_adjust(wspace=.25,top=.77,bottom=.225)
    fig.text(.07,.94,r"Signed fixed-bin signal at $\beta=0.0999$",fontsize=17,weight="bold")
    fig.text(.07,.864,"Full QRT calculation, scaled by input power cubed. Each vertical strip brackets a change of sign between adjacent grid points.",fontsize=10.5)
    for ax,M in zip(axes,(2,4)):
        ax.axhline(0,color=INK,lw=.9)
        ax.grid(axis="y",alpha=.2)
        ax.set_title(f"{M} atoms",loc="left")
        for w,color in ((2,BLUE),(3,RED)):
            z=q[(q.M==M)&(q.w==w)].sort_values("p")
            assert len(z)==60
            x=z.p.to_numpy()
            y=z.scaled.to_numpy()
            for k in np.where(y[:-1]*y[1:]<0)[0]:
                ax.axvspan(x[k],x[k+1],alpha=.14,color=color)
            ax.plot(x,y,color=color,label=f"Width {w}",lw=2)
            mask=np.isin(x,[.05,.24])
            ax.scatter(x[mask],y[mask],color=color,s=28,zorder=4)
        ax.set_xlim(0,.30)
        ax.set_xlabel(r"$p=P_{\rm in}/\Gamma_{\rm tot}$")
        ax.set_ylabel(r"$10^3 S/P_{\rm in}^3$")
    axes[0].legend(loc="upper left",frameon=False)
    fig.text(.07,.035,r"Points mark $p=0.05$ and $p=0.24$. The BSR uses the absolute value only after the signed bin average.",fontsize=10)
    write(fig,"signal")

def result_panels(r,stage,p,b):
    z=r[(r.stage==stage)&(r.p==p)&(r.beta==b)&(r.dt==.0025)].sort_values(["M","w"])
    q=z[z.tau==.15]
    if len(q)!=8 or not q.complete.all(): return
    fig,ax=plt.subplots(1,3,figsize=(13.4,5.3),sharey=True,gridspec_kw={"width_ratios":[1.55,1.1,1.12]})
    fig.subplots_adjust(wspace=.14,top=.765,bottom=.21,left=.15)
    fig.text(.071,.949,f"Connected BSR     /     p = {p:g}     β = {b:g}",fontsize=18,weight="bold")
    fig.text(.071,.885,"Ordinary trajectories at dt = 0.0025. Bars span ±1.96 paired standard errors. The same histories supply both detector settings.",fontsize=10.8)
    yy=np.arange(len(q))[::-1]
    for a in ax:
        a.grid(axis="x",color="#ddd",lw=.65)
        a.set_axisbelow(True)
        a.tick_params(axis="y",length=0)
        for y in [1.5,3.5,5.5]:
            a.axhline(y,color="#c9d1da",lw=.7)
    ax[0].set_yticks(yy,[f"M = {i.M}   w = {i.w}" for i in q.itertuples()])
    ax[0].axvspan(-.30,.30,color=TEAL,alpha=.075)
    for tau,d,c in ((.15,.12,BLUE),(.25,-.12,RED)):
        v=z[z.tau==tau]
        ax[0].errorbar(v.bsr,yy+d,xerr=1.96*v.se,fmt="o",ms=5,color=c,capsize=2,label=fr"$\tau_{{\rm dd}}={tau}$")
    ax[0].set_title("Signed BSR",loc="left")
    ax[0].legend(loc="upper left",bbox_to_anchor=(-.04,-.08),ncols=2,frameon=False)
    ax[0].axvline(0,color=INK,lw=.8)
    ax[0].set_xticks(np.arange(-.3,.401,.1))
    for x in (-.30,.30): ax[0].axvline(x,color=TEAL,ls="--",lw=1)
    ax[1].barh(yy,q.se,color=BLUE,height=.46)
    ax[1].axvline(.05,ls="--",color=TEAL)
    ax[1].set_xlim(0,max(.055,q.se.max()*1.15))
    ax[1].set_title("SE at dead time 0.15",loc="left")
    ax[2].errorbar(q.ds,yy,xerr=1.96*q.dsse,fmt="o",color=BLUE,capsize=2,ms=5)
    ax[2].set_title("Fine − coarse BSR",loc="left")
    ax[2].axvline(0,color=INK,lw=.8)
    for x in (-.025,.025): ax[2].axvline(x,color=TEAL,ls="--",lw=1)
    ax[2].set_xticks([-.025,0,.025])
    for a in ax: a.set_ylim(-.5,7.5)
    fig.text(.071,.04,"Green limits apply to the primary dead time of 0.15. The timestep contrast uses matched random draws at dt = 0.0025 and 0.005.",fontsize=10)
    write(fig,"validation_"+str(p).replace(".","_"))

def trajectories(r,raw):
    # Same draws within each line. Never use a favorable prefix to choose R.
    z=prefixes(raw)
    keys=["stage","M","p","beta","w"]
    fields=["n","bsr","se","bound","ds","dsse","dbound","affected3","nshift","support",
            "triple_support","influence","seconds","verified","complete"]
    selected=r[(r.tau==.15)&(r.dt==.0025)&r.stage.str.startswith("validate")]
    last=z.groupby(keys).tail(1)
    if not last.set_index(keys).n.equals(selected.set_index(keys).n):
        raise RuntimeError("Data changed during analysis. Rerun after the jobs finish.")
    np.testing.assert_allclose(last[["bsr","se","dbound"]],selected[["bsr","se","dbound"]],atol=1e-11)
    z[keys+fields].to_csv(ROOT/"trajectory_scan.csv",index=False,float_format="%.10g")
    choices=[]
    for (s,p,b),g in selected.groupby(["stage","p","beta"]):
        if len(g)==8 and g.complete.all() and g.verified.all():
            choices.append((p,b,s))
    if not choices: return
    p,b,s=min(choices)
    q=z[(z.stage==s)&(z.p==p)&(z.beta==b)]
    fig,axes=plt.subplots(2,4,figsize=(14,6.6),sharex="col",sharey="row")
    fig.subplots_adjust(left=.08,right=.98,top=.82,bottom=.22,wspace=.13,hspace=.13)
    fig.text(.08,.94,fr"Trajectory count and precision     /     $p={p:g}$     $\beta={b:g}$",fontsize=17,weight="bold")
    fig.text(.08,.885,r"Each line reuses the earlier trajectories. Points show the final estimates at $dt=0.0025$ and $\tau_{\rm dd}=0.15$.",fontsize=11)
    for j,(M,f) in enumerate(q.groupby("M")):
        a,c=axes[:,j]
        a.set_title(f"{M} atoms   ·   {f.n.max()/1e6:g} million",loc="left",fontsize=11)
        a.axhline(.05,color=TEAL,ls="--",lw=1.4)
        c.axhline(30,color=TEAL,ls="--",lw=1.4)
        for w,color in [(2,BLUE),(3,RED)]:
            k=f[f.w==w]
            x=k.n/1e6
            for ax,v in [(a,k.se),(c,k.triple_support)]:
                ax.plot(x,v,color=color,label=f"Width {w}",lw=1.6)
                ax.plot(x.iloc[-1],v.iloc[-1],"o",color=color,ms=5)
        for ax in (a,c):
            ax.grid(axis="y",alpha=.20)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.yaxis.set_major_formatter(FuncFormatter(lambda y,_:f"{y:g}"))
        ticks=[x for x in (.5,2,10,50,300) if f.n.min()/1e6<=x<=f.n.max()/1e6]
        c.set_xticks(ticks,[f"{x:g}" for x in ticks])
        c.set_xlabel("Trajectories (millions)")
    axes[0,0].set_ylabel("Paired BSR standard error")
    axes[1,0].set_ylabel("Effective triple-loss records")
    axes[1,0].legend(loc="upper left",bbox_to_anchor=(-.04,-.42),ncols=2,frameon=False)
    fig.text(.31,.063,"Green lines mark SE = 0.05 and 30 effective triple losses. Gaps mean that no losses have yet been observed.",fontsize=10)
    write(fig,"trajectories")

def drive(r):
    v=r[(r.M==2)&(r.tau==.15)&(r.dt==.0025)&(r.stage!="test")&(r.beta>=.09)&(r.p<=.30)]
    v=v.assign(holdout=v.stage.str.startswith("validate"))
    v=v.sort_values(["p","beta","w","holdout","n"]).drop_duplicates(["p","beta","w"],keep="last")
    v["display_p"]=v.p
    # Jitter only replicate powers to separate the error bars across betas.
    for _,f in v.groupby(["w","p"]):
        if len(f)>1:
            v.loc[f.index,"display_p"]+=np.linspace(-.0027,.0027,len(f))
    fig,axes=plt.subplots(1,2,figsize=(12,4.7),sharey=True)
    fig.subplots_adjust(wspace=.08,top=.76,bottom=.24)
    fig.text(.105,.938,"Two atoms constrain the minimum drive",fontsize=17,weight="bold")
    fig.text(.105,.86,"Direct estimates with ±1.96 SE at dead time 0.15. The entire interval must lie inside the green band and SE must be ≤ 0.05.",fontsize=10.5)
    colors={.09:"#8978b5",.095:"#b56319",.099:BLUE,.0999:TEAL}
    for j,w in enumerate((2,3)):
        a=axes[j]
        a.axhspan(-.30,.30,color=TEAL,alpha=.08)
        a.axhline(.30,lw=1,ls="--",color=TEAL)
        for b,grp in v[v.w==w].groupby("beta"):
            color=colors[b]
            a.errorbar(grp.display_p,grp.bsr,yerr=1.96*grp.se,fmt="o",ms=4,capsize=1.5,color=color,label=fr"$\beta={b}$")
            g=grp[grp.sparse_loss]
            a.scatter(g.display_p,g.bsr,color="white",s=7,zorder=5)
        a.set_xlabel(r"$P_{\rm in}/\Gamma_{\rm tot}$")
        a.set_title(f"Bin width {w}",loc="left",fontsize=12)
        a.set_ylim(min(0,(v.bsr-2.2*v.se).min()),max(.65,(v.bsr+2.2*v.se).max()))
        a.grid(axis="y",alpha=.2)
    axes[0].set_ylabel("Signed BSR")
    axes[0].legend(frameon=False,ncols=4,bbox_to_anchor=(0,-.23),loc="upper left")
    fig.text(.61,.037,"Open markers flag sparse losses. Replicate powers\nare offset slightly to separate the intervals.",fontsize=9.5)
    write(fig,"drive")

if __name__=="__main__":
    raw=blocks()
    r=data(raw)
    export(r)
    grid(r)
    drive(r)
    signal_scan()
    trajectories(r,raw)
    for (stage,p,b),g in r[(r.dt==.0025)&(r.stage.str.startswith("validate"))].groupby(["stage","p","beta"]):
        result_panels(r,stage,p,b)
