"""Share physical axes and colour scales across all atom counts."""
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir())/"fiber-bsr-mpl"))
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, SymLogNorm, Normalize
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

from analyze import ATOMS, ROOT, KEY, GRID, METHOD

OUT = ROOT / "figures"
INK = "#172f44"
mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":11,
                     "text.color":INK, "axes.labelcolor":INK, "axes.edgecolor":"#8798a4",
                     "xtick.color":INK, "ytick.color":INK, "axes.linewidth":.6,
                     "pdf.fonttype":42, "mathtext.fontset":"dejavusans"})


def draw(data, name, field, title, label, cmap, norm, ticks, caption, scale=1, fmt=None):
    for atoms, suffix in [((2,4,6),""), (ATOMS,"_all"), ((7,),"_m7")]:
        subset = data.loc[data.index.get_level_values("M").isin(atoms)]
        note = caption.format(tested=subset.step_shift_fraction.count())
        # Use the same scale across atom subsets.
        legend = norm
        marks = [x for x in ticks if legend.vmin<=x<=legend.vmax]
        panels(subset,atoms,name+suffix,field,title,label,cmap,legend,marks,note,scale,fmt)


def panels(data, atoms, name, field, title, label, cmap, norm, ticks, caption, scale, fmt):
    single = len(atoms)==1
    shape = (1,2) if single else (2,len(atoms))
    fig, axs = plt.subplots(*shape, figsize=(12.6,6.7) if single else (3.2*len(atoms)+3,8.6),
                            sharex=True,sharey=True,squeeze=False)
    top,bottom=(.80,.19) if single else (.85,.145)
    # Keep the four-column figure's physical margins when adding columns.
    margin = min(1., 15.8 / fig.get_figwidth())
    left, right = .113*margin, 1-.152*margin
    fig.subplots_adjust(top=top,bottom=bottom,left=left,right=right,wspace=.065,hspace=.10)
    fig.text(left,.94 if single else .95,title,weight="bold",size=17 if single else 18)
    fig.text(left,.885 if single else .909,
             r"$\Gamma_{\rm tot}\tau_{\rm dd}=0.15$     ·     $\Gamma_{\rm tot}T=75$"
             r"     ·     $\Gamma_{\rm tot}\,\Delta t=0.0025$     ·     Pooled moments, marked draws",
             size=11,color="#466376")
    cm = mpl.colormaps[cmap].copy()
    cm.set_bad("#d7dce0")
    for i,w in enumerate([2,3]):
        for j,m in enumerate(atoms):
            ax = axs[0,i] if single else axs[i,j]
            panel = data.xs((m,w),level=("M","w"))
            values = panel[field] if field in ("n","S") else panel[field].where(panel.resolved)
            z = values.unstack("p")*scale
            assert z.shape==(10,10)
            im = ax.pcolormesh(np.linspace(0,1,11), np.arange(.005,.106,.01),
                               z.to_numpy(), shading="flat",cmap=cm,norm=norm,
                               edgecolors="face",linewidth=.15)
            pending=panel.loc[~panel.resolved & panel.n.notna()].reset_index()
            if field != "S" and len(pending):
                ax.scatter(pending.p,pending.beta,s=25,marker="x",color=INK,linewidths=1.2)
            if field=="abs_bsr":
                flags=panel.loc[(panel.step_shift_fraction>.10) & panel.resolved].reset_index()
                for color, lw in [(INK,2.8),("white",1.5)]:
                    ax.scatter(flags.p,flags.beta,s=62,facecolors="none",
                               edgecolors=color,linewidths=lw)
            ax.set_xticks([.05,.35,.65,.95])
            ax.set_xticks(np.arange(5,100,10)/100,minor=True)
            ax.set_yticks(np.arange(1,11)/100)
            ax.tick_params(axis="both", length=3, labelsize=10, pad=5)
            if single:
                ax.set_title(rf"$M={m},\quad \Gamma_{{\rm tot}}t_{{\rm bin}}={w}$",size=14,pad=9)
            elif i==0:
                ax.set_title(f"$M={m}$", size=14, pad=8)
            if j==0 and (not single or i==0):
                ax.set_ylabel(r"Coupling $\beta$",labelpad=7,size=12)
            if j==0 and not single:
                fig.text(.022*margin, .681 if i==0 else .313, rf"$\Gamma_{{\rm tot}}t_{{\rm bin}}={w}$",
                         rotation=90,va="center",ha="center",fontsize=13)
    fig.text(.5-.02*margin,.094 if single else .077,r"Drive strength $P_{\rm in}/\Gamma_{\rm tot}$",ha="center",size=13)
    cax=fig.add_axes([1-.125*margin,bottom,.020*margin,top-bottom])
    cb=fig.colorbar(im,cax=cax,ticks=ticks)
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=10)
    if fmt:
        cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_:fmt(x)))
    cb.set_label(label,size=12,labelpad=11)
    fig.text(left,.023,caption,size=9.6,color="#456074")
    for ext in ("pdf","png"):
        fig.savefig(OUT/f"{name}.{ext}", dpi=220, facecolor="white")
    plt.close(fig)


def main(partial=False):
    data=pd.read_csv(ROOT/("progress.csv" if partial else "heatmaps.csv")).set_index(KEY)
    sampled=data.n.notna()
    assert data.index.sort_values().equals(GRID) and (partial or sampled.all())
    assert (data.loc[sampled,"order"]==0).all() and (data.loc[sampled,"estimator"]==METHOD).all()
    np.testing.assert_allclose(data.bsr,data.bias/data.S.abs())
    np.testing.assert_allclose(data.se,data.bias_se/data.S.abs())
    OUT.mkdir(exist_ok=True)
    # Cover the measured range without clipping spikes near a signal zero.
    lo=min(.001, data.loc[data.resolved,"abs_bsr"].min())
    hi=max(200., data.abs_bsr.max())
    ticks=[x for x in [.001,.003,.01,.03,.1,.3,1,3,10,30,100,200,300,1000] if lo<=x<=hi]
    draw(data,"bsr","abs_bsr","Detector dead-time bias relative to the non-Gaussian signal",
         r"$|\mathrm{B.S.R.}|$   (log scale)","viridis",LogNorm(lo,hi),ticks,
         "Crosses mark unresolved estimates. Circles flag estimated timestep shifts above 10% ({tested} precise denominators).",
         fmt=lambda x:f"{x:g}")
    draw(data,"relative_se","relative_se","Relative Monte Carlo standard error",
         r"$100\,\mathrm{S.E.}/|\mathrm{B.S.R.}|$  (%)","magma",Normalize(0,10),range(11),
         "Bootstrap of marked loss tuples. Crosses mark estimates that fail the quality criteria.",100)
    draw(data,"samples","n","Production sample count",
         "Independent marked-time draws   (log scale)","cividis",LogNorm(16000,max(1e6,data.n.max())),
         [16384,32768,65536,131072,262144,524288,1e6],
         "Counts exclude 65,536 preliminary draws per cell. Crosses indicate insufficient precision or support.",
         fmt=lambda x:f"{x:,.0f}")
    limit=max(.01,data.S.abs().max())
    draw(data,"signal","S","Signed finite-bin non-Gaussian signal",
         r"$S/\Gamma_{\rm tot}^{3}$   (symmetric log scale)","RdBu_r",
         SymLogNorm(1e-9,vmin=-limit,vmax=limit),
         [-.01,-1e-4,-1e-6,-1e-8,0,1e-8,1e-6,1e-4,.01],
         "Blue indicates a negative signal and red a positive signal. Small signal magnitudes can produce large bias-to-signal ratios.")


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--partial", action="store_true")
    main(parser.parse_args().partial)
