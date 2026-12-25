"""Six-panel maps with marked provisional estimates for pending checks."""
import os
from pathlib import Path
from tempfile import NamedTemporaryFile, gettempdir
import tomllib

os.environ.setdefault("MPLCONFIGDIR", str(Path(gettempdir())/"fiber-direct-mpl"))
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap, LogNorm, BoundaryNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

from verify import CRITERIA, OUT, verify

INK = "#172f44"
SUBTLE = "#466376"
PENDING = ["white", "#e6ebee", "#c4cfd7", "#98abb9"]
# Display only. The historical loss thresholds distinguish pending markers.
SPARSE_PAIRS, SPARSE_TRIPLES = 20, 10
MARKER = dict(markerfacecolor="white", markeredgecolor=INK, markeredgewidth=.5, linestyle="none")
PENDING_MARKERS = {
    1: ("No lost triples", dict(MARKER, marker="s", markersize=5)),
    2: ("Sparse losses", dict(MARKER, marker="^", markersize=6)),
    3: ("Other checks pending", dict(MARKER, marker="o", markersize=5)),
}
STYLE = {"font.family": "DejaVu Sans", "font.size": 11, "pdf.fonttype": 42,
         "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#8798a4",
         "xtick.color": INK, "ytick.color": INK, "axes.linewidth": .6}


def save(fig, folder, name):
    for ext in ("pdf", "png"):
        with NamedTemporaryFile(dir=folder, suffix=".part", delete=False) as tmp:
            fig.savefig(tmp, format=ext, dpi=150, facecolor="white")
        Path(tmp.name).replace(folder / f"{name}.{ext}")
    plt.close(fig)


def bsr_layers(data, final):
    """Keep provisional values separate from the convergence decision."""
    sparse = (data.status.eq("pending") & (data.lost3 > 0) &
              ((data.pair_support < SPARSE_PAIRS) |
               (data.triple_support < SPARSE_TRIPLES)))
    stage = np.select([data.status.eq("skipped"), data.lost3 == 0, sparse],
                      [0, 1, 2], default=3)
    visible = data.status.eq("resolved")
    if not final:
        visible |= data.status.eq("pending")
    return stage, data.abs_bsr.where(visible)


def mark_pending(ax, data, image):
    # After selecting M and w, the remaining index is (beta, p).
    pending = data.loc[data.status.eq("pending") & data.abs_bsr.notna()]
    for stage, group in pending.groupby("stage"):
        beta, p = (group.index.get_level_values(key) for key in ("beta", "p"))
        ax.plot(p, beta + .0022, **PENDING_MARKERS[stage][1])
    for (b, drive), value in pending.abs_bsr.items():
        # Light viridis cells and zeros (masked by LogNorm) need dark text.
        color = "#071924" if value == 0 or image.norm(value) > .5 else "white"
        label = f"{value:.0f}" if 100 <= value < 10000 else f"{value:.2g}"
        ax.text(drive, b - .0019, label, ha="center", va="center",
                fontsize=6.5 if len(label) <= 5 else 5, color=color)


def panels(frame, folder, field, name, title, label, palette, norm, footer, final):
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 8.6), sharex=True, sharey=True)
    fig.subplots_adjust(top=.85, bottom=.15, left=.113, right=.848, wspace=.065, hspace=.10)
    fig.text(.113, .95, title, weight="bold", size=17)
    fig.text(.113, .908, r"$\Gamma_{\rm tot}\tau_{\rm dd}=0.15$     ·     "
             r"$\Gamma_{\rm tot}T=75$     ·     $\Gamma_{\rm tot}\,\Delta t=0.005$"
             "     ·     Equal splitting     ·     Pooled trajectory moments", size=10.4, color=SUBTLE)
    cm = mpl.colormaps[palette].copy()
    cm.set_bad("white")
    for i, w in enumerate((2, 3)):
        for j, m in enumerate((2, 4, 6)):
            ax = axes[i,j]
            data = frame.xs((m, w), level=("M", "w"))
            z = data[field].unstack("p")
            x, y = np.linspace(0,1,11), np.arange(11)*.01+.005
            if not final:
                stage = data["stage"].unstack("p") if field=="abs_bsr" else (
                    data.status.ne("skipped").astype(int).unstack("p"))
                ax.pcolormesh(x, y, stage, cmap=ListedColormap(PENDING),
                              norm=BoundaryNorm(np.arange(5)-.5, 4),
                              edgecolors="#f1f3f5", linewidth=.38)
                cm.set_bad((1,1,1,0))
            image = ax.pcolormesh(x, y, z, cmap=cm, norm=norm, edgecolors="face", linewidth=.20)
            if field == "abs_bsr" and not final:
                mark_pending(ax, data, image)
            ax.set_xticks([.05,.35,.65,.95])
            ax.set_xticks(np.arange(5,100,10)/100, minor=True)
            ax.set_yticks(np.arange(1,11)/100)
            ax.tick_params(axis="both", length=3, labelsize=10, pad=5)
            if i==0:
                ax.set_title(f"$M={m}$", size=14, pad=8)
            if j==0:
                ax.set_ylabel(r"Coupling $\beta$", labelpad=7, size=12)
                fig.text(.022, .68 if i==0 else .315, rf"$\Gamma_{{\rm tot}}t_{{\rm bin}}={w}$",
                         rotation=90, va="center", ha="center", fontsize=13)
    fig.text(.48, .083, r"Drive strength $P_{\rm in}/\Gamma_{\rm tot}$", ha="center", size=13)
    cax = fig.add_axes([.875, .15, .020, .70])
    ticks = [v*10.**k for k in range(-12,19) for v in (1,3)
             if norm.vmin <= v*10.**k <= norm.vmax]
    if field=="abs_bsr" and norm.vmax >= 1.5*ticks[-1]:
        ticks.append(np.floor(norm.vmax))
    if len(ticks)>14:
        ticks=ticks[::2]
    cb = fig.colorbar(image, cax=cax, ticks=ticks)
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=9.5)
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:g}"))
    cb.set_label(label, size=11.5, labelpad=10)
    if field=="abs_bsr" and not final:
        fig.text(.927, .908, "Marked values are provisional", ha="right", size=10.4, color=SUBTLE)
        handles = [Patch(facecolor=PENDING[0], edgecolor="#8798a4", linewidth=.5, label="Skipped")]
        handles.extend(Line2D([], [], label=s, **style) for s, style in PENDING_MARKERS.values())
        fig.legend(handles=handles, ncol=4, frameon=False, loc="lower left",
                   bbox_to_anchor=(.105,.012), fontsize=9.3, columnspacing=1.1, handlelength=1.2)
        fig.text(.927, .027, footer, color=SUBTLE, ha="right", size=9.2, weight="bold")
    else:
        fig.text(.113, .026, footer, color=SUBTLE, size=9.6)
    save(fig, folder, name)


def log_scale(z, low, high):
    finite = z[np.isfinite(z) & (z>0)]
    return LogNorm(min(low, finite.min()) if len(finite) else low,
                   max(high, finite.max()) if len(finite) else high)


def render(root=OUT, final=False):
    if final:
        verify(root)
    data = pd.read_csv(root/"heatmaps.csv").set_index(["M","w","beta","p"]).sort_index()
    if not {"ideal","dead","ideal_se","dead_se","bias_se"}.issubset(data.columns):
        raise ValueError("Expected the pooled trajectory summary, not a historical heat map")
    folder = root / "figures"
    folder.mkdir(exist_ok=True)
    criteria = tomllib.loads(CRITERIA.read_text())
    passed = int(data.resolved.sum())
    n = int(data.n.sum()//2)
    skipped = data.status.eq("skipped")
    count = int(skipped.sum())
    limit = criteria["max_hours"]
    data["stage"], data["abs_bsr"] = bsr_layers(data, final)
    data["relative_se"] = 100*data.relative_se.where((data.relative_se>0) & ~skipped)
    data["n"] = data.n.where((data.n>0) & ~skipped)
    base = "Pooled detector dead-time bias relative to the non-Gaussian signal"
    with mpl.rc_context(STYLE):
        panels(data,folder,"abs_bsr","bsr_all" if final else "bsr_progress",
               base if final else "Direct trajectory B.S.R.  ·  convergence progress",
               r"$|\mathrm{B.S.R.}|$   (log scale)", "viridis",
               log_scale(data.abs_bsr,.003,200),
               (f"{passed} cells passed the {criteria['relative_se']:.0%} relative S.E. and "
                f"{criteria['influence']:.0%} influence limits. "
                f"White cells were skipped under the {limit:g}-hour cutoff ({count} cells)."
                if final else f"{passed} passed   ·   {count} skipped ({limit:g} h cutoff)   ·   {600-passed-count} pending"), final)
        panels(data,folder,"relative_se","relative_se_all","Relative standard error from paired bootstrap resampling",
               r"$100\,\mathrm{S.E.}/|\mathrm{B.S.R.}|$  (%)", "magma",
               log_scale(data.relative_se,1,100),
               "White cells were skipped. Gray indicates an undefined ratio or zero sample variance.",final)
        panels(data,folder,"n","samples_all","Complete quantum trajectories per setting",
               "Trajectories   (log scale)", "cividis", log_scale(data.n,1,1000),
               f"{n:,} records including prior samples at skipped cells. "
               "Both widths share trajectories. White cells were skipped.",final)


if __name__ == "__main__":
    render(final=verify(partial=True, audit=0)==600)
