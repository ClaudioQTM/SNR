"""Reconstruct paired trajectory statistics separately from marked-time errors."""
import os
import tempfile
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results"
MAPS = ROOT / "heatmaps" / "simplified method" / "previous_krylov"
KEY = ["M", "p", "beta", "w"]
CELL = KEY + ["tau", "dt"]


def paired_mean_se(b):
    n = int(b.n.sum())
    d = b.d.sum()
    return d/n, np.sqrt((b.d2.sum() - d**2/n) / (n*(n-1)))


def moments(blocks, source):
    """Use disjoint ordinary blocks. Each d is a sum of within-record differences."""
    rows = []
    for key, b in blocks.groupby(CELL):
        assert (b.n.cumsum() - b.n + 1 == b["first"]).all() and b.seed.nunique() == 1
        mean, se = paired_mean_se(b)
        d2 = b.d2.sum()
        row = dict(zip(CELL, key), source=source, n=int(b.n.sum()), bias=mean, bias_se=se,
                   affected1=int(b.affected1.sum()), affected3=int(b.affected3.sum()),
                   support=d2**2/b.d4.sum(), triple_support=b.t.sum()**2/b.tt.sum(),
                   influence=b.maxd.max()**2/d2)
        if b.n.nunique() == 1 and len(b) >= 2:
            row["block_se_ratio"] = (b.d/b.n).sem()/se
            if len(b) % 2 == 0:
                u, su = paired_mean_se(b.iloc[:len(b)//2])
                v, sv = paired_mean_se(b.iloc[len(b)//2:])
                row["half_z"] = (u-v)/np.hypot(su, sv)
        rows.append(row)
    return pd.DataFrame(rows)


def archived(selection, source):
    with ZipFile(DATA / "checkpoints.zip") as z:
        jobs = selection[["stage", "M", "p", "beta"]].drop_duplicates()
        raw = pd.concat([pd.read_csv(z.open(f"{stage}_{M}_{p}_{beta}.csv"))
                         for stage, M, p, beta in jobs.itertuples(index=False, name=None)])
    b = raw.merge(selection[CELL], validate="many_to_one")
    assert (b.n == b.sw).all() and (b.n == b.sw2).all()
    np.testing.assert_allclose(b.d2, b.tt+b.pp+b.cc+2*(b.tp+b.tc+b.pc), atol=1e-11)
    out = moments(b, source)
    check = out.merge(selection[CELL + ["S","n","bsr","se"]], on=CELL, validate="one_to_one")
    assert len(out) == len(check) == len(selection) and (check.n_x == check.n_y).all()
    np.testing.assert_allclose(check.bias/check.S.abs(), check.bsr, rtol=1e-8)
    np.testing.assert_allclose(check.bias_se/check.S.abs(), check.se, rtol=1e-8)
    return out


def weighted_moments(blocks):
    """Estimate the ordinary variance from independent importance samples.

    x = weight * D, y = weight * D^2. The delta method for the SD uses
    the covariance of x and y, with gradient (-2*mean(x), 1)/(2*SD).
    """
    rows = []
    for key, b in blocks.groupby(CELL):
        assert (b.n.cumsum() - b.n + 1 == b["first"]).all() and b.seed.nunique() == 1
        n = b.n.sum()
        assert n == (4_000_000 if key[1] == .95 else 1_000_000)
        sw = b.sw.sum()
        weight_z = (sw-n)/np.sqrt((b.sw2.sum()-sw**2/n)*n/(n-1))
        assert abs(weight_z) < 5
        x, y = b.x.sum()/n, b.y.sum()/n
        vx = (b.xx.sum()-n*x*x)/(n*(n-1))
        vy = (b.yy.sum()-n*y*y)/(n*(n-1))
        cov = (b.xy.sum()-n*x*y)/(n*(n-1))
        # Correct the bias in the square of the estimated first moment.
        sd = np.sqrt(y-x*x+vx)
        sd_se = np.sqrt(vy + 4*x*x*vx - 4*x*cov)/(2*sd)
        rows.append(dict(zip(CELL, key), weighted_n=n, weight_z=weight_z,
                         weighted_sd=sd, weighted_sd_se=sd_se,
                         weighted_support=b.y.sum()**2/b.yy.sum(),
                         weighted_influence=b.maxy.max()/b.y.sum()))
    return pd.DataFrame(rows)


def plot(rows):
    os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir())/"fiber-bsr-mpl"))
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    ink, blue, red, green = "#173448", "#165d89", "#b9481c", "#007967"
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 6.6), sharey=True)
    fig.subplots_adjust(left=.235, right=.966, bottom=.19, top=.77, wspace=.12)
    fig.text(.043, .925, "Trajectory fluctuations and precision of the mean", size=18,
             weight="bold", color=ink)
    fig.text(.043, .868, r"Paired ideal and filtered records     ·     $\Gamma_{\rm tot} T=75$"
             r"     ·     $\Gamma_{\rm tot} \tau_{\rm dd}=0.15$     ·     "
             r"$\Gamma_{\rm tot}\Delta t=0.0025$", size=11, color=ink)
    left.set_title("Single-trajectory SD", color=ink, weight="bold", pad=10)
    right.set_title("Signed B.S.R. ± one SE", color=ink, weight="bold", pad=10)
    for ax in [left, right]:
        ax.set_ylim(len(rows)-.5, -.5)
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, colors=ink)
        ax.grid(axis="x", color="#d5e0e5", lw=.7)
        for i in range(0, len(rows), 4):
            ax.axhspan(i-.5, i+1.5, color="#eff5f7", zorder=-1)
    left.set_xlim(0, 52)
    right.set_xlim(-.026, .056)
    right.axvline(0, color=ink, lw=1)
    xpos = [-.52, -.42, -.29, -.17, -.067]
    for x, label in zip(xpos, ["$M$", "$p$", r"$\beta$", "$w$", "$N/10^6$"]):
        left.text(x, 1.04, label, transform=left.transAxes, ha="center", color=ink, size=12)
    for i, r in enumerate(rows.itertuples()):
        for x, val in zip(xpos, [r.M, f"{r.p:.2f}", f"{r.beta:.2f}", r.w, r.n//10**6]):
            left.text(x, i, val, transform=left.get_yaxis_transform(), ha="center",
                      va="center", size=10, color=ink)
        direct = dict(fmt="o", color=blue, mfc=blue if r.support_ok else "white", mew=1.4)
        left.errorbar(r.trajectory_sd, i-.15, **direct)
        left.errorbar(r.weighted_sd, i+.15, xerr=r.weighted_sd_se, fmt="D", color=green,
                      mfc=green if r.weighted_support_ok else "white", ms=5, capsize=3)
        right.errorbar(r.bsr, i-.15, xerr=r.se, capsize=3, **direct)
        right.errorbar(r.map_bsr, i+.15, xerr=r.map_se, fmt="s", color=red, ms=5, capsize=3)
    items = [(blue,"o","Ordinary trajectories"),(green,"D","Reweighted SD ± one SE"),
             (red,"s","Marked-time mean")]
    fig.legend(handles=[Line2D([], [], marker=m, color=c, ls="", label=s) for c,m,s in items],
               frameon=False, loc="lower left", bbox_to_anchor=(.026,.062), ncol=3,
               labelcolor=ink, handletextpad=.3)
    fig.text(.043,.033,"Open markers flag sparse losses or high single-record influence. "
             "Both widths share the same N ordinary records. Some error bars are smaller than their markers.",
             color=ink, size=9.5)
    target = DATA/"figures"/"trajectory_uncertainty.png"
    target.parent.mkdir(exist_ok=True)
    fig.savefig(target, dpi=170)
    plt.close(fig)


def main():
    maps = pd.read_csv(MAPS/"heatmaps.csv")
    assert len(maps) == 1000 and maps.resolved.all()
    np.testing.assert_allclose(maps.se, maps.bias_se/maps.S.abs())
    np.testing.assert_allclose(maps.relative_se, maps.se/maps.bsr.abs())
    print("Marked-time relative SE (median, 95th percentile, max)",
          maps.relative_se.quantile([.5,.95,1]).to_list())
    print("Pilot vs production RMS in combined SE", np.sqrt(np.mean(maps.pilot_z**2)))
    benchmark = archived(pd.read_csv(DATA/"recommended.csv"), "benchmark")
    benchmark = benchmark.merge(pd.read_csv(DATA/"signals.csv")[KEY+["S"]], validate="many_to_one")

    # The archived search and reference runs overlap the grid at different cells.
    overlap = pd.read_csv(DATA/"direct.csv").merge(maps[CELL], on=CELL, validate="many_to_one")
    old = archived(overlap, "archive")
    ref = pd.read_csv(MAPS/"reference.csv").rename(columns={"se":"bias_se"})
    ref = ref[CELL+["n","bias","bias_se","support","triple_support","influence","affected3"]]
    ordinary = pd.read_csv(DATA/"trajectory_checks.csv")
    tilted = pd.read_csv(DATA/"trajectory_weighted.csv")
    for frame in [ordinary, tilted]:
        assert (frame["order"] == 96).all()
        assert frame.groupby(["M","p","beta","first","seed","n"]).w.nunique().eq(2).all()
    assert set(ordinary.seed).isdisjoint(tilted.seed)
    new = moments(ordinary, "new")
    assert len(new) == 8 and new.n.sum() == 2*29_000_000
    grid = pd.concat([old, ref.assign(source="reference"), new], ignore_index=True)
    grid = grid.merge(maps[CELL+["S","bsr","se","n"]].rename(
        columns={"bsr":"map_bsr","se":"map_se","n":"map_n"}), on=CELL, validate="one_to_one")
    assert len(grid) == 26 and len(benchmark) == 16
    weighted = weighted_moments(tilted)
    assert set(map(tuple, weighted[CELL].values)) == set(map(tuple, new[CELL].values))
    grid = grid.merge(weighted, how="left", on=CELL, validate="one_to_one")
    for name in ["weighted_sd","weighted_sd_se"]:
        grid[name] /= grid.S.abs()
    grid["projected_se"] = grid.weighted_sd/np.sqrt(grid.n)
    grid["weighted_support_ok"] = (
        (grid.weighted_support >= 30) & (grid.weighted_influence <= .10)
    ).astype("boolean").where(grid.weighted_n.notna())
    out = pd.concat([benchmark, grid], ignore_index=True).sort_values(["tau", *KEY])
    out["bsr"] = out.bias/out.S.abs()
    out["se"] = out.bias_se/out.S.abs()
    out["trajectory_sd"] = out.se*np.sqrt(out.n)
    out["relative_se"] = out.se/out.bsr.abs()
    out["support_ok"] = (out.support >= 30) & (out.triple_support >= 30) & (out.influence <= .10)
    out["map_z"] = (out.bsr-out.map_bsr)/np.hypot(out.se, out.map_se)
    for name in ["affected1","affected3","map_n","weighted_n"]:
        out[name] = out[name].astype("Int64")
    cols = CELL+["source","n","bsr","trajectory_sd","se","relative_se","support_ok",
                 "affected1","affected3","support","triple_support","influence",
                 "block_se_ratio","half_z","map_n","map_bsr","map_se","map_z",
                 "weighted_n","weighted_sd","weighted_sd_se","projected_se",
                 "weighted_support","weighted_influence","weighted_support_ok","weight_z","S"]
    out[cols].to_csv(DATA/"trajectory_uncertainty.csv", index=False, float_format="%.12g")
    plot(out.query("source == 'new'"))
    primary = out.query("tau == .15")
    for label, rows in primary.groupby(primary.source == "benchmark"):
        print("Benchmark" if label else "Grid", len(rows), "ordinary estimates,",
              rows.support_ok.sum(), "pass support,", (rows.relative_se <= .1).sum(), "within 10%")
        if label:
            print("Largest absolute split-half z", rows.half_z.abs().max())
        else:
            print("Largest absolute z vs map with support", rows[rows.support_ok].map_z.abs().max())
    print(out.query("source == 'new'")[KEY+["n","bsr","se","trajectory_sd","support_ok",
        "weighted_sd","weighted_sd_se","map_bsr","map_se"]].to_string(index=False))


if __name__ == "__main__":
    main()
