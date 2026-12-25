"""Aggregate disjoint block moments, keeping pilot and ordinary records separate."""
from pathlib import Path
import csv

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1] / "results"
KEY = ["stage", "M", "p", "beta", "dt", "w", "tau"]
PLAN = ROOT.parent / "confirmations.csv"


def blocks():
    rows = []
    for path in sorted((ROOT / "blocks").glob("*.csv")):
        with path.open() as fp:
            rows.extend(csv.DictReader(fp))
    if not rows:
        raise SystemExit("Restore the data first with uv run --locked analysis/checkpoints.py restore")
    raw = pd.DataFrame(rows)
    for name in raw.columns.difference(["stage"]):
        raw[name] = pd.to_numeric(raw[name])
    by_row = raw.groupby(KEY, sort=False)
    assert (by_row.n.cumsum() - raw.n + 1 == raw["first"]).all()
    assert by_row.seed.nunique().eq(1).all()
    assert raw.groupby("seed").size().size == len(raw[KEY[:4]].drop_duplicates())
    assert raw.groupby(KEY[:4] + ["first"]).size().isin([4, 8]).all()
    np.testing.assert_allclose(raw.d, raw.t + raw.pair + raw.cube, atol=2e-10)
    np.testing.assert_allclose(
        raw.d2, raw.tt + raw.pp + raw.cc + 2 * (raw.tc + raw.tp + raw.pc), atol=1e-11
    )
    # Compare the two matched timesteps per block, before any pooling.
    pairs = raw.set_index(KEY[:4] + ["w", "tau", "first"])
    fine = pairs[pairs.dt == .0025]
    coarse = pairs[pairs.dt == .005].loc[fine.index]
    assert (fine.n == coarse.n).all()
    np.testing.assert_allclose(fine["shift"], fine.d - coarse.d, atol=1e-10)
    assert set(raw.dt) <= {.005, .0025}
    return raw


def read_blocks(raw):
    agg = {key: "sum" for key in raw.columns.difference(KEY)}
    agg.update(seed="first", maxd="max")
    return raw.groupby(KEY, sort=False).agg(agg).reset_index().drop(columns="first")


def prefixes(raw):
    """Nested ordinary samples after each completed block, for the trajectory study."""
    z = raw[raw.stage.str.startswith("validate") & (raw.dt == .0025) & (raw.tau == .15)].copy()
    by = z.groupby(KEY, sort=False)
    names = z.columns.difference(KEY + ["seed","first","maxd"])
    z["maxd"] = by.maxd.cummax()
    z[names] = by[names].cumsum()
    return statistics(z)


def data(raw=None):
    return statistics(read_blocks(blocks() if raw is None else raw))


def read_signals():
    # Parse CSV decimals directly, including tiny signals close to zero.
    cols = ["p","beta","S401","S","relative_change","flux","ideal","gaussian"]
    return pd.read_csv(ROOT / "signals.csv", converters=dict.fromkeys(cols, float))


def statistics(r):
    signals = read_signals()
    r = r.merge(signals, on=["M", "p", "beta", "w"], how="left", validate="many_to_one")
    plan = pd.read_csv(PLAN).melt(id_vars=["stage","p","beta"], var_name="M", value_name="budget")
    plan["M"] = plan.M.str[1:].astype(int)
    r = r.merge(plan, on=["stage","p","beta","M"], how="left", validate="many_to_one")
    r["complete"] = r.n >= r.budget
    r["p_le_beta"] = r.p <= r.beta
    n = r.n
    scale = r.S.abs().replace(0, np.nan)
    pilot = r.stage.str.startswith("pilot")
    r["bsr"] = r.d / n / scale
    r["se"] = np.sqrt((r.d2 - r.d**2 / n).clip(lower=0) / (n - 1) / n) / scale
    r["bound"] = r.bsr.abs() + 1.96 * r.se
    r["ds"] = r["shift"] / n / scale
    r["dsse"] = np.sqrt((r.shift2 - r["shift"]**2 / n).clip(lower=0) / (n-1) / n) / scale
    r["dbound"] = r.ds.abs() + 1.96 * r.dsse
    r.loc[r.dt != .0025, ["ds", "dsse", "dbound"]] = np.nan
    r["support"] = r.d2**2 / r.d4.replace(0, np.nan)
    r["triple_support"] = r.t**2 / r.tt.replace(0, np.nan)
    r["influence"] = r.maxd**2 / r.d2.replace(0, np.nan)
    r["direct_sd"] = np.sqrt((r.direct2 / n - (r.d / n)**2).clip(lower=0)) / scale
    r["R05"] = np.ceil((r.direct_sd / .05)**2).where(r.prob3 > 0)
    r["R30"] = np.ceil(30 * n / r.prob3.replace(0, np.nan))
    margin = (.3 - r.bsr.abs()).where(r.bsr.abs() < .3)
    target = np.ceil((1.96 * r.direct_sd / margin)**2)
    r["projected_R"] = np.maximum(np.maximum(r.R05, target), r.R30)
    r["meanweight"] = r.sw / n
    r["flux_mc"] = r.hits / n / 75
    r["valid_signal"] = (r.relative_change < 1e-3) & (r.S401 * r.S > 0)
    r["sparse_loss"] = ((r.triple_support.fillna(0) < 30) | (r.support.fillna(0) < 30)
                        | (r.influence.fillna(1) > .10))
    r["stat_pass"] = (r.bound <= .3) & (r.se <= .05)
    r["step_pass"] = (r.dbound <= .025) & (r.nshift >= 30)
    r["verified"] = (~pilot & (r.dt == .0025) & r.stat_pass & ~r.sparse_loss
                     & r.valid_signal & r.step_pass)
    for a, b in ("tt", "pp", "cc", "tp", "tc", "pc"):
        key = {"t": "t", "p": "pair", "c": "cube"}
        r["cov_" + a + b] = (r[a+b] - r[key[a]] * r[key[b]] / n) / (n-1) / n / scale**2
    np.testing.assert_allclose(
        r.se**2, r.cov_tt + r.cov_pp + r.cov_cc + 2*(r.cov_tp + r.cov_tc + r.cov_pc),
        rtol=1e-7, atol=1e-14
    )
    return r.sort_values(KEY+["n"])


def export(r):
    assert r.S.notna().all(), "A signal calculation is missing"
    r.to_csv(ROOT / "summary.csv", index=False, float_format="%.12g")
    direct = r[(~r.stage.str.startswith("pilot")) & (r.dt == .0025)]
    columns = ["stage","M","p","beta","dt","w","tau","n","S","bsr","se","bound",
               "ds","dsse","dbound","affected1","affected2","affected3","support",
               "triple_support","influence","nshift","sparse_loss","stat_pass","step_pass","verified",
               "p_le_beta","budget","complete",
               "seconds","R05","R30","projected_R"]
    direct[columns].to_csv(ROOT / "direct.csv", index=False, float_format="%.10g")
    primary = direct[direct.tau == .15]
    grouped = primary.groupby(["stage","p","beta"], as_index=False).agg(
        rows=("w","size"), statistical_passes=("stat_pass","sum"),
        passes=("verified","sum"), complete=("complete","all"), worst_bound=("bound","max"),
        worst_se=("se","max"), worst_shift=("dbound","max"))
    grouped["p_le_beta"] = grouped.p <= grouped.beta
    grouped["all_pass"] = grouped.complete & (grouped.rows == 8) & (grouped.passes == 8)
    grouped = grouped.sort_values(["all_pass","p","beta"], ascending=[False,True,True])
    grouped.to_csv(ROOT / "candidates.csv", index=False, float_format="%.10g")
    print(grouped.to_string(index=False))


if __name__ == "__main__":
    export(data())
