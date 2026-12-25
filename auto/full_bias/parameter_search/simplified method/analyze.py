"""Pool raw losses and recompute the nonlinear estimator for each bootstrap sample."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import argparse
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / "heatmaps" / "simplified method"
ROOT = CACHE / "pooled"
KEY = ["M", "p", "beta", "w"]
ATOMS = (2, 4, 6, 7)
GRID = pd.MultiIndex.from_product(
    [ATOMS, np.arange(5, 100, 10) / 100, np.arange(1, 11) / 100, [2, 3]], names=KEY
)
BOOT = 500
METHOD = "pooled_marked_v1"


def check_sources(root):
    version, *files = (root/"sources.sha256").read_text().splitlines()
    assert version.startswith("Julia ") and files
    for line in files:
        digest, name = line.split("  ", 1)
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name


def estimate(data, stage, key):
    rows = data.loc[data.stage == stage]
    assert np.array_equal(rows.b, np.arange(BOOT + 1))
    assert rows.iloc[:, :18].nunique().eq(1).all()
    a = rows.iloc[0]
    assert a.n == 65536 if stage == "pilot" else 16384 <= a.n
    for field, label in (("seed", stage), ("boot_seed", stage+"-bootstrap")):
        expected = sha256(f"pooled:{key}:{label}".encode()).hexdigest()[:15]
        assert int(a[field]) == int(expected, 16)
    di, dp, dt = rows[["di", "dp", "dt3"]].to_numpy().T
    j = a.i0-di
    pair = -3*(a.p0*di+j*dp)
    cube = 2*di*(a.i0*a.i0+a.i0*j+j*j)
    delta = dt+pair+cube
    assert np.isfinite(delta).all()
    se = np.std(delta[1:], ddof=1) if np.ptp(delta[1:]) else 0.
    ideal = a.t0-3*a.i0*a.p0+2*a.i0**3
    return dict(n=a.n, bias=delta[0], bias_se=se, seconds=a.seconds, ideal_c=ideal,
                dead_c=ideal-delta[0], dead_se=se, triple=dt[0], pair=pair[0], cube=cube[0],
                **{k: a[k] for k in ("i0","p0","t0","di","dp","dt3","support",
                                       "triple_support","influence")})


def summarize(block, name):
    content, checksum = block.rsplit(b"#sha256=", 1)
    assert sha256(content).hexdigest() == checksum.decode().strip()
    data = pd.read_csv(BytesIO(content), float_precision="round_trip")
    assert len(data) == 2*(BOOT+1) and data.iloc[:, :6].nunique().eq(1).all()
    r = data.iloc[0]
    key = f"{r.M}_{r.p}_{r.beta}"
    assert name == f"{key}_0.0025_{r.w}.csv" and r["dt"] == .0025 and r.order == 0
    pilot = estimate(data, "pilot", key)
    main = estimate(data, "main", key)
    return dict(**r[KEY].to_dict(), **main, pilot_n=pilot["n"], pilot_bias=pilot["bias"],
                pilot_bias_se=pilot["bias_se"], bootstrap=BOOT, estimator=METHOD,
                order=0, dt=.0025, tau=.15)


def results(root=ROOT):
    check_sources(root)
    files = sorted((root/"full_blocks").glob("*.csv"))
    if files:
        rows = [summarize(f.read_bytes(), f.name) for f in files]
    elif (root/"blocks.zip").exists():
        with ZipFile(root/"blocks.zip") as z:
            rows = [summarize(z.read(p), p) for p in z.namelist()]
    else:
        raise FileNotFoundError(f"No pooled blocks in {root}. Run run.jl first.")
    main = pd.DataFrame(rows).set_index(KEY)
    assert main.index.is_unique and main.index.isin(GRID).all()
    signals = pd.read_csv(CACHE/"signals.csv", float_precision="round_trip").set_index(KEY).loc[GRID]
    assert signals.index.equals(GRID) and (signals.S != 0).all()
    d = signals[["S","S401","relative_change","flux"]].join(main)
    d["pilot_z"] = (d.bias-d.pilot_bias)/np.hypot(d.bias_se,d.pilot_bias_se)
    d["bsr"] = d.bias/d.S.abs()
    d["abs_bsr"] = d.bsr.abs()
    d["se"] = d.bias_se/d.S.abs()
    d["relative_se"] = d.se/d.abs_bsr
    d["resolved"] = ((d.S*d.S401>0) & (d.relative_change <= .001) &
                     (d.relative_se <= .1) & (d.relative_se > 0) & (d.support >= 30) &
                     (d.triple_support >= 30) & (d.influence <= .10) & np.isfinite(d.abs_bsr))
    d["step_shift_fraction"] = np.nan
    if (root/"full_timestep.csv").exists():
        checks = pd.read_csv(root/"full_timestep.csv").set_index(KEY)
        d["step_shift"] = checks["shift"]/d.S.abs()
        d["step_shift_se"] = checks.se_shift/d.S.abs()
        # The resolution study has independent draws. Only mark a relative
        # shift when its own fine-step denominator meets the precision goal.
        scale = checks.fine.abs().replace(0, np.nan)
        d["step_fine_relative_se"] = checks.se_fine/scale
        d["step_shift_fraction"] = (checks["shift"].abs()/scale).where(
            (checks.se_fine > 0) & (checks.se_fine <= .1*scale))
    return d


def publish(root=ROOT, archive=False):
    d = results(root)
    print(f"{d.resolved.sum()} resolved, {d.n.count()} sampled, {len(d)} total.")
    d.to_csv(root/"progress.csv")
    if d.n.isna().any():
        return
    d.to_csv(root/"heatmaps.csv")
    d.xs(7, level="M", drop_level=False).to_csv(root/"heatmaps_m7.csv")
    if (root/"reference.csv").exists():
        ref = pd.read_csv(root/"reference.csv").set_index(KEY)
        c = ref[["bias","se","n","order"]].add_prefix("ref_").join(d[["bias","bias_se"]])
        c["z"] = (c.bias-c.ref_bias)/np.hypot(c.bias_se,c.ref_se)
        c.to_csv(root/"comparison.csv")
    if archive:
        files = sorted((root/"full_blocks").glob("*.csv"))
        assert len(files)==len(GRID)
        with ZipFile(root/"blocks.part","w",compression=ZIP_DEFLATED) as z:
            for p in files:
                z.write(p,p.name)
        (root/"blocks.part").replace(root/"blocks.zip")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    publish(archive=parser.parse_args().archive)
