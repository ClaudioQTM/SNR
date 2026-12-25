"""Check the pooled heatmaps against saved replicate means and a separate polynomial."""
import argparse
from math import isclose
from zipfile import ZipFile

import numpy as np
import pandas as pd

from analyze import BOOT, GRID, KEY, ROOT, results


def check(root=ROOT, partial=False, restore=False):
    expected = results(root)
    file = "progress.csv" if partial else "heatmaps.csv"
    data = pd.read_csv(root/file, float_precision="round_trip").set_index(KEY)
    pd.testing.assert_frame_equal(expected, data, check_dtype=False, rtol=1e-12, atol=1e-28)
    if not partial:
        assert data.index.equals(GRID) and data.n.notna().all()
        subset = pd.read_csv(root/"heatmaps_m7.csv", float_precision="round_trip").set_index(KEY)
        pd.testing.assert_frame_equal(data.loc[[7]], subset)
    if restore or (root/"blocks.zip").exists():
        with ZipFile(root/"blocks.zip") as z:
            assert z.testzip() is None
            assert set(z.namelist()) == {f"{m}_{p}_{b}_0.0025_{w}.csv" for m,p,b,w in GRID}
            for name in z.namelist():
                path = root/"full_blocks"/name
                if path.exists():
                    assert path.read_bytes() == z.read(name), f"Stale archive for {name}"
                elif restore:
                    path.parent.mkdir(exist_ok=True)
                    path.write_bytes(z.read(name))
    for key, row in data.dropna(subset=["n"]).iterrows():
        # Evaluate the two connected polynomials directly, independently
        # of the cancellation-resistant difference used for production.
        m,p,b,w = key
        path = root/"full_blocks"/f"{m}_{p}_{b}_0.0025_{w}.csv"
        if path.exists():
            samples = pd.read_csv(path, comment="#", float_precision="round_trip")
        else:
            with ZipFile(root/"blocks.zip") as z, z.open(path.name) as f:
                samples = pd.read_csv(f, comment="#", float_precision="round_trip")
        a = samples[samples.stage == "main"]
        assert len(a) == 1+BOOT and a.passed.iloc[0] == (row.relative_se>0 and row.relative_se<=.1
            and min(row.support,row.triple_support)>=30 and row.influence<=.1)
        i = a.i0-a.di
        ideal = a.t0-3*a.i0*a.p0+2*a.i0**3
        dead = a.t0-a.dt3-3*i*(a.p0-a.dp)+2*i**3
        shift = (ideal-dead).to_numpy()
        tol = 1e-13*max(abs(row.t0),abs(row.i0)**3)
        for actual, ref in [(row.bias,shift[0]), (row.dead_c,dead.iloc[0]),
                            (row.bias_se,np.std(shift[1:],ddof=1)),
                            (row.bsr*abs(row.S),shift[0]),(row.se*abs(row.S),row.bias_se)]:
            assert isclose(actual,ref,abs_tol=tol,rel_tol=1e-9), (key,actual,ref)
    print(f"Verified {data.n.count()} pooled cells. {data.resolved.sum()} pass the quality criteria.")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--restore", action="store_true")
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    check(partial=args.partial, restore=args.restore)
