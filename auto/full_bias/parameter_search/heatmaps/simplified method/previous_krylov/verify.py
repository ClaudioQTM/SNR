"""Validate the saved CSV independently, using only Python's standard library."""
import csv
from hashlib import sha256
from itertools import product
from math import fsum, isclose, sqrt
from pathlib import Path
import statistics
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent / "heatmaps" / "simplified method"
VERSION = sha256((HERE / "tagged.jl").read_bytes()).hexdigest()
KEY = ("M","p","beta","w")
GRID = set(product((2,4,6,7,8), (i/100 for i in range(5,100,10)), (j/100 for j in range(1,11)), (2,3)))


def table(name):
    with (ROOT/name).open() as f:
        rows = list(csv.DictReader(f))
    d = {tuple(float(r[k]) for k in KEY): r for r in rows}
    assert len(rows)==len(GRID) and set(d)==GRID
    return d


def moments(rows,stage,key):
    n=0
    fields=("d","d2","d4","triple","triple2","pair","cube")
    r=[a for a in rows if a["stage"]==stage]
    for a in r:
        start=int(a["first"])
        assert n+1==start
        n+=int(a["n"])
        src=f"map:{VERSION}:{key}:{stage}:{start}"
        assert int(a["seed"])==int(sha256(src.encode()).hexdigest()[:15],16)
    sums={k:fsum(float(a[k]) for a in r) for k in fields}
    bias=sums["d"]/n
    se=sqrt((sums["d2"]-n*bias*bias)/((n-1)*n))
    assert isclose(sums["d"],fsum(sums[k] for k in ("triple","pair","cube")),rel_tol=1e-7)
    return dict(n=n,bias=bias,bias_se=se,support=sums["d2"]**2/sums["d4"],
                triple_support=sums["triple"]**2/sums["triple2"],
                influence=max(abs(float(a["maxd"])) for a in r)**2/sums["d2"],
                **{k:sums[k]/n for k in ("triple","pair","cube")})


def check():
    d=table("heatmaps.csv")
    signals=table("signals.csv")
    rel=[]
    with ZipFile(ROOT/"blocks.zip") as z:
        assert len(z.namelist())==len(GRID) and z.testzip() is None
        for M,p,b,w in sorted(GRID):
            key=f"{M}_{p}_{b}_0.0025"
            path=f"{key}_{w}.csv"
            record=z.read(path)
            local=ROOT/"blocks"/path
            if local.exists():
                assert local.read_bytes()==record
            rows=list(csv.DictReader(record.decode().splitlines()))
            result=d[M,p,b,w]
            for a in rows:
                assert tuple(float(a[k]) for k in KEY)==(M,p,b,w)
                assert float(a["dt"])==.0025 and a["order"]==result["order"]
                assert a["stage"] in ("pilot","main")
            sig=signals[M,p,b,w]
            S=float(sig["S"])
            assert float(sig["S401"])*S>0 and abs(float(sig["S401"])/S-1)<=.001
            pilot=moments(rows,"pilot",key)
            assert pilot["n"]==65536
            m=moments(rows,"main",key)
            r=m["bias_se"]/abs(m["bias"])
            assert 0<r<=.10 and min(m["support"],m["triple_support"])>=30
            assert m["influence"]<=.10 and result["resolved"]=="True"
            m.update(S=S,bsr=m["bias"]/abs(S),abs_bsr=abs(m["bias"]/S),
                     se=m["bias_se"]/abs(S),relative_se=r,dt=.0025,tau=.15,
                     pilot_bias=pilot["bias"],pilot_bias_se=pilot["bias_se"])
            for k,v in m.items():
                assert isclose(float(result[k]),v,rel_tol=1e-7), (key,w,k,v,result[k])
            rel.append(r)
    print(f"Verified {len(d)} cells including {sum(b==.1 for _,_,b,_ in GRID)} at beta = 0.10")
    for M in (7,8):
        with (ROOT/f"heatmaps_m{M}.csv").open() as f:
            subset=list(csv.DictReader(f))
        assert len(subset)==200 and subset==[d[k] for k in sorted(GRID) if k[0]==M]
        err=[float(r["relative_se"]) for r in subset]
        print(f"M={M} relative SE median {statistics.median(err):.6%}, maximum {max(err):.6%}")
    print(f"Relative SE median {statistics.median(rel):.6%}, maximum {max(rel):.6%}")
    print("Below unity",sum(float(r["abs_bsr"])<1 for r in d.values()))
    print("Pilot comparison RMS",sqrt(statistics.mean(float(r["pilot_z"])**2 for r in d.values())))


if __name__=="__main__":
    check()
    if sys.argv[1:]==["--restore"]:
        folder=ROOT/"blocks"
        folder.mkdir(exist_ok=True)
        with ZipFile(ROOT/"blocks.zip") as z:
            for name in z.namelist():
                if Path(name).name!=name or not name.endswith(".csv"):
                    raise ValueError(name)
                if not (folder/name).exists():
                    (folder/name).write_bytes(z.read(name))
