"""Keep the run log of sufficient statistics portable, without hundreds of git entries."""
from pathlib import Path
import csv
import hashlib
import sys
from zipfile import ZipFile, ZIP_DEFLATED

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE / "results"
ARCHIVE = ROOT / "checkpoints.zip"
BLOCKS = ROOT / "blocks"


def source_manifest():
    code = [p for name in ("scripts", "src", "analysis", "tests")
            for p in (HERE / name).rglob("*") if p.suffix in (".py", ".jl")]
    sources = [*code, HERE / "uv.lock",
               HERE / "pyproject.toml", HERE / "confirmations.csv",
               HERE.parent / "g3c_SNR_full_bias_optimized.jl",
               HERE.parent / "bias_mechanism" / "records.jl",
               HERE.parent / "bias_mechanism" / "slope.jl",
               HERE.parent.parent / "g3c_SNR_auto.jl",
               HERE.parent.parent / "bsr_signal.jl",
               HERE.parent.parent / "fixed_bin.jl"]
    hashes = []
    for f in sorted(sources):
        hashes.append((hashlib.sha256(f.read_bytes()).hexdigest(), f.relative_to(HERE.parent.parent)))
    return "".join(f"{digest}  {path}\n" for digest,path in hashes)


def save():
    manifest = source_manifest()
    files = sorted(BLOCKS.glob("*.csv"))
    if not files:
        raise SystemExit("No block data found. Restore before saving.")
    if ARCHIVE.exists():
        with ZipFile(ARCHIVE) as prev:
            if not set(prev.namelist()) <= {p.name for p in files}:
                raise SystemExit("Missing checkpoints. Restore before saving.")
    with ZipFile(ARCHIVE.with_suffix(".part"), "w", compression=ZIP_DEFLATED, compresslevel=6) as out, \
            (ROOT / "runs.csv").open("w", newline="") as fp:
        index = csv.writer(fp, lineterminator="\n")
        index.writerow(["stage","M","p","beta","n","seed"])
        intervals = []
        for f in files:
            contents = f.read_bytes()
            rows = list(csv.DictReader(contents.decode().splitlines()))
            first = rows[0]
            n = sum(int(float(r["n"])) for r in rows
                    if r["w"]=="2" and r["tau"]=="0.15" and r["dt"]=="0.005")
            assert n > 0
            seed = int(first["seed"])
            for base in (seed, seed + 10**12):
                intervals.append((base+1, base+n, f.name))
            index.writerow([first["stage"],first["M"],first["p"],first["beta"],n,seed])
            out.writestr(f.name, contents)
        intervals.sort()
        for previous, current in zip(intervals, intervals[1:]):
            assert previous[1] < current[0], (previous, current)
    ARCHIVE.with_suffix(".part").replace(ARCHIVE)
    (ROOT / "source_sha256.txt").write_text(manifest)
    print(f"Saved {len(files)} checkpoints to {ARCHIVE}")


def restore():
    BLOCKS.mkdir(exist_ok=True)
    with ZipFile(ARCHIVE) as z:
        for fn in z.namelist():
            if Path(fn).name != fn or not fn.endswith(".csv"):
                raise ValueError(fn)
            dst = BLOCKS / fn
            if not dst.exists():
                dst.write_bytes(z.read(fn))
            elif dst.read_bytes() != z.read(fn):
                print(f"Keeping existing local version of {fn}")


if __name__=="__main__":
    if sys.argv[1:]==["save"]:
        save()
    elif sys.argv[1:]==["restore"]:
        restore()
    else:
        sys.exit("Use save or restore")
