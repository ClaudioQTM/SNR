"""Validate pooled trajectory records, resampling and published summaries."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import batched
from math import isclose, isfinite, isnan
from pathlib import Path
import re
import tomllib

from signals import GRID, OUT, key
from budget import BLANK, classify, pooled


CRITERIA = Path(__file__).with_name("criteria.toml")
SUMMARY = ("n,ideal,dead,bias,ideal_se,dead_se,bias_se,triple,pair,cube,"
           "rel,second,pairs,triples,influence,lost2,lost22,lost3,lost32,affected2,affected3").split(",")
HEADER = ["M","p","beta","w","dt","tau","first","count","seed","seconds","digest",*SUMMARY,"version","row_sha256"]
COUNTS = ("lost2", "lost22", "lost3", "lost32", "affected2", "affected3")
SETTINGS = {f"{m}_{round(p*100):02d}_{round(b*100):02d}.csv": (m, p, b)
            for m, p, b, w in GRID if w == 2}


def read_inputs(root):
    version = (root / "version.txt").read_text().strip()
    if not re.fullmatch("[0-9a-f]{64}", version):
        raise ValueError("Bad checkpoint version")
    if root == OUT or (root / "sources.sha256").exists():
        manifest = (root / "sources.sha256").read_bytes()
        if sha256(manifest).hexdigest() != version:
            raise ValueError("Source manifest differs from the checkpoint version")
        for entry in manifest.decode().splitlines()[1:]:
            digest, name = entry.split("  ", 1)
            path = (root if name == "signals.csv" else CRITERIA.parent) / name
            if sha256(path.read_bytes()).hexdigest() != digest:
                raise ValueError(f"Changed input for this trajectory run: {name}")
    with (root / "signals.csv").open() as f:
        rows = list(csv.DictReader(f))
    if tuple(map(key, rows)) != GRID:
        raise ValueError("Expected one ordered signal per cell")
    signals = {}
    for row in rows:
        s, coarse = float(row["S"]), float(row["S401"])
        if not (isfinite(s) and isfinite(coarse) and s*coarse > 0 and abs(coarse/s-1) <= .001):
            raise ValueError(f"Unconverged signal at {key(row)}")
        signals[key(row)] = s
    return version, signals, tomllib.loads(CRITERIA.read_text())


def validate_moments(b, w):
    n = b["n"]
    if not all(isfinite(b[k]) for k in ("ideal","dead","bias","triple","pair","cube")):
        raise ValueError("Nonfinite estimate")
    for field in ("ideal_se","dead_se","bias_se"):
        if not (0 <= b[field] < float("inf") if n > 1 else isnan(b[field])):
            raise ValueError(f"Invalid {field}")
    for k in (2, 3):
        lost, squares, affected = b[f"lost{k}"], b[f"lost{k}2"], b[f"affected{k}"]
        if not (0 <= affected <= min(lost, n) and lost <= squares <= lost**2
                and lost**2 <= affected*squares):
            raise ValueError(f"Inconsistent order-{k} loss counts")
    if b["affected3"] > b["affected2"]:
        raise ValueError("A lost triple must also lose a pair")
    if not isclose(b["triple"], 27*b["lost3"]/((75//w)*w**3*n), abs_tol=1e-14):
        raise ValueError("Lost triples disagree with finite-bin normalization")
    rel = b["bias_se"]/abs(b["bias"]) if n>1 and b["bias"] else float("inf")
    if not isclose(b["rel"],rel):
        raise ValueError("Invalid relative standard error")
    if not (isclose(b["bias"],b["ideal"]-b["dead"],abs_tol=1e-13)
            and isclose(b["bias"],b["triple"]+b["pair"]+b["cube"],abs_tol=1e-13)):
        raise ValueError("Connected bias disagrees with the pooled estimates")


def checkpoints(root, version, limits=None, audit=None):
    """Use complete prefixes while the worker runs. An audit rereads the paired histograms."""
    files = {path.name: path for path in (root / "blocks").glob("*.csv")}
    if extras := files.keys() - SETTINGS.keys():
        raise ValueError(f"Unexpected checkpoint files: {extras}")
    for index, (name, setting) in enumerate(SETTINGS.items()):
        seed = 2**61 + index*2**51
        blocks = {2: [], 3: []}
        hist = {2: Counter(), 3: Counter()}
        total = 0
        cutoff = limits[setting] if limits is not None else None
        if name in files and cutoff != 0:
            with files[name].open() as f:
                reader = csv.DictReader(f)
                if reader.fieldnames != HEADER:
                    raise ValueError(f"Bad checkpoint header in {name}")
                for pair in batched(reader, 2):
                    for w, row in zip((2, 3), pair, strict=True):
                        pooled.check_index_row(row, HEADER)
                        if (None in row or key(row) != (*setting,w) or row["version"] != version
                                or float(row["dt"]) != .005 or float(row["tau"]) != .15
                                or int(row["seed"]) != seed or int(row["first"]) != total + 1):
                            raise ValueError(f"Bad checkpoint parameters in {name} at {total+1}")
                        block = {k: (int if k=="n" or k in COUNTS else float)(row[k]) for k in SUMMARY}
                        block.update(seconds=float(row["seconds"]), count=int(row["count"]))
                        if not (0 < block["seconds"] < float("inf") and block["count"] > 0
                                and total + block["count"] == block["n"] <= 2**50):
                            raise ValueError(f"Invalid count or duration in {name}")
                        validate_moments(block,w)
                        if audit is not None:
                            path = files[name].with_suffix("") / f"{w}_{total+1}.csv"
                            counts = pooled.loadhist(path,row["digest"])
                            if sum(counts.values()) != block["count"]:
                                raise ValueError(f"Wrong number of trajectories in {path}")
                            hist[w].update(counts)
                        blocks[w].append(block)
                    if any(blocks[2][-1][k] != blocks[3][-1][k] for k in ("n","seconds")):
                        raise ValueError(f"Unpaired blocks in {name}")
                    total = blocks[2][-1]["n"]
                    if cutoff is not None and total >= cutoff:
                        break
            if not total:
                raise ValueError(f"Empty checkpoint in {name}")
        if cutoff is not None and total != cutoff:
            raise ValueError(f"Missing or split checkpoint in {name}")
        for w in (2,3):
            if total and audit is not None:
                summary = pooled.summarize(hist[w],75,w,B=audit)
                for k, value in summary.items():
                    actual = blocks[w][-1][k]
                    if not (isclose(actual,value,rel_tol=1e-8,abs_tol=1e-13)
                            or (isnan(actual) and isnan(value))):
                        raise ValueError(f"{setting} w={w} {k} expected {value}, found {actual}")
            yield (*setting,w), blocks[w]


def reconstruct(blocks, signal, criteria):
    # The last row describes all records, including all previous batches.
    out = dict(n=0, S=signal, dt=.005, tau=.15, seconds=sum(b["seconds"] for b in blocks),
               resolved=False, **dict.fromkeys(COUNTS,0))
    if not blocks:
        return out
    s = blocks[-1]
    for k in (*COUNTS,"n","ideal","dead","bias","ideal_se","dead_se","bias_se",
              "triple","pair","cube","influence"):
        if isfinite(s[k]):
            out[k] = s[k]
    out.update(bsr=s["bias"]/abs(signal), abs_bsr=abs(s["bias"]/signal),
               support=s["second"], pair_support=s["pairs"], triple_support=s["triples"],
               resolved=bool(pooled.passed(s,criteria)))
    if s["n"] > 1:
        out["se"] = s["bias_se"]/abs(signal)
        if out["bsr"]:
            out["relative_se"] = out["se"]/abs(out["bsr"])
    return out


def verify(root=OUT, partial=False, audit=1000):
    version, signals, criteria = read_inputs(root)
    snapshot = (root / "heatmaps.csv").read_bytes()
    if snapshot != (root / "progress.csv").read_bytes():
        raise ValueError("Summary files differ. Rebuild the snapshot")
    rows = list(csv.DictReader(snapshot.decode().splitlines()))
    if tuple(map(key, rows)) != GRID:
        raise ValueError("Missing, misordered or repeated cells")
    limits = {key(r)[:3]: int(r["n"]) for r in rows}
    inputs = checkpoints(root, version, limits if partial else None, audit=audit)
    resolved = started = skipped = 0
    for row, (cell, blocks) in zip(rows, inputs, strict=True):
        expected = reconstruct(blocks, signals[cell], criteria)
        status, hours = classify(blocks, criteria)
        forecast = row["estimated_hours"]
        hours_match = forecast == "" if hours is None else isclose(float(forecast), hours)
        if row["status"] != status or not hours_match:
            raise ValueError(f"Wrong scheduling decision at {cell}")
        if status == "skipped":
            skipped += 1
            expected["resolved"] = False
            for field in BLANK:
                expected.pop(field, None)
        if expected["resolved"] != (status=="resolved"):
            raise ValueError(f"Acceptance and scheduling disagree at {cell}")
        if row["version"] != version or int(row["n"]) != expected["n"]:
            raise ValueError(f"Stale summary at {cell}")
        for k, value in expected.items():
            if isinstance(value, (bool, int)):
                ok = row[k] == str(value)
            else:
                ok = isclose(float(row[k]), value, rel_tol=1e-8, abs_tol=1e-20)
            if not ok:
                raise ValueError(f"{cell} {k} expected {value}, found {row[k]}")
        for k in (*BLANK, "support", "pair_support", "triple_support", "influence"):
            if k not in expected and row[k] != "":
                raise ValueError(f"{cell} {k} should be empty")
        resolved += expected["resolved"]
        started += expected["n"] > 0
    if not partial and resolved+skipped != len(GRID):
        raise ValueError(f"Only {resolved+skipped}/{len(GRID)} finished. Use --partial to check progress")
    print(f"Verified {len(GRID)} rows, {started} sampled, {resolved} resolved and {skipped} skipped.")
    return resolved + skipped


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partial", action="store_true", help="Check a possibly incomplete snapshot")
    parser.add_argument("--quick", action="store_true", help="Audit counts and means without resampling")
    args = parser.parse_args()
    verify(partial=args.partial, audit=0 if args.quick else 1000)
