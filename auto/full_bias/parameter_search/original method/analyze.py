"""Export pooled finite-bin statistics from the Julia checkpoint index."""
import csv
from io import StringIO
from tempfile import NamedTemporaryFile
from pathlib import Path

from signals import OUT
from budget import BLANK, classify
from verify import checkpoints, read_inputs, reconstruct


FIELDS = ("M,p,beta,w,dt,tau,n,S,ideal,dead,ideal_se,dead_se,bias,bias_se,bsr,abs_bsr,se,relative_se,"
          "support,pair_support,triple_support,influence,resolved,lost2,lost22,lost3,lost32,"
          "affected2,affected3,triple,pair,cube,seconds,version,status,estimated_hours").split(",")


def analyze(root=OUT):
    version, signals, criteria = read_inputs(root)
    stream = StringIO()
    writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator="\n")
    writer.writeheader()
    histories = started = resolved = skipped = 0
    for cell, blocks in checkpoints(root, version):
        m, p, beta, w = cell
        stats = reconstruct(blocks, signals[cell], criteria)
        status, hours = classify(blocks, criteria)
        if status == "skipped":
            skipped += 1
            stats["resolved"] = False
            for field in BLANK:
                stats.pop(field, None)
        stats.update(status=status, estimated_hours=hours)
        writer.writerow(dict(M=m, p=p, beta=beta, w=w, version=version, **stats))
        if w == 2:
            histories += stats["n"]
        started += stats["n"] > 0
        resolved += stats["resolved"]
    for name in ("progress.csv", "heatmaps.csv"):
        with NamedTemporaryFile(dir=root, suffix=".part", mode="w", delete=False) as tmp:
            tmp.write(stream.getvalue())
        Path(tmp.name).replace(root / name)
    print(f"{histories:,} trajectories, {started}/{len(signals)} sampled, {resolved} resolved, "
          f"{skipped} skipped, {len(signals)-resolved-skipped} pending.")


if __name__ == "__main__":
    analyze()
