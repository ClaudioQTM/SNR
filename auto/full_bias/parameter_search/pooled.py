"""Independent count normalization and inference for paired trajectory histograms."""
import atexit
from collections import Counter
import csv
from hashlib import sha256
from math import inf, nan
from pathlib import Path
import subprocess

import numpy as np

HEADER = "single0,pair0,triple0,single_dead,pair_dead,triple_dead,multiplicity"
_worker = None


def check_index_row(row, fields):
    # Use the original decimal strings, before conversion to floats.
    if None in row or None in row.values():
        raise ValueError("Incomplete checkpoint index row")
    body = ",".join(row[k] for k in fields[:-1])
    if sha256(body.encode()).hexdigest() != row["row_sha256"]:
        raise ValueError("Checkpoint index checksum mismatch")


def loadhist(path, digest):
    data = Path(path).read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Histogram checksum mismatch in {path}")
    rows = csv.reader(data.decode().splitlines())
    if next(rows, []) != HEADER.split(","):
        raise ValueError(f"Wrong histogram format in {path}")
    h = Counter()
    for row in rows:
        *x, freq = map(int, row)
        k = tuple(x)
        if (len(k) != 6 or freq < 1 or k in h or min(k) < 0
                or any(i < j for i, j in zip(k[:3], k[3:]))):
            raise ValueError("Invalid paired count tuple or multiplicity")
        for s, p, t in (k[:3], k[3:]):
            if 3*p > s*s or 3*t > s*p or (t and p < 3):
                raise ValueError("Impossible coincidence counts")
        if k[2] != k[5] and k[1] == k[4]:
            raise ValueError("A lost triple also loses a pair")
        h[k] = freq
    if not h:
        raise ValueError("Empty histogram")
    return h


@atexit.register
def _stop():
    if _worker is not None:
        _worker.stdin.close()
        _worker.stdout.close()
        _worker.wait()


def _replay(h, B, seed):
    """Use the same Julia random stream for an exact audit of the bootstrap."""
    global _worker
    if _worker is None:
        _worker = subprocess.Popen(
            ["julia", "--startup-file=no", str(Path(__file__).with_suffix(".jl"))],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
        )
    print(len(h), B, seed, file=_worker.stdin)
    for x, f in h.items():
        print(*x, f, file=_worker.stdin)
    _worker.stdin.flush()
    lines = ''.join(_worker.stdout.readline() for _ in range(B))
    return np.fromstring(lines, dtype=np.int64, sep=" ").reshape(B, 6)


def _moments(x, T, w, n):
    exposure = int(T//w)*w*n
    if exposure <= 0:
        raise ValueError("Expected at least one trajectory and one complete bin")
    i, p, t = x.T
    return i/exposure, 3*p/(exposure*w), 27*t/(exposure*w*w)


def _connected(i, p, t):
    return t - 3*p*i + 2*(i*i*i)


def _sd(x):
    return 0.0 if np.all(x == x[0]) else float(x.std(ddof=1))


def summarize(h, T, w, B=1000, seed=12345):
    """B=0 checks only deterministic fields for a cheap progress snapshot."""
    if not h or B < 0 or B == 1:
        raise ValueError("Expected a nonempty ensemble and B=0 or B>=2")
    x = np.array(list(h), dtype=np.int64)
    f = np.array(list(h.values()), dtype=np.int64)
    n = int(f.sum())
    sums = f @ x
    z = _moments(sums[:3], T, w, n)
    d = _moments(sums[3:], T, w, n)
    ideal, dead = float(_connected(*z)), float(_connected(*d))
    bias = ideal - dead

    def linear(raw, mean):
        i, p, t = _moments(raw, T, w, 1)
        a, b, c = mean
        return (t-c) - 3*a*(p-b) + (6*a**2-3*b)*(i-a)

    u = (linear(x[:, :3], z) - linear(x[:, 3:], d))**2
    m2 = float((u*f).sum())
    out = dict(n=n, ideal=ideal, dead=dead, bias=bias, triple=float(z[2]-d[2]),
               pair=float(-3*(z[1]*z[0]-d[1]*d[0])), cube=float(2*(z[0]**3-d[0]**3)),
               influence=float(u.max()/m2) if m2 else inf,
               second=float(m2*m2/(u*u*f).sum()) if m2 else 0.)
    for j, name in ((2, "pairs"), (3, "triples")):
        losses = x[:, j-1]-x[:, j+2]
        total, squares = int(f @ losses), int(f @ (losses**2))
        out[f"lost{j}"] = total
        out[f"lost{j}2"] = squares
        out[f"affected{j}"] = int(f[losses > 0].sum())
        out[name] = total**2/squares if squares else 0.
    if B:
        if n == 1:
            out.update(ideal_se=nan, dead_se=nan, bias_se=nan, rel=inf)
        else:
            counts = _replay(h, B, seed)
            ideal_b = _connected(*_moments(counts[:, :3], T, w, n))
            dead_b = _connected(*_moments(counts[:, 3:], T, w, n))
            se = _sd(ideal_b-dead_b)
            out.update(ideal_se=_sd(ideal_b), dead_se=_sd(dead_b),
                       bias_se=se, rel=se/abs(bias) if bias else inf)
    return out


def passed(s, limits):
    return (0 < s["rel"] <= limits["relative_se"] and s["influence"] <= limits["influence"]
            and all(s[k] >= limits[k] for k in ("second", "pairs", "triples")))
