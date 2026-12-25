"""Check the published selection from the compressed block sums, without summarize.py."""
import csv
import hashlib
import math
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1] / "results"


def read(filename):
    with (ROOT / filename).open() as fp:
        return list(csv.DictReader(fp))


def moments(rows, field, second, scale):
    s = math.fsum(float(x[field]) for x in rows)
    s2 = math.fsum(float(x[second]) for x in rows)
    n = sum(int(float(x["n"])) for x in rows)
    mu = s / n
    se = math.sqrt((s2 - n * mu**2) / (n * (n-1)))
    return mu/scale, se/scale


def check():
    for item in (ROOT / "source_sha256.txt").read_text().splitlines():
        digest, path = item.split("  ", 1)
        assert hashlib.sha256((ROOT.parents[2] / path).read_bytes()).hexdigest() == digest, path
    rows = read("recommended.csv")
    index = {(int(z["M"]), int(z["w"]), float(z["tau"])) for z in rows}
    assert len(rows) == 16 and index == {
        (m, w, t) for m in [2,4,6,7] for w in [2,3] for t in [.15,.25]
    }
    assert len({(z["stage"], z["p"], z["beta"]) for z in rows}) == 1
    passed = [(float(z["p"]),float(z["beta"]),z["stage"]) for z in read("candidates.csv")
              if z["all_pass"] == "True"]
    winner = min(passed)
    assert 0 < winner[1] < .1
    manifest = read("runs.csv")
    signals = {(z["M"], z["p"], z["beta"], z["w"]): z for z in read("signals.csv")}
    with ZipFile(ROOT/"checkpoints.zip") as archive:
        assert len(manifest) == len(archive.namelist()) and archive.testzip() is None
        paths = {}
        for job in manifest:
            key = tuple(job[f] for f in ["stage","M","p","beta"])
            name = "_".join(key) + ".csv"
            assert name in archive.namelist()
            if (float(job["p"]), float(job["beta"]), job["stage"]) == winner:
                paths[key] = (int(job["n"]),list(csv.DictReader(archive.read(name).decode().splitlines())))
        assert len(paths) == 4
        for z in rows:
            k = tuple(z[f] for f in ["stage","M","p","beta"])
            count, samples = paths[k]
            assert count == int(z["n"]) and count >= int(z["budget"])
            assert float(z["dt"]) == .0025 and z["stage"].startswith("validate")
            signal = signals[(*k[1:], z["w"])]
            scale = abs(float(signal["S"]))
            assert float(signal["relative_change"]) < .001
            assert float(signal["S401"])*float(signal["S"]) > 0
            group = [a for a in samples if a["w"] == z["w"] and a["tau"] == z["tau"]]
            fine = [a for a in group if a["dt"] == "0.0025"]
            coarse = [a for a in group if a["dt"] == "0.005"]
            for subset in (fine, coarse):
                first = 1
                for x in subset:
                    assert int(x["first"]) == first and x["n"] == x["sw"] == x["sw2"]
                    first += int(float(x["n"]))
                assert first == count+1
            b,se = moments(fine, "d","d2",scale)
            d,s = moments(fine, "shift","shift2",scale)
            c,_ = moments(coarse, "d","d2",scale)
            assert math.isclose(d,b-c,abs_tol=1e-12)
            for field,value in dict(bsr=b,se=se,bound=abs(b)+1.96*se,ds=d,dsse=s,
                                    dbound=abs(d)+1.96*s).items():
                assert math.isclose(float(z[field]),value,abs_tol=1e-11), field
            if z["tau"] == "0.15":
                assert abs(b)+1.96*se <= .30 and se <= .05
                assert abs(d)+1.96*s <= .025
                def total(field):
                    return math.fsum(float(x[field]) for x in fine)
                assert total("nshift") >= 30 and total("t")**2 >= 30*total("tt")
                assert total("d2")**2 >= 30*total("d4")
                assert max(float(x["maxd"]) for x in fine)**2 <= .10*total("d2")
    print(f"Verified {len(manifest)} archived tasks and source digests.")
    print(f"Recomputed all {len(rows)} selected cells from the archive for {winner}.")


if __name__ == "__main__":
    check()
