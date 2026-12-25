"""Exercise the pooled checkpoint, plotting and resumption workflow in isolation."""
from collections import Counter
import csv
from hashlib import sha256
from math import isclose
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from analyze import analyze
from budget import classify, pooled
from signals import GRID
from verify import HEADER, SETTINGS, SUMMARY, read_inputs, verify


class AnalysisTests(unittest.TestCase):
    def test_pending_bsr_display(self):
        import pandas as pd
        from plot import bsr_layers, mark_pending, plt

        # The two middle pending cells miss only one loss threshold each.
        data = pd.DataFrame({
            "status": ["skipped", "pending", "pending", "pending", "pending", "resolved"],
            "lost3": [0, 0, 1, 10, 10, 10],
            "pair_support": [1, 1, 20, 19, 20, 20],
            "triple_support": [1, 0, 1, 10, 10, 10],
            "abs_bsr": [1., 2., 3., 4., 5., 6.],
        })
        stage, values = bsr_layers(data, final=False)
        self.assertEqual(stage.tolist(), [0, 1, 2, 2, 3, 3])
        self.assertEqual(values.dropna().tolist(), [2., 3., 4., 5., 6.])
        _, final = bsr_layers(data, final=True)
        self.assertEqual(final.dropna().tolist(), [6.])

        panel = data.assign(stage=stage, abs_bsr=values)
        panel.index = pd.MultiIndex.from_product([[.07], [.05,.15,.25,.35,.45,.55]],
                                                 names=["beta", "p"])
        fig, ax = plt.subplots()
        self.addCleanup(plt.close, fig)
        mark_pending(ax, panel, ax.imshow([[1., 6.]]))
        self.assertEqual({line.get_marker(): list(line.get_xdata()) for line in ax.lines},
                         {"s": [.15], "^": [.25, .35], "o": [.45]})
        self.assertTrue(all(line.get_markerfacecolor() == "white" for line in ax.lines))
        self.assertEqual([text.get_text() for text in ax.texts], ["2", "3", "4", "5"])

    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        (self.root / "blocks").mkdir()
        (self.root / "version.txt").write_text("a"*64)
        with (self.root / "signals.csv").open("w") as f:
            writer = csv.writer(f)
            writer.writerow(["M", "p", "beta", "w", "S401", "S"])
            writer.writerows([*cell, -2., -2.] for cell in GRID)
        self.hist = Counter()

    def append(self, n=200, changed=120, seconds=3.):
        name = next(iter(SETTINGS))
        path = self.root / "blocks" / name
        first = self.hist.total()+1
        # A lost click changes (2,1,1) into (1,1,1). Remaining records are empty.
        chunk = Counter({(4,5,2,3,3,1):changed, (0,0,0,0,0,0):n-changed})
        self.hist.update(+chunk)
        with path.open("a") as f:
            writer = csv.writer(f)
            if first == 1:
                writer.writerow(HEADER)
            for w in (2, 3):
                h = path.with_suffix("") / f"{w}_{first}.csv"
                h.parent.mkdir(exist_ok=True)
                h.write_text(pooled.HEADER+"\n"+"".join(
                    ",".join(map(str,(*x,c)))+"\n" for x,c in sorted((+chunk).items())))
                digest = sha256(h.read_bytes()).hexdigest()
                summary = pooled.summarize(self.hist,75,w)
                values = [*SETTINGS[name],w,.005,.15,first,n,2**61,seconds,digest,
                          *(summary[k] for k in SUMMARY),"a"*64]
                writer.writerow([*values, sha256(",".join(map(str,values)).encode()).hexdigest()])
        return path

    def test_pooled_estimator(self):
        self.append()
        analyze(self.root)
        self.assertEqual(verify(self.root,partial=True),2)
        with (self.root / "heatmaps.csv").open() as f:
            row = next(csv.DictReader(f))
        # C(mean singles, mean pair, mean triple). Nonlinear terms scale as f² and f³.
        def bias(f):
            return 27*f/(74*4) - 9*11*f**2/(74**2*2) + 2*37*f**3/74**3
        self.assertAlmostEqual(float(row["bsr"]), bias(.6)/2)
        self.assertFalse(isclose(float(row["bsr"]), .6*bias(1)/2))
        self.assertAlmostEqual(float(row["se"]), float(row["bias_se"])/2)
        self.assertGreater(float(row["se"]),0.)
        self.assertAlmostEqual(float(row["pair_support"]),120.)
        self.assertAlmostEqual(float(row["triple_support"]),120.)

    def test_live_snapshot_and_unsupported_cells(self):
        self.append(changed=0)
        analyze(self.root)
        self.assertEqual(verify(self.root, partial=True), 0)
        with self.assertRaisesRegex(ValueError, "Only 0/600"):
            verify(self.root)
        self.append(n=1000, changed=850)
        self.assertEqual(verify(self.root, partial=True), 0)
        analyze(self.root)
        self.assertEqual(verify(self.root, partial=True), 2)
        for name in ("heatmaps.csv", "progress.csv"):
            path = self.root / name
            path.write_text(path.read_text().replace(",1200,", ",1201,", 2))
        with self.assertRaisesRegex(ValueError, "Missing or split"):
            verify(self.root, partial=True)

    def test_corruption(self):
        path = self.append()
        analyze(self.root)
        original = path.read_text()
        for content in (original.replace(",1,200,", ",2,200,"),
                        original.replace(str(2**61), str(2**61+1)),
                        original.replace("a"*64, "b"*64),
                        original.rsplit("\n", 2)[0],
                        "M,p,beta,w,dt,tau,first,n,seed,seconds,d,d2,d4,maxd\n"):
            with self.subTest(content=content):
                path.write_text(content)
                with self.assertRaises(ValueError):
                    verify(self.root, partial=True)
        path.write_text(original)
        hist = path.with_suffix("") / "2_1.csv"
        hist.write_text(hist.read_text()+"0,0,0,0,0,0,1\n")
        with self.assertRaisesRegex(ValueError, "checksum"):
            verify(self.root, partial=True)

    def test_old_prefix_cannot_change_skip_decision(self):
        path = self.append(changed=1,seconds=3600.)
        self.append(changed=190)
        analyze(self.root)
        self.assertEqual(verify(self.root,partial=True),2)
        lines = path.read_text().splitlines()
        first = lines[1].split(",")
        first[HEADER.index("influence")] = "0.001"
        lines[1] = ",".join(first)
        path.write_text("\n".join(lines)+"\n")
        with self.assertRaisesRegex(ValueError, "index checksum"):
            analyze(self.root)
        with self.assertRaisesRegex(ValueError, "index checksum"):
            verify(self.root,partial=True)

    def test_budget_and_blank_cells(self):
        _, _, limits = read_inputs(self.root)
        self.assertEqual(classify([], limits), ("pending", None))
        b = dict(rel=2.,influence=.08,seconds=36.)
        self.assertEqual(classify([b], limits)[0], "pending")
        self.assertEqual(classify([{**b,"seconds":37.}],limits)[0], "skipped")
        self.append(changed=0,seconds=14400.)
        self.append()
        analyze(self.root)
        self.assertEqual(verify(self.root,partial=True),2)
        with (self.root / "heatmaps.csv").open() as f:
            first = next(csv.DictReader(f))
        self.assertEqual((first["status"],first["bsr"],first["resolved"]),("skipped","","False"))

    def test_reject_incorrect_summary_even_when_files_agree(self):
        self.append()
        analyze(self.root)
        for name in ("heatmaps.csv", "progress.csv"):
            path = self.root / name
            with path.open() as f:
                rows = list(csv.DictReader(f))
            rows[0]["se"] = "0"
            with path.open("w") as f:
                writer = csv.DictWriter(f, fieldnames=rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)
        with self.assertRaisesRegex(ValueError, "se expected"):
            verify(self.root, partial=True)


if __name__ == "__main__":
    unittest.main()
