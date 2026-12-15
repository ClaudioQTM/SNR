"""Make a one-page comparison from a completed run and check_qrt.jl."""
import csv
import math
import statistics
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "bsr_dt005"
PDF = ROOT / "output" / "pdf" / "bsr_comparison.pdf"


def read(name):
    with (DATA / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def verify_and_read():
    results = read("comparison.csv")
    cpu = read("original_cpu_comparison.csv")
    signals = read("signals.csv")
    keys = [(str(n), str(w)) for n in (2, 4, 6) for w in (2, 3)]
    for rows in (results, cpu, signals):
        assert [(r["n"], r["width"]) for r in rows] == keys
    # Recalculate every entry directly from the saved integer counts.
    for r, s, old in zip(results, signals, cpu):
        assert r["definition"] == s["definition"] == old["definition"] == "fixed_bin"
        assert r["delta801"] == s["delta801"]
        assert math.isclose(float(s["delta801"]), float(s["ideal801"])-float(s["gaussian801"]), rel_tol=1e-10)
        n, w, count = (int(r[k]) for k in ("n", "width", "trajectories"))
        rows = read(f"trajectories_N{n}.csv")
        assert len(rows) == count == {2: 2500, 4: 2500, 6: 5000}[n]
        assert all(int(x["trajectory"]) == i for i, x in enumerate(rows, 1))
        losses = [int(x[f"w{w}_ideal"])-int(x[f"w{w}_dead"]) for x in rows]
        assert min(losses) >= 0 and sum(losses) == int(r["lost_triples"])
        assert sum(x > 0 for x in losses) == int(r["affected"])
        for row, delta in ((r, s["delta801"]), (old, old["original"])):
            scale = 27 / ((75 // w) * w**3 * abs(float(delta)))
            b = statistics.mean(losses) * scale
            e = statistics.stdev(losses) * scale / math.sqrt(count)
            for k, v in zip(("bsr", "se", "lo", "hi"), (b, e, max(0, b-1.96*e), b+1.96*e)):
                assert math.isclose(float(row[k]), v, rel_tol=1e-11, abs_tol=1e-14)
    return results, cpu, signals


def build():
    results, cpu, signals = verify_and_read()
    fonts = Path("C:/Windows/Fonts")
    for name, file in [("Text", "segoeui"), ("Bold", "segoeuib"), ("Title", "georgia")]:
        pdfmetrics.registerFont(TTFont(name, str(fonts / (file + ".ttf"))))
    PDF.parent.mkdir(parents=True, exist_ok=True)
    page = Canvas(str(PDF), pagesize=A4)
    page.setTitle("Bias-to-signal ratio | Reproduction at dt = 0.005")
    page.setAuthor("1D ensemble simulation")
    width, height = A4
    left, right = 36, width-36
    ink, muted, teal, orange = "#142C43", "#43596A", "#006F6B", "#AA4F22"
    soft = "#DFE6E7"

    def text(x, y, value, size=9.4, face="Text", color=ink, align="left"):
        length = pdfmetrics.stringWidth(value, face, size)
        x -= length * {"left": 0, "center": 0.5, "right": 1}[align]
        assert left-2 <= x and x + length <= right+2, (value, x, length)
        page.setFont(face, size)
        page.setFillColor(HexColor(color))
        page.drawString(x, height-y, value)

    def line(x1, y1, x2, y2, color=soft, thickness=0.6):
        page.setLineWidth(thickness)
        page.setStrokeColor(HexColor(color))
        page.line(x1, height-y1, x2, height-y2)

    def interval(x1, x, x2, y, color):
        line(x1, y, x2, y, color, 1.35)
        for edge in (x1, x2):
            line(edge, y-2.6, edge, y+2.6, color, 1.1)
        page.setFillColor(HexColor(color))
        page.circle(x, height-y, 3, stroke=0, fill=1)

    text(left, 36, "THREE-PHOTON CORRELATIONS", 9.3, "Bold", teal)
    text(right, 36, "Cascaded master equation   /   Quantum trajectories", 9, color=muted, align="right")
    line(left, 46, right, 46, teal, 1)
    text(left, 80, "Fixed-bin bias-to-signal ratio at dt = 0.005", 24, "Title")
    text(left, 103, "β = 0.08      Input power = 0.8 Γtot      Dead time = 0.15      Trajectory duration = 75      Time unit = 1/Γtot", 10, color=muted)
    text(left, 132, "At four atoms, both 95% intervals include a bias-to-signal ratio of 1.", 13, "Bold", teal)
    text(left, 149, "Both widths use the same 10,000 trajectories. The theoretical signal averages all three photon times in one bin.")

    text(left, 181, "Paired dead-time estimates", 15, "Title")
    cols = [left+12, 90, 160, 263, 376, 491, right]
    for x, title in zip(cols, ("N", "Bin", "Trajectories", "|ΔS| × 10³", "BSR ± SE", "Run 95% CI", "Affected")):
        text(x, 204, title, 9, "Bold", muted, "right")
    line(left, 212, right, 212, muted)
    for i, r in enumerate(results):
        y = 229 + 21*i
        vals = [r["n"], r["width"], f'{int(r["trajectories"]):,}',
                f'{1000*abs(float(r["delta801"])):.5f}',
                f'{float(r["bsr"]):.4f} ± {float(r["se"]):.4f}',
                f'[{float(r["lo"]):.4f}, {float(r["hi"]):.4f}]', r["affected"]]
        for j, (x, v) in enumerate(zip(cols, vals)):
            text(x, y, v, 9.4, "Bold" if j == 4 else "Text", teal if j == 4 else ink, "right")
        if i % 2:
            line(left, y+7, right, y+7)
    text(left, 359, "“Affected” gives the number of trajectories that lost at least one triple. Each SE uses paired trajectory differences.", 8.9, color=muted)
    text(left, 373, "The intervals use ±1.96 SE with a lower limit of zero. Few losses at N = 6 make this normal approximation uncertain.", 8.9, color=muted)

    text(left, 409, "95% intervals by atom count", 15, "Title")
    for tx, color, label in [(337, orange, "Float32 CPU"), (443, teal, "Float64 QRT")]:
        interval(tx, tx+8, tx+16, 405, color)
        text(tx+22, 408, label, 9.2, "Bold", color)
    for p, n in enumerate((2, 4, 6)):
        pair = list(zip(results, cpu))[2*p:2*p+2]
        high = max(float(r["hi"]) for both in pair for r in both)
        end = next(u for u in (1, 1.5, 2, 3, 4, 5, 10, 12, 15) if u >= high)
        x0, x1 = left+36+p*178, left+157+p*178
        text((x0+x1)/2, 437, f"N = {n}", 10, "Bold", align="center")
        for tick in (0, .5, 1):
            x = x0 + (x1-x0)*tick
            line(x, 447, x, 517)
            text(x, 530, f"{end*tick:g}", 8.6, color=muted, align="center")
        for j, (r, other) in enumerate(pair):
            y = 460 + j*37
            text(x0-9, y+8, f"Bin {r['width']}", 8.3, color=muted, align="right")
            for color, series, offset in [(orange,other,0), (teal,r,10)]:
                xx = [x0+(x1-x0)*float(series[key])/end for key in ("lo","bsr","hi")]
                interval(*xx, y+offset, color)
    text(left, 551, "Each panel has its own scale. Both solvers use the same measured loss. Bars show Monte Carlo uncertainty.", 9, color=muted)

    text(left, 587, "Fixed-bin signal and boundary check", 15, "Title")
    text(left, 607, "For ordered delays 0 ≤ u ≤ v ≤ w, the weight is 6(w - v)/w³. The last delay v = w carries zero weight.")
    text(left, 623, "Restoring missing endpoints in the CPU solver left all six fixed-bin signals unchanged.")
    text(left, 649, "Relative difference between CPU and double-precision signals on the 401-point grid", 9.6, "Bold")
    for j, title in enumerate(["N = 2", "N = 4", "N = 6"]):
        text(240 + j*130, 671, title, 9, "Bold", muted, "right")
    line(left, 678, right, 678)
    for j in range(2):
        text(left, 693+18*j, f"Bin width {j+2}")
        for p, r in enumerate(cpu[j::2]):
            pct = 100 * (float(r["complete"])/float(signals[2*p+j]["delta401"]) - 1)
            text(240+p*130, 693+18*j, f'{pct:+.5f}%', align="right")
    line(left, 719, right, 719)
    worst = max(float(r["relative_change"]) for r in signals)*100
    text(left, 741, f"The 801-point signal used for BSR differs from the 401-point check by at most {worst:.5f}%.")
    text(left, 757, "Agreement within Monte Carlo uncertainty does not establish timestep convergence.")
    line(left, 780, right, 780, teal)
    text(left, 798, "Sources   bsr_dt005/signals.csv and cpu_check.csv", 8.5, color=muted)
    text(right, 798, "Julia 1.12.7    /    Seed 1234    /    15,000 steps", 8.5, color=muted, align="right")
    page.save()
    print(PDF)


if __name__ == "__main__":
    build()
