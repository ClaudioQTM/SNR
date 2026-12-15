"""Compare the two completed fixed-bin reports. Use archived values only to show the definition change."""
import csv
import math
from pathlib import Path
from statistics import mean, stdev

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parent
OLD, NEW = ROOT / "bsr_dt005", ROOT / "bsr_steps24975"
PDF = ROOT / "output" / "pdf" / "bsr_steps24975_analysis.pdf"
SUMMARY = NEW / "timestep_comparison.csv"


def read(folder, name):
    with (folder / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def indexed(folder, name):
    rows = read(folder, name)
    data = {(int(r["n"]), int(r["width"])): r for r in rows}
    assert len(rows) == len(data) == 6
    return data


def estimate(values):
    return mean(values), stdev(values) / math.sqrt(len(values))


def paired(a, b):
    return estimate([x-y for x, y in zip(a, b, strict=True)])


def verify(folder, r, s, records, w):
    total = len(records)
    assert total == int(r["trajectories"])
    assert all(int(row["trajectory"]) == i for i, row in enumerate(records, 1))
    ideal = [int(row[f"w{w}_ideal"]) for row in records]
    dead = [int(row[f"w{w}_dead"]) for row in records]
    losses = [i-d for i, d in zip(ideal, dead)]
    assert min(dead) >= 0 and min(losses) >= 0
    scale = 27 / ((75 // w) * w**3)
    bias, bias_se = estimate([x*scale for x in losses])
    assert r["definition"] == s["definition"] == "fixed_bin"
    delta = float(s["delta801"])
    assert math.isclose(delta, float(s["ideal801"])-float(s["gaussian801"]), rel_tol=1e-10)
    scores = [x*scale/abs(delta) for x in losses]
    bsr, se = estimate(scores)
    checks = dict(bins=75//w, effective_time=(75//w)*w, affected=sum(x > 0 for x in losses),
                  lost_triples=sum(losses), sum_squared_loss=sum(x*x for x in losses),
                  bias=bias, bias_se=bias_se, delta401=float(s["delta401"]), delta801=delta, bsr=bsr, se=se,
                  lo=max(0, bsr-1.96*se), hi=bsr+1.96*se)
    for key, value in checks.items():
        assert math.isclose(value, float(r[key]), rel_tol=1e-11, abs_tol=1e-14), (folder, key)
    return scores, dict(definition=s["definition"], **checks, ideal_weight=sum(ideal), dead_weight=sum(dead))


def analyze():
    original = (OLD / "settings.txt").read_text()
    current = (NEW / "settings.txt").read_text()
    assert current.count("75.0, 24975,") == 6
    assert current.replace("75.0, 24975,", "75.0, 15000,") == original
    assert (OLD / "signals.csv").read_bytes() == (NEW / "signals.csv").read_bytes()
    results = {f: indexed(f, "comparison.csv") for f in (OLD, NEW)}
    signals = indexed(NEW, "signals.csv")
    archived = indexed(ROOT / "legacy_forward" / NEW.name, "comparison.csv")
    rows = []
    for n, total in ((2, 2500), (4, 2500), (6, 5000)):
        data = {f: read(f, f"trajectories_N{n}.csv") for f in (OLD, NEW)}
        assert all(len(d) == total for d in data.values())
        flux_mc, flux_se = estimate([int(x["emissions"])/75 for x in data[NEW]])
        for w in (2, 3):
            key = n, w
            s, r = signals[key], results[NEW][key]
            a, old = verify(OLD, results[OLD][key], s, data[OLD], w)
            b, new = verify(NEW, r, s, data[NEW], w)
            # Each trajectory index reuses its two seeds at both timesteps.
            change, change_se = paired(b, a)
            if w == 2:
                narrow = b
            else:
                width_diff, width_se = paired(b, narrow)
            assert archived[key]["bias"] == r["bias"]
            forward = float(archived[key]["bsr"])
            ideal, ideal_se = estimate([int(d[f"w{w}_ideal"])*27/((75//w)*w**3) for d in data[NEW]])
            rows.append(dict(n=n, width=w, trajectories=total, **new,
                previous_bsr=old["bsr"], previous_se=old["se"], previous_lost=old["lost_triples"],
                previous_affected=old["affected"], shared_affected=sum(x*y > 0 for x,y in zip(a,b)),
                bsr_change=change, paired_se=change_se, change_in_se=change/change_se,
                width3_minus_2=width_diff if w == 3 else "", width_paired_se=width_se if w == 3 else "",
                archived_forward_bsr=forward, fixed_pct=100*(new["bsr"]/forward-1),
                fixed_grid_relative_change=float(s["relative_change"]),
                flux_theory=float(s["flux"]), flux_mc=flux_mc, flux_se=flux_se,
                ideal_mc=ideal, ideal_se=ideal_se, ideal_fixed_theory=float(s["ideal801"]),
                gaussian_fixed_theory=float(s["gaussian801"])))
    with SUMMARY.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return rows


def report(rows):
    fonts = Path("C:/Windows/Fonts")
    for name, file in (("Body", "segoeui"), ("Strong", "segoeuib"), ("Heading", "georgia")):
        pdfmetrics.registerFont(TTFont(name, str(fonts / (file+".ttf"))))
    PDF.parent.mkdir(parents=True, exist_ok=True)
    c = Canvas(str(PDF), pagesize=A4)
    c.setTitle("Dead-time bias in three-photon counts | 24,975 steps")
    c.setAuthor("1D ensemble simulation")
    W, H = A4
    L, R = 37, W-37
    ink, dim, teal, gold, rule = "#132D42", "#496073", "#006E66", "#AD5122", "#CDDADD"

    def text(x, y, value, size=10, face="Body", color=ink, align="left"):
        length = pdfmetrics.stringWidth(value, face, size)
        x -= {"right": 1, "center": .5, "left": 0}[align]*length
        assert L-1 <= x and x+length <= R+1, (value, x, length)
        c.setFont(face, size)
        c.setFillColor(HexColor(color))
        c.drawString(x, H-y, value)

    def line(x, y, x1, y1, color=rule, stroke=.6):
        c.setLineWidth(stroke)
        c.setStrokeColor(HexColor(color))
        c.line(x, H-y, x1, H-y1)

    def header(i, topic, title, subtitle):
        text(L, 36, "THREE-PHOTON CORRELATIONS     /     "+topic, 9, "Strong", teal)
        text(R, 36, f"14 DEC 2026      ·      {i} / 2", 9, "Strong", dim, "right")
        line(L, 46, R, 46, teal, 1)
        text(L, 82, title, 24, "Heading")
        text(L, 104, subtitle, 10, color=dim)

    def footer(first, second):
        line(L, 783, R, 783, teal)
        text(L, 799, first, 8.6, color=dim)
        text(L, 812, second, 8.6, color=dim)
        c.showPage()

    def table(y, cols, labels, entries, bold):
        for x, label in zip(cols, labels):
            text(x, y, label, 9, "Strong", dim, "right")
        line(L, y+8, R, y+8, dim)
        for i, row in enumerate(entries):
            baseline = y + 24 + 20*i
            for j, (x, cell) in enumerate(zip(cols, row)):
                text(x, baseline, str(cell), 9.7, "Strong" if j == bold else "Body",
                     teal if j == bold else ink, "right")
            if i % 2:
                line(L, baseline+7, R, baseline+7)

    def pm(r, m, se):
        return f"{r[m]:.3f} ± {r[se]:.3f}"

    def ci(r, prefix=""):
        return f"[{r[prefix+'lo']:.3f}, {r[prefix+'hi']:.3f}]"

    def interval(x1, x, x2, y, color, solid):
        line(x1, y, x2, y, color, 1.1)
        for edge in (x1, x2):
            line(edge, y-2, edge, y+2, color, 1)
        c.setFillColor(HexColor(color if solid else "#FFFFFF"))
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(1.3)
        c.circle(x, H-y, 2.6, stroke=1, fill=1)

    header(1, "SIMULATION RESULTS", "Dead-time bias falls with atom count",
           "β = 0.08     Input power = 0.8 Γtot     Dead time = 0.15     Duration = 75     Time unit = 1/Γtot     Step = 1/333")
    text(L, 134, "At six atoms the estimated bias is 10% of the signal for width 2 and 39% for width 3.", 11.5, "Strong", teal)
    text(L, 153, "The bias-to-signal ratio (BSR) compares the loss in measured G⁽³⁾ with the predicted non-Gaussian signal.")
    text(L, 168, "A ratio of 1 means equal magnitudes. At two atoms the bias exceeds the signal for both widths.")

    text(L, 201, "Fixed-bin BSR at two timesteps", 15.3, "Heading")
    table(224, [L+12, 92, 184, 281, 379, 480, R],
          ["N", "Width", "Trajectories", "15,000 steps", "24,975 steps", "New 95% CI", "Lost triples"],
          [(r["n"],r["width"],f'{r["trajectories"]:,}',pm(r,"previous_bsr","previous_se"),
            pm(r,"bsr","se"),ci(r),f'{r["previous_lost"]} to {r["lost_triples"]}') for r in rows], 4)
    text(L, 375, "Entries show BSR ± one standard error. Lost triples compare the two runs in order. Both widths use the same trajectories.", 9.2, color=dim)
    text(L, 389, "The timesteps are 1/200 and 1/333. Both runs use the same continuous theoretical signal for each atom count and width.", 9.2, color=dim)

    text(L, 425, "How much did the estimates move?", 15.3, "Heading")
    for x, col, label, solid in [(342,dim,"15,000 steps",False),(453,teal,"24,975 steps",True)]:
        interval(x, x+9, x+18, 421, col, solid)
        text(x+24, 424, label, 9.3, "Strong", col)
    for p, (n, high) in enumerate(((2,8), (4,2), (6,1))):
        x0, x1 = 71+p*178, 194+p*178
        text((x0+x1)/2, 454, f"N = {n}", 10.2, "Strong", align="center")
        for val in sorted({0, high/2, high, 1}):
            x = x0 + (x1-x0)*val/high
            if val == 1:
                c.setDash(2, 2)
            line(x, 464, x, 546, gold if val == 1 else rule, .9)
            c.setDash()
            text(x, 559, f"{val:g}", 8.7, color=gold if val==1 else dim, align="center")
        for j, r in enumerate(rows[2*p:2*p+2]):
            y = 478+j*41
            text(x0-7, y+9, f"w = {j+2}", 8.8, color=dim, align="right")
            for off, v, e, color in [(0, r["previous_bsr"], r["previous_se"], dim), (13, r["bsr"], r["se"], teal)]:
                coords = [x0+(x1-x0)*u/high for u in (max(0,v-1.96*e),v,v+1.96*e)]
                interval(*coords, y+off, color, off>0)
    text(L, 582, "Each panel uses its own BSR scale. The dashed line marks 1. Bars show approximate 95% intervals (±1.96 SE,", 9.2, color=dim)
    text(L, 596, "clipped at zero). Sparse losses at six atoms make the normal approximation less reliable.", 9.2, color=dim)
    text(L, 632, "No clear timestep effect at this sample size", 15.3, "Heading")
    text(L, 653, "The largest shift is 1.03 paired standard errors. The two runs reuse seeds by trajectory index, so we calculated")
    text(L, 668, "the error of each change from per-index differences. The same random draws occur at different physical times.")
    text(L, 683, "These data cannot establish timestep convergence.")
    text(L, 710, "At N = 6 and width 3, the apparent 67% rise comes from six extra lost triples. Only 11 of 5,000 trajectories")
    text(L, 725, "contributed in the new run. At width 2, two trajectories lost one triple each. The earlier run had the same total")
    text(L, 740, "at width 2, but the losses occurred on different trajectories.")
    footer("Data from SNR/auto/bsr_dt005 and SNR/auto/bsr_steps24975. The six estimates and SEs were recalculated from each run.",
           "The manuscript uses a different average for the theoretical signal. Its N = 7 row was outside this run.")

    header(2, "INTERPRETATION", "How the bin average changes the result",
           "The count estimator places three photons in one fixed bin. The manuscript fixes the first photon at time zero.")
    text(L, 134, "Matching the theoretical averaging to the bins lowers BSR by 14% to 24%.", 12.3, "Strong", teal)
    text(L, 154, "Both calculations below use the same measured bias. The forward average weights two delays uniformly.")
    text(L, 169, "For a triple spanning time v to fit in a bin of width w, the first photon must arrive by w - v. This gives shorter")
    text(L, 184, "spans more weight and increases the predicted signal for all six cases.")
    text(L, 217, "Effect of the correction at 24,975 steps", 15.3, "Heading")
    table(239, [L+12, 92, 159, 241, 309, 413, 512, R],
          ["N", "Width", "Bias × 10³", "Old BSR", "|ΔS| × 10³", "Fixed BSR ± SE", "Fixed 95% CI", "Shift"],
          [(r["n"], r["width"], f'{1000*r["bias"]:.4f}', f'{r["archived_forward_bsr"]:.3f}', f'{1000*abs(r["delta801"]):.4f}',
            pm(r,"bsr","se"), ci(r), f'{r["fixed_pct"]:.1f}%') for r in rows], 5)
    text(L, 391, "Here |ΔS| is the continuous fixed-bin signal. The intervals describe Monte Carlo uncertainty in the bias alone.", 9.2, color=dim)
    text(L, 405, "Old BSR comes from the archived forward-delay run. All current estimates use the fixed-bin signal.", 9.2, color=dim)
    text(L, 437, "Four atoms give the borderline case", 15.3, "Heading")
    text(L, 458, "At width 3 the estimated BSR falls from 1.669 to 1.288. Its interval changes from [1.197, 2.140] to")
    text(L, 473, "[0.924, 1.652], so the fixed-bin estimate cannot clearly separate the bias from the signal in magnitude.")
    text(L, 488, "At width 2 both intervals include 1. The conclusions at two and six atoms are less sensitive to weighting.")
    text(L, 518, "Why the ratio drops with atom count", 15.3, "Heading")
    text(L, 539, "From two to six atoms the estimated bias falls by factors of 258 and 85 for widths 2 and 3. The fixed-bin signal")
    text(L, 554, "falls by a factor of about 5.5 for both. The output flux also falls from 0.510 to 0.172, reducing the number of")
    text(L, 569, "triples available for inference. A smaller BSR alone cannot establish experimental detectability.")
    text(L, 599, "Why the last delay no longer affects the signal", 15.3, "Heading")
    text(L, 620, "A triple spanning the entire bin has zero placement range. The original CPU solver omitted some values")
    text(L, 635, "at that boundary. Restoring those entries leaves all six fixed-bin signals unchanged. The older uniform")
    text(L, 650, "average gave these entries nonzero weight, so its endpoint sensitivity does not carry over.")
    line(L, 674, R, 674)
    text(L, 695, "Calculation notes", 10.6, "Strong", teal)
    text(L, 713, "The solver integrates G⁽³⁾ minus its Gaussian reference at ordered times (0, u, v) over 0 ≤ u ≤ v ≤ w", 9.4)
    text(L, 727, "with weight 6(w - v)/w³. Changing the grid from 401 to 801 points changed the result by less than 0.00014%.", 9.4)
    text(L, 745, "The first allowed gap on the same detector is 31/200 on the old grid and 50/333 on the new grid. Both use", 9.4)
    text(L, 759, "a nominal dead time of 0.15. Only the bias in G⁽³⁾ was measured, with a theoretical Gaussian reference.", 9.4)
    footer("The fixed-bin derivation is in Memory.md. SM.tex, lines 2405-2427, documents the earlier forward-delay average.",
           "Diagnostics use fixed_bin_check.jl, bsr_dt005/cpu_check.csv and bsr_steps24975/timestep_comparison.csv.")
    c.save()


if __name__ == "__main__":
    report(analyze())
    print(SUMMARY, PDF, sep="\n")
