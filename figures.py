"""Draw the two vector figures for the note. Requires ReportLab only."""
import csv
from math import log10
from reportlab.lib.colors import HexColor
from pathlib import Path
import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

FONTS = Path(reportlab.__file__).parent / "fonts"
pdfmetrics.registerFont(TTFont("Vera", str(FONTS / "Vera.ttf")))
pdfmetrics.registerFont(TTFont("VeraBd", str(FONTS / "VeraBd.ttf")))

INK = "#15303C"
TEAL = "#00685B"
RUST = "#AF451C"
GREY = "#566C73"
LIGHT = "#D4DEE0"
BLUE = "#375FA9"


def label(c, x, y, text, size=9, color=INK, align="left", bold=False):
    c.setFont("VeraBd" if bold else "Vera", size)
    c.setFillColor(HexColor(color))
    action = {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}
    action[align](x, y, text)


def line(c, start, end, color=LIGHT, weight=1):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(weight)
    c.line(*start, *end)


def diagram():
    c = Canvas("cuts.pdf", pagesize=(484, 114), invariant=1)
    c.setTitle("A shortest missed path spans three bonds")
    c.setAuthor("Zeel Patel")
    xs = [78+31*i for i in range(9)]
    for row, (name, cut) in enumerate((("A", (0,)), ("B", (2,)), ("C", (0, 2)))):
        y = 94-26*row
        label(c, 20, y-3, name, 11, bold=True)
        for j, (x, xx) in enumerate(zip(xs, xs[1:])):
            if j % 4 not in cut:
                line(c, (x, y), (xx, y), INK, 1.6)
            else:
                line(c, (x+13, y-4), (x+17, y+4), RUST, 1.5)
        for x in xs:
            c.setFillColor(HexColor(INK))
            c.circle(x, y, 3.2, fill=1, stroke=0)
    for i, x in enumerate(xs):
        label(c, x, 105, str(i), 8, GREY, "center")
    label(c, 350, 91, "Cut 0, 4, ...", 9.5)
    label(c, 350, 65, "Cut 2, 6, ...", 9.5)
    label(c, 350, 39, "Cut both sets", 9.5)
    label(c, 20, 13, "Repair", 10, TEAL, bold=True)
    label(c, 350, 13, "One endpoint pair", 9.5, TEAL)
    line(c, (xs[0], 16), (xs[3], 16), TEAL, 2)
    for x in (xs[0], xs[3]):
        c.setFillColor(HexColor(TEAL))
        c.circle(x, 16, 3.7, fill=1, stroke=0)
    label(c, xs[3]+14, 13, "0 to 3, then 2 to 5, 4 to 7, ...", 9, TEAL)
    c.save()


def chart():
    with open("long.csv") as f:
        results = list(csv.DictReader(f))
    assert len(results) == 105
    c = Canvas("comparison.pdf", pagesize=(484, 164), invariant=1)
    c.setTitle("Worst imbalance error over 501 times at step 0.1")
    c.setAuthor("Zeel Patel")
    x = lambda u: 47+20.5*u
    y = lambda order: 26+18.8*(order+7)
    for power in range(-7, 0):
        line(c, (x(0), y(power)), (x(20), y(power)), LIGHT, .6)
        label(c, 36, y(power)-3, f"1e{power}", 9, GREY, "right")
    for u in (0, 5, 10, 15, 20):
        label(c, x(u), 10, str(u), 9, GREY, "center")
    label(c, 8, 10, "U/J", 9, INK, bold=True)
    for method, name, color, pos in (("Suzuki4", "E / O / D Suzuki 4", RUST, 46),
                                    ("dimer4", "Dimer Suzuki 4", BLUE, 209),
                                    ("corrected", "Corrected blocks", TEAL, 354)):
        line(c, (pos, 156), (pos+15, 156), color, 2)
        label(c, pos+21, 153, name, 9, color, bold=True)
        series = sorted((int(r["U"]), float(r["max_I"])) for r in results if r["method"] == method)
        points = [(x(u), y(log10(v))) for u, v in series]
        assert all(19 < b < 147 for _, b in points)
        for (a, b), (d, e) in zip(points, points[1:]):
            line(c, (a, b), (d, e), color, 1.5)
        for a, b in points:
            c.setFillColor(HexColor(color))
            c.circle(a, b, 2.3, stroke=0, fill=1)
    c.save()


if __name__ == "__main__":
    diagram()
    chart()
