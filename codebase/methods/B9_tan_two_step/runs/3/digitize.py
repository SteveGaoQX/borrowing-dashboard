# B9 runs/3: read the two-step curves off Figures 2a, 2b and 3 of Tan et al. (2022) and write expected.json.
#   python3 digitize.py      (needs numpy and pillow; the three images are not kept in the repository, get them first:)
#   mkdir -p fig && for f in 4e920a0fa3b8/gr2a 03d5e7854444/gr2b 29b1535e614d/gr3; do
#     curl -s -o fig/$(basename $f).jpg https://cdn.ncbi.nlm.nih.gov/pmc/blobs/b7d1/9519429/$f.jpg; done
# Each curve is found by its colour inside its panel; its row at each HR_RWD = 0.5, 0.6, ..., 2.0 is the median over the
# columns within 2 px, or the straight line between the nearest columns if the dash leaves a gap (a gap at the end of a
# curve leaves the point out). Axes are calibrated on the grid lines. Reading error: 3 px on each panel's scale.
import csv, json
import numpy as np
from PIL import Image

GRID = [round(0.5 + 0.1 * i, 1) for i in range(16)]
def lin(r0, v0, px_per_unit): return lambda r: v0 + (r0 - r) / px_per_unit
# figure, panel, curve, colour, panel box (x0, x1, y0, y1), x of HR_RWD 0.5, px per unit of HR_RWD, value(row), px per unit of value
SPECS = []
for name, rgb in (("two_step_c8.25", (85, 160, 55)), ("no_borrowing", (105, 45, 140))):
    SPECS.append(("gr2b", "type_I_HRexp_1", name, rgb, (100, 468, 92, 322), 111.5, 228.67, lin(279, 0.025, 41.6 / 0.025), 41.6 / 0.025))
for x0, hr in zip((74.5, 250.5, 427.5, 604.5), ("0.7", "0.78", "0.85", "1")):
    SPECS.append(("gr2a", f"events_borrowed_HRexp_{hr}", "two_step_c8.25", (85, 160, 55), (x0 - 12, x0 + 163, 75, 229), x0, 100.67, lin(223.5, 0, 29 / 50), 29 / 50))
for name, rgb in (("two_step_c6", (240, 110, 105)), ("two_step_c8", (115, 165, 0)), ("two_step_c12", (0, 185, 185)), ("no_borrowing", (190, 115, 250))):
    SPECS.append(("gr3", "power_HRexp_0.78", name, rgb, (62, 286, 44, 258), 74, 133.67, lin(66.5, 0.9, 53.7 / 0.1), 53.7 / 0.1))
    if name != "no_borrowing":                   # Figure 2b already has the no-borrowing type I error
        SPECS.append(("gr3", "type_I_HRexp_1", name, rgb, (350, 574, 44, 258), 362, 133.67, lin(224, 0.025, 37.7 / 0.025), 37.7 / 0.025))

def read_curve(im, rgb, box, x05, ppu, yf):
    a, b, c, d = (int(v) for v in box)
    m = np.sqrt(((im - np.array(rgb)) ** 2).sum(2)) < 50
    keep = np.zeros_like(m); keep[c:d, a:b] = True; m &= keep
    cv = {x: np.where(m[:, x])[0].mean() for x in range(a, min(b, m.shape[1])) if m[:, x].any()}
    out = []
    for v in GRID:
        xp = x05 + (v - 0.5) * ppu; r = None
        near = [cv[x] for x in range(int(round(xp)) - 2, int(round(xp)) + 3) if x in cv]
        if near: r = float(np.median(near))
        else:                                    # in a gap of the dashes: straight line between the nearest columns
            L = [x for x in cv if x < xp]; R = [x for x in cv if x > xp]
            if L and R: xl, xr = max(L), min(R); r = cv[xl] + (cv[xr] - cv[xl]) * (xp - xl) / (xr - xl)
        out.append(None if r is None else round(yf(r), 4))
    return out

if __name__ == "__main__":
    pts = []
    for fig, panel, name, rgb, box, x05, ppu, yf, vpp in SPECS:
        im = np.array(Image.open(f"fig/{fig}.jpg").convert("RGB")).astype(float)
        for v, val in zip(GRID, read_curve(im, rgb, box, x05, ppu, yf)):
            if val is not None:
                pts.append({"figure": fig, "panel": panel, "curve": name, "HR_RWD": v, "value": val, "reading_error": round(3 / vpp, 5)})
    exp = {
        "source": "Tan WK, Segal BD, Curtis MD, et al. (2022) Contemp Clin Trials Commun 30:101000, doi:10.1016/j.conctc.2022.101000 (PMC9519429); Section 3, Web Appendix C, Figures 2a, 2b and 3; 1,000 replicates per cell",
        "pass_rule": "pass = every check agrees. A rejection rate agrees when |ours - paper| <= 3 sqrt(p (1 - p) / 1000 + q (1 - q) / R + e^2), p the paper's value, q ours, R our replicates, e the reading error (0 for numbers in the text); events borrowed the same with sd^2 / 1000 + sd^2 / R, sd our per-replicate SD",
        "text": {"two_step_power_HRexp_0.78_HRRWD_1": 0.885, "no_borrowing_power_HRexp_0.78_HRRWD_1": 0.741,
                 "two_step_max_type_I_HRexp_1": 0.097},
        "figures": pts}
    json.dump(exp, open("expected.json", "w"), indent=1); open("expected.json", "a").write("\n")
    print(len(pts), "points read")
