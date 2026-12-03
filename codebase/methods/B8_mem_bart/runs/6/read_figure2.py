# Read the box plots of Figure 2 of arXiv 2003.09680 (Simulation Part 2, ACIC; a 1440 x 720 JPEG inside the PDF) into
# expected.json. python3 read_figure2.py <figure.jpg>   (pdfimages -f 9 -l 9 -j 2003.09680.pdf acic -> acic-000.jpg)
# Axis: tick marks found on the two y axes (bias 0.8 ... -0.4 by 0.2; root MSE 1.2 ... 0.2 by 0.2), a straight line
# through them. Box: top and bottom border (fill edge + 1 pixel), median (centre of the thick line), whisker ends (the
# short horizontal caps). Reading error about 2 pixels, 0.006 on both axes. Outlier circles are not read.
import json, sys
import numpy as np
from PIL import Image
im = np.array(Image.open(sys.argv[1]).convert("RGB")).astype(int)
s = im.sum(2); r, g, b = im[:, :, 0], im[:, :, 1], im[:, :, 2]
colored = (np.abs(r - g) + np.abs(g - b) + np.abs(r - b) > 60) | ((s < 600) & (s > 250)); dark = s < 200

def ticks(ax):
    ys = [y for y in range(im.shape[0]) if (s[y, ax - 10:ax - 1] < 250).sum() >= 7]
    out, cur = [], [ys[0]]
    for y in ys[1:]:
        if y - cur[-1] <= 1: cur.append(y)
        else: out.append(np.mean(cur)); cur = [y]
    return out + [np.mean(cur)]

panels = {"bias": (118, (120, 700), [0.8, 0.6, 0.4, 0.2, 0.0, -0.2, -0.4]), "rmse": (838, (840, 1440), [1.2, 1.0, 0.8, 0.6, 0.4, 0.2])}
names = ["BART_NB (nbbart)", "BART (bart)", "BART_log2r (bartlogp)", "BART_r2 (bartp2)", "BLM_r (blmp)"]
out = {"source": "Boatman, Vock & Koopmeiners, arXiv 2003.09680 (2020), Figure 2 (page 9): ACIC 2016 simulation, delta = 0; "
                 "each box summarises 77 scenario means of 50 replicates",
       "read_with": "read_figure2.py (pixel positions of the box parts on the 1440 x 720 image)", "reading_error": 0.006, "panels": {}}
for name, (ax, (x0, x1), tv) in panels.items():
    ty = ticks(ax); assert len(ty) == len(tv), (name, ty)
    slope, icpt = np.polyfit(ty, tv, 1); val = lambda y: round(float(icpt + slope * y), 4)
    cols = [x for x in range(x0, x1) if colored[100:600, x].sum() > 15]
    groups, cur = [], [cols[0]]
    for x in cols[1:]:
        if x - cur[-1] <= 2: cur.append(x)
        else: groups.append(cur); cur = [x]
    groups.append(cur); groups = [gr for gr in groups if len(gr) >= 20]; assert len(groups) == 5
    axis_y = max(y for y in range(im.shape[0]) if dark[y, x0:x1].sum() > 300)         # the x axis line
    res = {}
    for nm, gr in zip(names, groups):
        xl, xr = gr[0], gr[-1]; xc = (xl + xr) // 2
        fill = [y for y in range(80, 620) if colored[y, xc - 15:xc + 15].sum() > 20]; top, bot = min(fill), max(fill)
        med = [y for y in range(top, bot + 1) if dark[y, xl + 3:xr - 3].mean() > 0.9]
        caps = [y for y in list(range(80, top - 2)) + list(range(bot + 3, axis_y - 1)) if dark[y, xc - 12:xc + 12].mean() > 0.9]
        res[nm] = {"whisker_low": val(max(caps)), "q1": val(bot + 1), "median": val(np.mean(med)), "q3": val(top - 1), "whisker_high": val(min(caps))}
    out["panels"][name] = res
json.dump(out, open("expected.json", "w"), indent=1)
print(json.dumps(out["panels"], indent=1))
