# Read the bar heights of Zhao et al. 2025, figures 1-4 and A1, from the vector drawing in the PDF.
# The axis labels are drawn as glyph outlines (no text), so the tick-mark positions come from the PDF
# and the tick values are transcribed from the rendered figure (TICKS below, top to bottom per panel).
import pdfplumber, sys, json
from collections import defaultdict
PDF, OUT = sys.argv[1], sys.argv[2]
FIGS = {"fig1": 7, "fig2": 8, "fig3": 9, "fig4": 10, "figA1": 15}
TICKS = {
 "fig1": [("type1", [0.8, 0.6, 0.4, 0.2, 0.0]), ("bias", [0.00, -0.04, -0.08, -0.12]),
          ("mse", [0.015, 0.010, 0.005, 0.000]), ("epss", [400, 300, 200, 100, 0])],
 "fig2": [("power", [0.8, 0.6, 0.4, 0.2, 0.0]), ("bias", [0.12, 0.08, 0.04, 0.00]),
          ("mse", [0.015, 0.010, 0.005, 0.000]), ("epss", [400, 300, 200, 100, 0])],
 "fig3": [("type1", [0.5, 0.4, 0.3, 0.2, 0.1, 0.0]), ("bias", [0.0, -0.2, -0.4, -0.6]),
          ("mse", [0.6, 0.4, 0.2, 0.0]), ("epss", [400, 300, 200, 100, 0])],
 "fig4": [("power", [0.8, 0.6, 0.4, 0.2, 0.0]), ("bias", [0.9, 0.6, 0.3, 0.0]),
          ("mse", [0.75, 0.50, 0.25, 0.00]), ("epss", [300, 200, 100, 0])],
 "figA1": [("w_S1", [0.75, 0.50, 0.25, 0.00]), ("w_S2", [0.75, 0.50, 0.25, 0.00]),
           ("w_S3", [0.75, 0.50, 0.25, 0.00]), ("w_S4", [0.75, 0.50, 0.25, 0.00])],
}
# figures 1-4 draw the legend text as outlines, so the colours are named from the rendered legend
COLOURS = {(0.75, 0.68, 0.67, 0.902): "No-borrow", (0.576, 0.806, 0.0, 0.0): "SAM prior", (0.859, 0.0, 0.0): "PS Matching",
           (0.067, 0.299, 0.991, 0.0): "PS-SAM_M", (0.352, 0.283, 0.288, 0.0): "PS-CP_M", (0.884, 0.769, 0.0, 0.0): "IPTW",
           (0.698, 0.0, 1.0, 0.0): "PS-SAM_W", (0.237, 0.957, 0.916, 0.175): "PS-CP_W"}
ORDER = ["No-borrow", "SAM prior", "PS Matching", "PS-SAM_M", "PS-CP_M", "IPTW", "PS-SAM_W", "PS-CP_W"]
GROUPS = ["noU_phi0.25", "noU_phi1", "U_phi0.25", "U_phi1"]
pdf = pdfplumber.open(PDF)
out, report = {}, []
for fig, pg in FIGS.items():
    p = pdf.pages[pg]
    words = p.extract_words()
    rects = [r for r in p.rects if r["fill"] and isinstance(r["non_stroking_color"], tuple) and (r["x1"] - r["x0"]) > 5]
    cols = defaultdict(list)
    for r in rects: cols[tuple(round(v, 3) for v in r["non_stroking_color"])].append(r)
    nb = 16
    meth_cols = {c: v for c, v in cols.items() if len(v) >= nb + 1}
    legend = {}
    for c, v in list(meth_cols.items()):
        key = max(v, key=lambda r: r["top"])            # legend key = lowest rect of that colour
        yc = (key["top"] + key["bottom"]) / 2
        lab, last = [], None
        for w in sorted([w for w in words if abs((w["top"] + w["bottom"]) / 2 - yc) < 6 and w["x0"] > key["x1"]], key=lambda w: w["x0"]):
            if last is not None and w["x0"] - last > 6: break
            lab.append(w["text"]); last = w["x1"]
        legend[c] = " ".join(lab) or COLOURS[c]
        bars = [r for r in v if r is not key and r["bottom"] < key["top"] - 5]
        meth_cols[c] = bars
    bars = [(legend[c], r) for c, v in meth_cols.items() for r in v]
    hidden = set()
    if fig == "figA1":
        seen = {}
        for i, r in enumerate(p.rects):
            if any(r is rr for _, rr in bars):
                k = (round(r["x0"], 1), round(r["bottom"], 1))
                if k in seen: hidden.add(id(seen[k]))
                seen[k] = r
    xmin_bar = min(r["x0"] for _, r in bars)
    ticks = sorted([(c["top"] + c["bottom"]) / 2 for c in p.curves if len(c["pts"]) == 4 and c["x1"] < xmin_bar
                    and 1.0 < c["x1"] - c["x0"] < 2.0 and c["bottom"] - c["top"] < 1.0])
    if not ticks:   # figure A1: tick labels are real text; shift label centres so 0.00 sits on the bar baseline
        lab = sorted([w for w in words if w["x1"] < xmin_bar and w["text"] in ("0.00", "0.25", "0.50", "0.75")], key=lambda w: w["top"])
        bases = sorted(set(round(r["bottom"], 2) for _, r in bars))
        ticks = []
        for i in range(0, len(lab), 4):
            g = [(w["top"] + w["bottom"]) / 2 for w in lab[i:i + 4]]
            off = min(bases, key=lambda b: abs(b - g[-1])) - g[-1]
            ticks += [y + off for y in g]
    groups, cur = [], [ticks[0]]
    for t in ticks[1:]:
        gap = t - cur[-1]
        if len(cur) >= 2 and abs(gap - (cur[1] - cur[0])) > 1.0: groups.append(cur); cur = [t]
        elif len(cur) == 1 and gap > 40: groups.append(cur); cur = [t]
        else: cur.append(t)
    groups.append(cur)
    if fig == "figA1": groups = [ticks[i:i + 4] for i in range(0, len(ticks), 4)]
    spec = TICKS[fig]
    assert [len(g) for g in groups] == [len(s[1]) for s in spec], (fig, [len(g) for g in groups])
    panels = []
    for (name, vals), ys in zip(spec, groups):
        n = len(ys); my = sum(ys) / n; mv = sum(vals) / n
        b = sum((y - my) * (v - mv) for y, v in zip(ys, vals)) / sum((y - my) ** 2 for y in ys)
        a = mv - b * my
        resid = max(abs(a + b * y - v) for y, v in zip(ys, vals))
        panels.append(dict(name=name, a=a, b=b, lo=min(ys) - 12, hi=max(ys) + 12, resid=resid, step=abs(vals[0] - vals[1])))
    res = []
    for m, r in bars:
        cand = [P for P in panels if P["lo"] - 30 <= r["top"] and r["bottom"] <= P["hi"] + 30]
        P = min(cand or panels, key=lambda P: abs((P["lo"] + P["hi"]) / 2 - (r["top"] + r["bottom"]) / 2))
        vt, vb = P["a"] + P["b"] * r["top"], P["a"] + P["b"] * r["bottom"]
        val, base = (vt, vb) if abs(vb) < abs(vt) else (vb, vt)
        res.append(dict(panel=P["name"], method=m, x=(r["x0"] + r["x1"]) / 2, value=val, base_off=base, hidden=id(r) in hidden))
    for P in panels:
        pb = sorted([b for b in res if b["panel"] == P["name"] and not b["hidden"]], key=lambda b: b["x"])
        assert len(pb) == 4 * (len(meth_cols)), (fig, P["name"], len(pb))
        k = len(pb) // 4
        for j, b in enumerate(pb): b["group"] = GROUPS[j // k]
        if fig != "figA1":   # the bar order inside every group must be the legend order
            assert all(pb[j]["method"] == ORDER[j % k] for j in range(len(pb))), (fig, P["name"])
    for b in res:
        if b["hidden"]:
            b["group"] = [q for q in res if not q["hidden"] and q["panel"] == b["panel"] and abs(q["x"] - b["x"]) < 0.5][0]["group"]
    out[fig] = [dict(panel=b["panel"], group=b["group"], method=b["method"], value=round(b["value"], 5), drawn_over=b["hidden"]) for b in res]
    report.append((fig, [(P["name"], round(P["resid"], 6)) for P in panels], round(max(abs(b["base_off"]) / [P for P in panels if P["name"] == b["panel"]][0]["step"] for b in res), 4), sorted(legend.values())))
json.dump(out, open(OUT, "w"), indent=1)
for r in report: print(r)
