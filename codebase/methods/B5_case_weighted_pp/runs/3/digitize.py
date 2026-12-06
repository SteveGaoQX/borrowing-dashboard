# B5 runs/3: read Kwiatkowski et al. (2024) Figures 1-3 and the text, write expected.json.
#   python3 digitize.py      (numpy, pillow; the images are not kept in the repository, get them first:)
#   mkdir -p fig && for f in 077f7b9b2f6e/ujae019fig1 5ee438c4d63d/ujae019fig2 3a00b6b30725/ujae019fig3; do
#     curl -sL -o fig/$(basename $f).jpg https://cdn.ncbi.nlm.nih.gov/pmc/blobs/7ea5/10968526/$f.jpg; done
# Figures 2 and 3: the transformed (solid blue) and discounted (dashed blue) curves at the seven beta3 of the authors'
# grid (0, +-log 1.5, +-log 2, +-log 3), and no borrowing (black) and pooling (solid red) at beta3 = 0. Axes from the
# panel frames (R's 4 % padding; ylim from the grid lines). Each point is first read by eye (GUESS) and then snapped to
# the nearest pixel row of that colour within 2 columns and 3 rows; reading error 2 px. Where the curve is hidden under
# another one the eye reading is kept, reading error 4 px. "above" / "below": the curve leaves the panel there.
# Figure 1: the 10/25/50/75/90 % marks of the boxes at beta3 = -1.10, 0, 1.10 (whisker caps, box edges, median),
# found as dark rows in a column 3 px right of the box centre; reading error 2 px.
import json
import numpy as np
from PIL import Image

BETA = [-np.log(3), -np.log(2), -np.log(1.5), 0.0, np.log(1.5), np.log(2), np.log(3)]
PANELS = {'fig2': {'type_I': (91, 341, 0, 0.05), 'power': (366, 616, 0.45, 1.0)},
          'fig3': {'type_I': (91, 341, 0, 0.25), 'power': (366, 616, 0.45, 1.0)}}
COLS = {'low': (51, 366), 'high': (391, 706)}
def x2px(b, x0, x1): s = (x1 - x0) / 1.08; return x0 + 0.04 * s + (b + np.log(3)) / (2 * np.log(3)) * s
def px2v(r, y0, y1, lo, hi): s = (y1 - y0) / 1.08; return lo + (y1 - 0.04 * s - r) / s * (hi - lo)
def v2px(v, y0, y1, lo, hi): s = (y1 - y0) / 1.08; return y1 - 0.04 * s - (v - lo) / (hi - lo) * s
def mask(im, colour):
    R, G, B = im[..., 0], im[..., 1], im[..., 2]
    return {'red': (R > 130) & (G < 120) & (B < 120) & (R - G > 70), 'blue': (B > 100) & (R < 100) & (G < 100) & (B - R > 50),
            'black': (im.max(2) < 90) & (im.max(2) - im.min(2) < 30)}[colour]
def clusters(col):
    ys = np.where(col)[0]; out = []
    for y in ys:
        if out and y <= out[-1][1] + 1: out[-1][1] = y
        else: out.append([y, y])
    return [(a + b) / 2 for a, b in out]

# eye readings at beta3 = -log 3 ... log 3 (Figure panel: curve -> 7 values); b0 = value at beta3 = 0 only
GUESS = {
 ('fig2', 'type_I', 'low'):  {'trans': [0.0167, 0.0214, 0.0240, 0.0288, 0.0273, 0.0234, 0.0226], 'disc': [0.0232, 0.0286, 0.0282, 0.0312, 0.0306, 0.0279, 0.0293],
                              'nb': {3: 0.0277}, 'pool': {3: 0.0258}},
 ('fig2', 'type_I', 'high'): {'trans': [0.0191, 0.0196, 0.0214, 0.0240, 0.0236, 0.0228, 0.0204], 'disc': [0.0290, 0.0255, 0.0271, 0.0276, 0.0276, 0.0279, 0.0284],
                              'nb': {3: 0.0278}, 'pool': {3: 0.0262}},
 ('fig2', 'power', 'low'):   {'trans': [0.7547, 0.7808, 0.7975, 0.8260, 0.8046, 0.7880, 0.7642], 'disc': [0.7179, 0.7381, 0.765, 0.7939, 0.7690, 0.7381, 0.7167],
                              'nb': {3: 0.7191}, 'pool': {3: 0.8592}},
 ('fig2', 'power', 'high'):  {'trans': [0.7309, 0.7666, 0.7737, 0.7820, 0.7761, 0.7761, 0.7559], 'disc': [0.7167, 0.7464, 0.756, 0.762, 0.755, 0.755, 0.735],
                              'nb': {3: 0.7202}, 'pool': {3: 0.8212}},
 ('fig3', 'type_I', 'low'):  {'trans': [0.0, 0.0024, 0.0030, 0.0289, 0.1374, 0.259, 'above'], 'disc': [0.0300, 0.0256, 0.0251, 0.0289, 0.1015, 0.1520, 0.0451],
                              'nb': {3: 0.0278}, 'pool': {3: 0.029}},
 ('fig3', 'type_I', 'high'): {'trans': [0.0003, 0.0003, 0.0040, 0.0229, 0.0953, 0.1833, 'above'], 'disc': [0.0143, 0.0251, 0.0229, 0.0229, 0.069, 0.1034, 0.0575],
                              'nb': {3: 0.0270}, 'pool': {3: 0.025}},
 ('fig3', 'power', 'low'):   {'trans': [None, 'below', 0.5230, 0.8272, 0.9519, 0.9828, 0.9923], 'disc': [None, 0.7167, 0.6858, 0.7963, 0.8854, 0.8462, 0.7274],
                              'nb': {3: 0.7202}, 'pool': {3: 0.8711}},
 ('fig3', 'power', 'high'):  {'trans': ['below', 'below', 0.5420, 0.7785, 0.9210, 0.9638, 0.9852], 'disc': [0.6929, 0.6644, 0.6727, 0.7785, 0.8474, 0.8260, 0.7262],
                              'nb': {3: 0.7214}, 'pool': {3: 0.8141}},
}
COLOUR = {'trans': 'blue', 'disc': 'blue', 'nb': 'black', 'pool': 'red'}

def read_fig23():
    pts = []
    for (fig, metric, side), curves in GUESS.items():
        im = np.array(Image.open(f'fig/ujae019{fig}.jpg').convert('RGB')).astype(int)
        y0, y1, lo, hi = PANELS[fig][metric]; x0, x1 = COLS[side]; px = (hi - lo) / ((y1 - y0) / 1.08)
        for curve, g in curves.items():
            m = mask(im, COLOUR[curve]); m[:y0 + 2] = 0; m[y1 - 1:] = 0
            for i, v in (g.items() if isinstance(g, dict) else enumerate(g)):
                if v is None: continue                 # Figure 3, low censoring, power: the curves start at beta3 = -0.92
                p = {'figure': fig[-1], 'metric': metric, 'censoring': side, 'curve': curve, 'beta3': round(BETA[i], 4)}
                if isinstance(v, str):
                    pts.append({**p, 'value': v, 'bound': round(hi if v == 'above' else lo, 4)}); continue
                xp = int(round(x2px(BETA[i], x0, x1))); r0 = v2px(v, y0, y1, lo, hi)
                near = [c for dx in range(-2, 3) for c in clusters(m[:, xp + dx]) if abs(c - r0) <= 3]
                if near: pts.append({**p, 'value': round(px2v(float(np.median(near)), y0, y1, lo, hi), 4), 'reading_error': round(2 * px, 4), 'read': 'pixels'})
                else: pts.append({**p, 'value': v, 'reading_error': round(4 * px, 4), 'read': 'eye, curve hidden'})
    return pts

def read_fig1():
    im = np.array(Image.open('fig/ujae019fig1.jpg').convert('L')).astype(int); pts = []
    for y0, y1, row in ((25, 298, 'untransformed'), (620, 893, 'discounted')):
        s = (y1 - y0) / 1.08
        for x0, x1, pan in ((48, 359, 'partial'), (383, 693, 'shift')):
            for i, b in ((1, BETA[0]), (7, 0.0), (13, BETA[6])):
                xc = x0 + 0.04 * (x1 - x0) / 1.08 + (i - 0.5) * (x1 - x0) / 1.08 / 13
                col = im[:, int(round(xc + 3))]
                rows = clusters(np.array([y0 + 2 <= y < y1 - 1 and col[y] < 175 for y in range(len(col))]))
                v = sorted([(y1 - 0.04 * s - r) / s for r in rows], reverse=True)
                v = [max(x, 0.0) for x in v] + [0.0] * (5 - len(v))     # marks at 0 coincide with the box bottom
                assert len(v) == 5, (row, pan, i, v)
                for q, x in zip((90, 75, 50, 25, 10), v):
                    pts.append({'figure': '1', 'weights': row, 'scenario': pan, 'beta3': round(b, 4), 'quantile': q,
                                'value': round(x, 3), 'reading_error': round(2 / s, 4)})
    return pts

if __name__ == '__main__':
    f23 = read_fig23(); f1 = read_fig1()
    exp = {
     'source': 'Kwiatkowski E, Zhu J, Li X, Pang H, Lieberman G, Psioda MA (2024) Biometrics 80(2):ujae019 (PMC10968526): Section 3, Figures 1-3; 10,000 data sets per beta3',
     'pass_rule': 'pass = every check agrees. A rate agrees when |ours - paper| <= 3 sqrt(p (1 - p) / 10000 + q (1 - q) / R + e^2), p the paper, q ours, R our data sets, e the reading error (0.005 for the two-digit numbers in the text); "above"/"below" when ours is beyond the panel edge minus that limit. A weight quantile agrees when |ours - paper| <= 3 sqrt(sd^2 / R + sd^2 / 10000 + e^2), sd the SD over our data sets',
     'text': [{'what': 'maximum power, homogeneous case (beta3 = 0), 100 external controls', 'cell': 4, 'value': 0.86},
              {'what': 'same, 200 external controls', 'cell': 172, 'value': 0.92},
              {'what': 'same, 50 external controls', 'cell': 214, 'value': 0.82},
              {'what': 'same, treatment effect delayed 50 days', 'cell': 88, 'value': 0.82},
              {'what': 'same, treatment effect delayed 100 days', 'cell': 130, 'value': 0.77}],
     'figures_2_3': f23, 'figure_1': f1}
    json.dump(exp, open('expected.json', 'w'), indent=1); open('expected.json', 'a').write('\n')
    print(len(f23), 'points from Figures 2-3,', sum(p.get('read', '') == 'pixels' for p in f23), 'snapped;', len(f1), 'from Figure 1')
