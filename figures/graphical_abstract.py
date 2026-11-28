"""Graphical abstract, EIT_IdxUQ (Measurement, Elsevier).

Author: Hoang Nhut Huynh

Drawn at the final print size (13 cm wide), so every font size below is the
printed size. Exports vector PDF/SVG (editable text) and a 600-dpi PNG to
figures/out/. Numbers are taken from the manuscript (Results, Tables II-VI).

Run:  python graphical_abstract.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Circle, FancyBboxPatch, Polygon, Rectangle, FancyArrowPatch
import numpy as np

# ---- house style (same colors as figstyle.m) --------------------------------
C_NOISE = (0.50, 0.50, 0.50)
C_MOD = (0.90, 0.60, 0.00)
C_SHIFT = (0.00, 0.45, 0.70)
C_RES = (0.84, 0.37, 0.00)
C_MISS = (0.80, 0.15, 0.15)
C_OK = (0.00, 0.55, 0.30)
C_PIG = (0.98, 0.78, 0.80)
C_PIG_EDGE = (0.80, 0.45, 0.52)
C_BELT = (0.20, 0.22, 0.26)
FS, FSL, FST = 7.5, 8.0, 8.5  # body, labels, panel titles (pt, printed)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans",
    "mathtext.it": "Liberation Sans:italic",
})

W, H = 13.0, 6.4  # cm
fig = plt.figure(figsize=(W / 2.54, H / 2.54))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.axis("off")


def txt(x, y, s, fs=FS, **kw):
    kw.setdefault("ha", "left"); kw.setdefault("va", "center")
    return ax.text(x, y, s, fontsize=fs, **kw)


def arrow(x0, y0, x1, y1, color="k", lw=0.8, style="-|>", ms=6):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style,
                                 mutation_scale=ms, color=color, lw=lw))


def pig(cx, cy, s=1.0, belt=True):
    """Original cartoon pig, side view, facing right; (cx, cy) = body center."""
    z = 3
    for dx in (-0.85, -0.45, 0.45, 0.85):  # legs
        ax.add_patch(FancyBboxPatch((cx + dx * s - 0.11 * s, cy - 0.95 * s), 0.22 * s, 0.45 * s,
                                    boxstyle="round,pad=0,rounding_size=%.3f" % (0.06 * s),
                                    fc=C_PIG, ec=C_PIG_EDGE, lw=0.6, zorder=z))
    t = np.linspace(0, 1.6 * np.pi, 60)  # curly tail
    ax.plot(cx - 1.35 * s - 0.12 * s * np.sin(t) - 0.06 * s * t / np.pi,
            cy + 0.15 * s + 0.12 * s * np.cos(t), color=C_PIG_EDGE, lw=0.8, zorder=z)
    ax.add_patch(Ellipse((cx, cy), 2.8 * s, 1.55 * s, fc=C_PIG, ec=C_PIG_EDGE, lw=0.7, zorder=z + 1))
    hx, hy = cx + 1.35 * s, cy + 0.28 * s
    ax.add_patch(Polygon([[hx - 0.3 * s, hy + 0.45 * s], [hx - 0.02 * s, hy + 0.85 * s],
                          [hx + 0.12 * s, hy + 0.42 * s]], fc=C_PIG, ec=C_PIG_EDGE, lw=0.6, zorder=z + 1))
    ax.add_patch(Circle((hx, hy), 0.55 * s, fc=C_PIG, ec=C_PIG_EDGE, lw=0.7, zorder=z + 2))
    ax.add_patch(Ellipse((hx + 0.55 * s, hy - 0.1 * s), 0.32 * s, 0.4 * s,
                         fc=(0.96, 0.66, 0.70), ec=C_PIG_EDGE, lw=0.6, zorder=z + 3))
    for dy in (-0.08, 0.06):
        ax.add_patch(Ellipse((hx + 0.6 * s, hy - 0.1 * s + dy * s), 0.05 * s, 0.08 * s,
                             fc=C_PIG_EDGE, ec="none", zorder=z + 4))
    ax.add_patch(Circle((hx + 0.18 * s, hy + 0.18 * s), 0.055 * s, fc="k", ec="none", zorder=z + 4))
    if belt:
        bx = cx + 0.55 * s
        ax.add_patch(FancyBboxPatch((bx - 0.1 * s, cy - 0.76 * s), 0.2 * s, 1.52 * s,
                                    boxstyle="round,pad=0,rounding_size=%.3f" % (0.06 * s),
                                    fc=C_BELT, ec="none", zorder=z + 5))
        for e in np.linspace(-0.6, 0.6, 5):
            ax.add_patch(Circle((bx, cy + e * s), 0.045 * s, fc=(0.85, 0.85, 0.85), ec="none", zorder=z + 6))
    return cx + 0.55 * s


def panel_title(x, s):
    txt(x, H - 0.28, s, fs=FST, fontweight="bold", va="center")


# ============================ (a) measurement =================================
panel_title(0.12, "(a) EIT belt as a sensor")
bx = pig(1.6, 4.5, s=0.7)
txt(bx - 0.2, 3.42, "16-electrode belt", fs=FS, ha="center")

# thorax cross-section with 16 electrodes and a tidal image
tx, ty = 0.98, 1.95
ax.add_patch(Ellipse((tx, ty), 1.7, 1.2, fc="white", ec="k", lw=0.7, zorder=2))
for lx in (tx - 0.39, tx + 0.39):
    for k, (w, h, a) in enumerate([(0.56, 0.8, 0.25), (0.38, 0.56, 0.45), (0.2, 0.3, 0.8)]):
        ax.add_patch(Ellipse((lx, ty - 0.03 - 0.05 * k), w, h, fc=(0.10, 0.45, 0.85, a),
                             ec="none", zorder=3))
ax.add_patch(Ellipse((tx + 0.05, ty + 0.2), 0.3, 0.26, fc=(0.85, 0.35, 0.35, 0.6), ec="none", zorder=3))
for th in np.linspace(0, 2 * np.pi, 16, endpoint=False):
    ax.add_patch(Circle((tx + 0.85 * np.cos(th), ty + 0.6 * np.sin(th)), 0.042, fc=C_BELT, zorder=4))
txt(tx, ty - 0.88, "tidal image", fs=FS, ha="center")
arrow(bx - 0.2, 3.27, tx + 0.25, 2.62, lw=0.7)

txt(2.0, 2.45, "Indices", fs=FSL, fontweight="bold")
txt(2.0, 2.1, "GI, CoV, RL", fs=FS)
txt(2.0, 1.78, r"$\Delta$EELI, $P_{\mathrm{cross}}$", fs=FS)
txt(2.0, 1.3, "shown without", fs=FS, color=C_MISS)
txt(2.0, 1.0, "uncertainty", fs=FS, color=C_MISS)

# ============================ (b) budget ======================================
x0 = 3.85
ax.plot([x0 - 0.12, x0 - 0.12], [0.25, H - 0.15], color=(0.85, 0.85, 0.85), lw=0.6)
panel_title(x0, "(b) Index-level budget")
y = H - 0.85
parts = [(r"$\hat g - g^{*}$ =", "k"), ("noise", C_NOISE), ("+", "k"),
         ("resolution", C_RES), ("+", "k"), ("model", C_SHIFT)]
xx = x0
for s_, c in parts:
    t = txt(xx, y, s_, fs=FSL, color=c, fontweight="bold" if c != "k" else "normal")
    fig.canvas.draw()
    bb = t.get_window_extent().transformed(ax.transData.inverted())
    xx = bb.x1 + 0.07
txt(x0, y - 0.4, "systematic terms up to 145\u00d7 the noise", fs=FS)

gl = x0 + 1.3  # target line
for ya, yb in ((1.35, 2.07), (2.37, 3.92)):   # gaps where the row labels sit
    ax.plot([gl, gl], [ya, yb], ls=(0, (2, 1.5)), color="k", lw=0.7)
txt(gl, 1.15, r"target $g^{*}$", fs=FS, ha="center")


def interval(yc, c0, hw, col, lbl, verdict, vcol, mark, dy=0.36):
    ax.plot([c0 - hw, c0 + hw], [yc, yc], color=col, lw=2.2, solid_capstyle="butt")
    for e in (c0 - hw, c0 + hw):
        ax.plot([e, e], [yc - 0.11, yc + 0.11], color=col, lw=1.0)
    ax.plot(c0, yc, "o", ms=3.5, color=col)
    t = txt(x0, yc + dy, lbl, fs=FS, color=col, fontweight="bold")
    fig.canvas.draw()
    bb = t.get_window_extent().transformed(ax.transData.inverted())
    txt(bb.x1 + 0.1, yc + dy, verdict, fs=FS, color=vcol)
    txt(c0 + hw + 0.25, yc, mark, fs=9, color=vcol, ha="center", fontweight="bold",
        fontfamily="DejaVu Sans")


interval(3.7, gl + 1.05, 0.2, C_NOISE, "noise only", "covers 0\u201341%", C_MISS, "\u2717")
interval(2.6, gl + 0.06, 0.62, C_SHIFT, "with model term", "nominal 95%", C_OK, "\u2713", dy=-0.38)
arrow(gl + 1.05, 3.5, gl + 0.15, 2.78, color=C_SHIFT, lw=0.6, ms=5)
txt(gl + 0.95, 3.2, "bias correction", fs=FS, color=C_SHIFT)
txt(x0, 0.75, "8 reconstructors; test geometries", fs=FS)
txt(x0, 0.45, "independent of the shape/belt ensemble", fs=FS)

# ============================ (c) absolute vs change ==========================
x1 = 8.75
ax.plot([x1 - 0.12, x1 - 0.12], [0.25, H - 0.15], color=(0.85, 0.85, 0.85), lw=0.6)
panel_title(x1, "(c) Same pig, same belt")
pig(x1 + 0.62, 4.85, s=0.32)
pig(x1 + 2.72, 4.85, s=0.32)
txt(x1 + 0.72, 4.2, "PEEP 0", fs=FS, ha="center")
txt(x1 + 2.82, 4.2, "PEEP 25", fs=FS, ha="center")
arrow(x1 + 1.42, 4.85, x1 + 2.02, 4.85, lw=0.8)
txt(x1 + 1.72, 5.2, r"$\Delta$CoV", fs=FS, ha="center")

zx = x1 + 0.95
ax.plot([zx, zx], [1.75, 3.55], color="k", lw=0.6)
txt(zx, 1.55, "0", fs=FS, ha="center")
dc = zx + 1.0


def chg(yc, hw, col, lbl, verdict):
    ax.plot([dc - hw, dc + hw], [yc, yc], color=col, lw=2.2, solid_capstyle="butt")
    for e in (dc - hw, dc + hw):
        ax.plot([e, e], [yc - 0.11, yc + 0.11], color=col, lw=1.0)
    ax.plot(dc, yc, "o", ms=3.5, color=col)
    txt(zx + 0.08, yc + 0.36, lbl, fs=FS, color=col, fontweight="bold")
    txt(dc + hw + 0.12, yc, verdict, fs=FS, color=col)


chg(3.05, 1.2, C_MOD, "two absolute intervals", "29%")
chg(2.0, 0.48, C_SHIFT, "within-recording interval", "64%")
txt(x1, 1.15, "share of real CoV changes resolved", fs=FS)
txt(x1, 0.75, "15\u00d7 less model error in changes", fs=FS, fontweight="bold")
txt(x1, 0.45, "absolute: valid only inside the prior", fs=FS)

# ---- export -------------------------------------------------------------------
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
os.makedirs(out, exist_ok=True)
base = os.path.join(out, "graphical_abstract")
fig.savefig(base + ".pdf")
fig.savefig(base + ".svg")
fig.savefig(base + ".png", dpi=600)

# ---- legibility / overlap check at print size -----------------------------------
fig.canvas.draw()
r = fig.canvas.get_renderer()
T = [t for t in ax.texts if t.get_text().strip()]
print("min font size (pt):", min(t.get_fontsize() for t in T))
bbs = [t.get_window_extent(r) for t in T]
fb = fig.bbox
bad = 0
for i, b in enumerate(bbs):
    if b.x0 < fb.x0 - 0.5 or b.x1 > fb.x1 + 0.5 or b.y0 < fb.y0 - 0.5 or b.y1 > fb.y1 + 0.5:
        print("outside figure:", repr(T[i].get_text())); bad += 1
    for j in range(i + 1, len(bbs)):
        if b.overlaps(bbs[j]):
            print("text overlap:", repr(T[i].get_text()), "<>", repr(T[j].get_text())); bad += 1
# text must not cross the panel separators
for xs in (x0 - 0.12, x1 - 0.12):
    xp = ax.transData.transform((xs, 0))[0]
    for t, b in zip(T, bbs):
        if b.x0 - 2 < xp < b.x1 + 2:
            print("crosses separator:", repr(t.get_text())); bad += 1
print("issues:", bad)
