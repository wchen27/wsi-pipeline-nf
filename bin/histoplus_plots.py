#!/usr/bin/env python3
import argparse
import gzip
import json

import numpy as np
import openslide
from openslide.deepzoom import DeepZoomGenerator
from PIL import Image

import read_wrap

COLORS = {"Cancer cell": "#e34948", "Mitotic Figures": "#8a1c1b", "Epithelial": "#eda100",
          "Lymphocytes": "#2a78d6", "Plasmocytes": "#7fb6f0", "Macrophages": "#0e3d7e", "Neutrophils": "#00a3c4",
          "Eosinophils": "#ee7fac", "Fibroblasts": "#1baf7a", "Endothelial Cell": "#0b6e4a", "Muscle Cell": "#8fd4b8",
          "Minor Stromal Cell": "#6b8e23", "Apoptotic Body": "#4a3aa7", "Red blood cell": "#b9b8b3"}
INK, SURF = "#0b0b0b", "#fcfcfb"
TILE = 224


def load(slide, path):
    data = json.load(gzip.open(path, "rt"))
    dz = DeepZoomGenerator(slide, tile_size=TILE, overlap=0, limit_bounds=False)
    xy, cls, boxes = [], [], []
    for t in data["cell_masks"]:
        ds = 2 ** (dz.level_count - 1 - int(t["level"]))
        ox, oy = t["x"] * TILE, t["y"] * TILE
        boxes.append((ox * ds, oy * ds, TILE * ds))
        for m in t["masks"]:
            xy.append(((ox + m["centroid"][0]) * ds, (oy + m["centroid"][1]) * ds))
            cls.append(m["cell_type"])
    return np.array(xy, float).reshape(-1, 2), np.array(cls), boxes


def read(slide, x0, y0, w, h, out_long):
    want = max(w, h) / out_long
    lvl = slide.get_best_level_for_downsample(max(want, 1))
    ds = slide.level_downsamples[lvl]
    img = slide.read_region((int(x0), int(y0)), lvl, (int(w / ds), int(h / ds))).convert("RGB")
    s = out_long / max(w, h)
    img = img.resize((max(1, int(w * s)), max(1, int(h * s))), Image.LANCZOS)
    return np.asarray(img), s


def clean(ax, title):
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(title, loc="left", fontsize=10, color=INK, pad=6)


def compare(slide, cells_json, name, path, thumb_px=1600):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    xy, cls, boxes = load(slide, cells_json)
    b = np.array(boxes)
    pad = 2 * b[0, 2]
    W, H = slide.dimensions
    x0, y0 = max(0, b[:, 0].min() - pad), max(0, b[:, 1].min() - pad)
    x1, y1 = min(W, (b[:, 0] + b[:, 2]).max() + pad), min(H, (b[:, 1] + b[:, 2]).max() + pad)
    thumb, s = read(slide, x0, y0, x1 - x0, y1 - y0, thumb_px)
    aspect = thumb.shape[0] / thumb.shape[1]
    fig, (a0, a1) = plt.subplots(1, 2, figsize=(14, 7 * aspect + 1.6), facecolor=SURF)
    a0.imshow(thumb)
    a1.imshow(thumb, alpha=0.55)
    if len(xy):
        a1.scatter((xy[:, 0] - x0) * s, (xy[:, 1] - y0) * s, s=0.6, c=[COLORS.get(c, "#b9b8b3") for c in cls],
                   lw=0, rasterized=True)
    for ax in (a0, a1):
        ax.set_xlim(0, thumb.shape[1])
        ax.set_ylim(thumb.shape[0], 0)
    clean(a0, "thumbnail")
    clean(a1, f"HistoPLUS  {len(xy):,} cells")
    fig.suptitle(f"{name}: HistoPLUS classes", x=0.01, ha="left", fontsize=13, weight="bold", color=INK)
    n = {c: int((cls == c).sum()) for c in COLORS}
    h = [Line2D([], [], ls="", marker="o", ms=6, mfc=col, mec="none", label=f"{c} ({n[c]:,})") for c, col in COLORS.items()]
    fig.legend(handles=h, loc="lower center", ncol=7, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.08, 1, 0.95))
    fig.savefig(path, dpi=150, facecolor=SURF)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slide", required=True)
    ap.add_argument("--cells", required=True, help="<name>_cell_masks.json.gz from histoplus_row.py")
    ap.add_argument("--name", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--icc", default="true")
    ap.add_argument("--fit", default=None)
    opts = ap.parse_args()
    read_wrap.patch(opts.icc == "true", json.load(open(opts.fit)) if opts.fit else None)
    compare(openslide.OpenSlide(opts.slide), opts.cells, opts.name, opts.out or f"{opts.name}_classes.png")


if __name__ == "__main__":
    main()
