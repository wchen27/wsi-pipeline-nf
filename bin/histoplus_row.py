#!/usr/bin/env python3
import argparse
import csv
import gzip
import json
import os
import time
from collections import Counter

import numpy as np
import openslide
import torch
from PIL import Image
from openslide.deepzoom import DeepZoomGenerator

import read_wrap

CLASSES = ["Cancer cell", "Mitotic Figures", "Epithelial", "Lymphocytes", "Plasmocytes", "Eosinophils", "Neutrophils",
           "Macrophages", "Fibroblasts", "Endothelial Cell", "Muscle Cell", "Minor Stromal Cell", "Apoptotic Body",
           "Red blood cell"]
GROUPS = {"cancer cell / mitotic": (["Cancer cell", "Mitotic Figures"], "#e24d4d"),
          "epithelial": (["Epithelial"], "#f2a600"),
          "immune": (["Lymphocytes", "Plasmocytes", "Eosinophils", "Neutrophils", "Macrophages"], "#257de0"),
          "stromal": (["Fibroblasts", "Endothelial Cell", "Muscle Cell", "Minor Stromal Cell"], "#00b894"),
          "other": (["Apoptotic Body", "Red blood cell"], "#73726c")}
TILE = 224


def local_weights(folder):
    def load(repo_id, filename, revision=None, map_location=None, **kw):
        path = os.path.join(folder, filename)
        if not os.path.exists(path):
            raise FileNotFoundError(f"{filename} not in --weights folder")
        return torch.load(path, map_location=map_location, weights_only=True)
    return load


def cells_level0(slide, data, dz_level):
    dz = DeepZoomGenerator(slide, tile_size=TILE, overlap=0, limit_bounds=False)
    scale = 2 ** (dz.level_count - 1 - dz_level)
    rows = []
    for t in data.cell_masks:
        for c in t.masks:
            x, y = c.centroid
            rows.append(((t.x * TILE + x) * scale, (t.y * TILE + y) * scale, c.cell_type, c.confidence))
    return rows


def preview(slide, cells, path, size=2000):
    from PIL import ImageDraw
    th = slide.get_thumbnail((size, size)).convert("RGB")
    f = th.size[0] / slide.dimensions[0]
    out = Image.new("RGB", (th.size[0] + 260, max(th.size[1], 160)), "white")
    out.paste(th, (0, 0))
    d = ImageDraw.Draw(out)
    for k, (lab, (names, col)) in enumerate(GROUPS.items()):
        pts = [(x * f, y * f) for x, y, t, _ in cells if t in names]
        for x, y in pts:
            d.point((x, y), fill=col)
        y0 = 10 + 28 * k
        d.rectangle([th.size[0] + 12, y0, th.size[0] + 26, y0 + 14], fill=col)
        d.text((th.size[0] + 34, y0), f"{lab} ({len(pts)})", fill="#3d3d3a")
    out.save(path, quality=90)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slide", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--weights", required=True, help="folder with histoplus_cellvit_segmentor_40x.pt (and _20x.pt)")
    ap.add_argument("--icc", default="true")
    ap.add_argument("--fit", default=None, help="stain fit json from stain_fit.py, normalise before inference")
    ap.add_argument("--n_tiles", type=int, default=0, help="first n tissue tiles only, 0 for all")
    ap.add_argument("--batch_size", type=int, default=16)
    ap.add_argument("--workers", type=int, default=4)
    opts = ap.parse_args()

    t0 = time.time()
    fit = json.load(open(opts.fit)) if opts.fit else None
    read_wrap.patch(opts.icc == "true", fit)

    import histoplus.helpers.hub as hub
    hub.load_weights_from_hub = local_weights(opts.weights)
    from histoplus.cli.utils import get_optimal_segmentor_for_slide
    from histoplus.extract import extract
    from histoplus.helpers.tissue_detection import detect_tissue_on_wsi

    slide = openslide.OpenSlide(opts.slide)
    segmentor = get_optimal_segmentor_for_slide(slide, verbose=0)
    coords, dz_level = detect_tissue_on_wsi(slide)
    data = extract(slide=slide, coords=coords, deepzoom_level=dz_level, segmentor=segmentor, tile_size=TILE,
                   n_tiles=opts.n_tiles or None, n_workers=opts.workers, batch_size=opts.batch_size, verbose=0)

    os.makedirs(opts.name, exist_ok=True)
    with gzip.open(f"{opts.name}/{opts.name}_cell_masks.json.gz", "wt") as f:
        f.write(data.to_json())
    cells = cells_level0(slide, data, dz_level)
    with gzip.open(f"{opts.name}/{opts.name}_cells.tsv.gz", "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["x", "y", "cell_type", "confidence"])
        w.writerows((round(x, 1), round(y, 1), t, round(p, 4)) for x, y, t, p in cells)
    preview(slide, cells, f"{opts.name}/{opts.name}_cells.jpg")

    n = Counter(t for _, _, t, _ in cells)
    row = {"name": opts.name, "model": segmentor.segmentor_name, "mpp": segmentor.target_mpp,
           "device": "cuda" if torch.cuda.is_available() else "cpu", "icc": opts.icc, "normalised": bool(fit),
           "tiles": len(data.cell_masks), "tissue_tiles": len(coords), "cells": len(cells),
           **{f"n_{c.lower().replace(' ', '_')}": n.get(c, 0) for c in CLASSES},
           "seconds": round(time.time() - t0, 1)}
    with open(f"{opts.name}.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, list(row), delimiter="\t")
        w.writeheader()
        w.writerow(row)
    print(json.dumps(row))


if __name__ == "__main__":
    main()
