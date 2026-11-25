#!/usr/bin/env python3
import glob
import os
import sys

import geopandas as gpd
import h5py
import matplotlib
import openslide
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

name, slide, job = sys.argv[1:4]
wsi = openslide.OpenSlide(slide)
mpp = float(wsi.properties.get("openslide.mpp-x", "nan"))
shapes = gpd.read_file(f"{job}/contours_geojson/{name}.geojson")
row = {"name": name, "error": "", "tissue_mm2": shapes.geometry.union_all().area * mpp ** 2 / 1e6}
for d in sorted(glob.glob(f"{job}/tiles_*")):
    with h5py.File(f"{d}/patches/{name}_patches.h5") as f:
        row[os.path.basename(d)] = len(f["coords"])
pd.DataFrame([row]).to_csv(f"{name}.tsv", sep="\t", index=False)

width, height = wsi.dimensions
fig, ax = plt.subplots(figsize=(6, 6 * height / width))
ax.imshow(wsi.get_thumbnail((1000, 1000)), extent=(0, width, height, 0))
shapes.boundary.plot(ax=ax, color="#2a78d6", lw=0.8)
ax.axis("off")
fig.savefig(f"{name}_tissue.jpg", dpi=150, bbox_inches="tight")
