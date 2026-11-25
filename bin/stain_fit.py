#!/usr/bin/env python3
import argparse
import csv
import json

import numpy as np
import openslide

from stainnorm import macenko as m


def fit(opts):
    s = openslide.OpenSlide(opts.slide)
    icc, profile = m.icc_transform(s) if opts.icc else (None, "")
    grid, size = m.tile_grid(s, n=opts.tiles)
    if not grid:
        raise ValueError("no tissue tiles")
    tiles = [m.read_tile(s, x, y, s0, size, icc) for x, y, s0 in grid]
    he, pc = m.fit_tiles(tiles)
    px = np.vstack([t.reshape(-1, 3) for t in tiles])
    keep = ~np.any(m.rgb_to_od(px) < m.BETA, axis=1)
    setting = "icc" if icc is not None else "stored"
    rhe, rpc, _ = m.load_reference(opts.reference, setting)
    out = {"name": opts.name, "setting": setting, "scaling": opts.scaling, "icc_profile": profile, "tiles": len(grid),
           "he": he.round(6).tolist(), "pcts": pc.round(6).tolist(),
           "ref_he": rhe.round(6).tolist(), "ref_pcts": rpc.round(6).tolist()}
    json.dump(out, open(f"{opts.name}_fit.json", "w"), indent=1)
    row = {"setting": setting, "icc_profile": profile, "tiles": len(grid),
           "clipped_pct": 100 * float(np.mean(np.any(px[keep] <= 2, axis=1)))}
    for i, st in enumerate("he"):
        row.update({f"{st}_{c}": he[j, i] for j, c in enumerate("rgb")})
        row[f"{st}_p99"] = pc[i, 2]
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slide", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--icc", choices=["true", "false"], default="true")
    ap.add_argument("--tiles", type=int, default=30)
    ap.add_argument("--scaling", choices=m.SCALINGS, default="p10-p90")
    opts = ap.parse_args()
    opts.icc = opts.icc == "true"
    try:
        row = {"name": opts.name, "error": "", **fit(opts)}
    except Exception as ex:
        row = {"name": opts.name, "error": f"{type(ex).__name__}: {ex}".replace(opts.slide, "<slide>")[:120]}
    with open(f"{opts.name}.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, list(row), delimiter="\t")
        w.writeheader()
        w.writerow({k: f"{v:.5g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
