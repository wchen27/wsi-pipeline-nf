#!/usr/bin/env python3
import json
import sys
from importlib.metadata import entry_points

import numpy as np
import openslide
from PIL import Image, ImageCms

IO, BETA = 240, 0.15
SRGB = ImageCms.createProfile("sRGB")
read_region = openslide.OpenSlide.read_region


def icc_transform(slide):
    prof = slide.color_profile
    return None if prof is None else ImageCms.buildTransform(prof, SRGB, "RGB", "RGB", ImageCms.getDefaultIntent(prof))


def normalise(rgb, fit, chunk=1 << 20):
    pinv = np.linalg.pinv(np.array(fit["he"]))
    src, ref_pc, ref = np.array(fit["pcts"]), np.array(fit["ref_pcts"]), np.array(fit["ref_he"])
    if fit["scaling"] == "p99":
        slope, offset = ref_pc[:, 2] / src[:, 2], np.zeros(2)
    else:
        slope = (ref_pc[:, 1] - ref_pc[:, 0]) / (src[:, 1] - src[:, 0])
        offset = ref_pc[:, 0] - src[:, 0] * slope
    flat = rgb.reshape(-1, 3)
    out = np.empty_like(flat)
    for i in range(0, len(flat), chunk):
        px = flat[i:i + chunk].astype(np.float64)
        od = -np.log((px + 1) / IO)
        w = np.clip(od.max(1) / BETA, 0, 1)[:, None]
        c = od @ pinv.T * slope + offset
        norm = IO * np.exp(-(c if fit["scaling"] == "p99" else np.clip(c, 0, None)) @ ref.T)
        out[i:i + chunk] = np.clip(w * norm + (1 - w) * px, 0, 255)
    return out.reshape(rgb.shape)


def wrapped_read_region(self, location, level, size):
    img = read_region(self, location, level, size)
    if not hasattr(self, "_icc"):
        self._icc = icc_transform(self) if ICC else None
    rgb = img.convert("RGB")
    if self._icc is not None:
        rgb = ImageCms.applyTransform(rgb, self._icc)
    if FIT:
        rgb = Image.fromarray(normalise(np.asarray(rgb), FIT))
    rgb.putalpha(img.getchannel("A"))
    return rgb


def patch(icc, fit=None):
    global ICC, FIT
    ICC, FIT = icc, fit
    openslide.OpenSlide.read_region = wrapped_read_region


ICC, FIT = False, None

if __name__ == "__main__":
    args = sys.argv[1:]
    icc, fit = False, None
    while args[0].startswith("--"):
        opt = args.pop(0)
        if opt == "--icc":
            icc = True
        elif opt == "--fit":
            fit = json.load(open(args.pop(0)))
    patch(icc, fit)
    sys.argv = args
    (ep,) = entry_points(group="console_scripts", name=args[0])
    sys.exit(ep.load()())
