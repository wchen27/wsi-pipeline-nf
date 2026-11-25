#!/usr/bin/env python3
import sys
from importlib.metadata import entry_points

import openslide
from PIL import ImageCms

SRGB = ImageCms.createProfile("sRGB")
read_region = openslide.OpenSlide.read_region


def icc_read_region(self, location, level, size):
    img = read_region(self, location, level, size)
    if not hasattr(self, "_icc"):
        prof = self.color_profile
        self._icc = None if prof is None else ImageCms.buildTransform(prof, SRGB, "RGB", "RGB", ImageCms.getDefaultIntent(prof))
    if self._icc is None:
        return img
    out = ImageCms.applyTransform(img.convert("RGB"), self._icc)
    out.putalpha(img.getchannel("A"))
    return out


openslide.OpenSlide.read_region = icc_read_region
prog = sys.argv.pop(1)
sys.argv[0] = prog
(ep,) = entry_points(group="console_scripts", name=prog)
sys.exit(ep.load()())
