#!/usr/bin/env python3
"""fig5_aggregation/supplementary/FigS4_crop_common.py

Crop the Additional file 1: Fig. S4 circle plots (given as arguments) to ONE shared
box around the union of their ink, so every network is drawn at the same scale,
then resize to 1200 px wide. Adapted from fig5_aggregation/_crop_square.py (Fig. 5A)."""
import sys
from PIL import Image, ImageChops

OUT, PAD = 1200, 0.012
files = sys.argv[1:]


def ink_box(im):
    bg = Image.new("RGB", im.size, (255, 255, 255))
    return ImageChops.difference(im, bg).convert("L").point(lambda v: 255 if v > 8 else 0).getbbox()


boxes = [ink_box(Image.open(f).convert("RGB")) for f in files]
l = min(b[0] for b in boxes); t = min(b[1] for b in boxes)
r = max(b[2] for b in boxes); btm = max(b[3] for b in boxes)
# Rectangular (not square): the networks are wider than tall once labelled, and
# a square crop would leave empty bands between the figure's rows.
px, py = (r - l) * PAD / 2, (btm - t) * PAD / 2
box = (round(l - px), round(t - py), round(r + px), round(btm + py))
outh = round(OUT * (box[3] - box[1]) / (box[2] - box[0]))
for f in files:
    im = Image.open(f).convert("RGB")
    im.crop(box).resize((OUT, outh), Image.LANCZOS).save(f, dpi=(600, 600))
print(f"  shared box {r - l}x{btm - t}px -> {OUT}x{outh}px")
