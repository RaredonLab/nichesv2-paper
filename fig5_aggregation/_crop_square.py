#!/usr/bin/env python3
"""fig5_aggregation/_crop_square.py

Crop the Fig. 5A circle plots to their ink (minimal margin), keep both at a
COMMON scale, pad to a square, and resize to the shared 3000 px canvas so all
three Fig. 5A plots share one aspect ratio and therefore one height.
Usage: python3 fig5_aggregation/_crop_square.py <panels folder>"""
import sys
from PIL import Image, ImageChops

D    = sys.argv[1]
FILES = ["fig5A_circle_NICHESv2.png", "fig5A_circle_CellChat.png"]
OUT   = 3000          # final px, matches fig5A_histogram.png
PAD   = 0.012         # uniform breathing room, fraction of the crop box


def ink_box(im):
    """Bounding box of everything that is not the white background."""
    rgb = im.convert("RGB")
    bg = Image.new("RGB", rgb.size, (255, 255, 255))
    return ImageChops.difference(rgb, bg).convert("L").point(lambda v: 255 if v > 8 else 0).getbbox()


ims = [Image.open(f"{D}/{f}").convert("RGB") for f in FILES]
boxes = [ink_box(im) for im in ims]

# One box shared by both images: the UNION of their ink, centred on that union
# rather than on the canvas centre (labels extend asymmetrically, so a centred
# crop would leave dead space on one side). A shared box keeps both networks at
# exactly the same scale.
l = min(b[0] for b in boxes); t = min(b[1] for b in boxes)
r = max(b[2] for b in boxes); btm = max(b[3] for b in boxes)
cx, cy = (l + r) / 2, (t + btm) / 2
half = max(r - l, btm - t) / 2 * (1 + PAD)     # square, minimal margin

for im, f in zip(ims, FILES):
    im.crop((round(cx - half), round(cy - half), round(cx + half), round(cy + half))) \
      .resize((OUT, OUT), Image.LANCZOS).save(f"{D}/{f}", dpi=(600, 600))
    print(f"  cropped -> {f}  ({OUT}x{OUT})")
print(f"  shared ink box {r-l}x{btm-t}px -> square half-extent {half:.0f}px "
      f"of {ims[0].size[0]}px canvas")
