"""
Add a prominent title to the Morpheus spatial simulation frame
(Panel C), matching the treatment used for Fig4B.

Usage:
    python figure_titled.py Fig2_GBMaflictedED.png
"""

import sys
from pathlib import Path
from PIL import Image
import matplotlib.pyplot as plt

INPUT_PATH = Path(sys.argv[1] if len(sys.argv) > 1 else "Figure3C_updated\Fig2_GBMaflictedED.png")
STEM = INPUT_PATH.stem

TITLE_TEXT = "C. GBM-afflicted endothelial/perivascular state"  # <-- confirm exact wording

if "_titled" in STEM:
    print(f"WARNING: '{INPUT_PATH.name}' looks like an already-titled output file. "
          f"Re-run this script on the ORIGINAL raw Morpheus PNG instead.")

im = Image.open(INPUT_PATH)
if im.format != "PNG":
    print(f"WARNING: source is {im.format}, not PNG.")

width_px, height_px = im.size
print(f"Source: {width_px}x{height_px} px, mode={im.mode}, format={im.format}")

dpi = 300
fig_w_in = width_px / dpi
fig_h_in = height_px / dpi

title_frac = 0.08
fig_h_total_in = fig_h_in / (1 - title_frac)

fig = plt.figure(figsize=(fig_w_in, fig_h_total_in), dpi=dpi)
fig.patch.set_facecolor("white")

ax_img = fig.add_axes([0, 0, 1, 1 - title_frac])
ax_img.imshow(im, interpolation="none", aspect="auto")
ax_img.axis("off")

ax_title = fig.add_axes([0, 1 - title_frac, 1, title_frac])
ax_title.axis("off")
ax_title.text(0.5, 0.5, TITLE_TEXT,
               ha="center", va="center",
               fontsize=5, fontweight="bold", color="black",
               transform=ax_title.transAxes)

out_png = Path(f"{STEM}_titled.png")
out_pdf = Path(f"{STEM}_titled.pdf")
out_svg = Path(f"{STEM}_titled.svg")

fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0)
fig.savefig(out_pdf, bbox_inches="tight", pad_inches=0)
fig.savefig(out_svg, bbox_inches="tight", pad_inches=0)

print(f"Saved {out_png}")
print(f"Saved {out_pdf}")
print(f"Saved {out_svg}")