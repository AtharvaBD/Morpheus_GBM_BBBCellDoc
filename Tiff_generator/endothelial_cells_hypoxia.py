from PIL import Image, ImageDraw
import math
import random

random.seed(42)

# Match Morpheus lattice
width, height = 500, 500

# Ring parameters — match original model exactly
R = 40          # matches <Constant symbol="R" value="40"/>
W = 15          # matches <Constant symbol="W" value="15"/>
cell_r = 20     # same as original generator

# Two ring centers (offset from each other, both fit in 500x500)
rings = [
    (160, 160),  # ring 1
    (340, 340),  # ring 2
]

n_cells_per_ring = 2  # matches original n_cells = 2

# Jitter for misshapen appearance
radial_jitter = 8
angle_jitter  = 0.15
shape_jitter  = 4

img = Image.new("L", (width, height), 0)
draw = ImageDraw.Draw(img)

# Ring 1: gray values 80, 160  (identical to original)
# Ring 2: gray values 200, 220  (distinct so Morpheus sees separate cells)
gray_values = [
    [80, 160],   # ring 1 — matches original exactly
    [200, 220],  # ring 2
]

for ring_idx, (cx, cy) in enumerate(rings):
    for i in range(n_cells_per_ring):
        base_angle = 2 * math.pi * i / n_cells_per_ring
        angle = base_angle + random.uniform(-angle_jitter, angle_jitter)
        r = R + random.uniform(-radial_jitter, radial_jitter)

        x = int(cx + r * math.cos(angle))
        y = int(cy + r * math.sin(angle))

        cr = cell_r + random.uniform(-shape_jitter, shape_jitter)
        cr = max(cr, 6)

        gray = gray_values[ring_idx][i]
        bbox = [x - cr, y - cr, x + cr, y + cr]
        draw.ellipse(bbox, fill=gray)

img.save("endothelial_cells_dual_ring.tif", format="TIFF")
print("Saved endothelial_cells_dual_ring.tif")