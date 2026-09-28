from PIL import Image, ImageDraw
import math
import random

random.seed(99)

width, height = 500, 500

# Same center as EC ring 1 — this is the key
cx, cy = 160, 160

# Larger radius so astrocytes sit OUTSIDE the EC ring
R_astro = 70       # EC ring is R=40, so astrocytes are further out
cell_r  = 20

# Partial arc — only wrap partway around
arc_start = math.pi * 0.8
arc_end   = math.pi * 2.2
n_astro   = 6

radial_jitter = 6
angle_jitter  = 0.1
shape_jitter  = 4

img = Image.new("L", (width, height), 0)
draw = ImageDraw.Draw(img)

for i in range(n_astro):
    t = arc_start + (arc_end - arc_start) * i / (n_astro - 1)
    t += random.uniform(-angle_jitter, angle_jitter)
    r = R_astro + random.uniform(-radial_jitter, radial_jitter)
    x = int(cx + r * math.cos(t))
    y = int(cy + r * math.sin(t))
    cr = cell_r + random.uniform(-shape_jitter, shape_jitter)
    gray = 60 + i * 30
    bbox = [x - cr, y - cr, x + cr, y + cr]
    draw.ellipse(bbox, fill=gray)

img.save("astrocyte_cells_hypoxia.tif", format="TIFF")
print("Saved astrocyte_cells.tif")