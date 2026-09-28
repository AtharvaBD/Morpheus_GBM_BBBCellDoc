from PIL import Image, ImageDraw
import math

width, height = 500, 500  # match your Morpheus lattice size
cx, cy = width // 2, height // 2

R = 40        # must match your Morpheus <Constant symbol="R" value="40"/>
cell_r = 20    # radius of each cell disk
n_cells = 2   # number of cells

img = Image.new("L", (width, height), 0)
draw = ImageDraw.Draw(img)

for i in range(n_cells):
    angle = 2 * math.pi * i / n_cells
    x = int(cx + R * math.cos(angle))
    y = int(cy + R * math.sin(angle))
    gray = 80 + i * 80  # distinct gray values: 80, 160
    bbox = [x - cell_r, y - cell_r, x + cell_r, y + cell_r]
    draw.ellipse(bbox, fill=gray)

img.save("endothelial_cells.tif", format="TIFF")
print("Saved endothelial_cells.tif")