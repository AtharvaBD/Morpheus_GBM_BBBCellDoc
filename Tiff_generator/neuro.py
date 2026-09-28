from PIL import Image, ImageDraw
import math


def make_neuron_grid_ring(
    filename: str = "neurons_grid_40.tif",
    width: int = 500,
    height: int = 500,
    exclusion_radius: int = 150,
    neuron_radius: int = 4,
    target: int = 60,
):
    cx, cy = width // 2, height // 2

    # binary search for the spacing that gives closest to target count
    lo, hi = 1, 500
    best_spacing = 50
    best_points = []

    for _ in range(30):
        mid = (lo + hi) / 2
        points = []
        x = mid
        while x < width:
            y = mid
            while y < height:
                dist = math.sqrt((x - cx)**2 + (y - cy)**2)
                if dist > exclusion_radius:
                    points.append((int(x), int(y)))
                y += mid
            x += mid

        if len(points) < target:
            hi = mid
        else:
            lo = mid
            best_spacing = mid
            best_points = points

    # trim to exactly target
    best_points = best_points[:target]

    img = Image.new("L", (width, height), 0)
    draw = ImageDraw.Draw(img)

    def draw_disk(center, disk_r, gray):
        x, y = center
        bbox = [x - disk_r, y - disk_r, x + disk_r, y + disk_r]
        draw.ellipse(bbox, fill=gray)

    for label, (x, y) in enumerate(best_points, start=1):
        draw_disk((x, y), neuron_radius, gray=label)

    img.save(filename, format="TIFF")
    print(f"Saved {filename}  —  {len(best_points)} neurons, spacing ~{best_spacing:.1f}px")


if __name__ == "__main__":
    make_neuron_grid_ring()