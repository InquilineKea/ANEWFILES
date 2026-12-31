"""Draw the brain pictures on the mouse atlas pages from the cells in this repo.

Every dot is one cell at its measured position (Allen Brain Cell Atlas, mouse C57BL6J-638850).
Run from anywhere: python3 site/draw_brain_pictures.py   (needs h5py, numpy and pillow)
"""
from pathlib import Path

import h5py
import numpy as np
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "mouse-brain-cell-atlas" / "cell-types-by-region"
BACK = (28, 18, 16)
OTHER, YELLOW, RED, BLUE, WHITE = (120, 98, 91), (255, 201, 51), (255, 112, 82), (120, 190, 255), (255, 255, 255)


def load(name, section):
    obs = h5py.File(DATA / name)["obs"]
    text = lambda k: np.array([c.decode() for c in obs[k]["categories"][:]])[obs[k]["codes"][:]]
    keep = text("brain_section_label") == f"C57BL6J-638850.{section}"
    return obs["x_reconstructed"][:][keep], obs["y_reconstructed"][:][keep], text("subclass")[keep]


def draw(path, x, y, layers, width, box=None, scale=3):
    """layers: (mask, colour, radius in final pixels), drawn in order."""
    x0, x1, y0, y1 = box or (x.min() - .1, x.max() + .1, y.min() - .1, y.max() + .1)
    k = width * scale / (x1 - x0)
    im = Image.new("RGB", (width * scale, int((y1 - y0) * k)), BACK)
    pen = ImageDraw.Draw(im)
    for mask, colour, r in layers:
        r *= scale
        for a, b in zip((x[mask] - x0) * k, (y[mask] - y0) * k):
            pen.ellipse((a - r, b - r, a + r, b + r), fill=colour)
    im = im.resize((width, im.height // scale), Image.LANCZOS)
    im.save(HERE / "pictures" / path, quality=82)
    print(path, im.size)


x, y, kind = load("abc_hippocampus.h5ad", 31)
dentate, ca1, ca3 = kind == "037 DG Glut", kind == "016 CA1-ProS Glut", kind == "017 CA3 Glut"
vessel = kind == "333 Endo NN"
rest = ~(dentate | ca1 | ca3)
draw("hippocampus-cell-types.webp", x, y,
     [(rest, OTHER, .8), (ca1, RED, 1.5), (ca3, BLUE, 1.5), (dentate, YELLOW, 1.5)], 1500)

# The same half of the hippocampus twice: three kinds of neuron, then the vessel cells.
half = (6.7, 9.62, y.min() - .05, y.max() + .05)
draw("hippocampus-neurons.webp", x, y,
     [(rest, (74, 57, 52), .9), (ca1, RED, 1.7), (ca3, BLUE, 1.7), (dentate, YELLOW, 1.7)], 760, half)
draw("hippocampus-vessels.webp", x, y,
     [(~vessel, (74, 57, 52), .9), (vessel, WHITE, 2.4)], 760, half)

x, y, kind = load("abc_endothelial.h5ad", 36)
draw("vessel-cells-one-slice.webp", x, y, [(kind == "333 Endo NN", (255, 150, 125), 1.7)], 1300)
