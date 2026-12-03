"""Render the pentomino-faced X prism and export a watertight STL (10 mm per cell)."""

from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
import struct

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Polygon

DEST = Path(__file__).resolve().parent
CROSS = {(1, 0), (0, 1), (1, 1), (2, 1), (1, 2)}
CELLS = {(x, y, z) for x, y in CROSS for z in range(5)}
# Counterclockwise unit-square corners as seen from outside.
TEMPLATES = {
    (-1, 0, 0): [(0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)],
    (1, 0, 0): [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)],
    (0, -1, 0): [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],
    (0, 1, 0): [(0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)],
    (0, 0, -1): [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)],
    (0, 0, 1): [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],
}


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def exposed_quads():
    quads = []
    for cell in sorted(CELLS):
        for normal, offsets in TEMPLATES.items():
            if add(cell, normal) not in CELLS:
                quads.append((normal, [add(cell, offset) for offset in offsets]))
    assert len(quads) == 70
    return quads


def write_stl(quads):
    triangles = [(normal, [v[0], v[i], v[i + 1]])
                 for normal, v in quads for i in (1, 2)]
    incidence = Counter()
    six_vol = 0
    faces = []
    for normal, (a, b, c) in triangles:
        aa, bb, cc = (np.array(point) for point in (a, b, c))
        assert tuple(np.cross(bb - aa, cc - aa)) == normal
        for u, v in ((a, b), (b, c), (c, a)):
            incidence[u, v] += 1
        six_vol += int(np.dot(aa, np.cross(bb, cc)))
        mm = [10 * value for point in (a, b, c) for value in point]
        faces.append(struct.pack("<12fH", *normal, *mm, 0))
    assert six_vol == 25 * 6
    assert all(count == incidence[v, u] == 1 for (u, v), count in incidence.items())
    assert len({u for u, v in incidence}) - len(incidence) // 2 + len(faces) == 2
    header = b"X-pentomino prism | 10 mm per cell | millimetres"
    (DEST / "cross-prism.stl").write_bytes(
        header.ljust(80, b" ") + struct.pack("<I", len(faces)) + b"".join(faces))


# Orthographic camera: the prism axis projects diagonally up and to the right.
R = np.array([-1, 0, 1]) / np.sqrt(2)
U = np.array([1, 2, 1]) / np.sqrt(6)
TOWARD_VIEWER = np.cross(R, U)
LINE = "#244353"
GRID = "#718b96"
CAP = "#dca076"
LIGHT = "#cee2e6"
SIDE = "#76aab6"
COLORS = {(0, 0, -1): CAP, (0, 1, 0): LIGHT, (-1, 0, 0): SIDE}


def project(vertices):
    xyz = np.asarray(vertices)
    return np.column_stack((xyz @ R, xyz @ U))


def isometric(ax, quads):
    neighbours = defaultdict(int)
    rendered = []
    for normal, vertices in quads:
        if np.dot(normal, TOWARD_VIEWER) <= 0:
            continue
        for a, b in pairwise(vertices + vertices[:1]):
            neighbours[normal, tuple(sorted((a, b)))] += 1
        rendered.append((normal, vertices))
    rendered.sort(key=lambda face: np.dot(np.mean(face[1], axis=0), TOWARD_VIEWER))
    for layer, (normal, v) in enumerate(rendered):
        z = 2 * layer + 1
        coords = project(v)
        ax.add_patch(Polygon(coords, facecolor=COLORS[normal], edgecolor="none", zorder=z))
        for a, b in pairwise(v + v[:1]):
            outer = neighbours[normal, tuple(sorted((a, b)))] == 1
            edge = project([a, b])
            ax.plot(*edge.T, color=LINE if outer else GRID,
                    lw=0.98 if outer else 0.34, zorder=z + 1, solid_capstyle="round")
    points = project([v for _, quad in rendered for v in quad])
    ax.set_xlim(points[:, 0].min() - .15, points[:, 0].max() + .15)
    ax.set_ylim(points[:, 1].min() - .15, points[:, 1].max() + .15)
    ax.set_aspect("equal")
    ax.axis("off")


def section(ax, squares, color):
    incidence = Counter()
    for x, y in squares:
        quad = [(x, y), (x+1, y), (x+1, y+1), (x, y+1)]
        ax.add_patch(Polygon(quad, facecolor=color, edgecolor="none"))
        for edge in pairwise(quad + quad[:1]):
            incidence[tuple(sorted(edge))] += 1
    for count, shade, width in ((2, GRID, .55), (1, LINE, 1.12)):
        edges = [segment for segment, value in incidence.items() if value == count]
        ax.add_collection(LineCollection(edges, colors=shade, linewidths=width,
                                         capstyle="round", zorder=2))
    m = np.array(list(squares)).max(axis=0) + 1
    ax.set_xlim(-.1, m[0] + .1)
    ax.set_ylim(-.1, m[1] + .1)
    ax.set_aspect("equal")
    ax.axis("off")


def draw(quads):
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(6.1, 2.72))
    ax = fig.add_axes([.012, .02, .56, .96])
    isometric(ax, quads)
    fig.add_artist(plt.Line2D([.594, .594], [.09, .91], transform=fig.transFigure,
                              color="#d4dce0", linewidth=.65))
    for label, y in (("End face  × 2", .878), ("Lateral face  × 12", .316)):
        fig.text(.646, y, label, fontsize=9.2, va="center", color=LINE, weight="semibold")
    section(fig.add_axes([.675, .397, .187, .398]), CROSS, CAP)
    section(fig.add_axes([.646, .094, .309, .16]), {(i, 0) for i in range(5)}, SIDE)
    fig.savefig(DEST / "cross-prism.pdf", metadata={"Title": "Pentomino faces of the 25-cube cross prism",
                                                    "Author": "Yusuke Saito"})
    fig.savefig(DEST / "cross-prism.png", dpi=230)
    plt.close(fig)


if __name__ == "__main__":
    surface = exposed_quads()
    write_stl(surface)
    draw(surface)
