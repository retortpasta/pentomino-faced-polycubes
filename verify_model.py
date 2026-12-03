"""Compare the published binary STL with the oriented boundary of the cross prism."""

from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
import struct


def check_stl():
    model = (Path(__file__).resolve().parent / "assets" / "cross-prism.stl").read_bytes()
    count, = struct.unpack_from("<I", model, 80)
    if count != 140 or len(model) != 84 + 50 * count:
        raise ValueError("Expected a binary STL of 140 triangles.")

    scale = 10  # millimetres per lattice unit
    cells = {(x, y, z) for x, y in [(0, 1), (1, 0), (1, 1), (1, 2), (2, 1)]
             for z in range(5)}
    expected = set()
    for cell in cells:
        for axis in range(3):
            for sign in (-1, 1):
                other = list(cell)
                other[axis] += sign
                if tuple(other) not in cells:
                    origin = list(cell)
                    origin[axis] += int(sign == 1)
                    expected.add((axis, sign, tuple(scale * c for c in origin)))

    squares = defaultdict(list)
    edges = Counter()
    for rec in struct.iter_unpack("<12fH", model[84:]):
        normal = rec[:3]
        p, q, r = vertices = (rec[3:6], rec[6:9], rec[9:12])
        if any(t % scale for v in vertices for t in v):
            raise ValueError("Vertex off the 10 mm grid.")
        u = [b - a for a, b in zip(p, q)]
        v = [c - a for a, c in zip(p, r)]
        cross = tuple(u[(i + 1) % 3] * v[(i + 2) % 3] -
                      u[(i + 2) % 3] * v[(i + 1) % 3] for i in range(3))
        if cross != tuple(scale**2 * n for n in normal) or sum(map(abs, normal)) != 1:
            raise ValueError("Unexpected oriented triangle area or normal.")
        axis = next(i for i in range(3) if normal[i])
        origin = tuple(map(min, zip(*vertices)))
        if any(max(col) - min(col) != (0 if i == axis else scale)
               for i, col in enumerate(zip(*vertices))):
            raise ValueError("Triangle does not span one unit square.")
        squares[axis, normal[axis], origin].append(frozenset(vertices))
        edges.update(pairwise(vertices + (p,)))
    if set(squares) != expected:
        raise ValueError("The mesh boundary differs from the cross prism.")
    for pair in squares.values():
        if len(pair) != 2 or len(pair[0] | pair[1]) != 4:
            raise ValueError("A square has missing or duplicate corners.")
    if any(n != 1 or edges[b, a] != 1 for (a, b), n in edges.items()):
        raise ValueError("The mesh is open, overlapping or inconsistently oriented.")
    print(f"STL matches {len(expected)} outward unit squares in {count} triangles (10 mm grid).")


if __name__ == "__main__":
    check_stl()
