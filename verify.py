"""Classify polycubes of volume at most 25 with every face of area five.

Run with Python 3.10+. A face is a connected component of coplanar exposed
unit squares with the same outward normal, joined across full unit edges.
"""

from collections import Counter, defaultdict
from itertools import permutations, product


def neighbors(point):
    for axis in range(len(point)):
        for step in (-1, 1):
            yield point[:axis] + (point[axis] + step,) + point[axis + 1:]


def component_sizes(points):
    remaining = set(points)
    sizes = []
    while remaining:
        stack = [remaining.pop()]
        size = 0
        while stack:
            point = stack.pop()
            size += 1
            for other in neighbors(point):
                if other in remaining:
                    stack.append(other)
                    remaining.remove(other)
        sizes.append(size)
    return sizes


def face_areas(cubes):
    planes = defaultdict(set)
    for point in cubes:
        for axis in range(3):
            for sign in (-1, 1):
                other = point[:axis] + (point[axis] + sign,) + point[axis + 1:]
                if other not in cubes:
                    square = point[:axis] + point[axis + 1:]
                    planes[axis, sign, point[axis]].add(square)
    return sorted(area for squares in planes.values() for area in component_sizes(squares))


def pentomino_masks(side):
    """All plane placements of a connected five-cell set in the bounding square."""
    shapes = {frozenset({(x, y)}) for x, y in product(range(side), repeat=2)}
    for _ in range(4):
        shapes = {shape | {point} for shape in shapes for cell in shape
                  for point in neighbors(cell) if point not in shape
                  and all(0 <= t < side for t in point)}
    return sorted(sum(1 << (x * side + y) for x, y in shape) for shape in shapes)


def layer_sequences(side, masks):
    """Each yield has longest extent side. Transverse translations are retained."""
    for mask in masks:
        yield (mask,) * side
    if side != 4:
        return

    # Only volume 25 and longest extent four can have a ten-cell layer.
    # For each decomposition into disjoint pentominoes record the smaller
    # layers that can be adjacent to their ten-cell union.
    splits = defaultdict(list)
    for i, first in enumerate(masks):
        for second in masks[i + 1:]:
            if not first & second:
                splits[first | second].extend((first, second))
    for big, parts in splits.items():
        # At an end, the big layer itself must split into two exposed faces.
        coords = [(i // 4, i % 4) for i in range(16) if big & (1 << i)]
        if sorted(component_sizes(coords)) == [5, 5]:
            for mask in parts:
                yield (big, mask, mask, mask)
                yield (mask, mask, mask, big)
        for left in parts:
            for right in parts:
                yield (left, big, right, right)
                yield (left, left, big, right)


def canonical(cubes):
    """Identify translations and all 48 symmetries of the coordinate axes."""
    records = []
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            moved = [tuple(p[a] * s for a, s in zip(perm, signs)) for p in cubes]
            offset = tuple(map(min, zip(*moved)))
            records.append(tuple(sorted(tuple(t - u for t, u in zip(p, offset)) for p in moved)))
    return min(records)


def search():
    solutions = set()
    four_profiles = {}
    for side in range(1, 6):
        masks = pentomino_masks(side)
        layer_coords = {}
        transverse_counts = {}
        tested_margins = tested_faces = 0
        # Bits on the two sides at x=0 and y=0.
        left = (1 << side) - 1
        bottom = sum(1 << (x * side) for x in range(side))
        for layers in layer_sequences(side, masks):
            # A translation need only be tested once within the transverse square.
            common = 0
            for mask in layers:
                common |= mask
            if not (common & left and common & bottom):
                continue
            tested_margins += 1
            for mask in layers:
                if mask not in layer_coords:
                    coords = [(x, y) for x, y in product(range(side), repeat=2)
                              if mask & (1 << (x * side + y))]
                    layer_coords[mask] = coords
                    transverse_counts[mask] = tuple(
                        sum(p[axis] == i for p in coords)
                        for axis in range(2) for i in range(side))
            if any(sum(row) % 5 for row in zip(*(transverse_counts[m] for m in layers))):
                continue
            tested_faces += 1
            cubes = {(x, y, z) for z, mask in enumerate(layers) for x, y in layer_coords[mask]}
            areas = face_areas(cubes)
            if side == 4:
                four_profiles[canonical(cubes)] = tuple(sorted(Counter(areas).items()))
            if set(areas) == {5} and component_sizes(cubes) == [len(cubes)]:
                solutions.add(canonical(cubes))
        print(f"longest side {side}: {tested_margins} anchored candidates, "
              f"{tested_faces} pass transverse slice divisibility")
    expected_profiles = {
        ((1, 2), (2, 2), (5, 7), (10, 2), (15, 1)),
        ((1, 1), (2, 2), (5, 7), (6, 1), (10, 3)),
    }
    print("Longest-side-four congruence classes after slice tests:", len(four_profiles))
    for profile in sorted(four_profiles.values()):
        print("  face areas and multiplicities:", dict(profile))
    if len(four_profiles) != 2 or set(four_profiles.values()) != expected_profiles:
        raise AssertionError("Longest-side-four classifications differ")
    return solutions


def main():
    # The witness is the product of the five-cell planar cross and a five-cell line.
    cross = {(0, 1), (1, 0), (1, 1), (1, 2), (2, 1)}
    witness = {(x, y, z) for x, y in cross for z in range(5)}
    solutions = search()
    print("Congruence classes by volume:", dict(Counter(map(len, solutions))))
    print("Cross prism face areas:", dict(Counter(face_areas(witness))))
    if solutions != {canonical(witness)}:
        raise AssertionError("Unexpected classification")
    if face_areas(witness) != [5] * 14:
        raise AssertionError("Witness face areas differ")


if __name__ == '__main__':
    main()
