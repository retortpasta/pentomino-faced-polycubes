# The minimum volume of a polycube with pentomino faces

**Yusuke Saito** · Preprint · December 4, 2026

[Paper (PDF)](paper/main.pdf) · [日本語](README.ja.md) · [3D model (STL)](assets/cross-prism.stl)

How many unit cubes do you need to build a solid in which **every face has area five**? The minimum is **25**. Up to rigid motion the only minimizer is a five-layer prism over the five-square cross. It has two cross-shaped ends and twelve rectangular sides of size 1 × 5.

![An isometric view of the cross prism beside its two face shapes.](assets/cross-prism.png)

George Sicherman supplied this 25-cube construction for Erich Friedman's June 2014 *Math Magic* problem. The archive lists it as the smallest known example for the singleton set of face areas {5}. This preprint proves its optimality and uniqueness. [Original problem and construction](https://erich-friedman.github.io/mathmagic/0614.html)

## Why a smaller solid cannot work

A polycube is face-connected. A face is a maximal, edge-connected patch of exposed unit squares in one plane with the same outward normal. When we pass from one layer to the next, squares entering or leaving the cross-section form whole faces. Both changes are multiples of five, so every nonempty layer contains a multiple of five cubes. If consecutive layers both contain five, they share a square by connectivity. Their differences must therefore be zero, and the two layers coincide.

Suppose there were fewer than 25 cubes. The longest side of the bounding box would have at most four layers. If it had four, all four would have size five. If it had three, a layer would fit inside a 3 × 3 square, again forcing size five. A side of length at most two has too little room even for one layer of five. The only candidates would thus be prisms of length three or four. Each lateral face of such a prism has area divisible by its length, ruling out area five.

At volume 25 the paper treats the remaining possible bounding boxes and proves that only the cross prism attains equality. The classification uses small tables of planar sections that can be checked by hand. An independent exhaustive check, based on generating layers, is included below.

## Files and reproduction

| File | Use |
|---|---|
| [Proof and classification](paper/main.pdf) · [TeX source](paper/main.tex) | Minimum, equality cases and a bound for other uniform face areas |
| [STL model](assets/cross-prism.stl) | 30 × 30 × 50 mm when opened in millimetres, with 10 mm per cube |
| [Geometry certificate](verify.py) | Enumerates all relevant layer configurations up to volume 25 and counts the faces |
| [Mesh certificate](verify_model.py) | Checks the actual STL triangles against all 70 outward unit squares |
| [Figure and model source](assets/draw_prism.py) | Rebuilds the PDF/PNG illustration and the STL |

From the repository root, run the two certificates with Python 3.10 or later. Both use only the standard library.

```sh
python3 verify.py
python3 verify_model.py
```

To regenerate the illustration and model, run `python3 assets/draw_prism.py` with Matplotlib and NumPy installed. To build the paper, run `pdflatex main.tex` twice in `paper/`.

[MIT license for code](LICENSE) · [CC BY 4.0 for the paper, text, figure and model](LICENSE-docs)
