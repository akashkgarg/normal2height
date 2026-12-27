# normal2height

Recover a height (displacement) map from a tangent-space normal map, plus a few
helpers for going the other way.

Given a normal map, the tools solve for a height field `h(x, y)` whose gradient
matches the slopes encoded in the normals. The output is an 8-bit grayscale PNG
(normalised to the min/max of the solved heights, so absolute scale is not
preserved).

## Tools

| Binary    | Source         | What it does |
|-----------|----------------|--------------|
| `n2hgeo`  | `geomethod.cpp`| Normal -> height. Single-resolution solve, either a sparse **least squares** solve (`lsq`, default) or a Jacobi-style **iterative** relaxation (`iterative`). |
| `n2h`     | `main.cpp`     | Normal -> height. **Multigrid / pyramid** solver: solves a 4x4 version first, then repeatedly upsamples and refines (powers of two up to the image size, 100 relaxation sweeps per level). Uses an edge-aware weight mask so that sharp normal discontinuities do not get smeared. Optionally takes a user mask image. |
| `h2n`     | `h2n.cpp`      | Height -> normal (Sobel gradient). Useful for round-trip checks. |
| `h2mesh`  | `h2mesh.cpp`   | Height image -> quad-mesh Wavefront `.obj` for inspecting the result in 3D. |

`laplacian.h` contains the various solver kernels used by `n2h`
(`normalsToHeightFieldIterativeER` is the one currently in use; the rest are
earlier experiments).

## Building

Requirements: CMake >= 3.1, a C++17 compiler, and Qt 6 (Core + Gui). Eigen 3.4 is
downloaded automatically by `cmake/eigen.cmake` (FetchContent).

`CMakeLists.txt` points `Qt6_DIR` at `~/Qt/6.9.2/macos/lib/cmake/Qt6`; edit that
line (or pass `-DQt6_DIR=...`) to match your install.

```sh
mkdir -p build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j8
cd ..
```

This produces `n2h`, `n2hgeo`, `h2n` and `h2mesh` in `build/`.

## Usage

```sh
# Least squares (most accurate, slowest; memory/time grow quickly with size)
build/n2hgeo normal.png height.png

# Iterative relaxation
build/n2hgeo -m iterative --iter 10000 normal.png height.png

# Optional per-pixel weights (white = trust the normals, black = ignore)
build/n2hgeo --mask mask.png normal.png height.png

# Multigrid / pyramid solver (fast); optional mask goes in the middle
build/n2h normal.png height.png
build/n2h normal.png mask.png height.png

# Height -> normal map (-s: integer strength, larger = steeper normals)
build/h2n -s 4 height.png normal.png

# Height -> .obj mesh (-s: height scale, default 64)
build/h2mesh -s 64 height.png mesh.obj
```

Helper scripts:

* `compare.sh input_normal.png truth_height.png` - runs `n2hgeo`, and builds a
  montage (input / result / negated result / ground truth) in `build/`.
  Requires ImageMagick.
* `compare-normals.sh a.png b.png` - converts two height maps to normal maps with
  `h2n` and writes a diff + side-by-side montage (ImageMagick).

Notes and limitations:

* Input must be **square** for `n2h` (the pyramid assumes `width == height`).
* The normal map must use the **OpenGL convention (+Y / green up)**. DirectX-style
  maps (green down) produce garbage; invert the green channel first, e.g.
  `magick in.png -channel G -negate +channel in_gl.png` (see results below).
* Boundaries are treated as periodic in `n2hgeo`, so non-tiling maps can show a
  low-frequency bow across the image.

## Test results

All timings are from an Apple Silicon Mac, Release build, single run each.

### 1. Ground-truth test: `tests/erictest.png` (1024x1024)

`tests/erictest.png` is a normal map of a pebble surface and
`tests/erictest-truth.png` is the height map it was generated from. Because the
truth is available we can score each solver by the Pearson correlation between
the solved height and the truth (both normalised to zero mean / unit variance;
1.0 is perfect) and by RMSE of the z-scored images (lower is better).

The test normal map is DirectX-style, so the numbers below are for the input
with its green channel inverted. Without the inversion every method fails
(correlation 0.01 - 0.10), which is why the convention note above matters.

| Solver | Command | Time | Correlation | RMSE (z-score) |
|--------|---------|-----:|------------:|---------------:|
| Least squares | `n2hgeo` | 11.2 s | **0.928** | 0.379 |
| Iterative, 50k iters | `n2hgeo -m iterative --iter 50000` | 40.2 s | **0.930** | 0.375 |
| Iterative, 10k iters | `n2hgeo -m iterative --iter 10000` | 8.3 s | 0.826 | 0.590 |
| Pyramid | `n2h` | 1.5 s | 0.701 | 0.773 |
| Iterative, 1k iters | `n2hgeo -m iterative --iter 1000` | 1.1 s | 0.475 | 1.024 |
| Iterative, 100 iters | `n2hgeo -m iterative --iter 100` | 0.4 s | 0.197 | 1.267 |

![erictest results](docs/erictest-results.jpg)

Takeaways:

* Least squares is the accuracy reference. The plain iterative solver only
  catches up after tens of thousands of sweeps because low frequencies converge
  very slowly.
* The pyramid solver (`n2h`) recovers fine detail and edges much more crisply
  than the iterative solver at the same cost (1.5 s vs 1.1 s, correlation 0.70
  vs 0.48), but it loses some of the large-scale shape (the big central pebble
  is flatter than in the truth), so it is best when speed matters or when fine
  detail is the goal.

### 2. Real asset: `MI_Gloves_Black_Normal.png` (2048x2048)

`MI_Gloves_Black_Normal.png` is a glove normal map (OpenGL convention, so used
as-is). `build/n2h` takes **7.6 s** on it and reproduces
`MI_Gloves_Black_Height.png` byte-for-byte; that file is the committed output of
the tool, not an independent ground truth, so it works as a regression check
(`build/n2h MI_Gloves_Black_Normal.png out.png && cmp out.png MI_Gloves_Black_Height.png`)
rather than an accuracy score. For reference, `n2hgeo -m iterative --iter 2000` takes
8.7 s on the same input and correlates only 0.78 with the pyramid result.

The result was checked visually in Blender (`height-test.blend`) by applying
the same asset three ways: base colour only, normal mapped, and with the
recovered height used as a displacement map. The displacement-mapped version
reproduces the grip dots on the palm and the finger ribbing that the normal
map describes:

![glove comparison](docs/gloves-compare.jpg)

(Source renders live in `tests/BaseColor.png`, `tests/NormalMapped.png`,
`tests/DisplacementMapped.png`, and the combined `tests/Compare.png`.)

### 3. Hard-surface panels: `tests/panels/`

Qualitative tests on a variety of hard-surface normal maps (no ground truth).
All seven maps run to completion with both solvers (the 424x424 tugboat panel
takes 0.1 s with `n2h` / 1.0 s with `n2hgeo`; 1024x1024 maps take about 1.4 s /
11 s). Each row below is input, `n2hgeo` (lsq) and `n2h` (pyramid):

![panel results](docs/panels-results.jpg)

* `normal_map_raisen.png` (512x512): the sanity check for sign handling. The
  letters in "RAISED" come out bright (above the surface) and the letters in
  "SUNKEN" come out dark (below it) with both solvers.
* `panel.png`, `Panelnormal.png`, `Door_way_N.jpg`: flat plates, vents and rivets
  come out at plausible relative heights. LSQ gives stronger large-scale
  contrast, but also shows low-frequency drift/bowing on maps that are not
  tileable (most visible on `Panelnormal.png` and `Door_way_N.jpg`); the pyramid
  result is flatter overall and stays closer to a uniform mid-grey background.

### 4. Height -> normal round trip

`h2n` is a simple Sobel-based inverse. Running it on `erictest-truth.png`
gives a very flat-looking normal map at the default `-s 1` (the truth heights
are normalised to 0-1, so slopes are tiny). The mean angular error against the
(green-inverted) `erictest.png` is 34.5 deg at `-s 1`, 38.0 deg at `-s 8` and
53.6 deg at `-s 32`. The absolute scale of a height map recovered by these tools
is arbitrary, and the truth image is a smoothed 8-bit height map, so use `h2n`
for qualitative comparisons (as in `compare-normals.sh`) rather than as a metric.

## Reproducing the numbers

```sh
# DirectX -> OpenGL green channel
magick tests/erictest.png -channel G -negate +channel /tmp/erictest_gl.png

build/n2hgeo /tmp/erictest_gl.png /tmp/lsq.png
build/n2h    /tmp/erictest_gl.png /tmp/pyr.png

python3 - <<'EOF'
import numpy as np
from PIL import Image
z = lambda a: (a - a.mean()) / a.std()
gt = np.asarray(Image.open('tests/erictest-truth.png').convert('L'), float)
for n in ['lsq', 'pyr']:
    a = np.asarray(Image.open(f'/tmp/{n}.png').convert('L'), float)
    print(n, 'corr=%.4f' % (z(a) * z(gt)).mean())
EOF
```
