<div align="center">

<img src=".github/images/g0cad-header.png" alt="G0CAD" width="640"/>

### Open Source CAD/CAM that make line go up

*FreeCAD, without the waiting.*

[![License: LGPL-2.1](https://img.shields.io/badge/License-LGPL--2.1--or--later-blue.svg)](LICENSE)
[![File Format](https://img.shields.io/badge/.FCStd-100%25%20Compatible-brightgreen.svg)](#compatibility-and-credits)
[![OCCT](https://img.shields.io/badge/OCCT-7.6%20to%208.0-orange.svg)](#building)
[![Qt](https://img.shields.io/badge/Qt-6-41CD52.svg)](#building)

</div>

---

FreeCAD is largely unusable for CAM at scale. G0CAD fixes that.

- **~15-90x** faster toolpath generation
- **~2-3x** faster machine cycle time (`v0.2`)
- **2.5D and 3-axis** (non-undercut) CNC focus
- **100%** `.FCStd`-compatible with upstream FreeCAD

## Toolpath Speed (`v0.1.0`, now)

Use better algorithms and data structures. That's literally it.

- Adaptive rest-machining region: **52 min -> 9 min**
- 922k-command path thickening: **>30 min (hung) -> 92 s**
- 4-op 3D carving regen (with [g0pencamlib](https://github.com/Barjak/g0pencamlib)): **23 min -> 30 s** (bit-identical)
- Faster Sketcher, Part, Mesh, and viewport rendering

## Machine Time (`v0.2.0`, next)

Untangling from private shop configs now:

- First-class machine, cutter, collet, and fixture collision + force/deflection physics
- Chronological heightfield stock tracking & hard air-cut removal
- Rounded retracts, biarc fitting, strict Climb
- Headless `.ngc` Pre-Flight Verifier + 3D violation overlay + setup sheets
- 9 new 2.5D / 3-axis ops (`SpiralRough`, `FlatSlopeFinish`, `DraftedProfile`, `ConstantScallopContour`, `CornerRestFinish`, `TaperedTerrace`, `VerticalWallProfile`, `HoldDownCounterbore`, `EngraveStrokes`)

## Roadmap

- `v0.1.0` (now): complexity fixes, UI/viewport speedups, `cam_accel`, [g0pencamlib](https://github.com/Barjak/g0pencamlib)
- `v0.2.0` (next): decoupled heightfield CAM engine, 9 ops, Pre-Flight Verifier
- Later: parametric modeling that isn't hieroglyphics?

## Building

Linux (GCC / Clang) and macOS (AppleClang 17+), Qt 6, OCCT 7.6 to 8.0:

```bash
git clone --recurse-submodules https://github.com/Barjak/G0CAD.git
cmake -S G0CAD -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DFREECAD_QT_VERSION=6 \
  -DBUILD_GUI=ON -DBUILD_CAM=ON -DBUILD_TEST=ON
cmake --build build -j4
```

`Surface` & `Waterline` speedup: [g0pencamlib](https://github.com/Barjak/g0pencamlib)

## Speedup Table

| What | Complexity |
|---|---|
| `ElementMap` save | $O(k^D) \to O(V + E)$ |
| `Document` topo sort | $O(V^2) \to O(V + E)$ |
| `Sketcher` solver | $O(N^3) \to O(\text{nnz})$ |
| `Part` wire stitching | $O(E^3) \to O(E)$ |
| `Part` FaceMakers | $O(W^2) \to O(W \log W)$ |
| `Mesh` borders | $O(E^2) \to O(E)$ |
| `MeshPart` & surface PIP | $O(S \cdot E) \to O(S \cdot K_y)$ |
| `CAM` Adaptive | $O(K^3 V) \to O(K \log K \cdot V)$ |
| `CAM` libarea / offsets | $O(N^2) \to O(N \log N)$ |
| `CAM` TSP solver | $O(N^4) \to O(N \log N)$ |
| `CAM` Surface & Waterline | $\text{Minutes} \to \text{Seconds}$ |
| `CAM` Pocket / Vcarve / Geom | $O(N^3) \to O(N \log N)$ |
| Viewport & G-code inspector | $O(N^2) \to O(N)$ |

## Compatibility and Credits

100% `.FCStd`-compatible. LGPL-2.1-or-later, forked from [FreeCAD](https://github.com/FreeCAD/FreeCAD). Every `v0.1.0` commit is clean and bisect-safe; upstream is welcome to cherry-pick any of it.
