# Manifold API Guide

This guide shows how to do common jobs with Manifold 4.0 in C++, Python and JS. Each task has a short goal, an example in each language, the mistakes people hit most, and links to the rules behind them. The text uses C++ method names, such as `TrimByPlane`, and Python and JS use the same names in snake_case and camelCase, with a few exceptions listed in [Bindings side by side](#bindings-side-by-side).

The C++ examples run inside `main()`, with `<iostream>`, `manifold/manifold.h` and `manifold/cross_section.h` included and `using namespace manifold`. The JS examples are ManifoldCAD models, which delete their objects for you. If you use the `manifold-3d` npm package directly, call `.delete()` on every Manifold, CrossSection and ExecutionContext you make, as [Memory Management](https://github.com/elalish/manifold/blob/master/bindings/wasm/documents/bindings.md#memory-management) explains.

## Contents

- [Part 1: Manifold (3D)](#part-1-manifold-3d)
  - [1. Build a part from primitives and Booleans](#1-build-a-part-from-primitives-and-booleans)
  - [2. Load a mesh, edit it, save it](#2-load-a-mesh-edit-it-save-it)
  - [3. Keep colors, UVs and materials through Booleans](#3-keep-colors-uvs-and-materials-through-booleans) (to come)
  - [4. Round, smooth or refine](#4-round-smooth-or-refine) (to come)
  - [5. Deform with a function](#5-deform-with-a-function) (to come)
  - [6. Make a shape from a formula](#6-make-a-shape-from-a-formula) (to come)
  - [7. Cut, split and measure](#7-cut-split-and-measure) (to come)
  - [8. Handle failures](#8-handle-failures) (to come)
  - [9. Long operations with progress and cancel](#9-long-operations-with-progress-and-cancel) (to come)
  - [10. Make it fast](#10-make-it-fast) (to come)
- [Part 2: CrossSection (2D)](#part-2-crosssection-2d)
  - [1. Sketch a profile](#1-sketch-a-profile)
  - [2. Offset, round and clean up](#2-offset-round-and-clean-up) (to come)
  - [3. Go from 2D to 3D](#3-go-from-2d-to-3d) (to come)
  - [4. Go from 3D to 2D](#4-go-from-3d-to-2d) (to come)
  - [5. Deform and measure](#5-deform-and-measure) (to come)
  - [6. Triangulate polygons yourself](#6-triangulate-polygons-yourself) (to come)
- [Part 3: How it works](#part-3-how-it-works)
  - [Lazy evaluation](#lazy-evaluation)
  - [Errors](#errors)
  - [Empty input](#empty-input)
  - [Precision](#precision) (to come)
  - [Fill rule](#fill-rule) (to come)
  - [Mesh layout](#mesh-layout) (to come)
  - [IDs and runs](#ids-and-runs) (to come)
  - [Cancel semantics](#cancel-semantics) (to come)
  - [Callback buffers](#callback-buffers) (to come)
  - [Bindings side by side](#bindings-side-by-side) (to come)
- [Part 4: Reference links](#part-4-reference-links) (to come)

## Part 1: Manifold (3D)

A `Manifold` is a solid object, stored as a closed triangle mesh. Every operation gives either another closed mesh or an error.

### 1. Build a part from primitives and Booleans

Make a solid from simple shapes. Start with primitives such as cubes, spheres and cylinders, then join, cut or intersect them with Booleans.

**C++**

```cpp
// A cube with rounded corners and a hole through it.
Manifold box = Manifold::Cube({20, 20, 20}, true);
Manifold ball = Manifold::Sphere(13);
// Height 30, both radii 5, default quality, centered.
Manifold hole = Manifold::Cylinder(30, 5, 5, {}, true);
Manifold part = (box ^ ball) - hole;
std::cout << part.Volume() << "\n";
```

**Python**

```python
from manifold3d import Manifold

# A cube with rounded corners and a hole through it.
box = Manifold.cube((20, 20, 20), center=True)
ball = Manifold.sphere(13)
hole = Manifold.cylinder(30, 5, center=True)
part = (box ^ ball) - hole
print(part.volume())
```

**JS**

```js
import {Manifold} from 'manifold-cad/manifoldCAD';

// A cube with rounded corners and a hole through it.
const box = Manifold.cube([20, 20, 20], true);
// Height 30, both radii 5, default quality, centered.
const hole = Manifold.cylinder(30, 5, 5, {}, true);
const part = box.intersect(Manifold.sphere(13)).subtract(hole);
console.log(part.volume());
export default part;
```

In C++ and Python, `+` is union, `-` is difference and `^` is intersection. JS uses `add`, `subtract` and `intersect`.

Watch out for:

- `Cube` and `Cylinder` sit at the origin only when you pass `center`. By default `Cube` has a corner at the origin, and `Cylinder` stands on the XY plane. `Sphere` is always centered.
- Round shapes are polygons. By default their segment count grows with the radius, up to 36. Pass a `CircularQuality` to change it.
- Booleans and transforms run only when you ask for a result. So a NaN in a transform shows up at a later query, not at the transform.

See also: [Lazy evaluation](#lazy-evaluation), [Errors](#errors).

### 2. Load a mesh, edit it, save it

Turn your own triangle mesh into a Manifold, change it, and get a mesh back. The core library doesn't read or write common file formats, so your file library reads the file into arrays and Manifold works from those.

**C++**

```cpp
// A tetrahedron: four corners, and four triangles wound
// counterclockwise when seen from outside.
MeshGL mesh;
mesh.numProp = 3;
mesh.vertProperties = {0, 0, 0, 10, 0, 0, 0, 10, 0, 0, 0, 10};
mesh.triVerts = {0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3};

Manifold tet(mesh);
if (tet.Status() != Manifold::Error::NoError) {
  std::cerr << "Bad mesh: " << ToString(tet.Status()) << "\n";
  return 1;
}

// Cut off the corner at the origin, then get the result as a mesh.
MeshGL out = (tet - Manifold::Cube({4, 4, 4})).GetMeshGL();
std::cout << out.NumVert() << " verts, " << out.NumTri() << " triangles\n";
```

**Python**

```python
import numpy as np
from manifold3d import Manifold, Mesh

# A tetrahedron: four corners, and four triangles wound
# counterclockwise when seen from outside.
verts = np.array([[0, 0, 0], [10, 0, 0], [0, 10, 0], [0, 0, 10]], np.float32)
tris = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], np.uint32)

# Raises ManifoldError if the mesh isn't a closed solid.
tet = Manifold(Mesh(vert_properties=verts, tri_verts=tris))

# Cut off the corner at the origin, then get the result as a mesh.
out = (tet - Manifold.cube((4, 4, 4))).to_mesh()
print(len(out.vert_properties), "verts,", len(out.tri_verts), "triangles")
```

**JS**

```js
import {Manifold, Mesh} from 'manifold-cad/manifoldCAD';

// A tetrahedron: four corners, and four triangles wound
// counterclockwise when seen from outside.
const mesh = new Mesh({
  numProp: 3,
  vertProperties: new Float32Array([0, 0, 0, 10, 0, 0, 0, 10, 0, 0, 0, 10]),
  triVerts: new Uint32Array([0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3]),
});

// Throws ManifoldError if the mesh isn't a closed solid.
const tet = new Manifold(mesh);

// Cut off the corner at the origin, then get the result as a mesh.
const edited = tet.subtract(Manifold.cube([4, 4, 4]));
const out = edited.getMesh();
console.log(out.numVert, 'verts,', out.numTri, 'triangles');
export default edited;
```

To save the result, pass the output arrays to your file library. Each vertex has `numProp` values, and the first three are its position. Each triangle is three vertex indices.

Watch out for:

- The mesh must be a closed solid. Every edge joins exactly two triangles, and neighboring triangles wind the same way. Anything else fails with `NotManifold`.
- A mesh wound inside out, with every triangle clockwise from outside, is accepted and has negative volume.
- Some formats, such as STL, store each triangle's corners separately, so no two triangles share a vertex. `Merge()` returns a copy of the mesh with matching corners joined, so build the Manifold from that copy.
- `MeshGL` stores floats, and a Manifold built from it gets float precision. To keep doubles and the finest precision, use `MeshGL64` (`Mesh64` in Python and JS).

See also: [Errors](#errors), [Mesh layout](#mesh-layout), [Precision](#precision).

### 3. Keep colors, UVs and materials through Booleans

(to come)

### 4. Round, smooth or refine

(to come)

### 5. Deform with a function

(to come)

### 6. Make a shape from a formula

(to come)

### 7. Cut, split and measure

(to come)

### 8. Handle failures

(to come)

### 9. Long operations with progress and cancel

(to come)

### 10. Make it fast

(to come)

## Part 2: CrossSection (2D)

A `CrossSection` is a flat shape in the XY plane, made of closed polygons that don't overlap. You use it to draw profiles, then extrude or revolve them into a Manifold.

### 1. Sketch a profile

Make a 2D shape, such as the outline of a bracket. Build it from squares, circles and your own polygons, and combine them with Booleans.

**C++**

```cpp
// An L-shaped plate with a round hole.
SimplePolygon outline = {{0, 0}, {40, 0}, {40, 10}, {10, 10}, {10, 30}, {0, 30}};
CrossSection plate(outline);
CrossSection hole = CrossSection::Circle(3).Translate({25, 5});
CrossSection profile = plate - hole;
std::cout << profile.Area() << "\n";
```

**Python**

```python
from manifold3d import CrossSection

# An L-shaped plate with a round hole.
outline = [(0, 0), (40, 0), (40, 10), (10, 10), (10, 30), (0, 30)]
plate = CrossSection([outline])
hole = CrossSection.circle(3).translate((25, 5))
profile = plate - hole
print(profile.area())
```

**JS**

```js
import {CrossSection} from 'manifold-cad/manifoldCAD';

// An L-shaped plate with a round hole.
const outline = [[0, 0], [40, 0], [40, 10], [10, 10], [10, 30], [0, 30]];
const hole = CrossSection.circle(3).translate([25, 5]);
const profile = new CrossSection(outline).subtract(hole);
console.log(profile.area());
export default profile;
```

Watch out for:

- Direction matters. A counterclockwise contour adds area and a clockwise one cuts a hole, so a clockwise contour on its own gives nothing. For input from a tool that fills by another rule, such as OpenSCAD, use `EvenOdd` or `NonZero`.
- CrossSection has no error status. A bad size, such as a negative square or a zero radius, quietly gives an empty CrossSection.
- The Python constructor takes a list of contours, even for one contour. C++ and JS take one contour or a list.

See also: [Fill rule](#fill-rule), [Empty input](#empty-input).

### 2. Offset, round and clean up

(to come)

### 3. Go from 2D to 3D

(to come)

### 4. Go from 3D to 2D

(to come)

### 5. Deform and measure

(to come)

### 6. Triangulate polygons yourself

(to come)

## Part 3: How it works

These sections explain the rules the tasks depend on. For the details of each method, see the [reference docs](#part-4-reference-links).

### Lazy evaluation

Booleans and transforms don't compute anything when you call them. They record the operation and return right away. `WithContext` doesn't run anything either. Every other call runs the pending work first. That includes queries such as `Status` and `Volume`, and operations such as `Refine` and `Warp`.

So a long chain of Booleans costs nothing until you ask for a result. Manifold then batches the unions and intersections together. A Manifold keeps its result once it runs, so asking again doesn't repeat the work.

An error appears where the work happens, not where you made the call. A NaN passed to `Translate` shows up at the next query.

CrossSection transforms are lazy in the same way, but its Booleans run right away.

See also: [Errors](#errors), [Cancel semantics](#cancel-semantics).

### Errors

A failed constructor or operation gives a Manifold with no geometry and an error status. Later operations pass the status on, like NaN in arithmetic, so the error doesn't get lost.

- C++ never throws. Check `Status()`, and use `ToString(status)` for a message.
- Python raises `ManifoldError`, with the status in `.code`. A cancel raises `ManifoldCancelled`, a subclass.
- JS throws `ManifoldError`, with the status name in `code`.

In Python and JS, Booleans, transforms, `TrimByPlane`, `WithContext`, `Status` and CrossSection methods other than extrude and revolve never throw. Other calls that return Manifolds check their results, and queries check their inputs. No call runs pending work just to check it. So an error in a lazy result throws at the first call that checks it, usually a query. `Status` reads it without an exception.

In C++, `IsEmpty()` is true for an errored Manifold. In Python and JS it throws instead, so a bad input can't pass for "no overlap".

**C++**

```cpp
Manifold result = Manifold::Cube().Translate({NAN, 0, 0}) + Manifold::Sphere(1);
std::cout << ToString(result.Status()) << "\n";
```

**Python**

```python
from manifold3d import Manifold, ManifoldError

result = Manifold.cube().translate((float("nan"), 0, 0)) + Manifold.sphere(1)
try:
    result.volume()
except ManifoldError as e:
    print(e.code.name, e)
```

**JS**

```js
import {Manifold} from 'manifold-cad/manifoldCAD';

const result = Manifold.cube().translate([NaN, 0, 0]).add(Manifold.sphere(1));
console.log(result.status());
// Exporting result would throw, since it has an error.
export default Manifold.sphere(1);
```

For the list of statuses, see `Manifold::Error` in the reference.

See also: [Lazy evaluation](#lazy-evaluation), [Empty input](#empty-input).

### Empty input

Empty input gives empty output with no error. That covers an empty Manifold or CrossSection, a profile with no contours, and too few points for a hull. An invalid parameter gives `InvalidConstruction`, even when the input is empty. Invalid means non-finite, negative, or zero where size matters, such as an extrude height of 0, or a zero or non-finite plane normal for `Mirror`, `SplitByPlane` and `TrimByPlane`.

| Call | Result |
| --- | --- |
| Extrude an empty CrossSection to height 5 | empty, `NoError` |
| Extrude a square to height 0 | `InvalidConstruction` |
| `Cube` of size (0, 0, 0) | `InvalidConstruction` |
| `Hull` of two points | empty, `NoError` |

So a profile that shrinks to nothing gives an empty part, not an error. CrossSection has no status, so its constructors give an empty CrossSection for invalid parameters too.

See also: [Errors](#errors).

### Precision

(to come)

### Fill rule

(to come)

### Mesh layout

(to come)

### IDs and runs

(to come)

### Cancel semantics

(to come)

### Callback buffers

(to come)

### Bindings side by side

(to come)

## Part 4: Reference links

(to come)
