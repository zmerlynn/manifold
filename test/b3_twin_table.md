# THE TWIN TABLE - what a transform does to a pose, in both directions

## READ THIS FIRST: EVERY NUMBER BELOW IS A MEASUREMENT WITH A BASE, AND THE BASE IS OLD

**The tree has moved a long way past `7806b969`.** Since these readings were taken, fixes have
landed that move poses out of the failing half - the interior-collinear admission arm, the
anchor-and-endpoint repair, the coplanarity re-spelling, and the in-plane clip-end narrowing. At
`fc935804` the committed ledger reads dyadic 164, reflex 99 and contact 5, against 156, 92 and 4
when these tables were built. **So the pose NAMES below are still a good place to pick a witness,
and the COUNTS are history.**

**DO NOT RE-DERIVE THE COUNTS.** Characterising a population is banned without the owner's
say-so (2026-08-09): "a failing manifest can generate one failure or a thousand attributable to one
bug or a thousand", so a count taken inside the failure measures cascade rather than defects. The
committed per-pose ledger `test/b3_pose_ledger.txt` is the live answer to which shapes pass, one
bit each. **This file's job is to say which transform moves which named pose** - that is what a
dissection needs, and it does not go stale the way a total does.

**And the vocabulary here predates a ruling.** Where this file says a pose "refuses" or
"declines", read it as **at least one internal assertion failed**. The operator never chooses to
give up: nine checks either hold or they do not.

---

THE REFUSING HALF was measured at `25e69563` by `cru-twin-hunter` and
RE-MEASURED BYTE-IDENTICAL at `3748eb36` after a rebase and again at `7806b969`
by `cru-totality-sweep` - every line of it, all three times.

THE RESOLVING HALF was measured at `7806b969` by `cru-totality-sweep` and is
new: until then the sweep looked only at poses that ALREADY REFUSED.

Release, with `MANIFOLD_TEST=ON`, `MANIFOLD_PAR=OFF`, `MANIFOLD_DEBUG=OFF`,
`MANIFOLD_ASSERT=OFF` and `MANIFOLD_CBIND=OFF` all stated explicitly (both of
those switches default OFF). Reproduce with

```text
B3_TWIN_FULL_SWEEP=1 ./build/test/b3_twin_hunter_test --gtest_filter=*FullSweep*
B3_TWIN_TOTALITY=1   ./build/test/b3_twin_hunter_test --gtest_filter=*TotalitySweep*
B3_TWIN_OCTAVES=1    ./build/test/b3_twin_hunter_test --gtest_filter=*OctaveLadder*
```

which are 16.1 s / 24 MB, 22.7 s / 23 MB and 13.4 s / 23 MB of peak RSS, or
point the tool at ONE pose with `B3_TWIN_POSE=<name>` (either sweep). The tool
is `test/b3_twin_hunter.h`; the pinned subset that runs on every gate is in
`test/b3_twin_hunter_test.cpp` and is 0.63 s.

## THE TWO DIRECTIONS, AND WHY THE SECOND ONE TOOK A YEAR TO ASK

`TheFullSweepOverEveryRefusingPose` opens with `if (probe.resolved) continue;`.
Every move it can observe is refused -> resolved, so it is STRUCTURALLY
INCAPABLE of seeing a pose that resolves today and stops resolving under a
transform. The other 1,167 poses had never been swept at all.

**THE CONTRACT SPLITS BY TRANSFORM (owner, 2026-08-09).** A translation does
NOT have to produce the same object: at a large enough shift binary64 rounding
destroys the geometry and a different solid is the honest outcome. What it may
not do is REFUSE.

| transform | same solid? | must answer? |
|---|---|---|
| exact isometry, EXACT translation, part reordering | **YES** - it is a twin | YES |
| ROUNDING translation | **NO** - the input genuinely changed | **YES** |
| nudge (the control) | no | YES |

**AND THERE ARE FOUR OUTCOMES, NOT TWO.** Keeping them apart is the whole
deliverable - a sweep that filed an unconstructible input as a refusal would
MANUFACTURE defects, and one that filed a refusal as an unconstructible input
would HIDE them.

| outcome | what it means | how it is told apart, at the code |
|---|---|---|
| RESOLVES | an answer came out | `RemoveOverlaps3D` returned with `resolved` |
| REFUSES | **a totality defect** | it returned with `resolved == false` |
| THE INPUT NEVER REACHED US | not our failure | measured BEFORE the call, in `MeasureInput`: `\|coord\| <= 2^100` fails (`out-of-domain`), or `Impl::status_ != NoError` (`rejected`), or `NumTri() == 0` after the constructor's own cleanup (`erased`), or `!IsManifold()` (`not-manifold`) |
| DOES NOT RETURN | worse than a refusal | not observable in-process; the sweep prints a flushed `PROGRESS` line per pose, so a run under a bounded timeout names the pose that never comes back, and `B3_TWIN_START` restarts past it. There is no list of known hangs to skip - the population is ZERO and a registry of nothing asserts nothing |

`sameComplexAsBase` is the fifth reading and it stops the counts being
overstated: an EXACTLY translated pose can still be handed over DECIMATED,
because `Impl`'s MeshGL constructor runs `CleanupTopology` and
`RemoveDegenerates` against a `tolerance_` derived from `bBox_.Scale()` - the
ABSOLUTE largest coordinate. An exact stop with the same complex is the
strongest witness there is; one without it is counted apart.

## WHY THIS FILE EXISTS

A TWIN is two inputs differing by something that CANNOT matter - a mirror, an
exact integer translation, a rotation, a reordering of the parts - with
DIFFERENT answers. It removes the explanation space: no property of the
geometry can explain the difference, so the difference is in the code, and the
work becomes "find where the two runs first diverge". On 2026-08-08 three lanes
picked their entry point that way and all three landed a fix, and each spent a
large part of its budget building the twin by hand first. THIS TABLE IS THAT
STEP, DONE ONCE. Pick a pose that already has a twin.

## THE REFUSING DIRECTION - 21 transforms, per pose

- **12 ISOMETRIES**: `mirror.x/y/z`, `point`, `half.x/y/z`, `quarter.x/y/z`,
  `cycle` (120 degrees about `(1,1,1)`), `swap.xy` (a mirror through `x = y`).
  Every one is a SIGNED PERMUTATION of the coordinates, so it and its inverse
  are EXACT in binary64 for every input, at every scale.
- **5 EXACT INTEGER TRANSLATIONS**: `shift.unit` `(1,1,1)`, `shift.7311`
  `(-7,3,11)` (`cru-translation-flip`'s own witness), `shift.64`, `shift.4k`,
  `shift.1m` up to `2^20`. Each is labelled EXACT or ROUNDING per pose by a
  2Sum on the addition - a shift that ROUNDS has changed the input and proves
  nothing.
- **2 PART REORDERINGS**: nothing geometric changes at all.
- **2 NUDGES**: every part but the first moved by `2^-20`, so the coincidence
  is no longer exact. THIS IS A CONTROL, NOT A TWIN - it changes the input on
  purpose - and it is counted separately.

The twin is always built from THE POSE'S OWN PARTS, never by pairing two family
members: `cru-mirror-asymmetry` found the reflex family's mirror arm congruent
as a SOLID and not as a MESH (16 of 36 triangles differ), which silently
confounds the diff.

## THE THREE-WAY VERDICT

| verdict | meaning |
|---|---|
| `resolved` moved | THE TWIN. A totality defect: the same solid, two answers. |
| SOLID moved | the worst case there is - two different enclosed solids. |
| mesh only | a different TRIANGULATION. **FINE under the contract** - equivariance is of the SOLID, not the mesh - and reporting it as a defect would bury the other two. |

## THE ANSWER FOR THE REFUSING POSES AT `25e69563`, UNMOVED AT `7806b969`

**490 refusing poses across the seven families. 35 HAVE A TWIN. 455 DO NOT,
and 96 of those are inert under every one of the 21 transforms.**

**RE-RUN AT `350c909d` BY `cru-hang-land`: `refusing=480 withTwin=35
noTwin=445 solidMovers=0 nudgeOnly=347 inert=96`.** The ten that stopped
refusing are the nine reflex poses and the one contact pose that
`cru-b-partner` and `cru-b-partner-trim` made resolve, and they all came out
of the no-twin nudge bucket. `withTwin` and `inert` did not move at all, and
`solidMovers` is still zero. The per-pose tables below are the `7806b969`
reading and are NOT re-derived here - ten of their no-twin entries have since
started resolving, so read them as that lane's record.

| family | poses | refusing | with a twin |
|---|---:|---:|---:|
| RANDOM | 750 | 0 | - |
| DYADIC | 338 | 182 | 9 |
| CAVITY | 120 | 0 | - |
| REFLEX | 344 | 261 | 21 |
| CONTACT | 6 | 2 | 0 |
| COPLANAR-ADVERSARY | 75 | 37 | 5 |
| ULP-LADDER | 24 | 8 | 0 |
| **total** | **1,657** | **490** | **35** |

**NOT ONE TRANSFORM MOVED THE SOLID, ANYWHERE.** 0 of 490 poses, over all 21
transforms. That is the loud bucket and it is empty, and the arm that would
report it is fired by its own falsifier in
`TheSolidMovedVerdictFiresOnBothOfItsRoutes` - a count of zero from a check
that cannot fire is worth nothing.

**NOT ONE OF THE 35 TWINS RESOLVES TO A WRONG SOLID.** Every twin's resolving
side matches its own truth (`wrong=0` in all 35), so each pair really is one
solid with two answers rather than two different answers to two questions.

**NO EXACT TRANSLATION MOVED `resolved` ANYWHERE IN THE POPULATION.** Every
shift that flipped an answer is labelled `(rounds)` - it moved the input.
`cru-translation-flip`'s fix holds over all 490 refusing poses and not only
over the pose that found it. Same for the part order: 21 transforms x 490
poses, and a reordering never changed anything at all.

**THE MESH-ONLY BUCKET IS 72 POSES AND EVERY ENTRY IN IT IS A ROUNDING SHIFT.**
No isometry, no exact shift and no reordering ever changed even the
TRIANGULATION on a pose whose `resolved` did not move: the emitted complex
comes back bit for bit under all 12 isometries. The 72 are `reflex.ell.*`,
whose part is a boolean UNION of two cubes, so its vertices are constructed and
an integer shift re-rounds them - a genuinely different mesh by an ulp.

**AND THE BIGGEST SINGLE READING IS IN THE NO-TWIN BUCKET: 357 of the 455
REFUSALS RESOLVE WHEN THE COINCIDENCE IS BROKEN.** No transform that cannot
matter moves them, and a `2^-20` nudge of one part does. Those refusals are
about the exact coincidence itself, not about orientation or address, so a
dissection that starts by hunting a frame will find nothing there.
## THE 35 POSES THAT HAVE A TWIN

`twin transforms` lists ONLY the exact, cannot-matter ones. A nudge that
flips the same pose is in the `nudge` column instead - it changed the
input, so it is a control and not a twin.

| pose | tri | volume | twin transforms | nudge flips | first twin -> |
|---|---:|---:|---|---:|---|
| `dyadic.28` | 24 | 16 | `quarter.y` `quarter.z` `swap.xy` | 1 | quarter.y res=1 tri=28 vol=14.125 wrong=0 |
| `dyadic.29` | 24 | 16 | `quarter.y` `quarter.z` `swap.xy` | 1 | quarter.y res=1 tri=28 vol=14.5 wrong=0 |
| `dyadic.32` | 24 | 16 | `quarter.y` `quarter.z` `swap.xy` | 1 | quarter.y res=1 tri=28 vol=14.5 wrong=0 |
| `dyadic.34` | 24 | 16 | `quarter.y` `quarter.z` `swap.xy` | 1 | quarter.y res=1 tri=28 vol=15 wrong=0 |
| `dyadic.37` | 24 | 16 | `quarter.y` `quarter.z` `swap.xy` | 1 | quarter.y res=1 tri=28 vol=15.25 wrong=0 |
| `dyadic.38` | 24 | 16 | `quarter.y` `quarter.z` `swap.xy` | 1 | quarter.y res=1 tri=28 vol=15.375 wrong=0 |
| `dyadic.78` | 36 | 24 | `mirror.z` `point` `half.x` `half.y` `quarter.x` `quarter.y` `cycle` | 2 | mirror.z res=1 tri=64 vol=20.7188 wrong=0 |
| `dyadic.84` | 36 | 24 | `mirror.y` `point` `half.x` `half.z` | 1 | mirror.y res=1 tri=64 vol=22.4062 wrong=0 |
| `dyadic.123` | 36 | 24 | `mirror.y` `point` `half.x` `half.z` | 1 | mirror.y res=1 tri=64 vol=20.25 wrong=0 |
| `reflex.notch.0` | 36 | 64 | `mirror.x` `point` `half.y` `quarter.z` | 1 | mirror.x res=1 tri=24 vol=56 wrong=0 |
| `reflex.notch.4` | 36 | 64 | `mirror.x` `point` `half.y` `quarter.y` `quarter.z` `cycle` | 1 | mirror.x res=1 tri=24 vol=56 wrong=0 |
| `reflex.notch.5` | 36 | 64 | `half.z` | 1 | half.z res=1 tri=24 vol=56 wrong=0 |
| `reflex.notch.10` | 36 | 64 | `half.z` | 1 | half.z res=1 tri=24 vol=56 wrong=0 |
| `reflex.notch.15` | 36 | 64 | `half.z` | 1 | half.z res=1 tri=24 vol=56 wrong=0 |
| `reflex.notch.20` | 36 | 64 | `half.y` | 1 | half.y res=1 tri=24 vol=56 wrong=0 |
| `reflex.notch.100` | 36 | 64 | `half.x` | 1 | half.x res=1 tri=24 vol=56 wrong=0 |
| `reflex.ell.37` | 40 | 32 | `mirror.y` `mirror.z` `point` `half.y` `quarter.x` `cycle` `swap.xy` | 2 | mirror.y res=1 tri=50 vol=28.5 wrong=0 |
| `reflex.ell.47` | 40 | 32 | `quarter.y` | 1 | quarter.y res=1 tri=46 vol=29 wrong=0 |
| `reflex.ell.56` | 40 | 32 | `mirror.x` `mirror.z` `half.x` `half.z` `quarter.y` `quarter.z` `swap.xy` | 2 | mirror.x res=1 tri=50 vol=26.75 wrong=0 |
| `reflex.ell.62` | 40 | 32 | `mirror.x` `mirror.z` `quarter.y` `swap.xy` | 2 | mirror.x res=1 tri=50 vol=29 wrong=0 |
| `reflex.ell.71` | 40 | 32 | `mirror.y` `mirror.z` `point` `half.y` | 1 | mirror.y res=1 tri=46 vol=29 wrong=0 |
| `reflex.ell.73` | 40 | 32 | `quarter.y` | 1 | quarter.y res=1 tri=46 vol=31 wrong=0 |
| `reflex.ell.86` | 40 | 32 | `quarter.x` `cycle` | 2 | quarter.x res=1 tri=52 vol=28.25 wrong=0 |
| `reflex.ell.113` | 40 | 32 | `quarter.z` `cycle` `swap.xy` | 1 | quarter.z res=1 tri=46 vol=31 wrong=0 |
| `reflex.ell.117` | 40 | 32 | `quarter.z` `cycle` `swap.xy` | 1 | quarter.z res=1 tri=46 vol=31 wrong=0 |
| `reflex.mirror.24` | 36 | 64 | `mirror.x` `cycle` | 1 | mirror.x res=1 tri=24 vol=56 wrong=0 |
| `reflex.mirror.30` | 36 | 64 | `mirror.z` `point` `half.x` `half.y` | 2 | mirror.z res=1 tri=32 vol=60.5 wrong=0 |
| `reflex.mirror.35` | 36 | 64 | `mirror.z` `point` `half.x` `half.y` | 2 | mirror.z res=1 tri=32 vol=59 wrong=0 |
| `reflex.mirror.55` | 36 | 64 | `mirror.z` `point` `half.x` `half.y` | 2 | mirror.z res=1 tri=32 vol=59 wrong=0 |
| `reflex.mirror.104` | 36 | 64 | `quarter.y` `quarter.z` `cycle` | 1 | quarter.y res=1 tri=24 vol=56 wrong=0 |
| `cop.segend.z` | 36 | 96 | `quarter.y` | 2 | quarter.y res=1 tri=60 vol=84 wrong=0 |
| `cop.segend.x` | 36 | 96 | `quarter.x` `cycle` | 2 | quarter.x res=1 tri=60 vol=84 wrong=0 |
| `cop.segend.zm` | 36 | 96 | `quarter.y` | 2 | quarter.y res=1 tri=60 vol=84 wrong=0 |
| `cop.tee.through.z` | 24 | 56 | `mirror.z` `point` `half.x` `half.y` `quarter.x` | 2 | mirror.z res=1 tri=36 vol=48 wrong=0 |
| `cop.tee.through.x` | 24 | 56 | `quarter.y` `quarter.z` `cycle` `swap.xy` | 1 | quarter.y res=1 tri=36 vol=48 wrong=0 |

## THE 357 REFUSALS WITH NO TWIN THAT THE NUDGE MOVES

No transform that cannot matter changes the answer, and breaking the
coincidence does. The refusal is ABOUT the exact coincidence, not about
orientation or address.

**dyadic (94)**

```text
dyadic.1 dyadic.2 dyadic.4 dyadic.5 dyadic.7 dyadic.8 dyadic.9 dyadic.10
dyadic.11 dyadic.13 dyadic.14 dyadic.16 dyadic.17 dyadic.19 dyadic.20
dyadic.21 dyadic.22 dyadic.23 dyadic.25 dyadic.26 dyadic.27 dyadic.31
dyadic.33 dyadic.35 dyadic.36 dyadic.39 dyadic.46 dyadic.47 dyadic.48
dyadic.49 dyadic.50 dyadic.55 dyadic.60 dyadic.65 dyadic.70 dyadic.75
dyadic.87 dyadic.91 dyadic.92 dyadic.93 dyadic.94 dyadic.95 dyadic.99
dyadic.100 dyadic.105 dyadic.110 dyadic.111 dyadic.115 dyadic.126 dyadic.136
dyadic.137 dyadic.139 dyadic.140 dyadic.144 dyadic.145 dyadic.155 dyadic.156
dyadic.162 dyadic.165 dyadic.174 dyadic.177 dyadic.181 dyadic.182 dyadic.184
dyadic.185 dyadic.190 dyadic.210 dyadic.216 dyadic.222 dyadic.226 dyadic.227
dyadic.230 dyadic.235 dyadic.255 dyadic.258 dyadic.261 dyadic.264 dyadic.267
dyadic.271 dyadic.275 dyadic.279 dyadic.297 dyadic.306 dyadic.312 dyadic.324
dyadic.336 dyadic.348 dyadic.357 dyadic.369 dyadic.381 dyadic.387 dyadic.393
dyadic.396 dyadic.399
```

**reflex (240)**

```text
reflex.notch.1 reflex.notch.2 reflex.notch.3 reflex.notch.6 reflex.notch.7
reflex.notch.8 reflex.notch.9 reflex.notch.11 reflex.notch.12
reflex.notch.13 reflex.notch.14 reflex.notch.16 reflex.notch.17
reflex.notch.18 reflex.notch.19 reflex.notch.21 reflex.notch.22
reflex.notch.23 reflex.notch.24 reflex.notch.25 reflex.notch.26
reflex.notch.27 reflex.notch.28 reflex.notch.29 reflex.notch.30
reflex.notch.34 reflex.notch.35 reflex.notch.39 reflex.notch.40
reflex.notch.44 reflex.notch.45 reflex.notch.46 reflex.notch.47
reflex.notch.48 reflex.notch.49 reflex.notch.50 reflex.notch.51
reflex.notch.52 reflex.notch.53 reflex.notch.54 reflex.notch.55
reflex.notch.59 reflex.notch.60 reflex.notch.64 reflex.notch.65
reflex.notch.70 reflex.notch.71 reflex.notch.72 reflex.notch.73
reflex.notch.74 reflex.notch.75 reflex.notch.76 reflex.notch.77
reflex.notch.78 reflex.notch.79 reflex.notch.80 reflex.notch.84
reflex.notch.85 reflex.notch.90 reflex.notch.95 reflex.notch.96
reflex.notch.97 reflex.notch.98 reflex.notch.99 reflex.notch.101
reflex.notch.102 reflex.notch.103 reflex.notch.104 reflex.notch.105
reflex.notch.106 reflex.notch.107 reflex.notch.108 reflex.notch.109
reflex.notch.110 reflex.notch.111 reflex.notch.112 reflex.notch.113
reflex.notch.114 reflex.notch.115 reflex.notch.116 reflex.notch.117
reflex.notch.118 reflex.notch.119 reflex.notch.120 reflex.notch.121
reflex.notch.122 reflex.notch.123 reflex.ell.0 reflex.ell.1 reflex.ell.2
reflex.ell.3 reflex.ell.5 reflex.ell.6 reflex.ell.7 reflex.ell.8
reflex.ell.10 reflex.ell.11 reflex.ell.12 reflex.ell.13 reflex.ell.15
reflex.ell.16 reflex.ell.17 reflex.ell.18 reflex.ell.20 reflex.ell.21
reflex.ell.22 reflex.ell.23 reflex.ell.25 reflex.ell.26 reflex.ell.27
reflex.ell.28 reflex.ell.30 reflex.ell.35 reflex.ell.40 reflex.ell.45
reflex.ell.46 reflex.ell.48 reflex.ell.50 reflex.ell.51 reflex.ell.52
reflex.ell.53 reflex.ell.55 reflex.ell.60 reflex.ell.65 reflex.ell.70
reflex.ell.72 reflex.ell.75 reflex.ell.76 reflex.ell.77 reflex.ell.78
reflex.ell.80 reflex.ell.85 reflex.ell.90 reflex.ell.95 reflex.ell.96
reflex.ell.98 reflex.ell.100 reflex.ell.101 reflex.ell.102 reflex.ell.103
reflex.ell.105 reflex.ell.106 reflex.ell.107 reflex.ell.108 reflex.ell.110
reflex.ell.111 reflex.ell.112 reflex.ell.115 reflex.ell.116 reflex.ell.118
reflex.mirror.1 reflex.mirror.2 reflex.mirror.3 reflex.mirror.4
reflex.mirror.5 reflex.mirror.6 reflex.mirror.7 reflex.mirror.8
reflex.mirror.9 reflex.mirror.10 reflex.mirror.11 reflex.mirror.12
reflex.mirror.13 reflex.mirror.14 reflex.mirror.15 reflex.mirror.16
reflex.mirror.17 reflex.mirror.18 reflex.mirror.19 reflex.mirror.20
reflex.mirror.21 reflex.mirror.22 reflex.mirror.23 reflex.mirror.25
reflex.mirror.26 reflex.mirror.27 reflex.mirror.28 reflex.mirror.29
reflex.mirror.34 reflex.mirror.39 reflex.mirror.40 reflex.mirror.44
reflex.mirror.45 reflex.mirror.46 reflex.mirror.47 reflex.mirror.48
reflex.mirror.49 reflex.mirror.50 reflex.mirror.51 reflex.mirror.52
reflex.mirror.53 reflex.mirror.54 reflex.mirror.59 reflex.mirror.60
reflex.mirror.64 reflex.mirror.65 reflex.mirror.69 reflex.mirror.70
reflex.mirror.71 reflex.mirror.72 reflex.mirror.73 reflex.mirror.74
reflex.mirror.75 reflex.mirror.76 reflex.mirror.77 reflex.mirror.78
reflex.mirror.79 reflex.mirror.80 reflex.mirror.84 reflex.mirror.85
reflex.mirror.89 reflex.mirror.90 reflex.mirror.94 reflex.mirror.95
reflex.mirror.96 reflex.mirror.97 reflex.mirror.98 reflex.mirror.99
reflex.mirror.100 reflex.mirror.101 reflex.mirror.102 reflex.mirror.103
reflex.mirror.105 reflex.mirror.106 reflex.mirror.107 reflex.mirror.108
reflex.mirror.109 reflex.mirror.110 reflex.mirror.111 reflex.mirror.112
reflex.mirror.113 reflex.mirror.114 reflex.mirror.115 reflex.mirror.116
reflex.mirror.117 reflex.mirror.118 reflex.mirror.119 reflex.mirror.121
reflex.mirror.122 reflex.mirror.123
```

**adversary (22)**

```text
cop.three.face.z cop.three.face.x cop.three.face.y cop.three.face.zm
cop.three.cross.z cop.three.cross.zm cop.four.stack.zm cop.hole.z cop.hole.x
cop.hole.y cop.hole.zm cop.hole.n cop.split.z cop.split.x cop.split.y
cop.split.zm cop.split.n cop.diag.flush.z cop.diag.flush.x cop.diag.flush.y
cop.slab.cross.x cop.slab.cross.y
```

**contact (1)**

```text
tee.corner
```

## THE 98 REFUSALS NOTHING IN THE SWEEP MOVES

Not an isometry, not an exact shift, not a reordering, and not the nudge.
96 of them are INERT - no verdict at all moved, including the mesh. The
other two are `ulpladder.cluster.e60.k3` and `.k16`, whose only movement
is a triangulation change under `shift.64`, which ROUNDS at `2^60`.

**dyadic (79)**

```text
dyadic.0 dyadic.3 dyadic.6 dyadic.12 dyadic.15 dyadic.18 dyadic.24 dyadic.30
dyadic.45 dyadic.51 dyadic.54 dyadic.57 dyadic.63 dyadic.66 dyadic.69
dyadic.81 dyadic.90 dyadic.96 dyadic.102 dyadic.108 dyadic.114 dyadic.117
dyadic.120 dyadic.132 dyadic.135 dyadic.138 dyadic.141 dyadic.147 dyadic.150
dyadic.153 dyadic.159 dyadic.168 dyadic.171 dyadic.180 dyadic.183 dyadic.186
dyadic.189 dyadic.192 dyadic.195 dyadic.198 dyadic.201 dyadic.204 dyadic.219
dyadic.225 dyadic.228 dyadic.231 dyadic.234 dyadic.237 dyadic.240 dyadic.243
dyadic.246 dyadic.249 dyadic.252 dyadic.270 dyadic.273 dyadic.276 dyadic.282
dyadic.285 dyadic.288 dyadic.291 dyadic.294 dyadic.300 dyadic.303 dyadic.315
dyadic.318 dyadic.321 dyadic.327 dyadic.330 dyadic.333 dyadic.339 dyadic.342
dyadic.345 dyadic.351 dyadic.354 dyadic.366 dyadic.372 dyadic.378 dyadic.384
dyadic.402
```

**adversary (10)**

```text
cop.three.cross.x cop.three.cross.y cop.four.stack.z cop.four.stack.x
cop.four.stack.y cop.stair.z cop.stair.x cop.stair.y cop.stair.zm
cop.diag.flush.zm
```

**ulpladder (8)**

```text
ulpladder.cluster.e0.k3 ulpladder.cluster.e0.k16 ulpladder.cluster.e20.k3
ulpladder.cluster.e20.k16 ulpladder.cluster.e60.k3 ulpladder.cluster.e60.k16
ulpladder.cluster.e99.k3 ulpladder.cluster.e99.k16
```

**contact (1)**

```text
nest.plus.cross
```


# THE RESOLVING DIRECTION - what makes a pose STOP answering

RE-MEASURED AT `350c909d` by `cru-hang-land`, over all **1,177** poses that
RESOLVE at base, against the 21 default transforms plus EIGHT OCTAVE SHIFTS -
`2^30`, `2^37`, `2^38`, `2^39`, `2^41`, `2^44`, `2^52`, `2^99`. The old sweep's
translations stopped at `2^20`; the declared input domain is `|coord| <= 2^100`,
so eighty octaves had never been asked.

**THE DENOMINATOR MOVED AND IT IS NOT THIS LANE'S DOING.** `cru-totality-sweep`
read 1,167 at `7806b969`. `cru-b-partner` and `cru-b-partner-trim` then made
NINE more reflex poses and ONE more contact pose resolve at base (REFLEX
83 -> 92, CONTACT 4 -> 5), so the resolving population is ten larger and the
refusing one ten smaller. Every row below is a fresh reading, not the old one
adjusted.

## THE HEADLINE: 187 OF 1,177 RESOLVING POSES STOP RESOLVING

| family | resolving | STOP | exact | ...of those, same complex | rounding | nudge | never returns | solid moved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| RANDOM | 750 | 78 | 3 | 3 | 75 | 0 | 0 | 439 |
| DYADIC | 156 | **26** | 26 | 26 | 0 | 0 | 0 | 149 |
| CAVITY | 120 | **0** | 0 | 0 | 0 | 0 | 0 | 23 |
| REFLEX | 92 | **56** | 50 | 19 | 8 | 7 | 0 | 62 |
| CONTACT | 5 | 2 | 2 | 2 | 0 | 0 | 0 | 1 |
| COPLANAR-ADVERSARY | 38 | 9 | 6 | 6 | 0 | 3 | 0 | 23 |
| ULP-LADDER | 16 | **16** | 1 | 1 | 16 | 0 | 0 | 0 |
| **total** | **1,177** | **187** | **88** | **57** | **99** | **10** | **0** | **697** |

A pose can be stopped by more than one kind, so the four kind columns do not
sum to `STOP`. CAVITY is the only family with a clean sheet.

**THE "NEVER RETURNS" COLUMN IS ZERO, AND IT IS ZERO BECAUSE EVERY POSE RAN.**
`random.tet.33` used to be SKIPPED by this sweep - a pose that hangs emits no
line, so the sweep's skip list stepped past it and its stops were never
counted.
The non-termination is fixed (`.claude/lane-reports/cru-hang-notebook.md`), the
pose is swept like any other, and RANDOM's row counts it: 77 -> 78 stopped,
2 -> 3 exact, 438 -> 439 solid moved. Read the column as "the sweep skipped
nothing", because that is all it can say - it counts entries in a
hand-maintained list, so with an empty list it is 0 by construction. The claim
with content is the one beside it: **all 1,177 poses ran to completion, 23.2 s
in Release under a bounded timeout.**

**WHAT IT WAS.** `random.tet.33` resolves at base and FIVE of the twelve
isometries - `mirror.y`, `half.z`, `quarter.x`, `cycle`, `swap.xy` - made
`RemoveOverlaps3D` run forever on an EIGHT-TRIANGLE input that is in domain,
manifold, and the same complex as the base one. The loop was
`Manifold::Impl::ForVert` (`src/impl.h:271-274`) under `SplitPinchedVerts`,
walking a vertex fan that does not close. It was PRE-EXISTING and invisible
only because the refusing sweep never reaches a resolving pose.

**AND IT STILL STOPS UNDER FIVE OTHER ISOMETRIES** - `mirror.z`, `point`,
`half.x`, `half.y`, `quarter.y` - which is a REFUSAL, not a hang, and is the
ordinary exact-isometry defect the row above counts.

**57 POSES STOP UNDER A TRANSFORM THAT CHANGED NOTHING WHATEVER** - an exact
isometry, an exact translation or a part reordering, with the operator
receiving a bit-identical complex. `random.pile.28` is the sharpest: it is in
the family the owner calls ordinary input, and SEVEN of the twelve isometries
stop it (`mirror.z`, `point`, `half.x`, `half.y`, `quarter.x`, `quarter.y`,
`cycle`).

**THE SOLID MOVES ON 697 POSES, AND ONLY EVER UNDER ONE KIND OF TRANSFORM.**
No isometry, no reordering and no translation up to `2^30` moved a solid
anywhere in the population - the same clean sheet the refusing half reports.
Every one of the 697 is a translation into `2^37`..`2^41` (`shift.e39` 670
times, `shift.e38` 499, `shift.e37` 263, `shift.e41` 77 - a pose can be moved
by more than one), and the cause is
named: the emitted mesh's `epsilon_` is `MaxEpsilon(-1, bBox_)` =
`1e-12 * bBox_.Scale()` (`src/shared.h`), and `Box::Scale()` is the ABSOLUTE
largest coordinate rather than the extent. At `2^38` that is 0.27 model units
against a dyadic pose whose own grid step is 0.25, so the tail's decimation
removes real geometry. That is inherited sticky-tolerance behaviour, not a
decision of this operator - and it is still a measured violation of "an exact
translation owes the same solid".

## THE SHAPE - WHERE BEHAVIOUR CHANGES, AND HOW

**THIS SECTION IS STILL `cru-totality-sweep`'S READING AT `7806b969`, OVER THE
1,167 POSES THAT RESOLVED THERE, AND IT HAS NOT BEEN RE-RUN AT `350c909d`** -
the ten poses the tip added are not in it, which is why REFLEX below says
"30 of 83" against the 92 in the table above. Nothing here is contradicted by
the re-measure; it is simply a smaller population. The octave ladder is
`B3_TWIN_OCTAVES=1`, 13.4 s, if you want it current.

Every octave from `2^8` to `2^60`, then `2^64`, `2^70`, `2^80`, `2^90`,
`2^99`, over those 1,167 poses. `X` is REFUSALS and `N` is inputs that never
reached us, both out of the family's resolving count.

| family | changes at | by | erased by | first source-point merge |
|---|---|---|---|---:|
| RANDOM | **`2^37`** | **REFUSING** - 6, then 36 at `2^38`, 47 at `2^39` | `2^42` (227 at `2^40`, 600 at `2^41`) | `2^49` |
| DYADIC | `2^41` | the input ceasing to be valid | `2^41`, all 156 at once | `2^51` |
| CAVITY | `2^44` | the input ceasing to be valid | `2^44`, all 120 at once | `2^53` |
| REFLEX | `2^8` (4 poses, flat to `2^40`) then **`2^41`** | REFUSING - 30 of 83 | `2^42` | `2^52` |
| CONTACT | `2^41` | the input ceasing to be valid | `2^42` | `2^53` |
| COPLANAR-ADVERSARY | `2^41` | the input ceasing to be valid | `2^42` | `2^49` |
| ULP-LADDER | `2^22` | **REFUSING** - 6 rises to 10 | `2^38` onward, in steps | `2^47` |

**THE OCTAVE EVERYONE EXPECTS IS THE WRONG ONE.** `2^52`, where binary64
spacing passes 1 and a pose's fractional coordinates cease to exist, is not
where anything happens. By then every family's input has ALREADY stopped being
constructible - eleven octaves earlier for DYADIC. The boundary is set by
`1e-12 * 2^e`, the library's own cleanup threshold, not by `2^(e-52)`, the
binary64 spacing. The two are TWELVE OCTAVES APART and the coarser one always
arrives first, so a whole-pose translation can never reach the regime where
rounding merges vertices - the input is gone before it gets there.

**AND THE REFUSAL BAND IS REAL, IT IS NARROW, AND IT SITS JUST BELOW THE
ERASURE BAND.** `random.sphere.10` resolves at every octave to `2^36`, REFUSES
at `2^37` and `2^38` while the operator receives THE SAME 144-triangle complex
with all 76 source points still distinct, answers again at `2^39` on a
decimated input, and is erased at `2^40`. Nothing merged; only the rounding of
the coordinates changed. That is the regime where rounding manufactures exact
coincidences - two points landing on one value, an edge landing exactly on a
face - out of a pose that had none, and it is precisely what this operator is
worst at. The prediction was that refusals would rise in the partial-collapse
band and fall away once the mesh stopped being valid. They do.

**THE COLLAPSE MEASURE IS A NUMBER, NOT A CATEGORY**, and it has one honest
limit worth stating: it counts VERTEX POSITIONS that become bit-identical. It
cannot see a coincidence manufactured BETWEEN DISTINCT vertices - three points
becoming exactly collinear, four becoming exactly coplanar - which is what the
`2^37`..`2^39` band above is made of. So `collapsedPoses = 0` there does not
mean nothing collapsed; it means no two vertices merged.

## WHAT IS PINNED, AND WHERE

`test/b3_twin_hunter_test.cpp`, on every gate, 0.63 s:

| test | what it pins |
|---|---|
| `TheFiveNonTerminatingTwinsAllAnswerNow` | `random.tet.33` under `mirror.y`, `half.z`, `quarter.x`, `cycle`, `swap.xy` - each resolves with the base frame's own 16-triangle solid. It CALLS the operator on all five, so it fails as a hang if the fix goes |
| `AnExactIsometryStopsTheseResolvingPosesFromResolving` | `random.pile.28`, `dyadic.72`, `nest.strict`, `cop.three.up.z` with their stopping isometries AS LISTS |
| `ThePartialCollapseBandRefusesOnAnIdenticalComplex` | `random.sphere.10` across `2^30`..`2^52` - resolve, refuse, refuse, resolve-decimated, erased |
| `AnExactTranslationIntoTheEpsilonBandMovesTheSolid` | `dyadic.72` at `2^30` (holds) and `2^38`/`2^39` (moves) |
| `TheDomainMirrorAgreesWithTheShippedGate` | the harness's copy of `2^100` against the operator's own answer on both sides |
| `TheThreeOutcomesAreDistinguishedAndAllOfThemFire` | that the third outcome can fire at all, and that a rounding shift is never solid-checked |

IF ANY OF THEM GOES RED BECAUSE A POSE STARTED ANSWERING, THAT IS A WIN.
Re-pin it and say what it now emits.
