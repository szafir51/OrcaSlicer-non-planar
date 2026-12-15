# Non-planar top surfaces

Gently sloped, upward facing surfaces are printed with curved layers that follow the surface, instead of as the stair-stepped tops of flat layers. This removes the steps on shallow domes and slopes and gives the top a continuous skin. The feature is off by default (`nonplanar_enabled`) and is set per object. It has two modes (`nonplanar_mode`):

- **Top surfaces**: the object is printed flat, and each gently sloped top gets a few curved layers laid over it. Works on any object; only the skin is curved.
- **Conformal**: every layer is curved, going over from flat at the bottom to the shape of the top, so infill and walls follow the top too. Needs a top that is gently sloped everywhere, such as a plate with a wavy or domed top.

Most of this document is about the top surfaces mode; the conformal mode has its own section below.

It differs from Z contouring (`zaa_*`, `ContourZ.cpp`), which only nudges the points of the top-most flat layer by up to one layer height. Here the curved layers reach several millimetres below the layer that prints them, and the flat layers under them are cut back to make room.

## Settings

- `nonplanar_max_angle`: only facets sloped by at most this angle are part of a surface. The same angle stands for the slope of the nozzle cone when the printhead is checked against the rest of the object, so it must not exceed the nozzle's own.
- `nonplanar_max_height`: how far the nozzle may go below the top of a surface, that is the surface's height plus the curved layers under its top one. It stands for the free length of the nozzle below the heater block, or below a probe mounted beside the nozzle.
- `nonplanar_layers`: how many curved layers are printed, each one `layer_height` thick.

## Pipeline

The work is spread over three existing steps, all in `NonPlanar.cpp`.

1. **Slice** (`PrintObject::detect_nonplanar_surfaces`, called from `PrintObject::slice` right after the volumes are sliced, so that the raw slice backup, perimeters and supports all see the result).
   - Facets facing up within the angle limit, with nothing of the object above them, are grouped into connected surfaces. Each surface gets its XY footprint and its Z range.
   - A surface is dropped when it is flat (less than a layer high), deeper than the maximum height (its height plus the curved layers under the top one), too close to the first layer, too small for an outline and infill, or when the printhead would hit the object. That check looks at every layer printed before the curved layers: anything outside the footprint that stands above the lowest point of the lowest curved layer must stay out of a cone of the angle limit, capped at the maximum height.
   - Inside the footprint, each flat layer keeps only the part where the surface lies at least the depth of the curved layers above its top (give or take half a layer). That area is the mesh sliced that much higher.
2. **Prepare infill** (`PrintObject::mark_nonplanar_covered_tops`, right after `detect_surfaces_type`): the tops of the trimmed flat layers are covered by the curved layers, so inside a footprint `stTop` becomes `stInternalSolid`. They are printed as solid support for the curved layers and get no top shells of their own.
3. **Contouring** (`PrintObject::make_nonplanar_layers`, from `PrintObject::contour_z`, after Z contouring if that is on): for each curved layer, bottom up, the footprint gets an outline and monotonic rectilinear solid infill, alternating by 90 degrees. Every path is resampled every 0.2 mm and each point is moved onto the surface by a vertical ray cast, one layer height deeper for each curved layer below the top one. The paths go into one `no_sort` collection in the fills of the first layer whose top reaches the top of the surface, so everything under the surface is printed first and the nozzle never has to go above that layer's `print_z`.

## Paths and G-code

Curved paths are `ExtrusionPath`s with `z_contoured` and `nonplanar` set. Their points carry Z relative to the layer's `print_z`, as Z-contoured paths do, so arc fitting and simplification already leave them alone. `nonplanar` changes three things in `GCode::_extrude`:

- The extrusion amount is not scaled by the Z offset: a curved layer keeps its height everywhere.
- The nozzle reaches the start of a path at the layer's `print_z` and then moves straight down, because a sloped travel could cut through the surface.
- Before the next travel, wipe or layer change, the nozzle moves straight back up to `print_z` (`GCode::leave_nonplanar_path`). A path that goes on from where the previous one ended needs no lift.

The layer that prints a surface may have empty layers below it, where the flat layers were cut away. The empty-layer check in `GCode` does not flag such a layer.

## Conformal mode

The conformal mode deforms the object instead of adding to it, so the whole slicing pipeline runs unchanged on the deformed object.

- **Before slicing** (`PrintObject::build_nonplanar_warp`, called from `PrintObject::slice` once the layers are laid out): the top is measured by vertical ray casts on a 0.5 mm grid, cells off the object are filled from their neighbours, and the result is smoothed over about 2 mm so small features of the top do not crease the layers. Where the smoothed top runs below the real one the real one counts, so the deformed top never rises above the object's height and no layer is lost. The mode stays off, with a warning, when the top is higher than `nonplanar_max_height`, steeper than `nonplanar_max_angle`, or when the object has modifiers, painting, scarf seams or Z contouring, which are made from the undeformed object and would not line up. Supports are made from the layers as sliced, which below the transition height are the object's own, so supports are allowed as long as no overhang that would get one (flatter than `support_threshold_angle`, or about 45 degrees when it is 0) reaches within the support's top distance of the curved layers. With supports on and no such overhang, nothing changes.
- **The deformation** (`NonPlanarWarp`): above `z_base`, a point at height `z` over a top at `S(x, y)` moves to `z_base + (z - z_base) / k` with `k = (S - z_base) / (z_top - z_base)`, so the top lands flat at the object's height and `z_base` stays put. `z_base` is the top of the first layer, or `nonplanar_transition_height` below the lowest point of the top, lowered where needed so that `k` never falls below 0.5. The model parts are subdivided to 1 mm edges and deformed where they are sliced (`slice_volume` in `PrintObjectSlice.cpp`).
- **After the paths are made** (`PrintObject::unwarp_nonplanar_layers`, in the contouring step): every path of every layer above `z_base` is resampled every 0.2 mm and each point is moved down to `z_base + (z_flat - z_base) * k`. The paths get `z_contoured` and `nonplanar`, so they are travelled to and left like curved top layers.
- **G-code**: a curved layer is `k` times as thick as flat at each point, so the extrusion of a `nonplanar` path is scaled by `NonPlanarWarp::thickness_ratio` at each point when the object has a deformation.

## Limits

- Only the object's model parts are considered; negative volumes and modifiers do not shape the surfaces.
- The reachability check covers the object itself, not other objects on the plate, and treats the heater block as no wider than the nozzle cone at the maximum height.
- Belt printers and spiral vase mode never use non-planar surfaces.
