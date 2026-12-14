#pragma once

#include <cstddef>
#include <vector>

#include "ExPolygon.hpp"
#include "libslic3r.h"

namespace Slic3r {

// A gently sloped, upward facing surface of a PrintObject that is printed as curved layers following it
// (non-planar top surface), see PrintObject::detect_nonplanar_surfaces() and PrintObject::make_nonplanar_layers().
// Z values are in the frame the object was sliced in: the object's bottom is at 0.
struct NonPlanarSurface
{
    // XY projection of the surface.
    ExPolygons footprint;
    // Lowest and highest point of the surface.
    coordf_t   z_min { 0. };
    coordf_t   z_max { 0. };
    // The layer whose G-code prints the curved layers: the first one whose top reaches z_max.
    size_t     layer_id { 0 };
    // The printing region the curved layers take their flow, speed and extruder from.
    size_t     region_id { 0 };
};

} // namespace Slic3r
