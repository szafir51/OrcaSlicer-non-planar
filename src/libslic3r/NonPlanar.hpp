#pragma once

#include <cstddef>
#include <vector>

#include "ExPolygon.hpp"
#include "Point.hpp"
#include "TriangleMesh.hpp"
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

// The deformation of the conformal non-planar mode, see PrintObject::build_nonplanar_warp(). It flattens the
// object's top: above z_base, every point is lifted in proportion to its height above z_base, so that the top
// surface lands at z_top while z_base stays where it is. The object is sliced flat in that frame, and its paths
// are bent back with unwarp(), which makes the layers curved, going over from flat at z_base to the shape of the
// top. A layer's thickness at a point is then its flat thickness times thickness_ratio() there.
// Z values are in the frame the object was sliced in: the object's bottom is at 0.
class NonPlanarWarp
{
public:
    // `top` holds the Z of the top on a grid of `nx` by `ny` cells, `step` apart, the first one centred at `origin`.
    NonPlanarWarp(const Vec2d &origin, double step, size_t nx, size_t ny, std::vector<float> top, coordf_t z_base, coordf_t z_top);

    coordf_t z_base() const { return m_z_base; }
    coordf_t z_top() const { return m_z_top; }
    // Z of the top above `p`, interpolated between grid cells.
    double   top_at(const Vec2d &p) const;
    // How much thinner than flat a layer above z_base is at `p`, in (0, 1].
    double   thickness_ratio(const Vec2d &p) const;
    // From the object's frame to the flat one and back.
    double   warp(const Vec2d &p, double z) const;
    double   unwarp(const Vec2d &p, double z_flat) const;
    void     warp(indexed_triangle_set &its) const;

private:
    Vec2d              m_origin;
    double             m_step;
    size_t             m_nx;
    size_t             m_ny;
    std::vector<float> m_top;
    coordf_t           m_z_base;
    coordf_t           m_z_top;
};

// A copy of `its`, in the object's slicing frame, deformed by `warp`.
indexed_triangle_set nonplanar_warp_mesh(const NonPlanarWarp &warp, indexed_triangle_set its);

} // namespace Slic3r
