// Non-planar top surfaces.
//
// A gently sloped, upward facing surface is printed as a few curved layers that follow it, instead of as the
// stair-stepped tops of flat layers. The work is split over three steps of the pipeline:
//
// 1) PrintObject::detect_nonplanar_surfaces(), right after slicing: finds the surfaces, drops those the printhead
//    could not reach, and trims the flat layers under each surface so they stop the thickness of the curved
//    layers below it.
// 2) PrintObject::mark_nonplanar_covered_tops(), in prepare_infill(): the tops of the trimmed flat layers are
//    covered by the curved layers, so they are filled as internal solid infill rather than as top surfaces.
// 3) PrintObject::make_nonplanar_layers(), in the contouring step: fills each surface's footprint as flat
//    infill and lowers every point onto the surface, one layer height deeper for each curved layer below the
//    top one. The paths are added to the layer that reaches the top of the surface, so everything under the
//    surface is printed before them, and they carry their Z per point like Z-contoured paths.
//
// The conformal mode curves every layer instead. PrintObject::build_nonplanar_warp(), before slicing, measures
// the object's top and sets up a NonPlanarWarp that flattens it. The object is sliced in that flattened frame,
// so the whole pipeline runs unchanged, and PrintObject::unwarp_nonplanar_layers(), in the contouring step,
// bends every path back. The G-code generator scales the flow by the local layer thickness.

#include "NonPlanar.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>

#include <boost/log/trivial.hpp>
#include <tbb/parallel_for.h>

#include "ClipperUtils.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "Fill/FillBase.hpp"
#include "Flow.hpp"
#include "Geometry.hpp"
#include "I18N.hpp"
#include "Layer.hpp"
#include "Model.hpp"
#include "Print.hpp"
#include "SLA/IndexedMesh.hpp"
#include "Surface.hpp"
#include "TriangleMesh.hpp"
#include "TextureDisplacement.hpp"
#include "TriangleMeshSlicer.hpp"

//! macro used to mark string used at localization, return same string
#define L(s) Slic3r::I18N::translate(s)

namespace Slic3r {

// Spacing of the points at which a path is lowered onto the surface, in mm.
static constexpr double NONPLANAR_RESOLUTION = 0.2;

// The object's model parts in the frame its layers were sliced in.
static indexed_triangle_set nonplanar_object_mesh(const PrintObject &object)
{
    indexed_triangle_set its;
    for (const ModelVolume *volume : object.model_object()->volumes)
        if (volume->is_model_part()) {
            TriangleMesh mesh = volume->mesh();
            mesh.transform(object.trafo_centered() * volume->get_matrix(), true);
            its_merge(its, mesh.its);
        }
    return its;
}

// Z of the top of a layer in the slicing frame.
static coordf_t layer_top_z(const Layer &layer, const SlicingParameters &slicing_params)
{
    return layer.print_z - slicing_params.object_print_z_min;
}

static bool nonplanar_enabled(const PrintObject &object, NonPlanarMode mode)
{
    return object.config().nonplanar_enabled.value && object.config().nonplanar_mode.value == mode &&
           ! object.print()->config().belt_printer.value && ! object.print()->config().spiral_mode.value;
}

// The Z of the surface above `xy`, found by a ray cast down from above `z_top`. Empty where the ray misses.
static std::optional<double> surface_z_at(const sla::IndexedMesh &mesh, const Vec2d &xy, double z_top)
{
    const double z_start = z_top + 1.;
    // A ray along an edge or through a vertex can slip between the triangles there and hit the bottom of the object
    // from inside, or nothing. That happens all over a mesh whose vertices lie on round coordinates when the rays
    // are cast on a grid from its corner, so such a ray is cast again a micrometre or so to each side. Only a face
    // the ray meets from outside, facing up, is the top.
    static constexpr double d = 1e-3;
    for (const Vec2d &nudge : { Vec2d(0., 0.), Vec2d(d, 0.7 * d), Vec2d(-0.7 * d, d), Vec2d(-d, -0.7 * d), Vec2d(0.7 * d, -d) }) {
        const sla::IndexedMesh::hit_result hit = mesh.query_ray_hit({ xy.x() + nudge.x(), xy.y() + nudge.y(), z_start }, { 0., 0., -1. });
        if (hit.is_hit() && ! hit.is_inside())
            return z_start - hit.distance();
    }
    // Off the object, or every ray slipped.
    return std::nullopt;
}

void PrintObject::detect_nonplanar_surfaces()
{
    m_nonplanar_surfaces.clear();
    if (! nonplanar_enabled(*this, npmTopSurfaces) || m_layers.size() < 3)
        return;

    BOOST_LOG_TRIVIAL(info) << "Detecting non-planar surfaces...";

    const double   max_angle    = Geometry::deg2rad(m_config.nonplanar_max_angle.value);
    const double   max_height   = m_config.nonplanar_max_height.value;
    const int      num_layers   = m_config.nonplanar_layers.value;
    const coordf_t layer_height = m_config.layer_height.value;
    // Depth of the curved layers below the surface.
    const coordf_t shell_depth  = num_layers * layer_height;

    const indexed_triangle_set its = nonplanar_object_mesh(*this);
    if (its.indices.empty())
        return;
    const sla::IndexedMesh mesh(its);

    // 1) Facets facing up within the angle limit and with nothing of the object above them.
    const double            cos_max_angle = std::cos(max_angle);
    const std::vector<Vec3f> normals      = its_face_normals(its);
    std::vector<char>       candidate(its.indices.size(), 0);
    tbb::parallel_for(tbb::blocked_range<size_t>(0, its.indices.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t face = range.begin(); face < range.end(); ++face) {
            if (double(normals[face].z()) < cos_max_angle)
                continue;
            // Look up from the centroid and from near the corners, so that a facet partly below an overhang is
            // not taken.
            const stl_triangle_vertex_indices &idx = its.indices[face];
            const Vec3d centroid = (its.vertices[idx[0]] + its.vertices[idx[1]] + its.vertices[idx[2]]).cast<double>() / 3.;
            bool        clear    = ! mesh.query_ray_hit(centroid + Vec3d(0., 0., EPSILON), { 0., 0., 1. }).is_hit();
            for (int i = 0; i < 3 && clear; ++i) {
                const Vec3d p = 0.9 * its.vertices[idx[i]].cast<double>() + 0.1 * centroid;
                clear         = ! mesh.query_ray_hit(p + Vec3d(0., 0., EPSILON), { 0., 0., 1. }).is_hit();
            }
            candidate[face] = clear;
        }
    });
    m_print->throw_if_canceled();

    // 2) Group the facets into connected surfaces.
    const std::vector<Vec3i32> neighbors = its_face_neighbors(its);
    std::vector<int>           surface_of(its.indices.size(), -1);
    std::vector<std::vector<size_t>> surfaces;
    for (size_t seed = 0; seed < its.indices.size(); ++seed) {
        if (! candidate[seed] || surface_of[seed] != -1)
            continue;
        const int id = int(surfaces.size());
        surfaces.emplace_back();
        std::vector<size_t> stack { seed };
        surface_of[seed] = id;
        while (! stack.empty()) {
            const size_t face = stack.back();
            stack.pop_back();
            surfaces.back().push_back(face);
            for (int i = 0; i < 3; ++i) {
                const int other = neighbors[face][i];
                if (other >= 0 && candidate[other] && surface_of[other] == -1) {
                    surface_of[other] = id;
                    stack.push_back(size_t(other));
                }
            }
        }
    }

    const coordf_t first_layer_top = layer_top_z(*m_layers.front(), m_slicing_params);
    const coordf_t object_top      = layer_top_z(*m_layers.back(), m_slicing_params);

    // 3) Describe each surface and keep the ones that are worth it and reachable.
    for (const std::vector<size_t> &faces : surfaces) {
        NonPlanarSurface surface;
        surface.z_min = std::numeric_limits<coordf_t>::max();
        surface.z_max = std::numeric_limits<coordf_t>::lowest();
        Polygons triangles;
        triangles.reserve(faces.size());
        for (size_t face : faces) {
            Polygon triangle;
            for (int i = 0; i < 3; ++i) {
                const stl_vertex &v = its.vertices[its.indices[face][i]];
                surface.z_min = std::min(surface.z_min, coordf_t(v.z()));
                surface.z_max = std::max(surface.z_max, coordf_t(v.z()));
                triangle.points.emplace_back(scaled<coord_t>(v.x()), scaled<coord_t>(v.y()));
            }
            if (std::abs(triangle.area()) > 0.) {
                triangle.make_counter_clockwise();
                triangles.emplace_back(std::move(triangle));
            }
        }
        // A flat surface is printed flat already. The nozzle goes down from the top of the surface to the lowest
        // point of the lowest curved layer, and beyond the maximum height the heater block or a probe beside the
        // nozzle would reach the part.
        if (surface.z_max - surface.z_min < layer_height ||
            surface.z_max - surface.z_min + (num_layers - 1) * layer_height > max_height + EPSILON)
            continue;
        // The curved layers have to stay clear of the first layer.
        if (surface.z_min - shell_depth < first_layer_top + EPSILON || surface.z_max > object_top + layer_height)
            continue;
        surface.footprint = union_safety_offset_ex(triangles);
        if (surface.footprint.empty())
            continue;

        // The layer that prints the curved layers, and the region they take their settings from: the one
        // covering most of the footprint just below it.
        surface.layer_id = m_layers.size() - 1;
        for (size_t layer_id = 0; layer_id < m_layers.size(); ++layer_id)
            // At or above the top of the surface, so the nozzle never goes below print_z of this layer.
            if (layer_top_z(*m_layers[layer_id], m_slicing_params) >= surface.z_max - EPSILON) {
                surface.layer_id = layer_id;
                break;
            }
        {
            const Layer *below = m_layers.front();
            for (const Layer *layer : m_layers)
                if (layer_top_z(*layer, m_slicing_params) < surface.z_min)
                    below = layer;
            double best_area = 0.;
            for (size_t region_id = 0; region_id < below->regions().size(); ++region_id) {
                const double a = area(intersection_ex(to_expolygons(below->regions()[region_id]->slices.surfaces), surface.footprint));
                if (a > best_area) {
                    best_area         = a;
                    surface.region_id = region_id;
                }
            }
            if (best_area <= 0.)
                continue;
        }
        const Flow   flow       = m_layers[surface.layer_id]->regions()[surface.region_id]->flow(frSolidInfill, layer_height);
        const double line_width = flow.width();
        // Too small to hold the outline and some infill.
        if (offset_ex(surface.footprint, -float(scale_(1.5 * line_width))).empty())
            continue;

        // Reachability: the nozzle reaches down to the lowest point of the lowest curved layer. Any part of the
        // object printed before the curved layers and standing above that point must keep out of the nozzle's
        // cone, which is taken as steep as the angle limit, up to the maximum height where the heater block
        // starts.
        const coordf_t z_lowest  = surface.z_min - (num_layers - 1) * layer_height;
        const ExPolygons own_area = offset_ex(surface.footprint, float(scale_(line_width)));
        bool reachable = true;
        for (size_t layer_id = 0; layer_id <= surface.layer_id && reachable; ++layer_id) {
            const Layer   &layer = *m_layers[layer_id];
            const coordf_t dz    = layer_top_z(layer, m_slicing_params) - z_lowest;
            if (dz <= 0.)
                continue;
            const ExPolygons others = diff_ex(layer.lslices, own_area);
            if (others.empty())
                continue;
            const double clearance = std::min(dz, max_height) / std::tan(max_angle);
            const ExPolygons hit   = intersection_ex(others, offset_ex(surface.footprint, float(scale_(clearance))));
            reachable = area(hit) < sqr(scale_(line_width));
        }
        if (! reachable) {
            BOOST_LOG_TRIVIAL(debug) << "Non-planar surface at Z " << surface.z_min << " - " << surface.z_max
                                     << " skipped: the printhead would hit the object";
            continue;
        }
        m_nonplanar_surfaces.emplace_back(std::move(surface));
    }
    m_print->throw_if_canceled();
    if (m_nonplanar_surfaces.empty())
        return;

    // 4) Trim the flat layers under each surface. A flat layer keeps the part of the footprint where the surface
    //    is at least the depth of the curved layers above its top, give or take half a layer, which is where the
    //    object sliced that much higher still is.
    std::vector<ExPolygons> removed(m_layers.size());
    for (const NonPlanarSurface &surface : m_nonplanar_surfaces) {
        std::vector<size_t> layer_ids;
        std::vector<float>  zs;
        for (size_t layer_id = 0; layer_id < m_layers.size(); ++layer_id) {
            const coordf_t top = layer_top_z(*m_layers[layer_id], m_slicing_params);
            const coordf_t z   = top + shell_depth - 0.5 * layer_height;
            // Whatever lies in the footprint of a layer entirely above the surface is not part of it.
            if (z <= surface.z_min || top - m_layers[layer_id]->height >= surface.z_max - EPSILON)
                continue;
            layer_ids.push_back(layer_id);
            zs.push_back(float(z));
        }
        const std::vector<ExPolygons> slices = slice_mesh_ex(its, zs, [this]() { m_print->throw_if_canceled(); });
        for (size_t i = 0; i < layer_ids.size(); ++i)
            append(removed[layer_ids[i]], diff_ex(surface.footprint, slices[i]));
    }
    tbb::parallel_for(tbb::blocked_range<size_t>(0, m_layers.size()), [this, &removed](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_id = range.begin(); layer_id < range.end(); ++layer_id) {
            if (removed[layer_id].empty())
                continue;
            Layer *layer = m_layers[layer_id];
            for (LayerRegion *layerm : layer->m_regions)
                if (! layerm->slices.empty())
                    layerm->slices.set(diff_ex(to_expolygons(layerm->slices.surfaces), removed[layer_id]), stInternal);
            layer->make_slices();
        }
    });
    m_print->throw_if_canceled();
    BOOST_LOG_TRIVIAL(info) << "Detected " << m_nonplanar_surfaces.size() << " non-planar surfaces";
}

void PrintObject::mark_nonplanar_covered_tops()
{
    if (m_nonplanar_surfaces.empty())
        return;
    const coordf_t layer_height = m_config.layer_height.value;
    const coordf_t shell_depth  = m_config.nonplanar_layers.value * layer_height;
    for (const NonPlanarSurface &surface : m_nonplanar_surfaces)
        for (size_t layer_id = 0; layer_id < surface.layer_id; ++layer_id) {
            Layer *layer = m_layers[layer_id];
            if (layer_top_z(*layer, m_slicing_params) < surface.z_min - shell_depth - layer_height)
                continue;
            for (LayerRegion *layerm : layer->m_regions)
                for (SurfaceCollection *surfaces : { &layerm->slices, &layerm->fill_surfaces }) {
                    if (! surfaces->has(stTop))
                        continue;
                    Surfaces out;
                    out.reserve(surfaces->surfaces.size());
                    for (Surface &s : surfaces->surfaces) {
                        if (s.surface_type != stTop) {
                            out.emplace_back(std::move(s));
                            continue;
                        }
                        for (ExPolygon &expoly : intersection_ex(s.expolygon, surface.footprint))
                            out.emplace_back(s, std::move(expoly)).surface_type = stInternalSolid;
                        for (ExPolygon &expoly : diff_ex(s.expolygon, surface.footprint))
                            out.emplace_back(s, std::move(expoly));
                    }
                    surfaces->surfaces = std::move(out);
                }
        }
}

// Lowers a flat path onto the surface, `depth` below it, with Z relative to `layer_top`.
static Polyline3 lower_onto_surface(const sla::IndexedMesh &mesh, const Points &points, bool closed, const NonPlanarSurface &surface,
                                    coordf_t depth, coordf_t layer_top)
{
    Points pts = points;
    if (closed && ! pts.empty())
        pts.push_back(pts.front());

    Pointf3s out;
    std::optional<double> last_z;
    auto add_point = [&](const Vec2d &p, bool keep) {
        std::optional<double> z = surface_z_at(mesh, p, surface.z_max);
        // A point just off the surface's edge keeps the height of the point before it.
        if (! z || *z < surface.z_min - EPSILON || *z > surface.z_max + EPSILON)
            z = last_z ? last_z : std::optional<double>(surface.z_min);
        last_z = z;
        const Vec3d pt(p.x(), p.y(), *z - depth - layer_top);
        // Merge collinear points, except for those of the original path.
        if (! keep && out.size() >= 2 && Linef3::distance_to_infinite_squared(pt, out[out.size() - 2], out.back()) < sqr(EPSILON))
            out.back() = pt;
        else
            out.push_back(pt);
    };
    for (size_t i = 0; i + 1 < pts.size(); ++i) {
        const Vec2d a = unscale(pts[i]);
        const Vec2d b = unscale(pts[i + 1]);
        const int   segments = std::max(1, int(std::ceil((b - a).norm() / NONPLANAR_RESOLUTION)));
        for (int j = (i == 0 ? 0 : 1); j <= segments; ++j)
            add_point(a + (b - a) * (double(j) / segments), j == 0 || j == segments);
    }

    Polyline3 polyline;
    for (const Vec3d &p : out)
        polyline.append(Point3(scaled<coord_t>(p.x()), scaled<coord_t>(p.y()), scaled<coord_t>(p.z())));
    return polyline;
}

void PrintObject::make_nonplanar_layers()
{
    if (m_nonplanar_surfaces.empty())
        return;

    BOOST_LOG_TRIVIAL(info) << "Generating non-planar layers...";
    const indexed_triangle_set its = nonplanar_object_mesh(*this);
    const sla::IndexedMesh     mesh(its);
    const coordf_t             layer_height = m_config.layer_height.value;
    const int                  num_layers   = m_config.nonplanar_layers.value;

    // A re-run of the contouring step finds the fills of its previous run.
    for (Layer *layer : m_layers)
        for (LayerRegion *layerm : layer->m_regions) {
            ExtrusionEntitiesPtr &entities = layerm->fills.entities;
            entities.erase(std::remove_if(entities.begin(), entities.end(),
                                          [](ExtrusionEntity *ee) {
                                              const auto *eec = dynamic_cast<const ExtrusionEntityCollection *>(ee);
                                              const auto *path = eec && ! eec->entities.empty() ?
                                                                     dynamic_cast<const ExtrusionPath *>(eec->entities.front()) :
                                                                     nullptr;
                                              if (path == nullptr || ! path->nonplanar)
                                                  return false;
                                              delete ee;
                                              return true;
                                          }),
                           entities.end());
        }

    for (const NonPlanarSurface &surface : m_nonplanar_surfaces) {
        m_print->throw_if_canceled();
        Layer                   *layer     = m_layers[surface.layer_id];
        LayerRegion             *layerm    = layer->m_regions[surface.region_id];
        const PrintRegionConfig &config    = layerm->region().config();
        const coordf_t           layer_top = layer_top_z(*layer, m_slicing_params);

        auto *collection    = new ExtrusionEntityCollection();
        // The curved layers are printed bottom up.
        collection->no_sort = true;

        std::unique_ptr<Fill> fill(Fill::new_from_type(ipRectilinear));
        fill->set_bounding_box(this->bounding_box());
        fill->layer_id = layer->id();
        fill->z        = layer->print_z;
        fill->overlap  = 0;
        FillParams fill_params;
        fill_params.density   = 1.f;
        fill_params.monotonic = true;

        for (int shell = num_layers - 1; shell >= 0; --shell) {
            const bool          top    = shell == 0;
            const ExtrusionRole role   = top ? erTopSolidInfill : erSolidInfill;
            const Flow          flow   = layerm->flow(top ? frTopSolidInfill : frSolidInfill, layer_height);
            const coordf_t      depth  = shell * layer_height;

            auto add_path = [&](const Points &points, bool closed) {
                if (points.size() < 2)
                    return;
                auto *path        = new ExtrusionPath(role, flow.mm3_per_mm(), flow.width(), float(layer_height));
                path->polyline    = lower_onto_surface(mesh, points, closed, surface, depth, layer_top);
                path->z_contoured = true;
                path->nonplanar   = true;
                if (path->polyline.size() >= 2)
                    collection->entities.push_back(path);
                else
                    delete path;
            };

            // The outline first, so that the infill has something to lean on.
            for (const ExPolygon &expoly : offset_ex(surface.footprint, -0.5f * float(flow.scaled_width())))
                for (const Polygon &polygon : to_polygons(expoly))
                    add_path(polygon.points, true);

            fill->spacing         = flow.spacing();
            fill->angle           = float(Geometry::deg2rad(config.solid_infill_direction.value) + (shell % 2 ? 0.5 * M_PI : 0.));
            fill->link_max_length = coord_t(scale_(3. * fill->spacing));
            for (const ExPolygon &expoly : offset_ex(surface.footprint, -float(flow.scaled_width()))) {
                Surface   fill_surface(top ? stTop : stInternalSolid, expoly);
                Polylines polylines;
                try {
                    polylines = fill->fill_surface(&fill_surface, fill_params);
                } catch (InfillFailedException &) {
                }
                for (const Polyline &polyline : polylines)
                    add_path(polyline.points, false);
            }
        }

        if (collection->entities.empty())
            delete collection;
        else
            layerm->fills.entities.push_back(collection);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Conformal mode

// The thinnest a curved layer may get, as a fraction of its flat thickness.
static constexpr double NONPLANAR_MIN_THICKNESS_RATIO = 0.5;
// Spacing of the grid the top is measured on, in mm, and the radius it is smoothed over.
static constexpr double NONPLANAR_GRID_STEP     = 0.5;
static constexpr double NONPLANAR_SMOOTH_RADIUS = 2.;
// Longest triangle edge of the mesh before it is deformed, in mm: the deformation bends straight edges.
static constexpr float  NONPLANAR_MAX_EDGE      = 1.f;

NonPlanarWarp::NonPlanarWarp(const Vec2d &origin, double step, size_t nx, size_t ny, std::vector<float> top, coordf_t z_base, coordf_t z_top)
    : m_origin(origin), m_step(step), m_nx(nx), m_ny(ny), m_top(std::move(top)), m_z_base(z_base), m_z_top(z_top)
{}

double NonPlanarWarp::top_at(const Vec2d &p) const
{
    const double gx = std::clamp((p.x() - m_origin.x()) / m_step, 0., double(m_nx - 1));
    const double gy = std::clamp((p.y() - m_origin.y()) / m_step, 0., double(m_ny - 1));
    const size_t ix = std::min(size_t(gx), m_nx > 1 ? m_nx - 2 : 0);
    const size_t iy = std::min(size_t(gy), m_ny > 1 ? m_ny - 2 : 0);
    const double fx = m_nx > 1 ? gx - double(ix) : 0.;
    const double fy = m_ny > 1 ? gy - double(iy) : 0.;
    auto at = [this](size_t x, size_t y) { return double(m_top[std::min(y, m_ny - 1) * m_nx + std::min(x, m_nx - 1)]); };
    return (1. - fy) * ((1. - fx) * at(ix, iy) + fx * at(ix + 1, iy)) + fy * ((1. - fx) * at(ix, iy + 1) + fx * at(ix + 1, iy + 1));
}

double NonPlanarWarp::thickness_ratio(const Vec2d &p) const
{
    return std::clamp((this->top_at(p) - m_z_base) / (m_z_top - m_z_base), NONPLANAR_MIN_THICKNESS_RATIO, 1.);
}

double NonPlanarWarp::warp(const Vec2d &p, double z) const
{
    return z <= m_z_base ? z : m_z_base + (z - m_z_base) / this->thickness_ratio(p);
}

double NonPlanarWarp::unwarp(const Vec2d &p, double z_flat) const
{
    return z_flat <= m_z_base ? z_flat : m_z_base + (z_flat - m_z_base) * this->thickness_ratio(p);
}

void NonPlanarWarp::warp(indexed_triangle_set &its) const
{
    for (stl_vertex &v : its.vertices)
        v.z() = float(this->warp(Vec2d(v.x(), v.y()), v.z()));
}

void PrintObject::build_nonplanar_warp()
{
    m_nonplanar_warp.reset();
    if (! nonplanar_enabled(*this, npmConformal) || m_layers.size() < 3)
        return;

    auto warn = [this](const std::string &message) {
        this->active_step_add_warning(PrintStateBase::WarningLevel::NON_CRITICAL, message);
        BOOST_LOG_TRIVIAL(warning) << message;
    };

    // The deformation is applied where the object's model parts are sliced. Modifiers, painting, scarf seams
    // and supports are made from the undeformed object, so they would not line up.
    for (const ModelVolume *volume : this->model_object()->volumes)
        if (! volume->is_model_part()) {
            warn(L("Conformal non-planar layers are off for an object with modifiers, negative volumes or support "
                   "enforcers or blockers. The object is printed with flat layers."));
            return;
        }
    if (this->model_object()->is_mm_painted() || this->model_object()->is_fuzzy_skin_painted() ||
        this->model_object()->is_fdm_support_painted()) {
        warn(L("Conformal non-planar layers are off for a painted object. The object is printed with flat layers."));
        return;
    }
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
        const PrintRegionConfig &config = this->printing_region(region_id).config();
        if (config.seam_slope_type.value != SeamScarfType::None || config.zaa_enabled.value) {
            warn(L("Conformal non-planar layers are off for an object with scarf seams or Z contouring. The object "
                   "is printed with flat layers."));
            return;
        }
    }

    const indexed_triangle_set its = nonplanar_object_mesh(*this);
    if (its.indices.empty())
        return;
    const sla::IndexedMesh mesh(its);
    BoundingBoxf3 bbox;
    for (const stl_vertex &v : its.vertices)
        bbox.merge(v.cast<double>());

    // 1) Measure the top on a grid by casting rays down.
    const Vec2d  size  = to_2d(bbox.size());
    const double step  = std::max(NONPLANAR_GRID_STEP, std::sqrt(size.x() * size.y() / 1e6));
    const size_t nx    = size_t(std::ceil(size.x() / step)) + 1;
    const size_t ny    = size_t(std::ceil(size.y() / step)) + 1;
    const Vec2d  origin = to_2d(bbox.min);
    std::vector<float> top(nx * ny, std::numeric_limits<float>::quiet_NaN());
    tbb::parallel_for(tbb::blocked_range<size_t>(0, ny), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t iy = range.begin(); iy < range.end(); ++iy)
            for (size_t ix = 0; ix < nx; ++ix)
                if (std::optional<double> z = surface_z_at(mesh, origin + Vec2d(double(ix), double(iy)) * step, bbox.max.z()))
                    top[iy * nx + ix] = float(*z);
    });
    m_print->throw_if_canceled();
    const std::vector<char> on_part = [&top]() {
        std::vector<char> out(top.size());
        for (size_t i = 0; i < top.size(); ++i)
            out[i] = ! std::isnan(top[i]);
        return out;
    }();

    // 2) Fill the cells off the object from their nearest neighbours, so the top is defined everywhere.
    {
        std::vector<size_t> queue;
        for (size_t i = 0; i < top.size(); ++i)
            if (on_part[i])
                queue.push_back(i);
        if (queue.empty())
            return;
        for (size_t head = 0; head < queue.size(); ++head) {
            const size_t i = queue[head], ix = i % nx, iy = i / nx;
            auto visit = [&](size_t j) {
                if (std::isnan(top[j])) {
                    top[j] = top[i];
                    queue.push_back(j);
                }
            };
            if (ix > 0) visit(i - 1);
            if (ix + 1 < nx) visit(i + 1);
            if (iy > 0) visit(i - nx);
            if (iy + 1 < ny) visit(i + nx);
        }
    }

    // 3) Smooth it, so small features of the top do not crease the layers, and check that it is gentle.
    std::vector<float> smooth = top;
    {
        const int radius = std::max(1, int(std::lround(NONPLANAR_SMOOTH_RADIUS / step)));
        std::vector<float> tmp(smooth.size());
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t iy = 0; iy < ny; ++iy)
                for (size_t ix = 0; ix < nx; ++ix) {
                    double sum = 0.;
                    int    n   = 0;
                    for (int d = -radius; d <= radius; ++d) {
                        const long x = long(ix) + d;
                        if (x >= 0 && x < long(nx)) { sum += smooth[iy * nx + size_t(x)]; ++n; }
                    }
                    tmp[iy * nx + ix] = float(sum / n);
                }
            for (size_t iy = 0; iy < ny; ++iy)
                for (size_t ix = 0; ix < nx; ++ix) {
                    double sum = 0.;
                    int    n   = 0;
                    for (int d = -radius; d <= radius; ++d) {
                        const long y = long(iy) + d;
                        if (y >= 0 && y < long(ny)) { sum += tmp[size_t(y) * nx + ix]; ++n; }
                    }
                    smooth[iy * nx + ix] = float(sum / n);
                }
        }
    }
    const double max_slope = std::tan(Geometry::deg2rad(m_config.nonplanar_max_angle.value));
    double       steepest  = 0.;
    float        low       = std::numeric_limits<float>::max();
    for (size_t iy = 0; iy < ny; ++iy)
        for (size_t ix = 0; ix < nx; ++ix) {
            const size_t i = iy * nx + ix;
            if (! on_part[i])
                continue;
            low = std::min(low, smooth[i]);
        }
    // Where the smoothed top runs below the real one, the real one counts, so the flattened top never rises above
    // z_top.
    for (size_t i = 0; i < top.size(); ++i)
        top[i] = std::max(top[i], smooth[i]);
    // The layers follow that top, so its slope is the one the nozzle has to clear: the smoothed one alone can be
    // much gentler than a steep ramp.
    for (size_t iy = 0; iy < ny; ++iy)
        for (size_t ix = 0; ix < nx; ++ix) {
            const size_t i = iy * nx + ix;
            if (! on_part[i])
                continue;
            if (ix + 1 < nx && on_part[i + 1])
                steepest = std::max(steepest, std::abs(double(top[i + 1] - top[i])) / step);
            if (iy + 1 < ny && on_part[i + nx])
                steepest = std::max(steepest, std::abs(double(top[i + nx] - top[i])) / step);
        }

    const coordf_t layer_height = m_config.layer_height.value;
    const coordf_t z_top        = bbox.max.z();
    const coordf_t height       = z_top - coordf_t(low);
    if (height < layer_height)
        // Flat enough to print flat.
        return;
    if (height > m_config.nonplanar_max_height.value + EPSILON) {
        warn(L("The top of the object is higher than the maximum non-planar height allows. The object is printed "
               "with flat layers."));
        return;
    }
    if (steepest > max_slope + EPSILON) {
        warn(L("The top of the object is steeper than the maximum non-planar angle in places. The object is printed "
               "with flat layers."));
        return;
    }

    // 4) Where the layers start to curve: the transition height below the lowest point of the top, but never into
    //    the first layer, and low enough that no layer gets thinner than the limit.
    const coordf_t first_layer_top = layer_top_z(*m_layers.front(), m_slicing_params);
    const coordf_t transition      = m_config.nonplanar_transition_height.value;
    coordf_t       z_base          = transition > 0. ? std::max(first_layer_top, coordf_t(low) - transition) : first_layer_top;
    // (low - z_base) / (z_top - z_base) >= ratio
    z_base = std::min(z_base, (coordf_t(low) - NONPLANAR_MIN_THICKNESS_RATIO * z_top) / (1. - NONPLANAR_MIN_THICKNESS_RATIO));
    if (z_base < first_layer_top - EPSILON) {
        warn(L("The object is too thin under its top for conformal non-planar layers. The object is printed with "
               "flat layers."));
        return;
    }

    // 5) Supports are made from the layers as sliced, and below z_base those are the object's own. A support that
    //    reaches higher would meet the curved layers at the wrong height, so an overhang there that would get one
    //    turns the warp off. With supports on but no such overhang, no support is made and the warp stays.
    if (m_config.enable_support.value) {
        const coordf_t z_reach = z_base - m_config.support_top_z_distance.value - layer_height;
        // Supports go under overhangs flatter than the threshold angle. At 0 the overlap threshold decides, which at
        // its default half a line width per layer is about 45 degrees. 5 degrees more covers what the slices round.
        const int    threshold = m_config.support_threshold_angle.value;
        const double max_cos   = std::cos(Geometry::deg2rad(std::min(85., (threshold > 0 ? threshold : 50.) + 5.)));
        for (const stl_triangle_vertex_indices &face : its.indices) {
            const Vec3f &a = its.vertices[face(0)], &b = its.vertices[face(1)], &c = its.vertices[face(2)];
            const Vec3f  n = (b - a).cross(c - a);
            const float  z_max = std::max({ a.z(), b.z(), c.z() });
            // Facing down flatter than the threshold, and above both the object's bottom and the support's reach.
            if (! (-n.z() > max_cos * n.norm() && z_max > z_reach && std::min({ a.z(), b.z(), c.z() }) > bbox.min.z() + EPSILON))
                continue;
            // And open below: where parts overlap, a face can lie inside the object, such as the bottom of one part
            // resting on another. A ray down from just under it then leaves the object through its bottom.
            const Vec3d below = ((a + b + c) / 3.f).cast<double>() - Vec3d(0., 0., 1e-3);
            const sla::IndexedMesh::hit_result hit = mesh.query_ray_hit(below, { 0., 0., -1. });
            if (! hit.is_hit() || ! hit.is_inside()) {
                warn(L("Conformal non-planar layers are off for an object with supports reaching its curved layers. "
                       "Supports are allowed only under overhangs below the transition height. The object is printed "
                       "with flat layers."));
                return;
            }
        }
    }

    m_nonplanar_warp = std::make_shared<NonPlanarWarp>(origin, step, nx, ny, std::move(top), z_base, z_top);
    BOOST_LOG_TRIVIAL(info) << "Conformal non-planar layers from Z " << z_base << " to the top at " << low << " - " << z_top;
}

indexed_triangle_set nonplanar_warp_mesh(const NonPlanarWarp &warp, indexed_triangle_set its)
{
    its = subdivide_mesh_uniform(its, NONPLANAR_MAX_EDGE);
    warp.warp(its);
    return its;
}

// Bends a path sliced in the flattened frame back into the object's: resamples it and gives each point its Z
// offset from the layer's flat Z.
static void unwarp_path(const NonPlanarWarp &warp, ExtrusionPath &path, coordf_t z_flat)
{
    const Points3 &pts = path.polyline.points;
    if (pts.size() < 2)
        return;
    Polyline3 out;
    auto add = [&](const Vec2d &p) {
        const coord_t dz = scaled<coord_t>(warp.unwarp(p, z_flat) - z_flat);
        out.append(Point3(scaled<coord_t>(p.x()), scaled<coord_t>(p.y()), dz));
    };
    add(unscale(Point(pts.front().x(), pts.front().y())));
    for (size_t i = 0; i + 1 < pts.size(); ++i) {
        const Vec2d a = unscale(Point(pts[i].x(), pts[i].y()));
        const Vec2d b = unscale(Point(pts[i + 1].x(), pts[i + 1].y()));
        const int   segments = std::max(1, int(std::ceil((b - a).norm() / NONPLANAR_RESOLUTION)));
        for (int j = 1; j <= segments; ++j)
            add(a + (b - a) * (double(j) / segments));
    }
    path.polyline    = std::move(out);
    path.z_contoured = true;
    path.nonplanar   = true;
}

static void unwarp_entity(const NonPlanarWarp &warp, ExtrusionEntity &entity, coordf_t z_flat)
{
    if (auto *path = dynamic_cast<ExtrusionPath *>(&entity)) {
        // Scarf seams and Z contouring keep conformal layers off, see build_nonplanar_warp().
        assert(dynamic_cast<ExtrusionPathSloped *>(path) == nullptr);
        unwarp_path(warp, *path, z_flat);
    } else if (auto *multipath = dynamic_cast<ExtrusionMultiPath *>(&entity)) {
        for (ExtrusionPath &p : multipath->paths)
            unwarp_path(warp, p, z_flat);
    } else if (auto *loop = dynamic_cast<ExtrusionLoop *>(&entity)) {
        for (ExtrusionPath &p : loop->paths)
            unwarp_path(warp, p, z_flat);
    } else if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(&entity)) {
        for (ExtrusionEntity *child : collection->entities)
            unwarp_entity(warp, *child, z_flat);
    }
}

void PrintObject::unwarp_nonplanar_layers()
{
    if (! m_nonplanar_warp)
        return;
    BOOST_LOG_TRIVIAL(info) << "Bending conformal non-planar layers...";
    const NonPlanarWarp &warp = *m_nonplanar_warp;
    tbb::parallel_for(tbb::blocked_range<size_t>(0, m_layers.size()), [this, &warp](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_id = range.begin(); layer_id < range.end(); ++layer_id) {
            m_print->throw_if_canceled();
            Layer         *layer  = m_layers[layer_id];
            const coordf_t z_flat = layer_top_z(*layer, m_slicing_params);
            if (z_flat <= warp.z_base() + EPSILON)
                continue;
            for (LayerRegion *layerm : layer->m_regions) {
                unwarp_entity(warp, layerm->perimeters, z_flat);
                unwarp_entity(warp, layerm->fills, z_flat);
            }
        }
    });
}

} // namespace Slic3r
