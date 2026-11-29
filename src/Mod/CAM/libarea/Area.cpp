// SPDX-License-Identifier: BSD-3-Clause

// Area.cpp

// Copyright 2011, Dan Heeks
// This program is released under the BSD license. See the file COPYING for details.

#include "Area.h"
#include "AreaOrderer.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <unordered_map>
#include <vector>

namespace heeks
{

double CArea::m_accuracy = 0.01;
bool CArea::m_fit_arcs = true;
double CArea::m_single_area_processing_length = 0.0;
double CArea::m_processing_done = 0.0;
bool CArea::m_please_abort = false;
double CArea::m_MakeOffsets_increment = 0.0;
double CArea::m_split_processing_length = 0.0;
bool CArea::m_set_processing_length_in_split = false;
double CArea::m_after_MakeOffsets_length = 0.0;

#define _CAREA_PARAM_DEFINE(_class, _type, _name) \
    _type CArea::get_##_name() \
    { \
        return _class::_name; \
    } \
    void CArea::set_##_name(_type _name) \
    { \
        _class::_name = _name; \
    }

#define CAREA_PARAM_DEFINE(_type, _name) \
    _type CArea::get_##_name() \
    { \
        return m_##_name; \
    } \
    void CArea::set_##_name(_type _name) \
    { \
        m_##_name = _name; \
    }

_CAREA_PARAM_DEFINE(Point, double, tolerance)
CAREA_PARAM_DEFINE(bool, fit_arcs)
CAREA_PARAM_DEFINE(double, accuracy)
CAREA_PARAM_DEFINE(double, clipper_scale)
CAREA_PARAM_DEFINE(Clipper2Lib::FillRule, subject_fill)

void CArea::append(const CCurve& curve)
{
    m_curves.push_back(curve);
}

void CArea::move(CCurve&& curve)
{
    m_curves.push_back(std::move(curve));
}

Point CArea::NearestPoint(const Point& p) const
{
    double best_dist = 0.0;
    Point best_point = Point(0, 0);
    for (std::list<CCurve>::const_iterator It = m_curves.begin(); It != m_curves.end(); It++) {
        const CCurve& curve = *It;
        Point near_point = curve.NearestPoint(p);
        double dist = near_point.dist(p);
        if (It == m_curves.begin() || dist < best_dist) {
            best_dist = dist;
            best_point = near_point;
        }
    }
    return best_point;
}

void CArea::GetBox(CBox2D& box) const
{
    for (std::list<CCurve>::const_iterator It = m_curves.begin(); It != m_curves.end(); It++) {
        const CCurve& curve = *It;
        curve.GetBox(box);
    }
}

void CArea::Reorder()
{
    // curves may have been added with wrong directions
    // test all kurves to see which one are outsides and which are insides and
    // make sure outsides are anti-clockwise and insides are clockwise

    // returns 0, if the curves are OK
    // returns 1, if the curves are overlapping

    CAreaOrderer ao;
    for (std::list<CCurve>::iterator It = m_curves.begin(), ItNext = It; It != m_curves.end();
         It = ItNext) {
        ++ItNext;
        CCurve& curve = *It;
        if (!It->IsClosed()) {
            continue;
        }
        ao.Insert(std::make_shared<CCurve>(curve));
        if (m_set_processing_length_in_split) {
            CArea::m_processing_done += (m_split_processing_length / m_curves.size());
        }
        m_curves.erase(It);
    }

    if (ao.m_top_level) {
        ao.m_top_level->GetArea(*this);
    }
}

class ZigZag
{
public:
    CCurve zig;
    CCurve zag;
    ZigZag(const CCurve& Zig, const CCurve& Zag)
        : zig(Zig)
        , zag(Zag)
    {}
};

static double stepover_for_pocket = 0.0;
static std::list<ZigZag> zigzag_list_for_zigs;
static std::list<CCurve>* curve_list_for_zigs = NULL;
static bool rightward_for_zigs = true;
static double sin_angle_for_zigs = 0.0;
static double cos_angle_for_zigs = 0.0;
static double sin_minus_angle_for_zigs = 0.0;
static double cos_minus_angle_for_zigs = 0.0;

static Point rotated_point(const Point& p)
{
    return Point(
        p.x * cos_angle_for_zigs - p.y * sin_angle_for_zigs,
        p.x * sin_angle_for_zigs + p.y * cos_angle_for_zigs
    );
}

static Point unrotated_point(const Point& p)
{
    return Point(
        p.x * cos_minus_angle_for_zigs - p.y * sin_minus_angle_for_zigs,
        p.x * sin_minus_angle_for_zigs + p.y * cos_minus_angle_for_zigs
    );
}

static CVertex rotated_vertex(const CVertex& v)
{
    if (v.m_type) {
        return CVertex(v.m_type, rotated_point(v.m_p), rotated_point(v.m_c));
    }
    return CVertex(v.m_type, rotated_point(v.m_p), Point(0, 0));
}

static CVertex unrotated_vertex(const CVertex& v)
{
    if (v.m_type) {
        return CVertex(v.m_type, unrotated_point(v.m_p), unrotated_point(v.m_c));
    }
    return CVertex(v.m_type, unrotated_point(v.m_p), Point(0, 0));
}

static void rotate_area(CArea& a)
{
    for (std::list<CCurve>::iterator It = a.m_curves.begin(); It != a.m_curves.end(); It++) {
        CCurve& curve = *It;
        for (std::list<CVertex>::iterator CIt = curve.m_vertices.begin();
             CIt != curve.m_vertices.end();
             CIt++) {
            CVertex& vt = *CIt;
            vt = rotated_vertex(vt);
        }
    }
}

void test_y_point(int i, const Point& p, Point& best_p, bool& found, int& best_index, double y, bool left_not_right)
{
    // only consider points at y
    if (fabs(p.y - y) < 0.002) {
        if (found) {
            // equal high point
            if (left_not_right) {
                // use the furthest left point
                if (p.x < best_p.x) {
                    best_p = p;
                    best_index = i;
                }
            }
            else {
                // use the furthest right point
                if (p.x > best_p.x) {
                    best_p = p;
                    best_index = i;
                }
            }
        }
        else {
            best_p = p;
            best_index = i;
            found = true;
        }
    }
}

static void make_zig_curve(const CCurve& input_curve, double y0, double y)
{
    CCurve curve(input_curve);

    if (rightward_for_zigs) {
        if (curve.IsClockwise()) {
            curve.Reverse();
        }
    }
    else {
        if (!curve.IsClockwise()) {
            curve.Reverse();
        }
    }

    // find a high point to start looking from
    Point top_left;
    int top_left_index = 0;
    bool top_left_found = false;
    Point top_right;
    int top_right_index = 0;
    bool top_right_found = false;
    Point bottom_left;
    int bottom_left_index = 0;
    bool bottom_left_found = false;

    int i = 0;
    for (std::list<CVertex>::const_iterator VIt = curve.m_vertices.begin();
         VIt != curve.m_vertices.end();
         VIt++, i++) {
        const CVertex& vertex = *VIt;

        test_y_point(i, vertex.m_p, top_right, top_right_found, top_right_index, y, !rightward_for_zigs);
        test_y_point(i, vertex.m_p, top_left, top_left_found, top_left_index, y, rightward_for_zigs);
        test_y_point(i, vertex.m_p, bottom_left, bottom_left_found, bottom_left_index, y0, rightward_for_zigs);
    }

    int start_index = 0;
    int end_index = 0;
    int zag_end_index = 0;

    if (bottom_left_found) {
        start_index = bottom_left_index;
    }
    else if (top_left_found) {
        start_index = top_left_index;
    }

    if (top_right_found) {
        end_index = top_right_index;
        zag_end_index = top_left_index;
    }
    else {
        end_index = bottom_left_index;
        zag_end_index = bottom_left_index;
    }
    if (end_index <= start_index) {
        end_index += (i - 1);
    }
    if (zag_end_index <= start_index) {
        zag_end_index += (i - 1);
    }

    CCurve zig, zag;

    bool zig_started = false;
    bool zig_finished = false;
    bool zag_finished = false;

    int v_index = 0;
    for (int i = 0; i < 2; i++) {
        // process the curve twice because we don't know where it will start
        if (zag_finished) {
            break;
        }
        for (std::list<CVertex>::const_iterator VIt = curve.m_vertices.begin();
             VIt != curve.m_vertices.end();
             VIt++) {
            if (i == 1 && VIt == curve.m_vertices.begin()) {
                continue;
            }

            const CVertex& vertex = *VIt;

            if (zig_finished) {
                zag.m_vertices.push_back(unrotated_vertex(vertex));
                if (v_index == zag_end_index) {
                    zag_finished = true;
                    break;
                }
            }
            else if (zig_started) {
                zig.m_vertices.push_back(unrotated_vertex(vertex));
                if (v_index == end_index) {
                    zig_finished = true;
                    if (v_index == zag_end_index) {
                        zag_finished = true;
                        break;
                    }
                    zag.m_vertices.push_back(unrotated_vertex(vertex));
                }
            }
            else {
                if (v_index == start_index) {
                    zig.m_vertices.push_back(unrotated_vertex(vertex));
                    zig_started = true;
                }
            }
            v_index++;
        }
    }

    if (zig_finished) {
        zigzag_list_for_zigs.emplace_back(zig, zag);
    }
}

void make_zig(const CArea& a, double y0, double y)
{
    for (std::list<CCurve>::const_iterator It = a.m_curves.begin(); It != a.m_curves.end(); It++) {
        const CCurve& curve = *It;
        make_zig_curve(curve, y0, y);
    }
}

namespace
{
struct ZigGridKey
{
    int64_t x;
    int64_t y;
    bool operator==(const ZigGridKey& o) const = default;
};

struct ZigGridKeyHash
{
    size_t operator()(const ZigGridKey& k) const noexcept
    {
        uint64_t h1 = static_cast<uint64_t>(k.x) * 0x9e3779b97f4a7c15ULL;
        uint64_t h2 = static_cast<uint64_t>(k.y) * 0xbf58476d1ce4e5b9ULL;
        return static_cast<size_t>(h1 ^ (h2 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2)));
    }
};

constexpr double ZIG_MATCH_TOL = 0.002;

inline ZigGridKey zigCell(const Point& p)
{
    return ZigGridKey {
        static_cast<int64_t>(std::floor(p.x / ZIG_MATCH_TOL)),
        static_cast<int64_t>(std::floor(p.y / ZIG_MATCH_TOL))
    };
}
}  // namespace

void reorder_zigs()
{
    std::vector<std::list<ZigZag>> chains;
    chains.reserve(zigzag_list_for_zigs.size());

    // Spatial hash of all vertices of all previously added zigs (for O(1) zag overlap removal)
    std::unordered_map<ZigGridKey, std::vector<Point>, ZigGridKeyHash> zigVertexGrid;
    // Spatial hash of active chain tail endpoints (cell -> chain indices)
    std::unordered_map<ZigGridKey, std::vector<size_t>, ZigGridKeyHash> chainTailGrid;

    for (ZigZag& zigzag : zigzag_list_for_zigs) {
        if (zigzag.zig.m_vertices.empty()) {
            continue;
        }

        // Check if the zag starts at a vertex of any existing zig (3x3 cell neighborhood)
        if (zigzag.zag.m_vertices.size() > 1) {
            const Point& zag_e = zigzag.zag.m_vertices.front().m_p;
            const ZigGridKey base = zigCell(zag_e);
            bool zag_removed = false;
            for (int64_t dx = -1; dx <= 1 && !zag_removed; ++dx) {
                for (int64_t dy = -1; dy <= 1 && !zag_removed; ++dy) {
                    auto it = zigVertexGrid.find(ZigGridKey {base.x + dx, base.y + dy});
                    if (it == zigVertexGrid.end()) {
                        continue;
                    }
                    for (const Point& vp : it->second) {
                        if (std::fabs(zag_e.x - vp.x) < ZIG_MATCH_TOL
                            && std::fabs(zag_e.y - vp.y) < ZIG_MATCH_TOL) {
                            zigzag.zag.m_vertices.clear();
                            zag_removed = true;
                            break;
                        }
                    }
                }
            }
        }

        // Find the earliest existing chain whose tail endpoint matches zig_s within ZIG_MATCH_TOL
        const Point& zig_s = zigzag.zig.m_vertices.front().m_p;
        const ZigGridKey sBase = zigCell(zig_s);
        size_t matchIdx = chains.size();
        for (int64_t dx = -1; dx <= 1; ++dx) {
            for (int64_t dy = -1; dy <= 1; ++dy) {
                auto it = chainTailGrid.find(ZigGridKey {sBase.x + dx, sBase.y + dy});
                if (it == chainTailGrid.end()) {
                    continue;
                }
                for (size_t idx : it->second) {
                    if (idx >= matchIdx) {
                        continue;
                    }
                    const Point& e = chains[idx].back().zig.m_vertices.back().m_p;
                    if (std::fabs(zig_s.x - e.x) < ZIG_MATCH_TOL
                        && std::fabs(zig_s.y - e.y) < ZIG_MATCH_TOL) {
                        matchIdx = idx;
                    }
                }
            }
        }

        const Point newTail = zigzag.zig.m_vertices.back().m_p;
        if (matchIdx < chains.size()) {
            // Remove matchIdx from its previous tail cell
            const Point oldTail = chains[matchIdx].back().zig.m_vertices.back().m_p;
            const ZigGridKey oldKey = zigCell(oldTail);
            auto oldIt = chainTailGrid.find(oldKey);
            if (oldIt != chainTailGrid.end()) {
                auto& vec = oldIt->second;
                auto pos = std::find(vec.begin(), vec.end(), matchIdx);
                if (pos != vec.end()) {
                    *pos = vec.back();
                    vec.pop_back();
                }
            }
            chains[matchIdx].push_back(zigzag);
            chainTailGrid[zigCell(newTail)].push_back(matchIdx);
        }
        else {
            const size_t newIdx = chains.size();
            chains.emplace_back();
            chains.back().push_back(zigzag);
            chainTailGrid[zigCell(newTail)].push_back(newIdx);
        }

        // Register all vertices of the newly added zig in zigVertexGrid
        for (const CVertex& v : zigzag.zig.m_vertices) {
            zigVertexGrid[zigCell(v.m_p)].push_back(v.m_p);
        }
    }

    zigzag_list_for_zigs.clear();

    for (std::list<ZigZag>& zigzag_list : chains) {
        if (zigzag_list.empty()) {
            continue;
        }

        curve_list_for_zigs->push_back(CCurve());
        for (std::list<ZigZag>::const_iterator It = zigzag_list.begin(); It != zigzag_list.end();) {
            const ZigZag& zigzag = *It;
            for (std::list<CVertex>::const_iterator It2 = zigzag.zig.m_vertices.begin();
                 It2 != zigzag.zig.m_vertices.end();
                 It2++) {
                if (It2 == zigzag.zig.m_vertices.begin() && It != zigzag_list.begin()) {
                    continue;  // only add the first vertex if doing the first zig
                }
                const CVertex& v = *It2;
                curve_list_for_zigs->back().m_vertices.push_back(v);
            }

            It++;
            if (It == zigzag_list.end()) {
                for (std::list<CVertex>::const_iterator It2 = zigzag.zag.m_vertices.begin();
                     It2 != zigzag.zag.m_vertices.end();
                     It2++) {
                    if (It2 == zigzag.zag.m_vertices.begin()) {
                        continue;  // don't add the first vertex of the zag
                    }
                    const CVertex& v = *It2;
                    curve_list_for_zigs->back().m_vertices.push_back(v);
                }
            }
        }
    }
}

static void zigzag(const CArea& input_a)
{
    if (input_a.m_curves.size() == 0) {
        CArea::m_processing_done += CArea::m_single_area_processing_length;
        return;
    }

    CArea a(input_a);
    rotate_area(a);

    CBox2D b;
    a.GetBox(b);

    const double x0 = b.MinX() - 1.0;
    const double x1 = b.MaxX() + 1.0;

    const double height = b.MaxY() - b.MinY();
    const int num_steps = int(height / stepover_for_pocket + 1);
    Point null_point(0, 0);
    rightward_for_zigs = true;

    if (CArea::m_please_abort) {
        return;
    }

    // Precompute exact strip Y coordinates matching iterative addition
    std::vector<double> ys(static_cast<size_t>(num_steps) + 1);
    ys[0] = b.MinY();
    for (int i = 0; i < num_steps; ++i) {
        ys[static_cast<size_t>(i) + 1] = ys[static_cast<size_t>(i)] + stepover_for_pocket;
    }

    // Precompute Y-bounds of each curve in `a` so chunks only clip curves overlapping their Y-band
    std::vector<std::pair<const CCurve*, CBox2D>> curveBoxes;
    curveBoxes.reserve(a.m_curves.size());
    for (const CCurve& curve : a.m_curves) {
        CBox2D cb;
        curve.GetBox(cb);
        curveBoxes.emplace_back(&curve, cb);
    }

    auto makeStripRect = [&](double y0, double y1) {
        CCurve c;
        Point p0(x0, y0);
        Point p1(x0, y1);
        Point p2(x1, y1);
        Point p3(x1, y0);
        c.m_vertices.emplace_back(0, p0, null_point);
        c.m_vertices.emplace_back(0, p3, null_point);
        c.m_vertices.emplace_back(0, p2, null_point);
        c.m_vertices.emplace_back(0, p1, null_point);
        c.m_vertices.emplace_back(0, p0, null_point);
        return c;
    };

    const double step_percent_increment = 0.8 * CArea::m_single_area_processing_length / num_steps;
    const double yTol = 2.0 / CArea::m_clipper_scale;
    const bool canBatchStrips = (stepover_for_pocket * CArea::m_clipper_scale > 4.0);

    if (!canBatchStrips) {
        for (int i = 0; i < num_steps; i++) {
            const double y0 = ys[static_cast<size_t>(i)];
            const double y1 = ys[static_cast<size_t>(i) + 1];
            CArea activeA;
            for (const auto& [cp, cb] : curveBoxes) {
                if (cb.m_valid && cb.MaxY() >= y0 - yTol && cb.MinY() <= y1 + yTol) {
                    activeA.m_curves.push_back(*cp);
                }
            }
            if (!activeA.m_curves.empty()) {
                CArea a2;
                a2.m_curves.push_back(makeStripRect(y0, y1));
                a2.Intersect(activeA);
                make_zig(a2, y0, y1);
            }
            rightward_for_zigs = !rightward_for_zigs;
            if (CArea::m_please_abort) {
                return;
            }
            CArea::m_processing_done += step_percent_increment;
        }
    }
    else {
        // Batch strips in chunks, separating even and odd strips so strips within each
        // batch are separated by a full stepover gap and clipped in a single Clipper2 sweep.
        constexpr int CHUNK_STRIPS = 128;
        std::vector<CArea> stripResults(CHUNK_STRIPS);

        for (int chunkStart = 0; chunkStart < num_steps; chunkStart += CHUNK_STRIPS) {
            if (CArea::m_please_abort) {
                return;
            }
            const int chunkEnd = std::min(num_steps, chunkStart + CHUNK_STRIPS);
            const int chunkLen = chunkEnd - chunkStart;
            const double chunkY0 = ys[static_cast<size_t>(chunkStart)];
            const double chunkY1 = ys[static_cast<size_t>(chunkEnd)];

            CArea activeA;
            for (const auto& [cp, cb] : curveBoxes) {
                if (cb.m_valid && cb.MaxY() >= chunkY0 - yTol && cb.MinY() <= chunkY1 + yTol) {
                    activeA.m_curves.push_back(*cp);
                }
            }

            if (!activeA.m_curves.empty()) {
                for (int k = 0; k < chunkLen; ++k) {
                    stripResults[static_cast<size_t>(k)].m_curves.clear();
                }

                for (int parity = 0; parity < 2; ++parity) {
                    CArea batchStrips;
                    for (int i = chunkStart + parity; i < chunkEnd; i += 2) {
                        batchStrips.m_curves.push_back(
                            makeStripRect(ys[static_cast<size_t>(i)], ys[static_cast<size_t>(i) + 1])
                        );
                    }
                    if (batchStrips.m_curves.empty()) {
                        continue;
                    }
                    batchStrips.Intersect(activeA);

                    for (const CCurve& outCurve : batchStrips.m_curves) {
                        CBox2D cb;
                        outCurve.GetBox(cb);
                        if (!cb.m_valid) {
                            continue;
                        }
                        const double cy = 0.5 * (cb.MinY() + cb.MaxY());
                        const double baseY = chunkY0 + (parity + 0.5) * stepover_for_pocket;
                        int slot = static_cast<int>(std::llround((cy - baseY) / (2.0 * stepover_for_pocket)));
                        int localIdx = parity + 2 * slot;
                        if (localIdx < 0) {
                            localIdx = parity;
                        }
                        if (localIdx >= chunkLen) {
                            localIdx = chunkLen - 1;
                            if ((localIdx & 1) != parity) {
                                localIdx = std::max(0, localIdx - 1);
                            }
                        }
                        stripResults[static_cast<size_t>(localIdx)].m_curves.push_back(outCurve);
                    }
                }

                for (int k = 0; k < chunkLen; ++k) {
                    const int i = chunkStart + k;
                    if (!stripResults[static_cast<size_t>(k)].m_curves.empty()) {
                        make_zig(
                            stripResults[static_cast<size_t>(k)],
                            ys[static_cast<size_t>(i)],
                            ys[static_cast<size_t>(i) + 1]
                        );
                    }
                    rightward_for_zigs = !rightward_for_zigs;
                }
            }
            else if (chunkLen & 1) {
                rightward_for_zigs = !rightward_for_zigs;
            }

            CArea::m_processing_done += step_percent_increment * chunkLen;
        }
    }

    reorder_zigs();
    CArea::m_processing_done += 0.2 * CArea::m_single_area_processing_length;
}

void CArea::SplitAndMakePocketToolpath(std::list<CCurve>& curve_list, const CAreaPocketParams& params) const
{
    CArea::m_processing_done = 0.0;

    std::list<CArea> areas;
    m_split_processing_length = 50.0;  // jump to 50 percent after split
    m_set_processing_length_in_split = true;
    Split(areas);
    m_set_processing_length_in_split = false;
    CArea::m_processing_done = m_split_processing_length;

    if (areas.size() == 0) {
        return;
    }

    double single_area_length = 50.0 / areas.size();

    for (std::list<CArea>::iterator It = areas.begin(); It != areas.end(); It++) {
        CArea::m_single_area_processing_length = single_area_length;
        CArea& ar = *It;
        ar.MakePocketToolpath(curve_list, params);
    }
}

void CArea::MakePocketToolpath(std::list<CCurve>& curve_list, const CAreaPocketParams& params) const
{
    double radians_angle = params.zig_angle * M_PI / 180;
    sin_angle_for_zigs = sin(-radians_angle);
    cos_angle_for_zigs = cos(-radians_angle);
    sin_minus_angle_for_zigs = sin(radians_angle);
    cos_minus_angle_for_zigs = cos(radians_angle);
    stepover_for_pocket = params.stepover;

    CArea a_offset = *this;
    double current_offset = params.tool_radius + params.extra_offset;

    a_offset.Offset(-current_offset);

    if (params.mode == ZigZagPocketMode || params.mode == ZigZagThenSingleOffsetPocketMode) {
        curve_list_for_zigs = &curve_list;
        zigzag(a_offset);
    }
    else if (params.mode == SpiralPocketMode) {
        std::list<CArea> m_areas;
        a_offset.Split(m_areas);
        if (CArea::m_please_abort) {
            return;
        }
        if (m_areas.size() == 0) {
            CArea::m_processing_done += CArea::m_single_area_processing_length;
            return;
        }

        CArea::m_single_area_processing_length /= m_areas.size();

        for (std::list<CArea>::iterator It = m_areas.begin(); It != m_areas.end(); It++) {
            CArea& a2 = *It;
            a2.MakeOnePocketCurve(curve_list, params);
        }
    }

    if (params.mode == SingleOffsetPocketMode || params.mode == ZigZagThenSingleOffsetPocketMode) {
        // if there are already curves, attempt to start the offset from the current tool position
        bool done = false;
        if (!curve_list.empty() && !curve_list.back().m_vertices.empty()) {
            // find the closest curve to the start point
            const Point start = curve_list.back().m_vertices.back().m_p;
            auto curve_itmin = a_offset.m_curves.begin();
            double dmin = Point::tolerance;
            for (auto it = a_offset.m_curves.begin(); it != a_offset.m_curves.end(); it++) {
                const double dist = it->NearestPoint(start).dist(start);
                if (dist < dmin) {
                    dmin = dist;
                    curve_itmin = it;
                }
            }

            // if the start point is on that curve (within Point::tolerance), do the profile
            // starting on that curve
            if (dmin < Point::tolerance) {
                // split the curve into two parts -- starting with this point, and ending with this
                // point
                CCurve startCurve;
                CCurve endCurve;

                std::list<Span> spans;
                curve_itmin->GetSpans(spans);
                int imin = -1;
                double dmin = std::numeric_limits<double>::max();
                Point nmin;
                Span smin;
                {
                    int i = 0;
                    for (auto it = spans.begin(); it != spans.end(); i++, it++) {
                        const Point nearest = it->NearestPoint(start);
                        const double dist = nearest.dist(start);
                        if (dist < dmin) {
                            dmin = dist;
                            imin = i;
                            nmin = nearest;
                            smin = *it;
                        }
                    }
                }

                startCurve.append(CVertex(nmin));
                endCurve.append(curve_itmin->m_vertices.front());
                {
                    int i = 0;
                    for (auto it = spans.begin(); it != spans.end(); i++, it++) {
                        if (i < imin) {
                            endCurve.append(it->m_v);
                        }
                        else if (i > imin) {
                            startCurve.append(it->m_v);
                        }
                        else {
                            if (nmin != endCurve.m_vertices.back().m_p) {
                                endCurve.append(CVertex(smin.m_v.m_type, nmin, smin.m_v.m_c));
                            }
                            if (nmin != it->m_v.m_p) {
                                startCurve.append(CVertex(smin.m_v.m_type, it->m_v.m_p, smin.m_v.m_c));
                            }
                        }
                    }
                }

                // append curves to the curve list: start curve, other curves wrapping around, end
                // curve
                const auto appendCurve = [&curve_list](const CCurve& curve) {
                    if (curve_list.size() > 0
                        && curve_list.back().m_vertices.back().m_p == curve.m_vertices.front().m_p) {
                        auto it = curve.m_vertices.begin();
                        for (it++; it != curve.m_vertices.end(); it++) {
                            curve_list.back().append(*it);
                        }
                    }
                    else {
                        curve_list.push_back(curve);
                    }
                };

                if (startCurve.m_vertices.size() > 1) {
                    appendCurve(startCurve);
                }
                {
                    auto it = curve_itmin;
                    for (it++; it != a_offset.m_curves.end(); it++) {
                        appendCurve(*it);
                    }
                }
                for (auto it = a_offset.m_curves.begin(); it != curve_itmin; it++) {
                    appendCurve(*it);
                }
                if (endCurve.m_vertices.size() > 1) {
                    appendCurve(endCurve);
                }


                done = true;
            }
        }

        // add the single offset too
        if (!done) {
            for (std::list<CCurve>::iterator It = a_offset.m_curves.begin();
                 It != a_offset.m_curves.end();
                 It++) {
                CCurve& curve = *It;
                curve_list.push_back(curve);
            }
        }
    }
}

void CArea::Split(std::list<CArea>& m_areas) const
{
    if (HolesLinked()) {
        for (std::list<CCurve>::const_iterator It = m_curves.begin(); It != m_curves.end(); It++) {
            const CCurve& curve = *It;
            m_areas.emplace_back();
            m_areas.back().m_curves.push_back(curve);
        }
    }
    else {
        CArea a = *this;
        a.Reorder();

        if (CArea::m_please_abort) {
            return;
        }

        for (std::list<CCurve>::const_iterator It = a.m_curves.begin(); It != a.m_curves.end(); It++) {
            const CCurve& curve = *It;
            if (curve.IsClockwise()) {
                if (m_areas.size() > 0) {
                    m_areas.back().m_curves.push_back(curve);
                }
            }
            else {
                m_areas.emplace_back();
                m_areas.back().m_curves.push_back(curve);
            }
        }
    }
}

double CArea::GetArea(bool always_add) const
{
    // returns the area of the area
    double area = 0.0;
    for (std::list<CCurve>::const_iterator It = m_curves.begin(); It != m_curves.end(); It++) {
        const CCurve& curve = *It;
        double a = curve.GetArea();
        if (always_add) {
            area += fabs(a);
        }
        else {
            area += a;
        }
    }
    return area;
}

eOverlapType GetOverlapType(const CCurve& c1, const CCurve& c2)
{
    CBox2D b1, b2;
    c1.GetBox(b1);
    c2.GetBox(b2);
    if (!b1.m_valid) {
        return eInside;
    }
    if (!b2.m_valid) {
        return eOutside;
    }
    const double tol = 2.0 / CArea::m_clipper_scale;
    if (!b1.Overlaps(b2, tol)) {
        return eSiblings;
    }

    CArea a1;
    a1.m_curves.push_back(c1);
    CArea a2;
    a2.m_curves.push_back(c2);

    return GetOverlapType(a1, a2);
}

eOverlapType GetOverlapType(const CArea& a1, const CArea& a2)
{
    CBox2D b1, b2;
    a1.GetBox(b1);
    a2.GetBox(b2);
    if (!b1.m_valid) {
        return eInside;
    }
    if (!b2.m_valid) {
        return eOutside;
    }

    const double tol = 2.0 / CArea::m_clipper_scale;
    if (!b1.Overlaps(b2, tol)) {
        return eSiblings;
    }

    if (b2.Contains(b1, tol)) {
        CArea A1(a1);
        A1.Subtract(a2);
        if (A1.m_curves.size() == 0) {
            return eInside;
        }
    }

    if (b1.Contains(b2, tol)) {
        CArea A2(a2);
        A2.Subtract(a1);
        if (A2.m_curves.size() == 0) {
            return eOutside;
        }
    }

    CArea A1(a1);
    A1.Intersect(a2);
    if (A1.m_curves.size() == 0) {
        return eSiblings;
    }

    return eCrossing;
}

}  // namespace heeks
