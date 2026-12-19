// SPDX-License-Identifier: LGPL-2.1-or-later
/***************************************************************************
 *   Copyright (c) 2026 FreeCAD project contributors                        *
 *                                                                         *
 *   This file is part of FreeCAD.                                         *
 *                                                                         *
 *   FreeCAD is free software: you can redistribute it and/or modify it    *
 *   under the terms of the GNU Lesser General Public License as           *
 *   published by the Free Software Foundation, either version 2.1 of the  *
 *   License, or (at your option) any later version.                       *
 *                                                                         *
 *   FreeCAD is distributed in the hope that it will be useful, but        *
 *   WITHOUT ANY WARRANTY; without even the implied warranty of            *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU      *
 *   Lesser General Public License for more details.                       *
 *                                                                         *
 *   You should have received a copy of the GNU Lesser General Public      *
 *   License along with FreeCAD. If not, see                               *
 *   <https://www.gnu.org/licenses/>.                                      *
 *                                                                         *
 **************************************************************************/

// cam_accel: C++ ports of CAM-op inner loops that were interpreted Python.
//
// extract_layers: the Waterline op's grid-based layer extraction, ported from
// Path/Op/Waterline.py (_createTopoMap, _bufferTopoMap, _highlightWaterline,
// _extractWaterlines, _trackLoop, _findNextWlPoint) statement by statement so
// that the loops it returns are identical to the Python original. The Python
// version walked every cell of the drop-cutter grid several times per layer in
// interpreted loops (minutes for a 10 M-cell scan with 50 layers); this does the
// same work in C++, with layers processed in parallel.

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <boost/algorithm/string.hpp>

#include "Command.h"
#include "CommandPy.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace py = pybind11;

namespace
{

// Direction tables of _extractWaterlines: 8 neighbours repeated 3 times,
// clockwise or counter-clockwise depending on the cut mode.
const int lC_climb[24] = {-1, -1, -1, 0, 1, 1, 1, 0, -1, -1, -1, 0, 1, 1, 1, 0, -1, -1, -1, 0, 1, 1, 1, 0};
const int pC_climb[24] = {-1, 0, 1, 1, 1, 0, -1, -1, -1, 0, 1, 1, 1, 0, -1, -1, -1, 0, 1, 1, 1, 0, -1, -1};
const int lC_conv[24] = {1, 1, 1, 0, -1, -1, -1, 0, 1, 1, 1, 0, -1, -1, -1, 0, 1, 1, 1, 0, -1, -1, -1, 0};
const int pC_conv[24] = {-1, 0, 1, 1, 1, 0, -1, -1, -1, 0, 1, 1, 1, 0, -1, -1, -1, 0, 1, 1, 1, 0, -1, -1};

// A topo map with a one-cell border of zeros: rows = lenSL + 2, cols = pntsPerLine + 2.
struct TopoMap
{
    long rows, cols;
    std::vector<uint8_t> v;
    TopoMap(long r, long c)
        : rows(r)
        , cols(c)
        , v(static_cast<size_t>(r) * c, 0)
    {}
    uint8_t& at(long l, long p)
    {
        return v[static_cast<size_t>(l) * cols + p];
    }
    uint8_t at(long l, long p) const
    {
        return v[static_cast<size_t>(l) * cols + p];
    }
};

// _createTopoMap + _bufferTopoMap: 2 where the scan is above the layer, else 0, bordered by 0.
void createTopoMap(const double* z, long lenSL, long pntsPerLine, double layDep, TopoMap& TM)
{
    for (long L = 0; L < lenSL; ++L) {
        const double* row = z + static_cast<size_t>(L) * pntsPerLine;
        uint8_t* out = &TM.at(L + 1, 1);
        for (long P = 0; P < pntsPerLine; ++P) {
            out[P] = row[P] > layDep ? 2 : 0;
        }
    }
}

// _highlightWaterline(extraMaterial=4, insCorn=9), same passes in the same order.
void highlightWaterline(TopoMap& TM, uint8_t extraMaterial, uint8_t insCorn)
{
    const long lastPnt = TM.cols - 1;
    const long lastLn = TM.rows - 1;

    // ("--Convert parallel data to ridges")
    for (long lin = 1; lin < lastLn; ++lin) {
        uint8_t* row = &TM.at(lin, 0);
        for (long pt = 1; pt < lastPnt; ++pt) {
            if (row[pt] == 0) {
                if (row[pt + 1] == 2) {  // step up
                    row[pt] = 1;
                }
                if (row[pt - 1] == 2) {  // step down
                    row[pt] = 1;
                }
            }
        }
    }

    // ("--Convert perpendicular data to ridges and highlight ridges")
    for (long pt = 1; pt < lastPnt; ++pt) {
        int highFlag = 0;
        for (long lin = 1; lin < lastLn; ++lin) {
            if (TM.at(lin, pt) == 0) {
                highFlag = 0;
                if (TM.at(lin + 1, pt) == 2) {  // step up
                    TM.at(lin, pt) = 1;
                }
                if (TM.at(lin - 1, pt) == 2) {  // step down
                    TM.at(lin, pt) = 1;
                }
            }
            else if (TM.at(lin, pt) == 2) {
                highFlag += 1;
                if (highFlag == 3) {
                    if (TM.at(lin - 1, pt - 1) < 2 || TM.at(lin - 1, pt + 1) < 2) {
                        highFlag = 2;
                    }
                    else {
                        TM.at(lin - 1, pt) = extraMaterial;
                        highFlag = 2;
                    }
                }
            }
        }
    }

    // ("--Square corners")
    for (long pt = 1; pt < lastPnt; ++pt) {
        for (long lin = 1; lin < lastLn; ++lin) {
            if (TM.at(lin, pt) == 1) {  // point == 1
                bool cont = true;
                if (TM.at(lin + 1, pt) == 0) {          // forward == 0
                    if (TM.at(lin + 1, pt - 1) == 1) {  // forward left == 1
                        if (TM.at(lin, pt - 1) == 2) {  // left == 2
                            TM.at(lin + 1, pt) = 1;     // square the corner
                            cont = false;
                        }
                    }
                    if (cont && TM.at(lin + 1, pt + 1) == 1) {  // forward right == 1
                        if (TM.at(lin, pt + 1) == 2) {          // right == 2
                            TM.at(lin + 1, pt) = 1;             // square the corner
                        }
                    }
                    cont = true;
                }
                if (TM.at(lin - 1, pt) == 0) {          // back == 0
                    if (TM.at(lin - 1, pt - 1) == 1) {  // back left == 1
                        if (TM.at(lin, pt - 1) == 2) {  // left == 2
                            TM.at(lin - 1, pt) = 1;     // square the corner
                            cont = false;
                        }
                    }
                    if (cont && TM.at(lin - 1, pt + 1) == 1) {  // back right == 1
                        if (TM.at(lin, pt + 1) == 2) {          // right == 2
                            TM.at(lin - 1, pt) = 1;             // square the corner
                        }
                    }
                }
            }
        }
    }

    // remove inside corners
    for (long pt = 1; pt < lastPnt; ++pt) {
        for (long lin = 1; lin < lastLn; ++lin) {
            if (TM.at(lin, pt) == 1) {  // point == 1
                if (TM.at(lin, pt + 1) == 1) {
                    if (TM.at(lin - 1, pt + 1) == 1 || TM.at(lin + 1, pt + 1) == 1) {
                        TM.at(lin, pt + 1) = insCorn;
                    }
                }
                else if (TM.at(lin, pt - 1) == 1) {
                    if (TM.at(lin - 1, pt - 1) == 1 || TM.at(lin + 1, pt - 1) == 1) {
                        TM.at(lin, pt - 1) = insCorn;
                    }
                }
            }
        }
    }
}

struct Next
{
    long l, p;
    int num;
};

// _findNextWlPoint
Next findNextWlPoint(const TopoMap& TM, const int* lC, const int* pC, long cl, long cp, long pl, long pp)
{
    const long dl = cl - pl;
    const long dp = cp - pp;
    int num = 0;
    int i = 3;
    int s = 0;
    int mtch = 0;
    bool found = false;
    while (mtch < 8) {  // check all 8 points around current point
        if (lC[i] == dl) {
            if (pC[i] == dp) {
                s = i - 3;
                found = true;
                // Check for y branch where current point is connection between branches
                for (int y = 1; y < mtch; ++y) {
                    if (lC[i + y] == dl) {
                        if (pC[i + y] == dp) {
                            num = 1;
                            break;
                        }
                    }
                }
                break;
            }
        }
        i += 1;
        mtch += 1;
    }
    if (!found) {
        return {cl, cp, num};
    }
    for (int r = 0; r < 8; ++r) {
        const long l = cl + lC[s + r];
        const long p = cp + pC[s + r];
        if (TM.at(l, p) == 1) {
            return {l, p, num};
        }
    }
    return {cl, cp, num};
}

// _trackLoop: appends (L-1, P-1) grid indices (unbuffered coordinates) to loop.
void trackLoop(TopoMap& TM, const int* lC, const int* pC, long L, long P, std::vector<long>& loop)
{
    loop.clear();
    loop.push_back(L - 1);
    loop.push_back(P - 1);
    long curL = L, curP = P;
    long prvL = L, prvP = P - 1;
    bool follow = true;
    long ptc = 0;
    const long ptLmt = 200000;
    while (follow) {
        ptc += 1;
        if (ptc > ptLmt) {
            break;  // Python: debug message, stop following
        }
        const Next nxt = findNextWlPoint(TM, lC, pC, curL, curP, prvL, prvP);
        loop.push_back(nxt.l - 1);
        loop.push_back(nxt.p - 1);
        TM.at(nxt.l, nxt.p) = static_cast<uint8_t>(nxt.num);  // Mute the point, if not Y stem
        if (nxt.l == L && nxt.p == P) {  // loop complete
            follow = false;
        }
        else if (nxt.l == curL && nxt.p == curP) {  // line cannot be detected
            follow = false;
        }
        prvL = curL;
        prvP = curP;
        curL = nxt.l;
        curP = nxt.p;
    }
}

// _extractWaterlines: up to 5 scans of the map, each tracing every remaining 1 cell.
void extractWaterlines(TopoMap& TM, bool climb, std::vector<std::vector<long>>& loops)
{
    const int* lC = climb ? lC_climb : lC_conv;
    const int* pC = climb ? pC_climb : pC_conv;
    const long lastPnt = TM.cols - 1;
    const long lastLn = TM.rows - 1;
    const int maxSrchs = 5;
    int srchCnt = 1;
    bool srch = true;
    std::vector<long> loop;
    while (srch) {
        srch = false;
        if (srchCnt > maxSrchs) {
            break;
        }
        for (long L = 1; L < lastLn; ++L) {
            for (long P = 1; P < lastPnt; ++P) {
                if (TM.at(L, P) == 1) {
                    srch = true;
                    trackLoop(TM, lC, pC, L, P, loop);
                    TM.at(L, P) = 0;  // Mute the starting point
                    loops.push_back(loop);
                }
            }
        }
        srchCnt += 1;
    }
}

}  // namespace

// extract_layers(z, lay_deps, climb) -> [[ (n_i, 2) int64 arrays of (row, col) ], ...] per layer.
// z: (lenSL, pntsPerLine) float64 drop-cutter heights (depth offset already applied).
py::list extract_layers(py::array_t<double, py::array::c_style | py::array::forcecast> z,
                        py::array_t<double, py::array::c_style | py::array::forcecast> layDeps,
                        bool climb)
{
    if (z.ndim() != 2) {
        throw std::invalid_argument("extract_layers: z must be a 2-D array (scan lines x points)");
    }
    const long lenSL = static_cast<long>(z.shape(0));
    const long pntsPerLine = static_cast<long>(z.shape(1));
    const double* zp = z.data();
    const long nLayers = static_cast<long>(layDeps.size());
    const double* deps = layDeps.data();

    std::vector<std::vector<std::vector<long>>> perLayer(nLayers);
    {
        py::gil_scoped_release release;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (long i = 0; i < nLayers; ++i) {
            TopoMap TM(lenSL + 2, pntsPerLine + 2);
            createTopoMap(zp, lenSL, pntsPerLine, deps[i], TM);
            highlightWaterline(TM, 4, 9);
            extractWaterlines(TM, climb, perLayer[i]);
        }
    }

    py::list result;
    for (long i = 0; i < nLayers; ++i) {
        py::list layer;
        for (const std::vector<long>& loop : perLayer[i]) {
            py::array_t<int64_t> a({static_cast<py::ssize_t>(loop.size() / 2), static_cast<py::ssize_t>(2)});
            int64_t* d = a.mutable_data();
            for (size_t k = 0; k < loop.size(); ++k) {
                d[k] = static_cast<int64_t>(loop[k]);
            }
            layer.append(a);
        }
        result.append(layer);
    }
    return result;
}

// simplify3d(points, tolerance) -> int64 indices of the points kept by
// PathScripts.PathUtils.simplify3dLine (Ramer-Douglas-Peucker, stack based), reproducing its
// arithmetic exactly: Base::Vector3d::DistanceToLineSegment (which returns p1 itself for a
// zero-length segment), Length(), strict '>' comparisons and the same traversal order.
py::array_t<int64_t> simplify3d(py::array_t<double, py::array::c_style | py::array::forcecast> points,
                                double tolerance)
{
    if (points.ndim() != 2 || points.shape(1) != 3) {
        throw std::invalid_argument("simplify3d: points must be an (N, 3) array");
    }
    const long n = static_cast<long>(points.shape(0));
    const double* P = points.data();
    std::vector<int64_t> results;
    if (n == 0) {
        throw std::out_of_range("simplify3d: empty point list");
    }
    results.reserve(64);
    std::vector<std::pair<long, long>> stack;
    stack.emplace_back(0, n - 1);
    while (!stack.empty()) {
        const long start = stack.back().first;
        const long end = stack.back().second;
        stack.pop_back();
        if (end - start < 2) {
            for (long i = start; i < end; ++i) {
                results.push_back(i);
            }
            continue;
        }
        const double* p1 = P + 3 * start;
        const double* p2 = P + 3 * end;
        const double lx = p1[0] - p2[0], ly = p1[1] - p2[1], lz = p1[2] - p2[2];
        const double len2 = lx * lx + ly * ly + lz * lz;
        const double dx = p2[0] - p1[0], dy = p2[1] - p1[1], dz = p2[2] - p1[2];
        long maxIndex = 0;
        double maxDistance = 0.0;
        for (long i = start + 1; i < end; ++i) {
            const double* q = P + 3 * i;
            double distance;
            if (len2 == 0) {
                distance = std::sqrt((p1[0] * p1[0]) + (p1[1] * p1[1]) + (p1[2] * p1[2]));
            }
            else {
                const double px = q[0] - p1[0], py = q[1] - p1[1], pz = q[2] - p1[2];
                const double dot = (px * dx) + (py * dy) + (pz * dz);
                const double t = std::clamp<double>(dot / len2, 0, 1);
                const double ex = dx * t - px, ey = dy * t - py, ez = dz * t - pz;
                distance = std::sqrt((ex * ex) + (ey * ey) + (ez * ez));
            }
            if (distance > maxDistance) {
                maxDistance = distance;
                maxIndex = i;
            }
        }
        if (maxDistance > tolerance && maxIndex > start) {
            stack.emplace_back(maxIndex, end);
            stack.emplace_back(start, maxIndex);
        }
        else {
            results.push_back(start);
        }
    }
    results.push_back(n - 1);
    py::array_t<int64_t> a(static_cast<py::ssize_t>(results.size()));
    std::copy(results.begin(), results.end(), a.mutable_data());
    return a;
}

// clip_lines(polygons, lines) -> (k, 5) float64 array of [line index, x0, y0, x1, y1]:
// the parts of each line segment (x0,y0)-(x1,y1) that lie inside the union of the closed
// polygons (even-odd rule; a point is inside when the ray from it crosses an odd number of
// polygon edges). Replaces Part's `face.common(lines)` for planar polygonal regions:
// segments come out in line order and, within a line, in the line's direction.
py::array_t<double> clip_lines(py::list polygons,
                               py::array_t<double, py::array::c_style | py::array::forcecast> lines)
{
    struct Edge
    {
        double x0, y0, x1, y1;
    };
    std::vector<Edge> edges;
    double bxmin = 1e300, bxmax = -1e300, bymin = 1e300, bymax = -1e300;
    for (py::handle h : polygons) {
        py::array_t<double, py::array::c_style | py::array::forcecast> poly = py::cast<py::array_t<double, py::array::c_style | py::array::forcecast>>(h);
        if (poly.ndim() != 2 || poly.shape(1) != 2 || poly.shape(0) < 3) {
            throw std::invalid_argument("clip_lines: each polygon must be an (n >= 3, 2) array");
        }
        const long n = static_cast<long>(poly.shape(0));
        const double* P = poly.data();
        for (long i = 0; i < n; ++i) {
            const long j = (i + 1) % n;
            Edge e {P[2 * i], P[2 * i + 1], P[2 * j], P[2 * j + 1]};
            if (e.x0 == e.x1 && e.y0 == e.y1) {
                continue;
            }
            edges.push_back(e);
            bxmin = std::min(bxmin, std::min(e.x0, e.x1));
            bxmax = std::max(bxmax, std::max(e.x0, e.x1));
            bymin = std::min(bymin, std::min(e.y0, e.y1));
            bymax = std::max(bymax, std::max(e.y0, e.y1));
        }
    }
    if (lines.ndim() != 2 || lines.shape(1) != 4) {
        throw std::invalid_argument("clip_lines: lines must be an (m, 4) array of x0 y0 x1 y1");
    }
    const long m = static_cast<long>(lines.shape(0));
    const double* L = lines.data();
    std::vector<double> out;
    std::vector<double> ts;
    for (long li = 0; li < m; ++li) {
        const double ax = L[4 * li], ay = L[4 * li + 1], bx = L[4 * li + 2], by = L[4 * li + 3];
        const double dx = bx - ax, dy = by - ay;
        if (std::max(ax, bx) < bxmin || std::min(ax, bx) > bxmax || std::max(ay, by) < bymin || std::min(ay, by) > bymax) {
            continue;
        }
        // Crossing parameters along the line. An edge counts when its endpoints are on
        // strictly different sides of the line under the half-open rule (side(p0) > 0) !=
        // (side(p1) > 0), so a vertex exactly on the line is counted once, not twice.
        ts.clear();
        for (const Edge& e : edges) {
            const double s0 = dx * (e.y0 - ay) - dy * (e.x0 - ax);
            const double s1 = dx * (e.y1 - ay) - dy * (e.x1 - ax);
            if ((s0 > 0) == (s1 > 0)) {
                continue;
            }
            // intersection parameter on the line: solve a + t*d = e0 + u*(e1 - e0)
            const double ex = e.x1 - e.x0, ey = e.y1 - e.y0;
            const double den = dx * ey - dy * ex;
            if (den == 0) {
                continue;
            }
            const double t = ((e.x0 - ax) * ey - (e.y0 - ay) * ex) / den;
            ts.push_back(t);
        }
        if (ts.size() < 2) {
            continue;
        }
        std::sort(ts.begin(), ts.end());
        // even-odd: inside between crossings 0-1, 2-3, ...; clip to the segment [0, 1]
        for (size_t k = 0; k + 1 < ts.size(); k += 2) {
            double t0 = std::max(ts[k], 0.0), t1 = std::min(ts[k + 1], 1.0);
            if (t1 <= t0) {
                continue;
            }
            const double x0 = (t0 == 0.0) ? ax : ax + t0 * dx;
            const double y0 = (t0 == 0.0) ? ay : ay + t0 * dy;
            const double x1 = (t1 == 1.0) ? bx : ax + t1 * dx;
            const double y1 = (t1 == 1.0) ? by : ay + t1 * dy;
            out.push_back(static_cast<double>(li));
            out.push_back(x0);
            out.push_back(y0);
            out.push_back(x1);
            out.push_back(y1);
        }
    }
    py::array_t<double> a({static_cast<py::ssize_t>(out.size() / 5), static_cast<py::ssize_t>(5)});
    std::copy(out.begin(), out.end(), a.mutable_data());
    return a;
}

// commands(name, keys, values) -> list of Path.Command: one command per row of the (N, k)
// float64 array `values`, with parameter names `keys` (upper-case letters, e.g. "X","Y","F").
// Equivalent to [Path.Command(name, dict(zip(keys, row))) for row in values] (same Parameters
// map, same G-code), without a Python dict and the per-key parsing for every command.
py::list commands(const std::string& name,
                  const std::vector<std::string>& keys,
                  py::array_t<double, py::array::c_style | py::array::forcecast> values)
{
    if (values.ndim() != 2 || static_cast<size_t>(values.shape(1)) != keys.size()) {
        throw std::invalid_argument("commands: values must be an (N, len(keys)) array");
    }
    const py::ssize_t n = values.shape(0);
    const size_t k = keys.size();
    const double* v = values.data();
    std::string sname = name;
    boost::to_upper(sname);
    std::vector<std::string> ukeys(keys);
    for (std::string& key : ukeys) {
        boost::to_upper(key);
    }
    Path::Command proto;
    proto.setFromGCode(sname);
    py::list out;
    for (py::ssize_t i = 0; i < n; ++i, v += k) {
        Path::Command* cmd = new Path::Command(proto);
        for (size_t j = 0; j < k; ++j) {
            cmd->Parameters[ukeys[j]] = v[j];
        }
        PyObject* obj = new Path::CommandPy(cmd);
        out.append(py::reinterpret_steal<py::object>(obj));
    }
    return out;
}

PYBIND11_MODULE(cam_accel, m)
{
    m.doc() = "C++ ports of CAM op inner loops: grid-based waterline layer extraction "
              "(Path/Op/Waterline.py) and simplify3dLine (PathScripts/PathUtils.py)";
    m.def("extract_layers", &extract_layers, py::arg("z"), py::arg("lay_deps"), py::arg("climb"),
          "Return, for each layer depth, the list of loops as (n, 2) int64 arrays of (scan line, "
          "point) indices into z. z is the (lines x points) array of drop-cutter heights.");
    m.def("simplify3d", &simplify3d, py::arg("points"), py::arg("tolerance"),
          "Indices of the points PathUtils.simplify3dLine keeps for an (N, 3) polyline.");
    m.def("commands", &commands, py::arg("name"), py::arg("keys"), py::arg("values"),
          "List of Path.Command(name, {key: value}) for every row of the (N, k) values array.");
    m.def("clip_lines", &clip_lines, py::arg("polygons"), py::arg("lines"),
          "Parts of the line segments (m, 4) inside the union of the (n, 2) polygons, as an "
          "(k, 5) array of [line index, x0, y0, x1, y1], in line order.");
}
