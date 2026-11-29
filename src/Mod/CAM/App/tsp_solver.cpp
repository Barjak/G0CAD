// SPDX-License-Identifier: LGPL-2.1-or-later

/***************************************************************************
 *   Copyright (c) 2025 Billy Huddleston <billy@ivdc.com>                  *
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU Lesser General Public License (LGPL)    *
 *   as published by the Free Software Foundation; either version 2 of     *
 *   the License, or (at your option) any later version.                   *
 *   for detail see the LICENCE text file.                                 *
 *                                                                         *
 *   This program is distributed in the hope that it will be useful,       *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of        *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the         *
 *   GNU Library General Public License for more details.                  *
 *                                                                         *
 *   You should have received a copy of the GNU Library General Public     *
 *   License along with this program; if not, write to the Free Software   *
 *   Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  *
 *   USA                                                                   *
 *                                                                         *
 ***************************************************************************/

#include "tsp_solver.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>
#include <Base/Precision.h>

namespace
{

constexpr size_t SMALL_N_THRESHOLD = 64;
constexpr size_t KNN_CANDIDATES = 24;
constexpr int MAX_OUTER_PASSES = 20;
constexpr int MAX_INNER_PASSES = 30;

inline double distSq2D(double x1, double y1, double x2, double y2) noexcept
{
    const double dx = x1 - x2;
    const double dy = y1 - y2;
    return dx * dx + dy * dy;
}

inline double dist2D(double x1, double y1, double x2, double y2) noexcept
{
    return std::sqrt(distSq2D(x1, y1, x2, y2));
}

inline double dist(const TSPPoint& a, const TSPPoint& b) noexcept
{
    return dist2D(a.x, a.y, b.x, b.y);
}

inline double distSquared(const TSPPoint& a, const TSPPoint& b) noexcept
{
    return distSq2D(a.x, a.y, b.x, b.y);
}

// Lightweight 2D KD-tree for O(N log N) nearest-neighbor tour construction and k-NN candidate lists.
class KDTree2D
{
public:
    struct Entry
    {
        double x;
        double y;
        int itemId;   // logical item index (e.g. point / tunnel / pair index)
        uint8_t tag;  // 0 = primary/start, 1 = alt/end
    };

private:
    struct Node
    {
        double minX, maxX, minY, maxY;
        int left = -1;
        int right = -1;
        int start = 0;
        int count = 0;
    };

    std::vector<Entry> entries_;
    std::vector<Node> nodes_;
    int root_ = -1;

    static constexpr int LEAF_SIZE = 8;

    int build(int start, int count)
    {
        const int idx = static_cast<int>(nodes_.size());
        nodes_.emplace_back();

        double minX = entries_[start].x, maxX = minX;
        double minY = entries_[start].y, maxY = minY;
        for (int i = start + 1; i < start + count; ++i) {
            minX = std::min(minX, entries_[i].x);
            maxX = std::max(maxX, entries_[i].x);
            minY = std::min(minY, entries_[i].y);
            maxY = std::max(maxY, entries_[i].y);
        }
        nodes_[idx].minX = minX;
        nodes_[idx].maxX = maxX;
        nodes_[idx].minY = minY;
        nodes_[idx].maxY = maxY;

        if (count <= LEAF_SIZE) {
            nodes_[idx].start = start;
            nodes_[idx].count = count;
            return idx;
        }

        const bool splitX = (maxX - minX) >= (maxY - minY);
        const int mid = start + count / 2;
        std::nth_element(
            entries_.begin() + start,
            entries_.begin() + mid,
            entries_.begin() + start + count,
            [splitX](const Entry& a, const Entry& b) {
                return splitX ? (a.x < b.x) : (a.y < b.y);
            }
        );

        const int leftIdx = build(start, mid - start);
        const int rightIdx = build(mid, start + count - mid);
        nodes_[idx].left = leftIdx;
        nodes_[idx].right = rightIdx;
        return idx;
    }

    static inline double boxDistSq(const Node& n, double qx, double qy) noexcept
    {
        double dx = 0.0;
        if (qx < n.minX) {
            dx = n.minX - qx;
        }
        else if (qx > n.maxX) {
            dx = qx - n.maxX;
        }
        double dy = 0.0;
        if (qy < n.minY) {
            dy = n.minY - qy;
        }
        else if (qy > n.maxY) {
            dy = qy - n.maxY;
        }
        return dx * dx + dy * dy;
    }

public:
    void build(std::vector<Entry> entries)
    {
        entries_ = std::move(entries);
        nodes_.clear();
        root_ = -1;
        if (!entries_.empty()) {
            nodes_.reserve(2 * entries_.size());
            root_ = build(0, static_cast<int>(entries_.size()));
        }
    }

    // Find the nearest unvisited entry to (qx, qy).
    // Optional tieBreakTol > 0 matches solve_impl's Y-axis tie-breaker within +/- tieBreakTol.
    bool nearestUnvisited(
        double qx,
        double qy,
        const std::vector<uint8_t>& visited,
        int& outItemId,
        uint8_t& outTag,
        double tieBreakTol = 0.0,
        double refStartY = 0.0
    ) const
    {
        if (root_ < 0) {
            return false;
        }
        double bestDistSq = std::numeric_limits<double>::max();
        double bestYDiff = std::numeric_limits<double>::max();
        outItemId = -1;
        outTag = 0;

        int stack[128];
        int sp = 0;
        stack[sp++] = root_;

        while (sp > 0) {
            const Node& node = nodes_[stack[--sp]];
            const double pruneLim = (bestDistSq < std::numeric_limits<double>::max())
                ? (bestDistSq + tieBreakTol)
                : std::numeric_limits<double>::max();
            if (boxDistSq(node, qx, qy) > pruneLim) {
                continue;
            }
            if (node.left < 0) {
                for (int i = node.start; i < node.start + node.count; ++i) {
                    const Entry& e = entries_[i];
                    if (visited[e.itemId]) {
                        continue;
                    }
                    const double d = distSq2D(qx, qy, e.x, e.y);
                    if (tieBreakTol > 0.0) {
                        if (d > bestDistSq + tieBreakTol) {
                            continue;
                        }
                        const double yDiff = std::abs(refStartY - e.y);
                        if (d < bestDistSq - tieBreakTol || yDiff < bestYDiff) {
                            bestDistSq = d;
                            bestYDiff = yDiff;
                            outItemId = e.itemId;
                            outTag = e.tag;
                        }
                    }
                    else if (d < bestDistSq) {
                        bestDistSq = d;
                        outItemId = e.itemId;
                        outTag = e.tag;
                    }
                }
                continue;
            }
            const double dL = boxDistSq(nodes_[node.left], qx, qy);
            const double dR = boxDistSq(nodes_[node.right], qx, qy);
            // Push farther child first so closer child is popped first
            if (dL <= dR) {
                if (dR <= pruneLim) {
                    stack[sp++] = node.right;
                }
                if (dL <= pruneLim) {
                    stack[sp++] = node.left;
                }
            }
            else {
                if (dL <= pruneLim) {
                    stack[sp++] = node.left;
                }
                if (dR <= pruneLim) {
                    stack[sp++] = node.right;
                }
            }
        }
        return outItemId != -1;
    }

    // Collect up to k distinct itemIds (excluding excludeItemId) nearest to (qx, qy).
    void kNearestItems(double qx, double qy, int excludeItemId, size_t k, std::vector<int>& out) const
    {
        out.clear();
        if (root_ < 0 || k == 0) {
            return;
        }
        // Maintain small sorted array of (distSq, itemId) of size <= k
        std::vector<std::pair<double, int>> best;
        best.reserve(k + 1);

        int stack[128];
        int sp = 0;
        stack[sp++] = root_;

        while (sp > 0) {
            const Node& node = nodes_[stack[--sp]];
            const double worst = (best.size() == k) ? best.back().first
                                                    : std::numeric_limits<double>::max();
            if (boxDistSq(node, qx, qy) >= worst) {
                continue;
            }
            if (node.left < 0) {
                for (int i = node.start; i < node.start + node.count; ++i) {
                    const Entry& e = entries_[i];
                    if (e.itemId == excludeItemId) {
                        continue;
                    }
                    const double d = distSq2D(qx, qy, e.x, e.y);
                    if (best.size() == k && d >= best.back().first) {
                        continue;
                    }
                    // Check if itemId already present (when multiple entries share itemId)
                    bool found = false;
                    for (auto& kv : best) {
                        if (kv.second == e.itemId) {
                            found = true;
                            if (d < kv.first) {
                                kv.first = d;
                                std::sort(best.begin(), best.end());
                            }
                            break;
                        }
                    }
                    if (!found) {
                        best.emplace_back(d, e.itemId);
                        size_t pos = best.size() - 1;
                        while (pos > 0 && best[pos].first < best[pos - 1].first) {
                            std::swap(best[pos], best[pos - 1]);
                            --pos;
                        }
                        if (best.size() > k) {
                            best.pop_back();
                        }
                    }
                }
                continue;
            }
            const double dL = boxDistSq(nodes_[node.left], qx, qy);
            const double dR = boxDistSq(nodes_[node.right], qx, qy);
            if (dL <= dR) {
                if (dR < worst) {
                    stack[sp++] = node.right;
                }
                if (dL < worst) {
                    stack[sp++] = node.left;
                }
            }
            else {
                if (dL < worst) {
                    stack[sp++] = node.left;
                }
                if (dR < worst) {
                    stack[sp++] = node.right;
                }
            }
        }

        out.reserve(best.size());
        for (const auto& kv : best) {
            out.push_back(kv.second);
        }
    }
};

std::vector<int> solve_impl(
    const std::vector<TSPPoint>& points,
    const TSPPoint* startPoint,
    const TSPPoint* endPoint
)
{
    if (points.empty()) {
        return {};
    }

    // STEP 1: Prepare point set with temporary start/end markers
    std::vector<TSPPoint> pts = points;
    int tempStartIdx = -1;
    int tempEndIdx = -1;

    if (startPoint) {
        pts.insert(pts.begin(), TSPPoint(startPoint->x, startPoint->y));
        tempStartIdx = 0;
    }
    else {
        pts.insert(pts.begin(), TSPPoint(pts[0].x, pts[0].y));
        tempStartIdx = 0;
    }

    if (endPoint) {
        pts.push_back(TSPPoint(endPoint->x, endPoint->y));
        tempEndIdx = static_cast<int>(pts.size()) - 1;
    }

    const size_t n = pts.size();

    // STEP 2: Build initial route using Nearest Neighbor
    std::vector<int> route;
    route.reserve(n);
    std::vector<uint8_t> visited(n, 0);
    route.push_back(0);
    visited[0] = 1;

    KDTree2D kdTree;
    if (n > SMALL_N_THRESHOLD) {
        std::vector<KDTree2D::Entry> entries;
        entries.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            entries.push_back(KDTree2D::Entry {pts[i].x, pts[i].y, static_cast<int>(i), 0});
        }
        kdTree.build(std::move(entries));

        const double startY = pts[0].y;
        for (size_t step = 1; step < n; ++step) {
            int next = -1;
            uint8_t tag = 0;
            const TSPPoint& cur = pts[route.back()];
            if (!kdTree.nearestUnvisited(cur.x, cur.y, visited, next, tag, 0.1, startY)) {
                break;
            }
            route.push_back(next);
            visited[next] = 1;
        }
    }
    else {
        const double startY = pts[0].y;
        for (size_t step = 1; step < n; ++step) {
            double minDist = std::numeric_limits<double>::max();
            int next = -1;
            double nextYDiff = std::numeric_limits<double>::max();
            const TSPPoint& cur = pts[route.back()];

            for (size_t i = 0; i < n; ++i) {
                if (!visited[i]) {
                    const double d = distSquared(cur, pts[i]);
                    if (d > minDist + 0.1) {
                        continue;
                    }
                    const double yDiff = std::abs(startY - pts[i].y);
                    if (d < minDist - 0.1 || yDiff < nextYDiff) {
                        minDist = d;
                        next = static_cast<int>(i);
                        nextYDiff = yDiff;
                    }
                }
            }
            if (next == -1) {
                break;
            }
            route.push_back(next);
            visited[next] = 1;
        }
    }

    // Ensure temporary end point is at the end of route
    if (tempEndIdx != -1 && route.back() != tempEndIdx) {
        auto it = std::find(route.begin(), route.end(), tempEndIdx);
        if (it != route.end()) {
            route.erase(it);
        }
        route.push_back(tempEndIdx);
    }

    // STEP 3: Iterative improvement using 2-Opt and Relocation
    const size_t routeSize = route.size();
    if (routeSize >= 3) {
        const double eps = Base::Precision::Confusion();
        const size_t limitReorderI = (tempEndIdx != -1) ? (routeSize - 3) : (routeSize - 2);
        const size_t limitReorderJ = routeSize;
        const size_t limitRelocationI = routeSize - 1;
        const size_t limitRelocationJ = routeSize - 1;

        if (routeSize <= SMALL_N_THRESHOLD) {
            int lastImprovementAtStep = 0;
            for (int outer = 0; outer < MAX_OUTER_PASSES; ++outer) {
                if (lastImprovementAtStep == 1) {
                    break;
                }
                bool reorderFound = true;
                for (int pass = 0; reorderFound && pass < MAX_INNER_PASSES; ++pass) {
                    reorderFound = false;
                    for (size_t i = 0; i < limitReorderI; ++i) {
                        double curEdgeI = dist(pts[route[i]], pts[route[i + 1]]);
                        for (size_t j = i + 3; j < limitReorderJ; ++j) {
                            const double curLen = curEdgeI + dist(pts[route[j - 1]], pts[route[j]]);
                            const double newLen = dist(pts[route[i + 1]], pts[route[j]])
                                + dist(pts[route[i]], pts[route[j - 1]]) + eps;
                            if (newLen < curLen) {
                                std::reverse(route.begin() + i + 1, route.begin() + j);
                                curEdgeI = dist(pts[route[i]], pts[route[i + 1]]);
                                reorderFound = true;
                                lastImprovementAtStep = 1;
                            }
                        }
                        if (tempEndIdx == -1) {
                            const double curLen = dist(pts[route[i]], pts[route[i + 1]]);
                            const double newLen
                                = dist(pts[route[i]], pts[route[limitReorderJ - 1]]) + eps;
                            if (newLen < curLen) {
                                std::reverse(route.begin() + i + 1, route.begin() + limitReorderJ);
                                reorderFound = true;
                                lastImprovementAtStep = 1;
                            }
                        }
                    }
                }

                if (lastImprovementAtStep == 2) {
                    break;
                }
                bool relocateFound = true;
                for (int pass = 0; relocateFound && pass < MAX_INNER_PASSES; ++pass) {
                    relocateFound = false;
                    for (size_t i = 1; i < limitRelocationI; ++i) {
                        double curPart = dist(pts[route[i - 1]], pts[route[i]])
                            + dist(pts[route[i]], pts[route[i + 1]]);
                        double newPart = dist(pts[route[i - 1]], pts[route[i + 1]]) + eps;

                        for (size_t j = 0; j + 2 < i; ++j) {
                            const double curLen = curPart + dist(pts[route[j]], pts[route[j + 1]]);
                            const double newLen = newPart + dist(pts[route[j]], pts[route[i]])
                                + dist(pts[route[i]], pts[route[j + 1]]);
                            if (newLen < curLen) {
                                std::rotate(route.begin() + j + 1, route.begin() + i, route.begin() + i + 1);
                                curPart = dist(pts[route[i - 1]], pts[route[i]])
                                    + dist(pts[route[i]], pts[route[i + 1]]);
                                newPart = dist(pts[route[i - 1]], pts[route[i + 1]]) + eps;
                                relocateFound = true;
                                lastImprovementAtStep = 2;
                            }
                        }
                        for (size_t j = i + 1; j < limitRelocationJ; ++j) {
                            const double curLen = curPart + dist(pts[route[j]], pts[route[j + 1]]);
                            const double newLen = newPart + dist(pts[route[j]], pts[route[i]])
                                + dist(pts[route[i]], pts[route[j + 1]]);
                            if (newLen < curLen) {
                                std::rotate(route.begin() + i, route.begin() + i + 1, route.begin() + j + 1);
                                curPart = dist(pts[route[i - 1]], pts[route[i]])
                                    + dist(pts[route[i]], pts[route[i + 1]]);
                                newPart = dist(pts[route[i - 1]], pts[route[i + 1]]) + eps;
                                relocateFound = true;
                                lastImprovementAtStep = 2;
                            }
                        }
                    }
                    if (tempEndIdx == -1) {
                        double curPart = dist(pts[route[routeSize - 2]], pts[route[routeSize - 1]]);
                        for (size_t j = 0; j + 2 < routeSize; ++j) {
                            const double curLen = curPart + dist(pts[route[j]], pts[route[j + 1]]);
                            const double newLen = dist(pts[route[j]], pts[route[routeSize - 1]])
                                + dist(pts[route[routeSize - 1]], pts[route[j + 1]]) + eps;
                            if (newLen < curLen) {
                                std::rotate(route.begin() + j + 1, route.end() - 1, route.end());
                                curPart = dist(pts[route[routeSize - 2]], pts[route[routeSize - 1]]);
                                relocateFound = true;
                                lastImprovementAtStep = 2;
                            }
                        }
                    }
                }
                if (lastImprovementAtStep == 0) {
                    break;
                }
            }
        }
        else {
            // Large N: k-NN candidate lists + don't-look bits + squared-distance early rejection
            std::vector<std::vector<int>> candidates(n);
            for (size_t id = 0; id < n; ++id) {
                kdTree.kNearestItems(pts[id].x, pts[id].y, static_cast<int>(id), KNN_CANDIDATES, candidates[id]);
            }

            std::vector<size_t> posOf(n, 0);
            for (size_t k = 0; k < routeSize; ++k) {
                posOf[route[k]] = k;
            }
            std::vector<uint8_t> dontLook(n, 0);

            auto wakePos = [&](size_t p) {
                dontLook[route[p]] = 0;
                if (p > 0) {
                    dontLook[route[p - 1]] = 0;
                }
                if (p + 1 < routeSize) {
                    dontLook[route[p + 1]] = 0;
                }
            };

            auto updatePosRange = [&](size_t lo, size_t hi) {
                for (size_t k = lo; k < hi; ++k) {
                    posOf[route[k]] = k;
                }
            };

            int lastImprovementAtStep = 0;
            for (int outer = 0; outer < MAX_OUTER_PASSES; ++outer) {
                // --- 2-Opt via k-NN candidate lists ---
                if (lastImprovementAtStep == 1) {
                    break;
                }
                std::fill(dontLook.begin(), dontLook.end(), 0);
                bool reorderFound = true;
                for (int pass = 0; reorderFound && pass < MAX_INNER_PASSES; ++pass) {
                    reorderFound = false;
                    for (size_t i = 0; i < limitReorderI; ++i) {
                        const int u = route[i];
                        if (dontLook[u]) {
                            continue;
                        }
                        bool improvedI = false;
                        double curEdgeI = dist(pts[u], pts[route[i + 1]]);

                        // Candidate j positions where route[j - 1] is a k-NN of route[i]
                        for (int cand : candidates[u]) {
                            const size_t pos = posOf[cand];
                            const size_t j = pos + 1;
                            if (j < i + 3 || j >= limitReorderJ) {
                                continue;
                            }
                            const double dI_jm1_sq = distSquared(pts[route[i]], pts[route[j - 1]]);
                            const double curEdgeJ = dist(pts[route[j - 1]], pts[route[j]]);
                            const double curLen = curEdgeI + curEdgeJ;
                            if (dI_jm1_sq >= curLen * curLen) {
                                continue;
                            }
                            const double newLen = std::sqrt(dI_jm1_sq)
                                + dist(pts[route[i + 1]], pts[route[j]]) + eps;
                            if (newLen < curLen) {
                                std::reverse(route.begin() + i + 1, route.begin() + j);
                                updatePosRange(i + 1, j);
                                wakePos(i);
                                wakePos(i + 1);
                                wakePos(j - 1);
                                wakePos(j);
                                curEdgeI = dist(pts[route[i]], pts[route[i + 1]]);
                                reorderFound = true;
                                improvedI = true;
                                lastImprovementAtStep = 1;
                            }
                        }

                        // Open route tail reversal
                        if (tempEndIdx == -1) {
                            const double newLen
                                = dist(pts[route[i]], pts[route[limitReorderJ - 1]]) + eps;
                            if (newLen < curEdgeI) {
                                std::reverse(route.begin() + i + 1, route.begin() + limitReorderJ);
                                updatePosRange(i + 1, limitReorderJ);
                                wakePos(i);
                                wakePos(i + 1);
                                wakePos(limitReorderJ - 1);
                                reorderFound = true;
                                improvedI = true;
                                lastImprovementAtStep = 1;
                            }
                        }

                        if (!improvedI) {
                            dontLook[u] = 1;
                        }
                    }
                }

                // --- Relocation via k-NN candidate lists ---
                if (lastImprovementAtStep == 2) {
                    break;
                }
                std::fill(dontLook.begin(), dontLook.end(), 0);
                bool relocateFound = true;
                for (int pass = 0; relocateFound && pass < MAX_INNER_PASSES; ++pass) {
                    relocateFound = false;
                    for (size_t i = 1; i < limitRelocationI; ++i) {
                        const int u = route[i];
                        if (dontLook[u]) {
                            continue;
                        }
                        bool improvedI = false;
                        const double curPart = dist(pts[route[i - 1]], pts[u])
                            + dist(pts[u], pts[route[i + 1]]);
                        const double newPart = dist(pts[route[i - 1]], pts[route[i + 1]]) + eps;
                        const double saved = curPart - newPart;

                        size_t bestJ = routeSize;
                        double bestGain = 0.0;

                        auto evalInsertAfter = [&](size_t j) {
                            if (j >= limitRelocationJ || j == i || j + 1 == i) {
                                return;
                            }
                            const double edgeJ = dist(pts[route[j]], pts[route[j + 1]]);
                            const double bound = saved + edgeJ;
                            if (bound <= 0.0) {
                                return;
                            }
                            const double d1Sq = distSquared(pts[route[j]], pts[u]);
                            if (d1Sq >= bound * bound) {
                                return;
                            }
                            const double newCost
                                = std::sqrt(d1Sq) + dist(pts[u], pts[route[j + 1]]);
                            const double gain = bound - newCost;
                            if (gain > bestGain) {
                                bestGain = gain;
                                bestJ = j;
                            }
                        };

                        for (int cand : candidates[u]) {
                            const size_t pos = posOf[cand];
                            evalInsertAfter(pos);
                            if (pos > 0) {
                                evalInsertAfter(pos - 1);
                            }
                        }

                        if (bestJ < routeSize) {
                            if (bestJ < i) {
                                std::rotate(route.begin() + bestJ + 1, route.begin() + i, route.begin() + i + 1);
                                updatePosRange(bestJ + 1, i + 1);
                                wakePos(bestJ);
                                wakePos(bestJ + 1);
                                wakePos(i);
                            }
                            else {
                                std::rotate(route.begin() + i, route.begin() + i + 1, route.begin() + bestJ + 1);
                                updatePosRange(i, bestJ + 1);
                                wakePos(i);
                                wakePos(bestJ);
                            }
                            relocateFound = true;
                            improvedI = true;
                            lastImprovementAtStep = 2;
                        }
                        if (!improvedI) {
                            dontLook[u] = 1;
                        }
                    }

                    // Open route: relocate last point using its k-NN candidates
                    if (tempEndIdx == -1) {
                        const int u = route[routeSize - 1];
                        const double curPart = dist(pts[route[routeSize - 2]], pts[u]);
                        size_t bestJ = routeSize;
                        double bestGain = 0.0;
                        auto evalTail = [&](size_t j) {
                            if (j + 2 >= routeSize) {
                                return;
                            }
                            const double curLen = curPart + dist(pts[route[j]], pts[route[j + 1]]);
                            const double newLen = dist(pts[route[j]], pts[u])
                                + dist(pts[u], pts[route[j + 1]]) + eps;
                            const double gain = curLen - newLen;
                            if (gain > bestGain) {
                                bestGain = gain;
                                bestJ = j;
                            }
                        };
                        for (int cand : candidates[u]) {
                            const size_t pos = posOf[cand];
                            evalTail(pos);
                            if (pos > 0) {
                                evalTail(pos - 1);
                            }
                        }
                        if (bestJ < routeSize) {
                            std::rotate(route.begin() + bestJ + 1, route.end() - 1, route.end());
                            updatePosRange(bestJ + 1, routeSize);
                            wakePos(bestJ);
                            wakePos(bestJ + 1);
                            wakePos(routeSize - 1);
                            relocateFound = true;
                            lastImprovementAtStep = 2;
                        }
                    }
                }

                if (lastImprovementAtStep == 0) {
                    break;
                }
            }
        }
    }

    // STEP 4: Remove temporary start/end points
    if (tempEndIdx != -1 && !route.empty() && route.back() == tempEndIdx) {
        route.pop_back();
    }
    if (tempStartIdx != -1 && !route.empty() && route.front() == tempStartIdx) {
        route.erase(route.begin());
    }

    // STEP 5: Map route indices back to original point array
    std::vector<int> result;
    result.reserve(route.size());
    for (int idx : route) {
        if (tempStartIdx != -1) {
            --idx;
        }
        if (idx >= 0 && idx < static_cast<int>(points.size())) {
            result.push_back(idx);
        }
    }
    return result;
}

inline void flipTunnel(TSPTunnel& t) noexcept
{
    t.flipped = !t.flipped;
    std::swap(t.startX, t.endX);
    std::swap(t.startY, t.endY);
}

inline void flipPair(TSPPair& p) noexcept
{
    p.flipped = !p.flipped;
    std::swap(p.x, p.xAlt);
    std::swap(p.y, p.yAlt);
}

}  // namespace

std::vector<int> TSPSolver::solve(
    const std::vector<TSPPoint>& points,
    const TSPPoint* startPoint,
    const TSPPoint* endPoint
)
{
    return solve_impl(points, startPoint, endPoint);
}

std::vector<TSPTunnel> TSPSolver::solveTunnels(
    std::vector<TSPTunnel> tunnels,
    bool allowFlipping,
    const TSPPoint* routeStartPoint,
    const TSPPoint* routeEndPoint
)
{
    if (tunnels.empty()) {
        return tunnels;
    }

    const size_t origCount = tunnels.size();
    for (size_t i = 0; i < origCount; ++i) {
        tunnels[i].index = static_cast<int>(i);
    }

    // STEP 1: Add temporary start point (at id = origCount)
    TSPTunnel startTunnel = routeStartPoint
        ? TSPTunnel(routeStartPoint->x, routeStartPoint->y, routeStartPoint->x, routeStartPoint->y, false)
        : TSPTunnel(0.0, 0.0, 0.0, 0.0, false);

    // STEP 2: Nearest neighbor construction
    std::vector<TSPTunnel> route;
    route.reserve(origCount + 2);
    route.push_back(startTunnel);

    KDTree2D kdTree;
    if (origCount > SMALL_N_THRESHOLD) {
        std::vector<KDTree2D::Entry> entries;
        entries.reserve(origCount * (allowFlipping ? 2 : 1));
        for (size_t i = 0; i < origCount; ++i) {
            entries.push_back(
                KDTree2D::Entry {tunnels[i].startX, tunnels[i].startY, static_cast<int>(i), 0}
            );
            if (allowFlipping && tunnels[i].isOpen) {
                entries.push_back(
                    KDTree2D::Entry {tunnels[i].endX, tunnels[i].endY, static_cast<int>(i), 1}
                );
            }
        }
        kdTree.build(std::move(entries));

        std::vector<uint8_t> visited(origCount, 0);
        for (size_t step = 0; step < origCount; ++step) {
            int nextId = -1;
            uint8_t tag = 0;
            if (!kdTree.nearestUnvisited(route.back().endX, route.back().endY, visited, nextId, tag)) {
                break;
            }
            visited[nextId] = 1;
            TSPTunnel chosen = tunnels[nextId];
            if (tag == 1 && chosen.isOpen) {
                flipTunnel(chosen);
            }
            route.push_back(chosen);
        }
    }
    else {
        std::vector<TSPTunnel> potentialNeighbours = std::move(tunnels);
        while (!potentialNeighbours.empty()) {
            double costCurrent = std::numeric_limits<double>::max();
            bool toBeFlipped = false;
            size_t bestIdx = 0;

            for (size_t idx = 0; idx < potentialNeighbours.size(); ++idx) {
                const double costNew = distSq2D(
                    route.back().endX,
                    route.back().endY,
                    potentialNeighbours[idx].startX,
                    potentialNeighbours[idx].startY
                );
                if (costNew < costCurrent) {
                    costCurrent = costNew;
                    toBeFlipped = false;
                    bestIdx = idx;
                }
            }
            if (allowFlipping) {
                for (size_t idx = 0; idx < potentialNeighbours.size(); ++idx) {
                    if (potentialNeighbours[idx].isOpen) {
                        const double costNew = distSq2D(
                            route.back().endX,
                            route.back().endY,
                            potentialNeighbours[idx].endX,
                            potentialNeighbours[idx].endY
                        );
                        if (costNew < costCurrent) {
                            costCurrent = costNew;
                            toBeFlipped = true;
                            bestIdx = idx;
                        }
                    }
                }
            }
            if (toBeFlipped) {
                flipTunnel(potentialNeighbours[bestIdx]);
            }
            route.push_back(potentialNeighbours[bestIdx]);
            potentialNeighbours.erase(potentialNeighbours.begin() + bestIdx);
        }
    }

    // STEP 3: Add temporary end point
    if (routeEndPoint) {
        route.push_back(
            TSPTunnel(routeEndPoint->x, routeEndPoint->y, routeEndPoint->x, routeEndPoint->y, false)
        );
    }

    // STEP 4: Iterative local search improvement
    const size_t routeSize = route.size();
    const double eps = Base::Precision::Confusion();

    if (routeSize >= 2) {
        const size_t limitReorderI = (routeSize >= 3)
            ? (routeEndPoint ? (routeSize > 3 ? routeSize - 3 : 0) : routeSize - 2)
            : 0;
        const size_t limitReorderJ = routeSize;
        const size_t limitFlipI = routeSize - 1;
        const size_t limitRelocationI = routeSize - 1;
        const size_t limitRelocationJ = routeSize - 1;

        if (routeSize <= SMALL_N_THRESHOLD) {
            int lastImprovementAtStep = 0;
            for (int outer = 0; outer < MAX_OUTER_PASSES; ++outer) {
                if (allowFlipping) {
                    if (lastImprovementAtStep == 1) {
                        break;
                    }
                    bool improvementFound = true;
                    for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                        improvementFound = false;
                        for (size_t i = 0; i < limitReorderI; ++i) {
                            double curEdgeI = dist2D(
                                route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY
                            );
                            for (size_t j = i + 3; j < limitReorderJ; ++j) {
                                const double curLen = curEdgeI
                                    + dist2D(route[j - 1].endX, route[j - 1].endY, route[j].startX, route[j].startY);
                                const double newLen
                                    = dist2D(route[i + 1].startX, route[i + 1].startY, route[j].startX, route[j].startY)
                                    + dist2D(route[i].endX, route[i].endY, route[j - 1].endX, route[j - 1].endY)
                                    + eps;
                                if (newLen < curLen) {
                                    for (size_t k = i + 1; k < j; ++k) {
                                        if (route[k].isOpen) {
                                            flipTunnel(route[k]);
                                        }
                                    }
                                    std::reverse(route.begin() + i + 1, route.begin() + j);
                                    curEdgeI = dist2D(
                                        route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY
                                    );
                                    improvementFound = true;
                                    lastImprovementAtStep = 1;
                                }
                            }
                            if (!routeEndPoint) {
                                const double curLen = dist2D(
                                    route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY
                                );
                                const double newLen = dist2D(
                                    route[i].endX,
                                    route[i].endY,
                                    route[routeSize - 1].endX,
                                    route[routeSize - 1].endY
                                ) + eps;
                                if (newLen < curLen) {
                                    for (size_t k = i + 1; k < limitReorderJ; ++k) {
                                        if (route[k].isOpen) {
                                            flipTunnel(route[k]);
                                        }
                                    }
                                    std::reverse(route.begin() + i + 1, route.begin() + limitReorderJ);
                                    improvementFound = true;
                                    lastImprovementAtStep = 1;
                                }
                            }
                        }
                    }

                    if (lastImprovementAtStep == 2) {
                        break;
                    }
                    improvementFound = true;
                    for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                        improvementFound = false;
                        for (size_t i = 1; i < limitFlipI; ++i) {
                            if (route[i].isOpen) {
                                const double curLen
                                    = dist2D(route[i - 1].endX, route[i - 1].endY, route[i].startX, route[i].startY)
                                    + dist2D(route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY);
                                const double newLen
                                    = dist2D(route[i - 1].endX, route[i - 1].endY, route[i].endX, route[i].endY)
                                    + dist2D(route[i].startX, route[i].startY, route[i + 1].startX, route[i + 1].startY)
                                    + eps;
                                if (newLen < curLen) {
                                    flipTunnel(route[i]);
                                    improvementFound = true;
                                    lastImprovementAtStep = 2;
                                }
                            }
                        }
                        if (!routeEndPoint && route[routeSize - 1].isOpen) {
                            const double curLen = dist2D(
                                route[routeSize - 2].endX,
                                route[routeSize - 2].endY,
                                route[routeSize - 1].startX,
                                route[routeSize - 1].startY
                            );
                            const double newLen = dist2D(
                                route[routeSize - 2].endX,
                                route[routeSize - 2].endY,
                                route[routeSize - 1].endX,
                                route[routeSize - 1].endY
                            ) + eps;
                            if (newLen < curLen) {
                                flipTunnel(route[routeSize - 1]);
                                improvementFound = true;
                                lastImprovementAtStep = 2;
                            }
                        }
                    }
                }

                if (lastImprovementAtStep == 3) {
                    break;
                }
                bool improvementFound = true;
                for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                    improvementFound = false;
                    for (size_t i = 1; i < limitRelocationI; ++i) {
                        double curPart
                            = dist2D(route[i - 1].endX, route[i - 1].endY, route[i].startX, route[i].startY)
                            + dist2D(route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY);
                        double newPart
                            = dist2D(route[i - 1].endX, route[i - 1].endY, route[i + 1].startX, route[i + 1].startY)
                            + eps;

                        for (size_t j = 0; j + 2 < i; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].endX, route[j].endY, route[j + 1].startX, route[j + 1].startY);
                            const double newLen = newPart
                                + dist2D(route[j].endX, route[j].endY, route[i].startX, route[i].startY)
                                + dist2D(route[i].endX, route[i].endY, route[j + 1].startX, route[j + 1].startY);
                            if (newLen < curLen) {
                                std::rotate(route.begin() + j + 1, route.begin() + i, route.begin() + i + 1);
                                curPart = dist2D(route[i - 1].endX, route[i - 1].endY, route[i].startX, route[i].startY)
                                    + dist2D(route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY);
                                newPart = dist2D(route[i - 1].endX, route[i - 1].endY, route[i + 1].startX, route[i + 1].startY)
                                    + eps;
                                improvementFound = true;
                                lastImprovementAtStep = 3;
                            }
                        }
                        for (size_t j = i + 1; j < limitRelocationJ; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].endX, route[j].endY, route[j + 1].startX, route[j + 1].startY);
                            const double newLen = newPart
                                + dist2D(route[j].endX, route[j].endY, route[i].startX, route[i].startY)
                                + dist2D(route[i].endX, route[i].endY, route[j + 1].startX, route[j + 1].startY);
                            if (newLen < curLen) {
                                std::rotate(route.begin() + i, route.begin() + i + 1, route.begin() + j + 1);
                                curPart = dist2D(route[i - 1].endX, route[i - 1].endY, route[i].startX, route[i].startY)
                                    + dist2D(route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY);
                                newPart = dist2D(route[i - 1].endX, route[i - 1].endY, route[i + 1].startX, route[i + 1].startY)
                                    + eps;
                                improvementFound = true;
                                lastImprovementAtStep = 3;
                            }
                        }
                    }
                    if (!routeEndPoint && routeSize >= 3) {
                        double curPart = dist2D(
                            route[routeSize - 2].endX,
                            route[routeSize - 2].endY,
                            route[routeSize - 1].startX,
                            route[routeSize - 1].startY
                        );
                        for (size_t j = 0; j + 2 < routeSize; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].endX, route[j].endY, route[j + 1].startX, route[j + 1].startY);
                            const double newLen
                                = dist2D(route[j].endX, route[j].endY, route[routeSize - 1].startX, route[routeSize - 1].startY)
                                + dist2D(route[routeSize - 1].endX, route[routeSize - 1].endY, route[j + 1].startX, route[j + 1].startY)
                                + eps;
                            if (newLen < curLen) {
                                std::rotate(route.begin() + j + 1, route.end() - 1, route.end());
                                curPart = dist2D(
                                    route[routeSize - 2].endX,
                                    route[routeSize - 2].endY,
                                    route[routeSize - 1].startX,
                                    route[routeSize - 1].startY
                                );
                                improvementFound = true;
                                lastImprovementAtStep = 3;
                            }
                        }
                    }
                }
                if (lastImprovementAtStep == 0) {
                    break;
                }
            }
        }
        else {
            // Large N: build full endpoint KD-tree across all route nodes and precompute k-NN lists
            // Assign internal nodeId: route[0] -> 0, ..., route[routeSize-1] -> routeSize-1
            // We track nodeId alongside route in routeIds[] so TSPTunnel.index stays untouched.
            std::vector<int> routeIds(routeSize);
            std::iota(routeIds.begin(), routeIds.end(), 0);
            std::vector<size_t> posOf(routeSize);
            std::iota(posOf.begin(), posOf.end(), 0);

            // Store initial orientation coords per nodeId so candidate lookups stay valid across flips
            std::vector<uint8_t> initFlipped(routeSize);
            std::vector<KDTree2D::Entry> allEntries;
            allEntries.reserve(routeSize * 2);
            for (size_t k = 0; k < routeSize; ++k) {
                initFlipped[k] = route[k].flipped ? 1 : 0;
                allEntries.push_back(KDTree2D::Entry {route[k].startX, route[k].startY, static_cast<int>(k), 0});
                allEntries.push_back(KDTree2D::Entry {route[k].endX, route[k].endY, static_cast<int>(k), 1});
            }
            KDTree2D fullTree;
            fullTree.build(std::move(allEntries));

            std::vector<std::vector<int>> candStart(routeSize);
            std::vector<std::vector<int>> candEnd(routeSize);
            for (size_t k = 0; k < routeSize; ++k) {
                fullTree.kNearestItems(route[k].startX, route[k].startY, static_cast<int>(k), KNN_CANDIDATES, candStart[k]);
                fullTree.kNearestItems(route[k].endX, route[k].endY, static_cast<int>(k), KNN_CANDIDATES, candEnd[k]);
            }

            auto curStartCands = [&](size_t pos) -> const std::vector<int>& {
                const int id = routeIds[pos];
                const bool flippedSinceInit = (route[pos].flipped ? 1 : 0) != initFlipped[id];
                return flippedSinceInit ? candEnd[id] : candStart[id];
            };
            auto curEndCands = [&](size_t pos) -> const std::vector<int>& {
                const int id = routeIds[pos];
                const bool flippedSinceInit = (route[pos].flipped ? 1 : 0) != initFlipped[id];
                return flippedSinceInit ? candStart[id] : candEnd[id];
            };

            std::vector<uint8_t> dontLook(routeSize, 0);
            auto wakePos = [&](size_t p) {
                dontLook[routeIds[p]] = 0;
                if (p > 0) {
                    dontLook[routeIds[p - 1]] = 0;
                }
                if (p + 1 < routeSize) {
                    dontLook[routeIds[p + 1]] = 0;
                }
            };
            auto updatePosRange = [&](size_t lo, size_t hi) {
                for (size_t k = lo; k < hi; ++k) {
                    posOf[routeIds[k]] = k;
                }
            };

            int lastImprovementAtStep = 0;
            for (int outer = 0; outer < MAX_OUTER_PASSES; ++outer) {
                if (allowFlipping) {
                    // 4.1: 2-opt via k-NN candidate lists
                    if (lastImprovementAtStep == 1) {
                        break;
                    }
                    std::fill(dontLook.begin(), dontLook.end(), 0);
                    bool improvementFound = true;
                    for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                        improvementFound = false;
                        for (size_t i = 0; i < limitReorderI; ++i) {
                            const int uid = routeIds[i];
                            if (dontLook[uid]) {
                                continue;
                            }
                            bool improvedI = false;
                            double curEdgeI = dist2D(
                                route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY
                            );
                            const auto& cands = curEndCands(i);
                            for (int cand : cands) {
                                const size_t pos = posOf[cand];
                                const size_t j = pos + 1;
                                if (j < i + 3 || j >= limitReorderJ) {
                                    continue;
                                }
                                const double curEdgeJ = dist2D(
                                    route[j - 1].endX, route[j - 1].endY, route[j].startX, route[j].startY
                                );
                                const double curLen = curEdgeI + curEdgeJ;
                                const double d1Sq = distSq2D(
                                    route[i].endX, route[i].endY, route[j - 1].endX, route[j - 1].endY
                                );
                                if (d1Sq >= curLen * curLen) {
                                    continue;
                                }
                                const double newLen = std::sqrt(d1Sq)
                                    + dist2D(route[i + 1].startX, route[i + 1].startY, route[j].startX, route[j].startY)
                                    + eps;
                                if (newLen < curLen) {
                                    for (size_t k = i + 1; k < j; ++k) {
                                        if (route[k].isOpen) {
                                            flipTunnel(route[k]);
                                        }
                                    }
                                    std::reverse(route.begin() + i + 1, route.begin() + j);
                                    std::reverse(routeIds.begin() + i + 1, routeIds.begin() + j);
                                    updatePosRange(i + 1, j);
                                    wakePos(i);
                                    wakePos(i + 1);
                                    wakePos(j - 1);
                                    wakePos(j);
                                    curEdgeI = dist2D(
                                        route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY
                                    );
                                    improvementFound = true;
                                    improvedI = true;
                                    lastImprovementAtStep = 1;
                                }
                            }
                            if (!routeEndPoint) {
                                const double newLen = dist2D(
                                    route[i].endX,
                                    route[i].endY,
                                    route[routeSize - 1].endX,
                                    route[routeSize - 1].endY
                                ) + eps;
                                if (newLen < curEdgeI) {
                                    for (size_t k = i + 1; k < limitReorderJ; ++k) {
                                        if (route[k].isOpen) {
                                            flipTunnel(route[k]);
                                        }
                                    }
                                    std::reverse(route.begin() + i + 1, route.begin() + limitReorderJ);
                                    std::reverse(routeIds.begin() + i + 1, routeIds.begin() + limitReorderJ);
                                    updatePosRange(i + 1, limitReorderJ);
                                    wakePos(i);
                                    wakePos(i + 1);
                                    wakePos(limitReorderJ - 1);
                                    improvementFound = true;
                                    improvedI = true;
                                    lastImprovementAtStep = 1;
                                }
                            }
                            if (!improvedI) {
                                dontLook[uid] = 1;
                            }
                        }
                    }

                    // 4.2: Single-tunnel flipping (O(N) per pass)
                    if (lastImprovementAtStep == 2) {
                        break;
                    }
                    improvementFound = true;
                    for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                        improvementFound = false;
                        for (size_t i = 1; i < limitFlipI; ++i) {
                            if (route[i].isOpen) {
                                const double curLen
                                    = dist2D(route[i - 1].endX, route[i - 1].endY, route[i].startX, route[i].startY)
                                    + dist2D(route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY);
                                const double newLen
                                    = dist2D(route[i - 1].endX, route[i - 1].endY, route[i].endX, route[i].endY)
                                    + dist2D(route[i].startX, route[i].startY, route[i + 1].startX, route[i + 1].startY)
                                    + eps;
                                if (newLen < curLen) {
                                    flipTunnel(route[i]);
                                    improvementFound = true;
                                    lastImprovementAtStep = 2;
                                }
                            }
                        }
                        if (!routeEndPoint && route[routeSize - 1].isOpen) {
                            const double curLen = dist2D(
                                route[routeSize - 2].endX,
                                route[routeSize - 2].endY,
                                route[routeSize - 1].startX,
                                route[routeSize - 1].startY
                            );
                            const double newLen = dist2D(
                                route[routeSize - 2].endX,
                                route[routeSize - 2].endY,
                                route[routeSize - 1].endX,
                                route[routeSize - 1].endY
                            ) + eps;
                            if (newLen < curLen) {
                                flipTunnel(route[routeSize - 1]);
                                improvementFound = true;
                                lastImprovementAtStep = 2;
                            }
                        }
                    }
                }

                // 4.3: Relocation via k-NN candidate lists
                if (lastImprovementAtStep == 3) {
                    break;
                }
                std::fill(dontLook.begin(), dontLook.end(), 0);
                bool improvementFound = true;
                for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                    improvementFound = false;
                    for (size_t i = 1; i < limitRelocationI; ++i) {
                        const int uid = routeIds[i];
                        if (dontLook[uid]) {
                            continue;
                        }
                        bool improvedI = false;
                        const double curPart
                            = dist2D(route[i - 1].endX, route[i - 1].endY, route[i].startX, route[i].startY)
                            + dist2D(route[i].endX, route[i].endY, route[i + 1].startX, route[i + 1].startY);
                        const double newPart
                            = dist2D(route[i - 1].endX, route[i - 1].endY, route[i + 1].startX, route[i + 1].startY)
                            + eps;
                        const double saved = curPart - newPart;

                        size_t bestJ = routeSize;
                        double bestGain = 0.0;
                        auto evalInsert = [&](size_t j) {
                            if (j >= limitRelocationJ || j == i || j + 1 == i) {
                                return;
                            }
                            const double edgeJ = dist2D(
                                route[j].endX, route[j].endY, route[j + 1].startX, route[j + 1].startY
                            );
                            const double bound = saved + edgeJ;
                            if (bound <= 0.0) {
                                return;
                            }
                            const double d1Sq = distSq2D(
                                route[j].endX, route[j].endY, route[i].startX, route[i].startY
                            );
                            if (d1Sq >= bound * bound) {
                                return;
                            }
                            const double newCost = std::sqrt(d1Sq)
                                + dist2D(route[i].endX, route[i].endY, route[j + 1].startX, route[j + 1].startY);
                            const double gain = bound - newCost;
                            if (gain > bestGain) {
                                bestGain = gain;
                                bestJ = j;
                            }
                        };

                        for (int cand : curStartCands(i)) {
                            const size_t pos = posOf[cand];
                            evalInsert(pos);
                            if (pos > 0) {
                                evalInsert(pos - 1);
                            }
                        }
                        for (int cand : curEndCands(i)) {
                            const size_t pos = posOf[cand];
                            if (pos > 0) {
                                evalInsert(pos - 1);
                            }
                        }

                        if (bestJ < routeSize) {
                            if (bestJ < i) {
                                std::rotate(route.begin() + bestJ + 1, route.begin() + i, route.begin() + i + 1);
                                std::rotate(routeIds.begin() + bestJ + 1, routeIds.begin() + i, routeIds.begin() + i + 1);
                                updatePosRange(bestJ + 1, i + 1);
                                wakePos(bestJ);
                                wakePos(bestJ + 1);
                                wakePos(i);
                            }
                            else {
                                std::rotate(route.begin() + i, route.begin() + i + 1, route.begin() + bestJ + 1);
                                std::rotate(routeIds.begin() + i, routeIds.begin() + i + 1, routeIds.begin() + bestJ + 1);
                                updatePosRange(i, bestJ + 1);
                                wakePos(i);
                                wakePos(bestJ);
                            }
                            improvementFound = true;
                            improvedI = true;
                            lastImprovementAtStep = 3;
                        }
                        if (!improvedI) {
                            dontLook[uid] = 1;
                        }
                    }

                    if (!routeEndPoint && routeSize >= 3) {
                        const double curPart = dist2D(
                            route[routeSize - 2].endX,
                            route[routeSize - 2].endY,
                            route[routeSize - 1].startX,
                            route[routeSize - 1].startY
                        );
                        size_t bestJ = routeSize;
                        double bestGain = 0.0;
                        auto evalTail = [&](size_t j) {
                            if (j + 2 >= routeSize) {
                                return;
                            }
                            const double curLen = curPart
                                + dist2D(route[j].endX, route[j].endY, route[j + 1].startX, route[j + 1].startY);
                            const double newLen
                                = dist2D(route[j].endX, route[j].endY, route[routeSize - 1].startX, route[routeSize - 1].startY)
                                + dist2D(route[routeSize - 1].endX, route[routeSize - 1].endY, route[j + 1].startX, route[j + 1].startY)
                                + eps;
                            const double gain = curLen - newLen;
                            if (gain > bestGain) {
                                bestGain = gain;
                                bestJ = j;
                            }
                        };
                        for (int cand : curStartCands(routeSize - 1)) {
                            const size_t pos = posOf[cand];
                            evalTail(pos);
                            if (pos > 0) {
                                evalTail(pos - 1);
                            }
                        }
                        if (bestJ < routeSize) {
                            std::rotate(route.begin() + bestJ + 1, route.end() - 1, route.end());
                            std::rotate(routeIds.begin() + bestJ + 1, routeIds.end() - 1, routeIds.end());
                            updatePosRange(bestJ + 1, routeSize);
                            wakePos(bestJ);
                            wakePos(bestJ + 1);
                            wakePos(routeSize - 1);
                            improvementFound = true;
                            lastImprovementAtStep = 3;
                        }
                    }
                }

                if (lastImprovementAtStep == 0) {
                    break;
                }
            }
        }
    }

    // STEP 5: Delete temporary start and end point
    if (!route.empty()) {
        route.erase(route.begin());
    }
    if (routeEndPoint && !route.empty()) {
        route.pop_back();
    }

    return route;
}

std::vector<TSPPair> TSPSolver::solvePairs(
    std::vector<TSPPair> pairs,
    const TSPPoint* routeStartPoint,
    const TSPPoint* routeEndPoint
)
{
    if (pairs.empty()) {
        return pairs;
    }

    const size_t origCount = pairs.size();
    for (size_t i = 0; i < origCount; ++i) {
        pairs[i].index = static_cast<int>(i);
    }

    // STEP 1: Temporary start point
    TSPPair startPair = routeStartPoint
        ? TSPPair(routeStartPoint->x, routeStartPoint->y, routeStartPoint->x, routeStartPoint->y)
        : TSPPair(0.0, 0.0, 0.0, 0.0);

    // STEP 2: Nearest neighbor construction
    std::vector<TSPPair> route;
    route.reserve(origCount + 2);
    route.push_back(startPair);

    if (origCount > SMALL_N_THRESHOLD) {
        std::vector<KDTree2D::Entry> entries;
        entries.reserve(origCount * 2);
        for (size_t i = 0; i < origCount; ++i) {
            entries.push_back(KDTree2D::Entry {pairs[i].x, pairs[i].y, static_cast<int>(i), 0});
            entries.push_back(KDTree2D::Entry {pairs[i].xAlt, pairs[i].yAlt, static_cast<int>(i), 1});
        }
        KDTree2D kdTree;
        kdTree.build(std::move(entries));

        std::vector<uint8_t> visited(origCount, 0);
        for (size_t step = 0; step < origCount; ++step) {
            int nextId = -1;
            uint8_t tag = 0;
            if (!kdTree.nearestUnvisited(route.back().x, route.back().y, visited, nextId, tag)) {
                break;
            }
            visited[nextId] = 1;
            TSPPair chosen = pairs[nextId];
            if (tag == 1) {
                flipPair(chosen);
            }
            route.push_back(chosen);
        }
    }
    else {
        std::vector<TSPPair> potentialNeighbours = std::move(pairs);
        while (!potentialNeighbours.empty()) {
            double costCurrent = std::numeric_limits<double>::max();
            bool toBeFlipped = false;
            size_t bestIdx = 0;

            for (size_t idx = 0; idx < potentialNeighbours.size(); ++idx) {
                const double costNew = distSq2D(
                    route.back().x, route.back().y, potentialNeighbours[idx].x, potentialNeighbours[idx].y
                );
                if (costNew < costCurrent) {
                    costCurrent = costNew;
                    toBeFlipped = false;
                    bestIdx = idx;
                }
                const double costNewAlt = distSq2D(
                    route.back().x,
                    route.back().y,
                    potentialNeighbours[idx].xAlt,
                    potentialNeighbours[idx].yAlt
                );
                if (costNewAlt < costCurrent) {
                    costCurrent = costNewAlt;
                    toBeFlipped = true;
                    bestIdx = idx;
                }
            }

            if (toBeFlipped) {
                flipPair(potentialNeighbours[bestIdx]);
            }
            route.push_back(potentialNeighbours[bestIdx]);
            potentialNeighbours.erase(potentialNeighbours.begin() + bestIdx);
        }
    }

    // STEP 3: Add temporary end point
    if (routeEndPoint) {
        route.push_back(
            TSPPair(routeEndPoint->x, routeEndPoint->y, routeEndPoint->x, routeEndPoint->y)
        );
    }

    // STEP 4: Iterative local search improvement
    const size_t routeSize = route.size();
    const double eps = Base::Precision::Confusion();

    if (routeSize >= 2) {
        const size_t limitReorderI = (routeSize >= 3)
            ? (routeEndPoint ? (routeSize > 3 ? routeSize - 3 : 0) : routeSize - 2)
            : 0;
        const size_t limitReorderJ = routeSize;
        const size_t limitRelocationI = routeSize - 1;
        const size_t limitRelocationJ = routeSize - 1;

        if (routeSize <= SMALL_N_THRESHOLD) {
            int lastImprovementAtStep = 0;
            for (int outer = 0; outer < MAX_OUTER_PASSES; ++outer) {
                // STEP 4.1: 2-opt
                if (lastImprovementAtStep == 1) {
                    break;
                }
                bool improvementFound = true;
                for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                    improvementFound = false;
                    for (size_t i = 0; i < limitReorderI; ++i) {
                        double curEdgeI = dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                        if (i + 3 < limitReorderJ) {
                            for (size_t j = i + 3; j < limitReorderJ; ++j) {
                                const double curLen = curEdgeI
                                    + dist2D(route[j - 1].x, route[j - 1].y, route[j].x, route[j].y);
                                const double newLen
                                    = dist2D(route[i + 1].x, route[i + 1].y, route[j].x, route[j].y)
                                    + dist2D(route[i].x, route[i].y, route[j - 1].x, route[j - 1].y)
                                    + eps;
                                if (newLen < curLen) {
                                    std::reverse(route.begin() + i + 1, route.begin() + j);
                                    curEdgeI = dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                                    improvementFound = true;
                                    lastImprovementAtStep = 1;
                                }
                            }
                        }
                        if (!routeEndPoint) {
                            const double curLen = dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                            const double newLen = dist2D(
                                route[i].x, route[i].y, route[limitReorderJ - 1].x, route[limitReorderJ - 1].y
                            ) + eps;
                            if (newLen < curLen) {
                                std::reverse(route.begin() + i + 1, route.begin() + limitReorderJ);
                                improvementFound = true;
                                lastImprovementAtStep = 1;
                            }
                        }
                    }
                }

                // STEP 4.2: Relocation
                if (lastImprovementAtStep == 2) {
                    break;
                }
                improvementFound = true;
                for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                    improvementFound = false;
                    for (size_t i = 1; i < limitRelocationI; ++i) {
                        double curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                            + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                        double newPart
                            = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y) + eps;

                        for (size_t j = 0; j + 2 < i; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double newLen = newPart
                                + dist2D(route[j].x, route[j].y, route[i].x, route[i].y)
                                + dist2D(route[i].x, route[i].y, route[j + 1].x, route[j + 1].y);
                            if (newLen < curLen) {
                                std::rotate(route.begin() + j + 1, route.begin() + i, route.begin() + i + 1);
                                curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                                    + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                                newPart = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y)
                                    + eps;
                                improvementFound = true;
                                lastImprovementAtStep = 2;
                            }
                        }
                        for (size_t j = i + 1; j < limitRelocationJ; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double newLen = newPart
                                + dist2D(route[j].x, route[j].y, route[i].x, route[i].y)
                                + dist2D(route[i].x, route[i].y, route[j + 1].x, route[j + 1].y);
                            if (newLen < curLen) {
                                std::rotate(route.begin() + i, route.begin() + i + 1, route.begin() + j + 1);
                                curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                                    + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                                newPart = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y)
                                    + eps;
                                improvementFound = true;
                                lastImprovementAtStep = 2;
                            }
                        }
                    }
                    if (!routeEndPoint && routeSize >= 3) {
                        double curPart = dist2D(
                            route[routeSize - 2].x,
                            route[routeSize - 2].y,
                            route[routeSize - 1].x,
                            route[routeSize - 1].y
                        );
                        for (size_t j = 0; j + 2 < routeSize; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double newLen
                                = dist2D(route[j].x, route[j].y, route[routeSize - 1].x, route[routeSize - 1].y)
                                + dist2D(route[routeSize - 1].x, route[routeSize - 1].y, route[j + 1].x, route[j + 1].y)
                                + eps;
                            if (newLen < curLen) {
                                std::rotate(route.begin() + j + 1, route.end() - 1, route.end());
                                curPart = dist2D(
                                    route[routeSize - 2].x,
                                    route[routeSize - 2].y,
                                    route[routeSize - 1].x,
                                    route[routeSize - 1].y
                                );
                                improvementFound = true;
                                lastImprovementAtStep = 2;
                            }
                        }
                    }
                }

                // STEP 4.3: Relocation with alternative point
                if (lastImprovementAtStep == 3) {
                    break;
                }
                improvementFound = true;
                for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                    improvementFound = false;
                    for (size_t i = 1; i < limitRelocationI; ++i) {
                        double curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                            + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                        double newPart
                            = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y) + eps;

                        for (size_t j = 0; j + 2 < i; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double newLen = newPart
                                + dist2D(route[j].x, route[j].y, route[i].xAlt, route[i].yAlt)
                                + dist2D(route[i].xAlt, route[i].yAlt, route[j + 1].x, route[j + 1].y);
                            if (newLen < curLen) {
                                flipPair(route[i]);
                                std::rotate(route.begin() + j + 1, route.begin() + i, route.begin() + i + 1);
                                curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                                    + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                                newPart = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y)
                                    + eps;
                                improvementFound = true;
                                lastImprovementAtStep = 3;
                            }
                        }

                        // Try alternative point in-place (j = i - 1)
                        {
                            const double altLen
                                = dist2D(route[i - 1].x, route[i - 1].y, route[i].xAlt, route[i].yAlt)
                                + dist2D(route[i].xAlt, route[i].yAlt, route[i + 1].x, route[i + 1].y);
                            if (altLen < curPart) {
                                flipPair(route[i]);
                                curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                                    + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                                newPart = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y)
                                    + eps;
                                improvementFound = true;
                                lastImprovementAtStep = 3;
                            }
                        }

                        for (size_t j = i + 1; j < limitRelocationJ; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double newLen = newPart
                                + dist2D(route[j].x, route[j].y, route[i].xAlt, route[i].yAlt)
                                + dist2D(route[i].xAlt, route[i].yAlt, route[j + 1].x, route[j + 1].y);
                            if (newLen < curLen) {
                                flipPair(route[i]);
                                std::rotate(route.begin() + i, route.begin() + i + 1, route.begin() + j + 1);
                                curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                                    + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                                newPart = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y)
                                    + eps;
                                improvementFound = true;
                                lastImprovementAtStep = 3;
                            }
                        }
                    }

                    if (!routeEndPoint && routeSize >= 3) {
                        double curPart = dist2D(
                            route[routeSize - 2].x,
                            route[routeSize - 2].y,
                            route[routeSize - 1].x,
                            route[routeSize - 1].y
                        );
                        for (size_t j = 0; j + 2 < routeSize; ++j) {
                            const double curLen = curPart
                                + dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double newLen
                                = dist2D(route[j].x, route[j].y, route[routeSize - 1].xAlt, route[routeSize - 1].yAlt)
                                + dist2D(route[routeSize - 1].xAlt, route[routeSize - 1].yAlt, route[j + 1].x, route[j + 1].y)
                                + eps;
                            if (newLen < curLen) {
                                flipPair(route.back());
                                std::rotate(route.begin() + j + 1, route.end() - 1, route.end());
                                curPart = dist2D(
                                    route[routeSize - 2].x,
                                    route[routeSize - 2].y,
                                    route.back().x,
                                    route.back().y
                                );
                                improvementFound = true;
                                lastImprovementAtStep = 3;
                            }
                        }
                    }
                }

                if (lastImprovementAtStep == 0) {
                    break;
                }
            }
        }
        else {
            // Large N: k-NN candidate lists + don't-look bits + squared-distance rejection
            std::vector<int> routeIds(routeSize);
            std::iota(routeIds.begin(), routeIds.end(), 0);
            std::vector<size_t> posOf(routeSize);
            std::iota(posOf.begin(), posOf.end(), 0);

            std::vector<uint8_t> initFlipped(routeSize);
            std::vector<KDTree2D::Entry> allEntries;
            allEntries.reserve(routeSize * 2);
            for (size_t k = 0; k < routeSize; ++k) {
                initFlipped[k] = route[k].flipped ? 1 : 0;
                allEntries.push_back(KDTree2D::Entry {route[k].x, route[k].y, static_cast<int>(k), 0});
                allEntries.push_back(KDTree2D::Entry {route[k].xAlt, route[k].yAlt, static_cast<int>(k), 1});
            }
            KDTree2D fullTree;
            fullTree.build(std::move(allEntries));

            std::vector<std::vector<int>> candPrim(routeSize);
            std::vector<std::vector<int>> candAlt(routeSize);
            for (size_t k = 0; k < routeSize; ++k) {
                fullTree.kNearestItems(route[k].x, route[k].y, static_cast<int>(k), KNN_CANDIDATES, candPrim[k]);
                fullTree.kNearestItems(route[k].xAlt, route[k].yAlt, static_cast<int>(k), KNN_CANDIDATES, candAlt[k]);
            }

            auto curPrimCands = [&](size_t pos) -> const std::vector<int>& {
                const int id = routeIds[pos];
                const bool flippedSinceInit = (route[pos].flipped ? 1 : 0) != initFlipped[id];
                return flippedSinceInit ? candAlt[id] : candPrim[id];
            };
            auto curAltCands = [&](size_t pos) -> const std::vector<int>& {
                const int id = routeIds[pos];
                const bool flippedSinceInit = (route[pos].flipped ? 1 : 0) != initFlipped[id];
                return flippedSinceInit ? candPrim[id] : candAlt[id];
            };

            std::vector<uint8_t> dontLook(routeSize, 0);
            auto wakePos = [&](size_t p) {
                dontLook[routeIds[p]] = 0;
                if (p > 0) {
                    dontLook[routeIds[p - 1]] = 0;
                }
                if (p + 1 < routeSize) {
                    dontLook[routeIds[p + 1]] = 0;
                }
            };
            auto updatePosRange = [&](size_t lo, size_t hi) {
                for (size_t k = lo; k < hi; ++k) {
                    posOf[routeIds[k]] = k;
                }
            };

            int lastImprovementAtStep = 0;
            for (int outer = 0; outer < MAX_OUTER_PASSES; ++outer) {
                // STEP 4.1: 2-opt via k-NN candidate lists
                if (lastImprovementAtStep == 1) {
                    break;
                }
                std::fill(dontLook.begin(), dontLook.end(), 0);
                bool improvementFound = true;
                for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                    improvementFound = false;
                    for (size_t i = 0; i < limitReorderI; ++i) {
                        const int uid = routeIds[i];
                        if (dontLook[uid]) {
                            continue;
                        }
                        bool improvedI = false;
                        double curEdgeI = dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);

                        for (int cand : curPrimCands(i)) {
                            const size_t pos = posOf[cand];
                            const size_t j = pos + 1;
                            if (j < i + 3 || j >= limitReorderJ) {
                                continue;
                            }
                            const double curEdgeJ
                                = dist2D(route[j - 1].x, route[j - 1].y, route[j].x, route[j].y);
                            const double curLen = curEdgeI + curEdgeJ;
                            const double d1Sq
                                = distSq2D(route[i].x, route[i].y, route[j - 1].x, route[j - 1].y);
                            if (d1Sq >= curLen * curLen) {
                                continue;
                            }
                            const double newLen = std::sqrt(d1Sq)
                                + dist2D(route[i + 1].x, route[i + 1].y, route[j].x, route[j].y)
                                + eps;
                            if (newLen < curLen) {
                                std::reverse(route.begin() + i + 1, route.begin() + j);
                                std::reverse(routeIds.begin() + i + 1, routeIds.begin() + j);
                                updatePosRange(i + 1, j);
                                wakePos(i);
                                wakePos(i + 1);
                                wakePos(j - 1);
                                wakePos(j);
                                curEdgeI = dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                                improvementFound = true;
                                improvedI = true;
                                lastImprovementAtStep = 1;
                            }
                        }

                        if (!routeEndPoint) {
                            const double newLen = dist2D(
                                route[i].x, route[i].y, route[limitReorderJ - 1].x, route[limitReorderJ - 1].y
                            ) + eps;
                            if (newLen < curEdgeI) {
                                std::reverse(route.begin() + i + 1, route.begin() + limitReorderJ);
                                std::reverse(routeIds.begin() + i + 1, routeIds.begin() + limitReorderJ);
                                updatePosRange(i + 1, limitReorderJ);
                                wakePos(i);
                                wakePos(i + 1);
                                wakePos(limitReorderJ - 1);
                                improvementFound = true;
                                improvedI = true;
                                lastImprovementAtStep = 1;
                            }
                        }
                        if (!improvedI) {
                            dontLook[uid] = 1;
                        }
                    }
                }

                // STEP 4.2: Relocation via k-NN candidate lists
                if (lastImprovementAtStep == 2) {
                    break;
                }
                std::fill(dontLook.begin(), dontLook.end(), 0);
                improvementFound = true;
                for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                    improvementFound = false;
                    for (size_t i = 1; i < limitRelocationI; ++i) {
                        const int uid = routeIds[i];
                        if (dontLook[uid]) {
                            continue;
                        }
                        bool improvedI = false;
                        const double curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                            + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);
                        const double newPart
                            = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y) + eps;
                        const double saved = curPart - newPart;

                        size_t bestJ = routeSize;
                        double bestGain = 0.0;
                        auto evalInsert = [&](size_t j) {
                            if (j >= limitRelocationJ || j == i || j + 1 == i) {
                                return;
                            }
                            const double edgeJ
                                = dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double bound = saved + edgeJ;
                            if (bound <= 0.0) {
                                return;
                            }
                            const double d1Sq = distSq2D(route[j].x, route[j].y, route[i].x, route[i].y);
                            if (d1Sq >= bound * bound) {
                                return;
                            }
                            const double newCost = std::sqrt(d1Sq)
                                + dist2D(route[i].x, route[i].y, route[j + 1].x, route[j + 1].y);
                            const double gain = bound - newCost;
                            if (gain > bestGain) {
                                bestGain = gain;
                                bestJ = j;
                            }
                        };

                        for (int cand : curPrimCands(i)) {
                            const size_t pos = posOf[cand];
                            evalInsert(pos);
                            if (pos > 0) {
                                evalInsert(pos - 1);
                            }
                        }

                        if (bestJ < routeSize) {
                            if (bestJ < i) {
                                std::rotate(route.begin() + bestJ + 1, route.begin() + i, route.begin() + i + 1);
                                std::rotate(routeIds.begin() + bestJ + 1, routeIds.begin() + i, routeIds.begin() + i + 1);
                                updatePosRange(bestJ + 1, i + 1);
                                wakePos(bestJ);
                                wakePos(bestJ + 1);
                                wakePos(i);
                            }
                            else {
                                std::rotate(route.begin() + i, route.begin() + i + 1, route.begin() + bestJ + 1);
                                std::rotate(routeIds.begin() + i, routeIds.begin() + i + 1, routeIds.begin() + bestJ + 1);
                                updatePosRange(i, bestJ + 1);
                                wakePos(i);
                                wakePos(bestJ);
                            }
                            improvementFound = true;
                            improvedI = true;
                            lastImprovementAtStep = 2;
                        }
                        if (!improvedI) {
                            dontLook[uid] = 1;
                        }
                    }

                    if (!routeEndPoint && routeSize >= 3) {
                        const double curPart = dist2D(
                            route[routeSize - 2].x,
                            route[routeSize - 2].y,
                            route[routeSize - 1].x,
                            route[routeSize - 1].y
                        );
                        size_t bestJ = routeSize;
                        double bestGain = 0.0;
                        auto evalTail = [&](size_t j) {
                            if (j + 2 >= routeSize) {
                                return;
                            }
                            const double curLen = curPart
                                + dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double newLen
                                = dist2D(route[j].x, route[j].y, route[routeSize - 1].x, route[routeSize - 1].y)
                                + dist2D(route[routeSize - 1].x, route[routeSize - 1].y, route[j + 1].x, route[j + 1].y)
                                + eps;
                            const double gain = curLen - newLen;
                            if (gain > bestGain) {
                                bestGain = gain;
                                bestJ = j;
                            }
                        };
                        for (int cand : curPrimCands(routeSize - 1)) {
                            const size_t pos = posOf[cand];
                            evalTail(pos);
                            if (pos > 0) {
                                evalTail(pos - 1);
                            }
                        }
                        if (bestJ < routeSize) {
                            std::rotate(route.begin() + bestJ + 1, route.end() - 1, route.end());
                            std::rotate(routeIds.begin() + bestJ + 1, routeIds.end() - 1, routeIds.end());
                            updatePosRange(bestJ + 1, routeSize);
                            wakePos(bestJ);
                            wakePos(bestJ + 1);
                            wakePos(routeSize - 1);
                            improvementFound = true;
                            lastImprovementAtStep = 2;
                        }
                    }
                }

                // STEP 4.3: Relocation + flip with alternative point via k-NN candidate lists
                if (lastImprovementAtStep == 3) {
                    break;
                }
                std::fill(dontLook.begin(), dontLook.end(), 0);
                improvementFound = true;
                for (int pass = 0; improvementFound && pass < MAX_INNER_PASSES; ++pass) {
                    improvementFound = false;
                    for (size_t i = 1; i < limitRelocationI; ++i) {
                        const int uid = routeIds[i];
                        if (dontLook[uid]) {
                            continue;
                        }
                        bool improvedI = false;
                        double curPart = dist2D(route[i - 1].x, route[i - 1].y, route[i].x, route[i].y)
                            + dist2D(route[i].x, route[i].y, route[i + 1].x, route[i + 1].y);

                        // In-place flip check
                        const double altInPlace
                            = dist2D(route[i - 1].x, route[i - 1].y, route[i].xAlt, route[i].yAlt)
                            + dist2D(route[i].xAlt, route[i].yAlt, route[i + 1].x, route[i + 1].y);
                        if (altInPlace < curPart) {
                            flipPair(route[i]);
                            wakePos(i);
                            curPart = altInPlace;
                            improvementFound = true;
                            improvedI = true;
                            lastImprovementAtStep = 3;
                        }

                        const double newPart
                            = dist2D(route[i - 1].x, route[i - 1].y, route[i + 1].x, route[i + 1].y) + eps;
                        const double saved = curPart - newPart;

                        size_t bestJ = routeSize;
                        double bestGain = 0.0;
                        auto evalAltInsert = [&](size_t j) {
                            if (j >= limitRelocationJ || j == i || j + 1 == i) {
                                return;
                            }
                            const double edgeJ
                                = dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double bound = saved + edgeJ;
                            if (bound <= 0.0) {
                                return;
                            }
                            const double d1Sq
                                = distSq2D(route[j].x, route[j].y, route[i].xAlt, route[i].yAlt);
                            if (d1Sq >= bound * bound) {
                                return;
                            }
                            const double newCost = std::sqrt(d1Sq)
                                + dist2D(route[i].xAlt, route[i].yAlt, route[j + 1].x, route[j + 1].y);
                            const double gain = bound - newCost;
                            if (gain > bestGain) {
                                bestGain = gain;
                                bestJ = j;
                            }
                        };

                        for (int cand : curAltCands(i)) {
                            const size_t pos = posOf[cand];
                            evalAltInsert(pos);
                            if (pos > 0) {
                                evalAltInsert(pos - 1);
                            }
                        }

                        if (bestJ < routeSize) {
                            flipPair(route[i]);
                            if (bestJ < i) {
                                std::rotate(route.begin() + bestJ + 1, route.begin() + i, route.begin() + i + 1);
                                std::rotate(routeIds.begin() + bestJ + 1, routeIds.begin() + i, routeIds.begin() + i + 1);
                                updatePosRange(bestJ + 1, i + 1);
                                wakePos(bestJ);
                                wakePos(bestJ + 1);
                                wakePos(i);
                            }
                            else {
                                std::rotate(route.begin() + i, route.begin() + i + 1, route.begin() + bestJ + 1);
                                std::rotate(routeIds.begin() + i, routeIds.begin() + i + 1, routeIds.begin() + bestJ + 1);
                                updatePosRange(i, bestJ + 1);
                                wakePos(i);
                                wakePos(bestJ);
                            }
                            improvementFound = true;
                            improvedI = true;
                            lastImprovementAtStep = 3;
                        }
                        if (!improvedI) {
                            dontLook[uid] = 1;
                        }
                    }

                    if (!routeEndPoint && routeSize >= 3) {
                        const double curPart = dist2D(
                            route[routeSize - 2].x,
                            route[routeSize - 2].y,
                            route[routeSize - 1].x,
                            route[routeSize - 1].y
                        );
                        size_t bestJ = routeSize;
                        double bestGain = 0.0;
                        auto evalTailAlt = [&](size_t j) {
                            if (j + 2 >= routeSize) {
                                return;
                            }
                            const double curLen = curPart
                                + dist2D(route[j].x, route[j].y, route[j + 1].x, route[j + 1].y);
                            const double newLen
                                = dist2D(route[j].x, route[j].y, route[routeSize - 1].xAlt, route[routeSize - 1].yAlt)
                                + dist2D(route[routeSize - 1].xAlt, route[routeSize - 1].yAlt, route[j + 1].x, route[j + 1].y)
                                + eps;
                            const double gain = curLen - newLen;
                            if (gain > bestGain) {
                                bestGain = gain;
                                bestJ = j;
                            }
                        };
                        for (int cand : curAltCands(routeSize - 1)) {
                            const size_t pos = posOf[cand];
                            evalTailAlt(pos);
                            if (pos > 0) {
                                evalTailAlt(pos - 1);
                            }
                        }
                        if (bestJ < routeSize) {
                            flipPair(route.back());
                            std::rotate(route.begin() + bestJ + 1, route.end() - 1, route.end());
                            std::rotate(routeIds.begin() + bestJ + 1, routeIds.end() - 1, routeIds.end());
                            updatePosRange(bestJ + 1, routeSize);
                            wakePos(bestJ);
                            wakePos(bestJ + 1);
                            wakePos(routeSize - 1);
                            improvementFound = true;
                            lastImprovementAtStep = 3;
                        }
                    }
                }

                if (lastImprovementAtStep == 0) {
                    break;
                }
            }
        }
    }

    // STEP 5: Delete temporary start and end points
    if (!route.empty()) {
        route.erase(route.begin());
    }
    if (routeEndPoint && !route.empty()) {
        route.pop_back();
    }

    return route;
}
