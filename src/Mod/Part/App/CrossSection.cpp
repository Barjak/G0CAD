// SPDX-License-Identifier: LGPL-2.1-or-later

/***************************************************************************
 *   Copyright (c) 2010 Werner Mayer <wmayer[at]users.sourceforge.net>     *
 *                                                                         *
 *   This file is part of the FreeCAD CAx development system.              *
 *                                                                         *
 *   This library is free software; you can redistribute it and/or         *
 *   modify it under the terms of the GNU Library General Public           *
 *   License as published by the Free Software Foundation; either          *
 *   version 2 of the License, or (at your option) any later version.      *
 *                                                                         *
 *   This library  is distributed in the hope that it will be useful,      *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of        *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the         *
 *   GNU Library General Public License for more details.                  *
 *                                                                         *
 *   You should have received a copy of the GNU Library General Public     *
 *   License along with this library; see the file COPYING.LIB. If not,    *
 *   write to the Free Software Foundation, Inc., 59 Temple Place,         *
 *   Suite 330, Boston, MA  02111-1307, USA                                *
 *                                                                         *
 ***************************************************************************/

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <BRepAdaptor_Surface.hxx>
#include <Mod/Part/App/FCBRepAlgoAPI_Common.h>
#include <Mod/Part/App/FCBRepAlgoAPI_Cut.h>
#include <Mod/Part/App/FCBRepAlgoAPI_Section.h>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeHalfSpace.hxx>
#include <BRep_Tool.hxx>
#include <gp_Pln.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <ShapeFix_Wire.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_HSequenceOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>


#include "CrossSection.h"
#include "ShapeAnalysis_FreeBoundsFix.h"
#include "TopoShapeOpCode.h"


using namespace Part;

CrossSection::CrossSection(double a, double b, double c, const TopoDS_Shape& s)
    : a(a)
    , b(b)
    , c(c)
    , s(s)
{}

std::list<TopoDS_Wire> CrossSection::slice(double d) const
{
    std::list<TopoDS_Wire> wires;
    // Fixes: 0001228: Cross section of Torus in Part Workbench fails or give wrong results
    // Fixes: 0001137: Incomplete slices when using Part.slice on a torus
    TopExp_Explorer xp;
    for (xp.Init(s, TopAbs_SOLID); xp.More(); xp.Next()) {
        sliceSolid(d, xp.Current(), wires);
    }
    for (xp.Init(s, TopAbs_SHELL, TopAbs_SOLID); xp.More(); xp.Next()) {
        sliceNonSolid(d, xp.Current(), wires);
    }
    for (xp.Init(s, TopAbs_FACE, TopAbs_SHELL); xp.More(); xp.Next()) {
        sliceNonSolid(d, xp.Current(), wires);
    }

    return removeDuplicates(wires);
}

std::list<TopoDS_Wire> CrossSection::removeDuplicates(const std::list<TopoDS_Wire>& wires) const
{
    struct WireEdgeKey
    {
        std::vector<TopoDS_Shape> edges;
        bool operator==(const WireEdgeKey& other) const
        {
            if (edges.size() != other.edges.size()) {
                return false;
            }
            for (size_t i = 0; i < edges.size(); ++i) {
                if (!edges[i].IsSame(other.edges[i])) {
                    return false;
                }
            }
            return true;
        }
    };

    struct WireEdgeKeyHash
    {
        size_t operator()(const WireEdgeKey& key) const noexcept
        {
            size_t h = key.edges.size();
            for (const TopoDS_Shape& e : key.edges) {
                size_t eh = std::hash<const TopoDS_TShape*> {}(e.TShape().get());
                h ^= eh + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            }
            return h;
        }
    };

    std::unordered_set<WireEdgeKey, WireEdgeKeyHash> seen;
    seen.reserve(wires.size());
    std::list<TopoDS_Wire> wires_reduce;

    for (const auto& wire : wires) {
        TopTools_IndexedMapOfShape mapOfEdges;
        TopExp::MapShapes(wire, TopAbs_EDGE, mapOfEdges);

        WireEdgeKey key;
        key.edges.reserve(static_cast<size_t>(mapOfEdges.Extent()));
        for (int i = 1; i <= mapOfEdges.Extent(); ++i) {
            key.edges.push_back(mapOfEdges.FindKey(i));
        }

        if (seen.insert(std::move(key)).second) {
            wires_reduce.push_back(wire);
        }
    }
    return wires_reduce;
}

void CrossSection::sliceNonSolid(double d, const TopoDS_Shape& shape, std::list<TopoDS_Wire>& wires) const
{
    FCBRepAlgoAPI_Section cs(shape, gp_Pln(a, b, c, -d));
    if (cs.IsDone()) {
        std::list<TopoDS_Edge> edges;
        TopExp_Explorer xp;
        for (xp.Init(cs.Shape(), TopAbs_EDGE); xp.More(); xp.Next()) {
            edges.push_back(TopoDS::Edge(xp.Current()));
        }
        connectEdges(edges, wires);
    }
}

void CrossSection::sliceSolid(double d, const TopoDS_Shape& shape, std::list<TopoDS_Wire>& wires) const
{
    gp_Pln slicePlane(a, b, c, -d);
    BRepBuilderAPI_MakeFace mkFace(slicePlane);
    TopoDS_Face face = mkFace.Face();

    // Make sure to choose a point that does not lie on the plane (fixes #0001228)
    gp_Vec tempVector(a, b, c);
    tempVector.Normalize();  // just in case.
    tempVector *= (d + 1.0);
    gp_Pnt refPoint(0.0, 0.0, 0.0);
    refPoint.Translate(tempVector);

    BRepPrimAPI_MakeHalfSpace mkSolid(face, refPoint);
    TopoDS_Solid solid = mkSolid.Solid();
    FCBRepAlgoAPI_Cut mkCut(shape, solid);

    if (mkCut.IsDone()) {
        // sort and repair the wires
        for (const TopoDS_Shape& sliceFace : mkCut.Modified(face)) {
            TopTools_IndexedMapOfShape mapOfWires;
            TopExp::MapShapes(sliceFace, TopAbs_WIRE, mapOfWires);
            connectWires(mapOfWires, wires);
        }
    }
}

void CrossSection::connectEdges(const std::list<TopoDS_Edge>& edges, std::list<TopoDS_Wire>& wires) const
{
    const size_t numEdges = edges.size();
    if (numEdges == 0) {
        return;
    }

    std::vector<TopoDS_Edge> edgeList(edges.begin(), edges.end());

    struct CellKey3D
    {
        int64_t x, y, z;
        bool operator==(const CellKey3D& o) const = default;
    };
    struct CellKey3DHash
    {
        size_t operator()(const CellKey3D& k) const noexcept
        {
            uint64_t h1 = static_cast<uint64_t>(k.x) * 0x9e3779b97f4a7c15ULL;
            uint64_t h2 = static_cast<uint64_t>(k.y) * 0xbf58476d1ce4e5b9ULL;
            uint64_t h3 = static_cast<uint64_t>(k.z) * 0x94d049bb133111ebULL;
            h1 ^= h2 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2);
            return static_cast<size_t>(h1 ^ (h3 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2)));
        }
    };

    struct EdgeInfo
    {
        TopoDS_Vertex v0;
        TopoDS_Vertex v1;
        gp_Pnt p0;
        gp_Pnt p1;
        bool hasVerts = false;
    };

    constexpr double cellSize = 1e-4;
    constexpr double invCell = 1.0 / cellSize;
    auto toCell = [](const gp_Pnt& p) -> CellKey3D {
        return CellKey3D {
            static_cast<int64_t>(std::floor(p.X() * invCell)),
            static_cast<int64_t>(std::floor(p.Y() * invCell)),
            static_cast<int64_t>(std::floor(p.Z() * invCell))
        };
    };

    std::vector<EdgeInfo> info(numEdges);
    std::unordered_map<const TopoDS_TShape*, std::vector<size_t>> vtxMap;
    std::unordered_map<CellKey3D, std::vector<size_t>, CellKey3DHash> grid;
    std::vector<size_t> fallbackEdges;
    vtxMap.reserve(numEdges * 2);
    grid.reserve(numEdges * 2);

    for (size_t i = 0; i < numEdges; ++i) {
        TopoDS_Vertex v0, v1;
        TopExp::Vertices(edgeList[i], v0, v1);
        if (v0.IsNull() || v1.IsNull()) {
            fallbackEdges.push_back(i);
            continue;
        }
        info[i].v0 = v0;
        info[i].v1 = v1;
        info[i].p0 = BRep_Tool::Pnt(v0);
        info[i].p1 = BRep_Tool::Pnt(v1);
        info[i].hasVerts = true;

        vtxMap[v0.TShape().get()].push_back(i);
        if (v1.TShape().get() != v0.TShape().get()) {
            vtxMap[v1.TShape().get()].push_back(i);
        }

        const double maxVTol = std::max(BRep_Tool::Tolerance(v0), BRep_Tool::Tolerance(v1));
        if (maxVTol > cellSize * 0.5) {
            fallbackEdges.push_back(i);
        }
        else {
            const CellKey3D c0 = toCell(info[i].p0);
            const CellKey3D c1 = toCell(info[i].p1);
            grid[c0].push_back(i);
            if (!(c1 == c0)) {
                grid[c1].push_back(i);
            }
        }
    }

    std::vector<uint8_t> used(numEdges, 0);
    std::vector<uint32_t> candStamp(numEdges, 0);
    uint32_t curStamp = 0;
    std::vector<size_t> cands;

    auto gatherCandidates = [&](const TopoDS_Vertex& v, const gp_Pnt& p) {
        if (!v.IsNull()) {
            auto vit = vtxMap.find(v.TShape().get());
            if (vit != vtxMap.end()) {
                for (size_t idx : vit->second) {
                    if (!used[idx] && candStamp[idx] != curStamp) {
                        candStamp[idx] = curStamp;
                        cands.push_back(idx);
                    }
                }
            }
        }
        const CellKey3D base = toCell(p);
        for (int64_t dx = -1; dx <= 1; ++dx) {
            for (int64_t dy = -1; dy <= 1; ++dy) {
                for (int64_t dz = -1; dz <= 1; ++dz) {
                    auto git = grid.find(CellKey3D {base.x + dx, base.y + dy, base.z + dz});
                    if (git == grid.end()) {
                        continue;
                    }
                    for (size_t idx : git->second) {
                        if (!used[idx] && candStamp[idx] != curStamp) {
                            candStamp[idx] = curStamp;
                            cands.push_back(idx);
                        }
                    }
                }
            }
        }
        for (size_t idx : fallbackEdges) {
            if (!used[idx] && candStamp[idx] != curStamp) {
                candStamp[idx] = curStamp;
                cands.push_back(idx);
            }
        }
    };

    for (size_t seed = 0; seed < numEdges; ++seed) {
        if (used[seed]) {
            continue;
        }
        used[seed] = 1;
        BRepBuilderAPI_MakeWire mkWire;
        mkWire.Add(edgeList[seed]);

        TopoDS_Vertex endV[2] = {info[seed].v0, info[seed].v1};
        gp_Pnt endP[2] = {info[seed].p0, info[seed].p1};
        bool wireHasVerts = info[seed].hasVerts;

        bool found = true;
        while (found) {
            found = false;
            cands.clear();
            ++curStamp;
            if (wireHasVerts) {
                gatherCandidates(endV[0], endP[0]);
                gatherCandidates(endV[1], endP[1]);
                std::sort(cands.begin(), cands.end());
            }
            else {
                for (size_t idx = seed + 1; idx < numEdges; ++idx) {
                    if (!used[idx]) {
                        cands.push_back(idx);
                    }
                }
            }

            for (size_t idx : cands) {
                mkWire.Add(edgeList[idx]);
                if (mkWire.Error() != BRepBuilderAPI_DisconnectedWire) {
                    used[idx] = 1;
                    found = true;
                    if (wireHasVerts && info[idx].hasVerts) {
                        auto matchCost = [](const TopoDS_Vertex& va, const gp_Pnt& pa,
                                            const TopoDS_Vertex& vb, const gp_Pnt& pb) -> double {
                            return va.IsSame(vb) ? -1.0 : pa.SquareDistance(pb);
                        };
                        const double d00 = matchCost(endV[0], endP[0], info[idx].v0, info[idx].p0);
                        const double d01 = matchCost(endV[0], endP[0], info[idx].v1, info[idx].p1);
                        const double d10 = matchCost(endV[1], endP[1], info[idx].v0, info[idx].p0);
                        const double d11 = matchCost(endV[1], endP[1], info[idx].v1, info[idx].p1);
                        if (std::min(d00, d01) <= std::min(d10, d11)) {
                            if (d00 <= d01) {
                                endV[0] = info[idx].v1;
                                endP[0] = info[idx].p1;
                            }
                            else {
                                endV[0] = info[idx].v0;
                                endP[0] = info[idx].p0;
                            }
                        }
                        else {
                            if (d10 <= d11) {
                                endV[1] = info[idx].v1;
                                endP[1] = info[idx].p1;
                            }
                            else {
                                endV[1] = info[idx].v0;
                                endP[1] = info[idx].p0;
                            }
                        }
                    }
                    else {
                        wireHasVerts = false;
                    }
                    break;
                }
            }
        }

        // Fix any topological issues of the wire
        wires.push_back(fixWire(mkWire.Wire()));
    }
}

void CrossSection::connectWires(
    const TopTools_IndexedMapOfShape& wireMap,
    std::list<TopoDS_Wire>& wires
) const
{
    Handle(TopTools_HSequenceOfShape) hWires = new TopTools_HSequenceOfShape();
    for (int i = 1; i <= wireMap.Extent(); i++) {
        const TopoDS_Shape& wire = wireMap.FindKey(i);
        hWires->Append(wire);
    }

    Handle(TopTools_HSequenceOfShape) hSorted = new TopTools_HSequenceOfShape();
    Part::Fix_ShapeAnalysis_FreeBounds_ConnectWiresToWires(hWires, Precision::Confusion(), false, hSorted);

    for (int i = 1; i <= hSorted->Length(); i++) {
        const TopoDS_Wire& new_wire = TopoDS::Wire(hSorted->Value(i));
        // Fix any topological issues of the wire
        wires.push_back(fixWire(new_wire));
    }
}

TopoDS_Wire CrossSection::fixWire(const TopoDS_Wire& wire) const
{
    // Fix any topological issues of the wire
    ShapeFix_Wire aFix;
    aFix.SetPrecision(Precision::Confusion());
    aFix.Load(wire);
    aFix.FixReorder();
    aFix.FixConnected();
    aFix.FixClosed();
    return aFix.Wire();
}

TopoCrossSection::TopoCrossSection(double a, double b, double c, const TopoShape& s, const char* op)
    : a(a)
    , b(b)
    , c(c)
    , shape(s)
    , op(op ? op : Part::OpCodes::Slice)
{}

void TopoCrossSection::slice(int idx, double d, std::vector<TopoShape>& wires) const
{
    // Fixes: 0001228: Cross section of Torus in Part Workbench fails or give wrong results
    // Fixes: 0001137: Incomplete slices when using Part.slice on a torus
    bool found = false;
    for (auto& s : shape.getSubTopoShapes(TopAbs_SOLID)) {
        sliceSolid(idx, d, s, wires);
        found = true;
    }
    if (!found) {
        for (auto& s : shape.getSubTopoShapes(TopAbs_SHELL)) {
            sliceNonSolid(idx, d, s, wires);
            found = true;
        }
        if (!found) {
            for (auto& s : shape.getSubTopoShapes(TopAbs_FACE)) {
                sliceNonSolid(idx, d, s, wires);
            }
        }
    }
}

TopoShape TopoCrossSection::slice(int idx, double d) const
{
    std::vector<TopoShape> wires;
    slice(idx, d, wires);
    return TopoShape()
        .makeElementCompound(wires, 0, TopoShape::SingleShapeCompoundCreationPolicy::returnShape);
}

void TopoCrossSection::sliceNonSolid(
    int idx,
    double d,
    const TopoShape& shape,
    std::vector<TopoShape>& wires
) const
{
    FCBRepAlgoAPI_Section cs(shape.getShape(), gp_Pln(a, b, c, -d));
    if (cs.IsDone()) {
        std::string prefix(op);
        prefix += Data::indexSuffix(idx);
        auto res = TopoShape()
                       .makeElementShape(cs, shape, prefix.c_str())
                       .makeElementWires()
                       .getSubTopoShapes(TopAbs_WIRE);
        wires.insert(wires.end(), res.begin(), res.end());
    }
}

void TopoCrossSection::sliceSolid(
    int idx,
    double d,
    const TopoShape& shape,
    std::vector<TopoShape>& wires
) const
{
    gp_Pln slicePlane(a, b, c, -d);
    BRepBuilderAPI_MakeFace mkFace(slicePlane);
    TopoShape face(idx);
    face.setShape(mkFace.Face());

    // Make sure to choose a point that does not lie on the plane (fixes #0001228)
    gp_Vec tempVector(a, b, c);
    tempVector.Normalize();  // just in case.
    tempVector *= (d + 1.0);
    gp_Pnt refPoint(0.0, 0.0, 0.0);
    refPoint.Translate(tempVector);

    BRepPrimAPI_MakeHalfSpace mkSolid(TopoDS::Face(face.getShape()), refPoint);
    TopoShape solid(idx);
    std::string prefix(op);
    prefix += Data::indexSuffix(idx);
    solid.makeElementShape(mkSolid, face, prefix.c_str());
    FCBRepAlgoAPI_Cut mkCut(shape.getShape(), solid.getShape());

    if (mkCut.IsDone()) {
        TopoShape res(shape.Tag, shape.Hasher);
        std::vector<TopoShape> shapes;
        shapes.push_back(shape);
        shapes.push_back(solid);
        res.makeElementShape(mkCut, shapes, prefix.c_str());
        for (auto& face : res.getSubTopoShapes(TopAbs_FACE)) {
            BRepAdaptor_Surface adapt(TopoDS::Face(face.getShape()));
            if (adapt.GetType() == GeomAbs_Plane) {
                gp_Pln plane = adapt.Plane();
                if (plane.Axis().IsParallel(slicePlane.Axis(), Precision::Confusion())
                    && plane.Distance(slicePlane.Location()) < Precision::Confusion()) {
                    auto repaired_wires = TopoShape(face.Tag)
                                              .makeElementWires(
                                                  face.getSubTopoShapes(TopAbs_EDGE),
                                                  prefix.c_str(),
                                                  true
                                              )
                                              .getSubTopoShapes(TopAbs_WIRE);
                    wires.insert(wires.end(), repaired_wires.begin(), repaired_wires.end());
                }
            }
        }
    }
}
