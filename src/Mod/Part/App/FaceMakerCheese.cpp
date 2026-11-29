// SPDX-License-Identifier: LGPL-2.1-or-later

/***************************************************************************
 *   Copyright (c) 2016 Victor Titov (DeepSOIC) <vv.titov@gmail.com>       *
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
#include <cstdint>
#include <memory>
#include <numeric>
#include <Bnd_Box.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepBndLib.hxx>
#include <ElSLib.hxx>
#include <Geom_Plane.hxx>
#include <IntTools_FClass2d.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <ShapeExtend_Explorer.hxx>
#include <ShapeFix_Shape.hxx>
#include <ShapeFix_Wire.hxx>
#include <TopoDS.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_HSequenceOfShape.hxx>
#include <QtGlobal>


#include "FaceMakerCheese.h"


using namespace Part;

TYPESYSTEM_SOURCE(Part::FaceMakerCheese, Part::FaceMakerPublic)


TopoDS_Face FaceMakerCheese::validateFace(const TopoDS_Face& face)
{
    BRepCheck_Analyzer aChecker(face);
    if (!aChecker.IsValid()) {
        TopoDS_Wire outerwire = ShapeAnalysis::OuterWire(face);
        TopTools_IndexedMapOfShape myMap;
        myMap.Add(outerwire);

        TopExp_Explorer xp(face, TopAbs_WIRE);
        ShapeFix_Wire fix;
        fix.SetFace(face);
        fix.Load(outerwire);
        fix.Perform();
        BRepBuilderAPI_MakeFace mkFace(fix.WireAPIMake());
        while (xp.More()) {
            if (!myMap.Contains(xp.Current())) {
                fix.Load(TopoDS::Wire(xp.Current()));
                fix.Perform();
                mkFace.Add(fix.WireAPIMake());
            }
            xp.Next();
        }

        aChecker.Init(mkFace.Face());
        if (!aChecker.IsValid()) {
            ShapeFix_Shape fix(mkFace.Face());
            fix.SetPrecision(Precision::Confusion());
            fix.SetMaxTolerance(Precision::Confusion());
            fix.SetMaxTolerance(Precision::Confusion());
            fix.Perform();
            fix.FixWireTool()->Perform();
            fix.FixFaceTool()->Perform();
            TopoDS_Face fixedFace = TopoDS::Face(fix.Shape());
            aChecker.Init(fixedFace);
            if (!aChecker.IsValid()) {
                throw Standard_Failure("Failed to validate broken face");
            }
            return fixedFace;
        }
        return mkFace.Face();
    }

    return face;
}

bool FaceMakerCheese::Wire_Compare::operator()(const TopoDS_Wire& w1, const TopoDS_Wire& w2)
{
    Bnd_Box box1, box2;
    if (!w1.IsNull()) {
        BRepBndLib::Add(w1, box1);
        box1.SetGap(0.0);
    }

    if (!w2.IsNull()) {
        BRepBndLib::Add(w2, box2);
        box2.SetGap(0.0);
    }

    return box1.SquareExtent() < box2.SquareExtent();
}

bool FaceMakerCheese::isInside(const TopoDS_Wire& wire1, const TopoDS_Wire& wire2)
{
    Bnd_Box box1;
    BRepBndLib::Add(wire1, box1);
    box1.SetGap(0.0);

    Bnd_Box box2;
    BRepBndLib::Add(wire2, box2);
    box2.SetGap(0.0);

    if (box1.IsOut(box2)) {
        return false;
    }

    double prec = Precision::Confusion();

    BRepBuilderAPI_MakeFace mkFace(wire1);
    if (!mkFace.IsDone()) {
        throw Standard_Failure("Failed to create a face from wire in sketch");
    }
    TopoDS_Face face = validateFace(mkFace.Face());
    BRepAdaptor_Surface adapt(face);
    IntTools_FClass2d class2d(face, prec);
    Handle(Geom_Surface) surf = new Geom_Plane(adapt.Plane());
    ShapeAnalysis_Surface as(surf);

    TopExp_Explorer xp(wire2, TopAbs_VERTEX);
    while (xp.More()) {
        TopoDS_Vertex v = TopoDS::Vertex(xp.Current());
        gp_Pnt p = BRep_Tool::Pnt(v);
        gp_Pnt2d uv = as.ValueOfUV(p, prec);
        if (class2d.Perform(uv) == TopAbs_IN) {
            return true;
        }
        // TODO: We can make a check to see if all points are inside or all outside
        // because otherwise we have some intersections which is not allowed
        else {
            return false;
        }
        // xp.Next();
    }

    return false;
}

TopoDS_Shape FaceMakerCheese::makeFace(std::list<TopoDS_Wire>& wires)
{
    BRepBuilderAPI_MakeFace mkFace(wires.front());
    const TopoDS_Face& face = mkFace.Face();
    if (face.IsNull()) {
        return face;
    }
    gp_Dir axis(0, 0, 1);
    BRepAdaptor_Surface adapt(face);
    if (adapt.GetType() == GeomAbs_Plane) {
        axis = adapt.Plane().Axis().Direction();
    }

    wires.pop_front();
    for (auto wire : wires) {
        BRepBuilderAPI_MakeFace mkInnerFace(wire);
        const TopoDS_Face& inner_face = mkInnerFace.Face();
        if (inner_face.IsNull()) {
            return inner_face;  // failure
        }
        gp_Dir inner_axis(0, 0, 1);
        BRepAdaptor_Surface adapt(inner_face);
        if (adapt.GetType() == GeomAbs_Plane) {
            inner_axis = adapt.Plane().Axis().Direction();
        }
        // It seems that orientation is always 'Forward' and we only have to reverse
        // if the underlying plane have opposite normals.
        if (axis.Dot(inner_axis) < 0) {
            wire.Reverse();
        }
        mkFace.Add(wire);
    }
    return validateFace(mkFace.Face());
}

TopoDS_Shape FaceMakerCheese::makeFace(const std::vector<TopoDS_Wire>& w)
{
    if (w.empty()) {
        return {};
    }

    // Precompute bounding boxes, square extents, and first vertex ONCE per wire (O(W))
    struct CachedWire
    {
        TopoDS_Wire wire;
        Bnd_Box box;
        double sqExtent {0.0};
        double xMin {0.0}, xMax {0.0}, yMin {0.0}, yMax {0.0}, zMin {0.0}, zMax {0.0};
        gp_Pnt firstPnt;
        bool hasVertex {false};
    };

    const size_t n = w.size();
    std::vector<CachedWire> cached(n);
    for (size_t i = 0; i < n; ++i) {
        cached[i].wire = w[i];
        if (!w[i].IsNull()) {
            BRepBndLib::Add(w[i], cached[i].box);
            cached[i].box.SetGap(0.0);
            if (!cached[i].box.IsVoid()) {
                cached[i].sqExtent = cached[i].box.SquareExtent();
                cached[i].box.Get(
                    cached[i].xMin,
                    cached[i].yMin,
                    cached[i].zMin,
                    cached[i].xMax,
                    cached[i].yMax,
                    cached[i].zMax
                );
            }
            TopExp_Explorer xp(w[i], TopAbs_VERTEX);
            if (xp.More()) {
                cached[i].firstPnt = BRep_Tool::Pnt(TopoDS::Vertex(xp.Current()));
                cached[i].hasVertex = true;
            }
        }
    }

    // Sort descending by bounding box diagonal length (largest outer wires first)
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&cached](size_t a, size_t b) {
        return cached[a].sqExtent > cached[b].sqExtent;
    });

    // Build X-sorted index of wires by their first vertex for O(log W + K) spatial lookup
    std::vector<size_t> xOrder;
    xOrder.reserve(n);
    for (size_t rank = 0; rank < n; ++rank) {
        if (cached[order[rank]].hasVertex) {
            xOrder.push_back(rank);
        }
    }
    std::sort(xOrder.begin(), xOrder.end(), [&cached, &order](size_t r1, size_t r2) {
        return cached[order[r1]].firstPnt.X() < cached[order[r2]].firstPnt.X();
    });

    const double prec = Precision::Confusion();
    std::vector<uint8_t> consumed(n, 0);
    std::vector<size_t> matchedRanks;

    // separate the wires into several independent faces
    std::list<std::list<TopoDS_Wire>> sep_wire_list;
    for (size_t outerRank = 0; outerRank < n; ++outerRank) {
        if (consumed[outerRank]) {
            continue;
        }
        consumed[outerRank] = 1;
        const CachedWire& outer = cached[order[outerRank]];

        std::list<TopoDS_Wire> sep_list;
        sep_list.push_back(outer.wire);

        if (!outer.box.IsVoid() && !xOrder.empty()) {
            // Find candidate remaining wires whose first vertex falls inside outer.box X-range
            const double qMinX = outer.xMin - prec;
            const double qMaxX = outer.xMax + prec;
            auto lo = std::lower_bound(
                xOrder.begin(),
                xOrder.end(),
                qMinX,
                [&cached, &order](size_t rank, double val) {
                    return cached[order[rank]].firstPnt.X() < val;
                }
            );

            // Lazily build face + IntTools_FClass2d ONCE per outer wire (only if a candidate overlaps)
            bool classifierReady = false;
            TopoDS_Face outerFace;
            gp_Pln outerPlane;
            std::unique_ptr<IntTools_FClass2d> class2d;

            matchedRanks.clear();
            for (auto it = lo; it != xOrder.end(); ++it) {
                const size_t candRank = *it;
                const CachedWire& cand = cached[order[candRank]];
                if (cand.firstPnt.X() > qMaxX) {
                    break;
                }
                if (candRank <= outerRank || consumed[candRank]) {
                    continue;
                }
                if (cand.firstPnt.Y() < outer.yMin - prec || cand.firstPnt.Y() > outer.yMax + prec
                    || cand.firstPnt.Z() < outer.zMin - prec || cand.firstPnt.Z() > outer.zMax + prec) {
                    continue;
                }
                if (outer.box.IsOut(cand.box)) {
                    continue;
                }
                if (!classifierReady) {
                    BRepBuilderAPI_MakeFace mkFace(outer.wire);
                    if (!mkFace.IsDone()) {
                        throw Standard_Failure("Failed to create a face from wire in sketch");
                    }
                    outerFace = validateFace(mkFace.Face());
                    BRepAdaptor_Surface adapt(outerFace);
                    outerPlane = adapt.Plane();
                    class2d = std::make_unique<IntTools_FClass2d>(outerFace, prec);
                    classifierReady = true;
                }
                double u, v;
                ElSLib::Parameters(outerPlane, cand.firstPnt, u, v);
                if (class2d->Perform(gp_Pnt2d(u, v)) == TopAbs_IN) {
                    matchedRanks.push_back(candRank);
                }
            }

            // Preserve original descending-extent insertion order
            std::sort(matchedRanks.begin(), matchedRanks.end());
            for (size_t r : matchedRanks) {
                consumed[r] = 1;
                sep_list.push_back(cached[order[r]].wire);
            }
        }

        sep_wire_list.push_back(std::move(sep_list));
    }

    if (sep_wire_list.size() == 1) {
        std::list<TopoDS_Wire>& wires = sep_wire_list.front();
        return makeFace(wires);
    }
    else if (sep_wire_list.size() > 1) {
        TopoDS_Compound comp;
        BRep_Builder builder;
        builder.MakeCompound(comp);
        for (auto& it : sep_wire_list) {
            TopoDS_Shape aFace = makeFace(it);
            if (!aFace.IsNull()) {
                builder.Add(comp, aFace);
            }
        }

        return TopoDS_Shape(std::move(comp));
    }
    else {
        return {};  // error
    }
}


std::string FaceMakerCheese::getUserFriendlyName() const
{
    return {tr("Cheese facemaker").toStdString()};
}

std::string FaceMakerCheese::getBriefExplanation() const
{
    return {tr("Supports making planar faces with holes, but no islands inside holes").toStdString()};
}

void FaceMakerCheese::Build_Essence()
{
    TopoDS_Shape faces = makeFace(this->myWires);
    ShapeExtend_Explorer xp;
    Handle(TopTools_HSequenceOfShape) seq = xp.SeqFromCompound(faces, Standard_True);
    for (int i = 0; i < seq->Length(); i++) {
        this->myShapesToReturn.push_back(seq->Value(i + 1));
    }
}
