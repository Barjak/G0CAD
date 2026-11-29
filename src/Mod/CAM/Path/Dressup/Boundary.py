# SPDX-License-Identifier: LGPL-2.1-or-later
# SPDX-FileCopyrightText: 2019 sliptonic <shopinthewoods@gmail.com>
# SPDX-FileNotice: Part of the FreeCAD project.

################################################################################
#                                                                              #
#   FreeCAD is free software: you can redistribute it and/or modify            #
#   it under the terms of the GNU Lesser General Public License as             #
#   published by the Free Software Foundation, either version 2.1              #
#   of the License, or (at your option) any later version.                     #
#                                                                              #
#   FreeCAD is distributed in the hope that it will be useful,                 #
#   but WITHOUT ANY WARRANTY; without even the implied warranty                #
#   of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.                    #
#   See the GNU Lesser General Public License for more details.                #
#                                                                              #
#   You should have received a copy of the GNU Lesser General Public           #
#   License along with FreeCAD. If not, see https://www.gnu.org/licenses       #
#                                                                              #
################################################################################

from PySide.QtCore import QT_TRANSLATE_NOOP
import FreeCAD
import Part
import Path
import Path.Base.Util as PathUtil
from Path.Base.Generator import linking
import Path.Dressup.Utils as PathDressup
import Path.Main.Stock as PathStock
import PathScripts.PathUtils as PathUtils

if False:
    Path.Log.setLevel(Path.Log.Level.DEBUG, Path.Log.thisModule())
    Path.Log.trackModule(Path.Log.thisModule())
else:
    Path.Log.setLevel(Path.Log.Level.INFO, Path.Log.thisModule())


translate = FreeCAD.Qt.translate


def _vstr(v):
    if v:
        return "(%.2f, %.2f, %.2f)" % (v.x, v.y, v.z)
    return "-"


def _analyze_boundary_shape(boundary):
    """Precompute overall 3D AABB and detect exact axis-aligned box boundaries."""
    shapes = boundary if isinstance(boundary, (list, tuple)) else [boundary]
    valid = [s for s in shapes if s is not None and not s.isNull()]
    if not valid:
        return None, False

    bb0 = valid[0].BoundBox
    xmin, xmax = bb0.XMin, bb0.XMax
    ymin, ymax = bb0.YMin, bb0.YMax
    zmin, zmax = bb0.ZMin, bb0.ZMax
    for s in valid[1:]:
        bb = s.BoundBox
        if bb.XMin < xmin:
            xmin = bb.XMin
        if bb.XMax > xmax:
            xmax = bb.XMax
        if bb.YMin < ymin:
            ymin = bb.YMin
        if bb.YMax > ymax:
            ymax = bb.YMax
        if bb.ZMin < zmin:
            zmin = bb.ZMin
        if bb.ZMax > zmax:
            zmax = bb.ZMax

    bounds = (xmin, xmax, ymin, ymax, zmin, zmax)

    is_aabox = False
    if len(valid) == 1:
        sh = valid[0]
        dx = xmax - xmin
        dy = ymax - ymin
        dz = zmax - zmin
        if (
            dx > 1e-9
            and dy > 1e-9
            and dz > 1e-9
            and len(sh.Solids) == 1
            and len(sh.Faces) == 6
            and all(isinstance(f.Surface, Part.Plane) for f in sh.Faces)
        ):
            bb_vol = dx * dy * dz
            if abs(sh.Volume - bb_vol) <= 1e-7 * bb_vol:
                is_aabox = True

    return bounds, is_aabox


def _liang_barsky_3d(x0, y0, z0, dx, dy, dz, xmin, xmax, ymin, ymax, zmin, zmax):
    """Exact 3D Liang-Barsky segment-vs-AABB clip. Returns (hit, t0, t1) in [0, 1]."""
    t0 = 0.0
    t1 = 1.0
    for p, q in (
        (-dx, x0 - xmin),
        (dx, xmax - x0),
        (-dy, y0 - ymin),
        (dy, ymax - y0),
        (-dz, z0 - zmin),
        (dz, zmax - z0),
    ):
        if p == 0.0:
            if q < 0.0:
                return False, 0.0, 0.0
        else:
            r = q / p
            if p < 0.0:
                if r > t1:
                    return False, 0.0, 0.0
                if r > t0:
                    t0 = r
            else:
                if r < t0:
                    return False, 0.0, 0.0
                if r < t1:
                    t1 = r
    return True, t0, t1


class DressupPathBoundary(object):
    def promoteStockToBoundary(self, stock):
        """Ensure stock object has boundary properties set."""
        if stock:
            if not hasattr(stock, "IsBoundary"):
                stock.addProperty("App::PropertyBool", "IsBoundary", "Base")
            stock.IsBoundary = True
            if hasattr(stock, "setEditorMode"):
                stock.setEditorMode("IsBoundary", 3)
            stock.Label = "Boundary"

    def __init__(self, obj, base, job):
        obj.addProperty(
            "App::PropertyLink",
            "Base",
            "Base",
            QT_TRANSLATE_NOOP("App::Property", "The base path to modify"),
        )
        obj.Base = base
        obj.addProperty(
            "App::PropertyLink",
            "Stock",
            "Boundary",
            QT_TRANSLATE_NOOP(
                "App::Property",
                "Solid object to be used to limit the generated Path.",
            ),
        )
        obj.Stock = PathStock.CreateFromBase(job)
        self.promoteStockToBoundary(obj.Stock)
        obj.addProperty(
            "App::PropertyBool",
            "Inside",
            "Boundary",
            QT_TRANSLATE_NOOP(
                "App::Property",
                "Determines if Boundary describes an inclusion or exclusion mask.",
            ),
        )
        obj.Inside = True
        obj.addProperty(
            "App::PropertyLength",
            "RetractThreshold",
            "Boundary",
            QT_TRANSLATE_NOOP(
                "App::Property",
                "Set distance which will attempts to avoid unnecessary retractions.",
            ),
        )
        obj.addProperty(
            "App::PropertyBool",
            "RestMachiningPass",
            "Boundary",
            QT_TRANSLATE_NOOP(
                "App::Property",
                "Apply boundary to Rest Machining.",
            ),
        )
        obj.addProperty(
            "App::PropertyLength",
            "Offset",
            "Boundary",
            QT_TRANSLATE_NOOP(
                "App::Property",
                "Apply offset to stock shape.",
            ),
        )

        self.obj = obj
        self.safeHeight = None
        self.clearanceHeight = None

    def dumps(self):
        return None

    def loads(self, state):
        return None

    def onChanged(self, obj, prop):
        if prop == "Path" and obj.ViewObject:
            obj.ViewObject.signalChangeIcon()

        # If Stock is changed, ensure boundary stock properties are set
        if prop == "Stock" and obj.Stock:
            self.promoteStockToBoundary(obj.Stock)

    def onDocumentRestored(self, obj):
        self.obj = obj
        # Ensure Stock property exists and is flagged as boundary stock
        self.promoteStockToBoundary(obj.Stock)
        if not hasattr(obj, "RetractThreshold"):
            obj.addProperty(
                "App::PropertyLength",
                "RetractThreshold",
                "Boundary",
                QT_TRANSLATE_NOOP(
                    "App::Property",
                    "Set distance which will attempts to avoid unnecessary retractions.",
                ),
            )
        if hasattr(obj, "KeepToolDown"):
            if obj.KeepToolDown:
                obj.RetractThreshold = 999999
            obj.removeProperty("KeepToolDown")
        if not hasattr(obj, "RestMachiningPass"):
            obj.addProperty(
                "App::PropertyBool",
                "RestMachiningPass",
                "Boundary",
                QT_TRANSLATE_NOOP(
                    "App::Property",
                    "Apply boundary to Rest Machining.",
                ),
            )
        if not hasattr(obj, "Offset"):
            obj.addProperty(
                "App::PropertyLength",
                "Offset",
                "Boundary",
                QT_TRANSLATE_NOOP(
                    "App::Property",
                    "Apply offset to stock shape.",
                ),
            )

    def onDelete(self, obj, args):
        if obj.Base:
            if job := PathUtils.findParentJob(obj):
                before = None if "group_recursive_deletion" in args else obj
                job.Proxy.addOperation(obj.Base, before=before)
            if obj.Base.ViewObject:
                obj.Base.ViewObject.Visibility = True
            obj.Base = None
        if getattr(obj, "Stock", None):
            obj.Document.removeObject(obj.Stock.Name)
            obj.Stock = None
        return True

    def execute(self, obj):
        if not hasattr(obj, "Stock") or obj.Stock is None:
            Path.Log.error("BoundaryStock (Stock) missing; cannot execute dressup.")
            obj.Path = Path.Path()
            return
        if not hasattr(obj.Stock, "Shape") or obj.Stock.Shape is None:
            Path.Log.error("Boundary stock has no Shape; cannot execute dressup.")
            obj.Path = Path.Path()
            return
        PathDressup.placeWithBase(obj)
        # The base operation's path is in its work plane's frame; the
        # boundary is world geometry. Bring the boundary into that frame.
        boundary = obj.Stock.Shape
        frame = PathUtil.workplaneForOp(obj)
        if not frame.isIdentity(1e-9):
            boundary = boundary.transformed(frame.inverse().toMatrix())

        if obj.Offset and obj.Stock and not boundary.isNull():
            offset = obj.Offset
            if obj.Inside:
                offset = -offset
            stock = Path.Geom.uncompound(boundary)
            shape = [sh.makeOffsetShape(offset, tolerance=0.1, join=2) for sh in stock]
        else:
            shape = boundary

        pb = PathBoundary(obj.Base, shape, obj.Inside, obj.RetractThreshold)
        obj.Path = pb.execute()


class PathBoundary:
    """class PathBoundary...
    This class requires a base operation, boundary shape, and optional inside boolean (default is True).
    The `execute()` method returns a Path object with path commands limited to cut paths inside or outside
    the provided boundary shape.
    """

    def __init__(self, baseOp, boundaryShape, inside=True, retractThreshold=0):
        self.baseOp = baseOp
        self.boundary = boundaryShape
        self.inside = inside
        self.retractThreshold = retractThreshold
        self.firstBoundary = True

    def boundaryCommands(self, begin, end, vertFeed, horizFeed=None):
        Path.Log.track(_vstr(begin), _vstr(end))
        if Path.Geom.pointsCoincide(begin, end):
            return []
        cmds = []
        if (
            not self.firstBoundary
            and self.linkingArgs
            and begin.distanceToPoint(end) > self.retractThreshold
        ):
            # link the same way as the base operation (its collision avoidance strategy)
            cmds = linking.get_dressup_linking_moves(
                self.linkingArgs, begin, end, self.startDepth, self.safeHeight, vertFeed
            )
            if cmds:
                return cmds
            cmds = []
        if self.firstBoundary or begin.distanceToPoint(end) > self.retractThreshold:
            # moves with retract
            if begin.z < self.clearanceHeight:
                cmds.append(self.strG0ZclearanceHeight)
            cmds.append(Path.Command("G0", {"X": end.x, "Y": end.y}))
            if end.z < self.clearanceHeight and end.z < self.safeHeight:
                cmds.append(self.strG0ZsafeHeight)
            cmds.append(Path.Command("G1", {"Z": end.z, "F": vertFeed}))
        else:
            # moves without retract
            if horizFeed and Path.Geom.isRoughly(begin.z, end.z, 0.001):
                speed = horizFeed
            else:
                speed = vertFeed
            cmds.append(Path.Command("G1", {"X": end.x, "Y": end.y, "Z": end.z, "F": speed}))

        self.firstBoundary = False

        return cmds

    def execute(self):
        if (
            not self.baseOp
            or not self.baseOp.isDerivedFrom("Path::Feature")
            or not self.baseOp.Path
        ):
            return None

        path = self.baseOp.Path
        if len(path.Commands) == 0:
            Path.Log.warning("No Path Commands for %s" % self.baseOp.Label)
            return []

        tc = PathDressup.toolController(self.baseOp)

        self.safeHeight = float(PathUtil.opProperty(self.baseOp, "SafeHeight"))
        self.clearanceHeight = float(PathUtil.opProperty(self.baseOp, "ClearanceHeight"))
        self.strG0ZsafeHeight = Path.Command("G0", {"Z": self.safeHeight})
        op = PathDressup.baseOp(self.baseOp)
        self.linkingArgs = linking.get_linking_args(op, PathUtils.findParentJob(op))
        startDepth = getattr(op, "StartDepth", None)
        self.startDepth = startDepth.Value if startDepth is not None else self.safeHeight
        self.strG0ZclearanceHeight = Path.Command("G0", {"Z": self.clearanceHeight})

        b_bounds, is_aabox = _analyze_boundary_shape(self.boundary)
        straight_cmds = (
            set(Path.Geom.CmdMoveStraight)
            | set(Path.Geom.CmdMoveRapid)
            | set(Path.Geom.CmdMoveDrill)
        )
        drill_cmds = set(Path.Geom.CmdMoveDrill)
        move_all = set(Path.Geom.CmdMoveAll)
        tol_face = 1e-5
        tol_len = 1e-6

        cmd = path.Commands[0]
        pos = cmd.Placement.Base  # bogus m/c position to create first edge
        bogusX = True  # true for start moves, than position X not defined
        bogusY = True  # true for start moves, than position Y not defined
        commands = [cmd]
        lastExit = None
        for cmd in path.Commands[1:]:
            if cmd.Name not in move_all:
                Path.Log.track("no-move", cmd)
                commands.append(cmd)
                continue

            bogusX = True if bogusX and cmd.x is None else False
            bogusY = True if bogusY and cmd.y is None else False

            if cmd.z is not None and Path.Geom.isRoughly(cmd.z, self.clearanceHeight):
                # append move to clearance height
                commands.append(cmd)
                pos = Path.Geom.commandEndPoint(cmd, pos)
                lastExit = None
                continue

            # Fast analytic classification / clipping before invoking 3D OCCT booleans
            fast_state = None  # "in", "out", "clipped", or None (fallback to OCCT)
            inside = None
            outside = None

            if b_bounds is not None and cmd.Name in straight_cmds:
                end_pt = Path.Geom.commandEndPoint(cmd, pos)
                if Path.Geom.pointsCoincide(pos, end_pt):
                    # skip cmd with zero move
                    continue
                bxmin, bxmax, bymin, bymax, bzmin, bzmax = b_bounds
                x0, y0, z0 = pos.x, pos.y, pos.z
                x1, y1, z1 = end_pt.x, end_pt.y, end_pt.z
                dx = x1 - x0
                dy = y1 - y0
                dz = z1 - z0

                # 1) Strict AABB disjointness check (valid for any boundary shape)
                if (
                    (x0 < bxmin - tol_face and x1 < bxmin - tol_face)
                    or (x0 > bxmax + tol_face and x1 > bxmax + tol_face)
                    or (y0 < bymin - tol_face and y1 < bymin - tol_face)
                    or (y0 > bymax + tol_face and y1 > bymax + tol_face)
                    or (z0 < bzmin - tol_face and z1 < bzmin - tol_face)
                    or (z0 > bzmax + tol_face and z1 > bzmax + tol_face)
                ):
                    fast_state = "out"
                else:
                    hit_exp, _, _ = _liang_barsky_3d(
                        x0,
                        y0,
                        z0,
                        dx,
                        dy,
                        dz,
                        bxmin - tol_face,
                        bxmax + tol_face,
                        bymin - tol_face,
                        bymax + tol_face,
                        bzmin - tol_face,
                        bzmax + tol_face,
                    )
                    if not hit_exp:
                        fast_state = "out"
                    elif is_aabox:
                        # 2) Exact analytic box classification / Liang-Barsky clipping
                        if (
                            bxmin + tol_face <= x0 <= bxmax - tol_face
                            and bxmin + tol_face <= x1 <= bxmax - tol_face
                            and bymin + tol_face <= y0 <= bymax - tol_face
                            and bymin + tol_face <= y1 <= bymax - tol_face
                            and bzmin + tol_face <= z0 <= bzmax - tol_face
                            and bzmin + tol_face <= z1 <= bzmax - tol_face
                        ):
                            fast_state = "in"
                        else:
                            # Fall back to OCCT only for segments coplanar with a box face
                            coplanar = (
                                (abs(dx) <= tol_face and (abs(x0 - bxmin) <= tol_face or abs(x0 - bxmax) <= tol_face))
                                or (abs(dy) <= tol_face and (abs(y0 - bymin) <= tol_face or abs(y0 - bymax) <= tol_face))
                                or (abs(dz) <= tol_face and (abs(z0 - bzmin) <= tol_face or abs(z0 - bzmax) <= tol_face))
                            )
                            if not coplanar:
                                hit, t0, t1 = _liang_barsky_3d(
                                    x0, y0, z0, dx, dy, dz, bxmin, bxmax, bymin, bymax, bzmin, bzmax
                                )
                                seg_len = (dx * dx + dy * dy + dz * dz) ** 0.5
                                if not hit or (t1 - t0) * seg_len <= tol_len:
                                    # Avoid grazing-corner ambiguity within tol_face
                                    if not hit:
                                        fast_state = "out"
                                elif t0 * seg_len <= tol_len and (1.0 - t1) * seg_len <= tol_len:
                                    fast_state = "in"
                                else:
                                    p_enter = FreeCAD.Vector(x0 + t0 * dx, y0 + t0 * dy, z0 + t0 * dz)
                                    p_exit = FreeCAD.Vector(x0 + t1 * dx, y0 + t1 * dy, z0 + t1 * dz)
                                    inside = [Part.makeLine(p_enter, p_exit)]
                                    outside = []
                                    if t0 * seg_len > tol_len:
                                        outside.append(Part.makeLine(pos, p_enter))
                                    if (1.0 - t1) * seg_len > tol_len:
                                        outside.append(Part.makeLine(p_exit, end_pt))
                                    fast_state = "clipped"

            if fast_state is None:
                # convert cmd to edge
                edge = Path.Geom.edgeForCmd(cmd, pos)
                if not edge:
                    # skip cmd with zero move
                    continue

                if b_bounds is not None:
                    bxmin, bxmax, bymin, bymax, bzmin, bzmax = b_bounds
                    ebb = edge.BoundBox
                    if (
                        ebb.XMax < bxmin - tol_face
                        or ebb.XMin > bxmax + tol_face
                        or ebb.YMax < bymin - tol_face
                        or ebb.YMin > bymax + tol_face
                        or ebb.ZMax < bzmin - tol_face
                        or ebb.ZMin > bzmax + tol_face
                    ):
                        fast_state = "out"
                    elif (
                        is_aabox
                        and ebb.XMin >= bxmin + tol_face
                        and ebb.XMax <= bxmax - tol_face
                        and ebb.YMin >= bymin + tol_face
                        and ebb.YMax <= bymax - tol_face
                        and ebb.ZMin >= bzmin + tol_face
                        and ebb.ZMax <= bzmax - tol_face
                    ):
                        fast_state = "in"

                if fast_state is None:
                    inside = edge.common(self.boundary).Edges
                    if not inside:
                        outside = [edge]
                    else:
                        in_len = sum(e.Length for e in inside)
                        edge_len = edge.Length
                        if abs(in_len - edge_len) <= tol_len * max(1.0, edge_len):
                            outside = []
                        else:
                            outside = edge.cut(self.boundary).Edges

            if fast_state == "in":
                fully_included = self.inside
                fully_excluded = not self.inside
            elif fast_state == "out":
                fully_included = not self.inside
                fully_excluded = self.inside
            else:
                if not self.inside:
                    inside, outside = outside, inside
                fully_included = bool(inside) and not outside
                fully_excluded = (not inside) and bool(outside)

            if cmd.Name in drill_cmds:
                # process cmd G73, G81, G82, G83, G85
                if fully_included:
                    commands.append(cmd)
                continue

            if fully_included:
                # cmd fully included by boundary
                Path.Log.track(_vstr(pos), _vstr(lastExit), " + ", cmd)
                if lastExit:
                    if not bogusX and not bogusY:
                        # don't insert false paths based on bogus m/c position
                        commands.extend(self.boundaryCommands(lastExit, pos, tc.VertFeed.Value))
                    lastExit = None
                commands.append(cmd)
                pos = Path.Geom.commandEndPoint(cmd, pos)
                continue

            if fully_excluded:
                # cmd fully excluded by boundary
                Path.Log.track(_vstr(pos), _vstr(lastExit), " - ", cmd)
                if not lastExit:
                    lastExit = pos
                pos = Path.Geom.commandEndPoint(cmd, pos)
                continue

            # cmd pierces boundary
            Path.Log.track(_vstr(pos), _vstr(lastExit), len(inside), len(outside), cmd)
            while inside or outside:
                ie = [e for e in inside if Path.Geom.edgeConnectsTo(e, pos)]
                Path.Log.track(ie)
                if ie:
                    e = ie[0]
                    LastPt = e.valueAt(e.LastParameter)
                    flip = Path.Geom.pointsCoincide(pos, LastPt)
                    # inside edges are taken at this point (see swap of inside/outside
                    # above - so we can just connect the dots ...
                    if lastExit:
                        if not bogusX and not bogusY:
                            commands.extend(
                                self.boundaryCommands(
                                    begin=lastExit,
                                    end=pos,
                                    vertFeed=tc.VertFeed.Value,
                                    horizFeed=tc.HorizFeed.Value,
                                )
                            )
                        lastExit = None
                    Path.Log.track(e, flip)
                    if not bogusX and not bogusY:
                        # don't insert false paths based on bogus m/c position
                        edgeCommands = Path.Geom.cmdsForEdge(
                            e,
                            flip=flip,
                            hSpeed=tc.HorizFeed.Value,
                            vSpeed=tc.VertFeed.Value,
                        )
                        if cmd.Name in Path.Geom.CmdMoveRapid:  # restore G0 movement
                            edgeCommands[-1].Name = cmd.Name
                        if cmd.Annotations:
                            # keep linking moves recognizable for other dressups
                            for edgeCommand in edgeCommands:
                                edgeCommand.Annotations = cmd.Annotations
                        commands.extend(edgeCommands)
                    inside.remove(e)
                    newPos = e.valueAt(e.FirstParameter) if flip else LastPt
                    pos = newPos
                    lastExit = newPos
                else:
                    oe = [e for e in outside if Path.Geom.edgeConnectsTo(e, pos)]
                    Path.Log.track(oe)
                    if oe:
                        # define next point
                        e = oe[0]
                        ptL = e.valueAt(e.LastParameter)
                        flip = Path.Geom.pointsCoincide(pos, ptL)
                        pos = e.valueAt(e.FirstParameter) if flip else ptL
                        outside.remove(e)

        if lastExit:
            commands.append(self.strG0ZclearanceHeight)
            lastExit = None

        Path.Log.track(commands)
        return Path.Path(commands)


def Create(base, name="DressupPathBoundary"):
    """Create(base, name='DressupPathBoundary') ... creates a dressup limiting base's Path to a boundary."""

    if not base.isDerivedFrom("Path::Feature"):
        Path.Log.error(
            translate("CAM_DressupPathBoundary", "The selected object is not a path") + "\n"
        )
        return None

    obj = FreeCAD.ActiveDocument.addObject("Path::FeaturePython", name)
    job = PathUtils.findParentJob(base)
    obj.Proxy = DressupPathBoundary(obj, base, job)
    job.Proxy.addOperation(obj, base, True)
    return obj
