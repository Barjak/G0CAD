// SPDX-License-Identifier: LGPL-2.1-or-later
// SPDX-FileCopyrightText: 2021 Abdullah Tahiri
// SPDX-FileNotice: Part of the FreeCAD project.

/******************************************************************************
 *                                                                            *
 *   FreeCAD is free software: you can redistribute it and/or modify          *
 *   it under the terms of the GNU Lesser General Public License as           *
 *   published by the Free Software Foundation, either version 2.1            *
 *   of the License, or (at your option) any later version.                   *
 *                                                                            *
 *   FreeCAD is distributed in the hope that it will be useful,               *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty              *
 *   of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.                  *
 *   See the GNU Lesser General Public License for more details.              *
 *                                                                            *
 *   You should have received a copy of the GNU Lesser General Public         *
 *   License along with FreeCAD. If not, see https://www.gnu.org/licenses     *
 *                                                                            *
 ******************************************************************************/

#include <FCConfig.h>

#include <algorithm>
#include <cmath>

#include "Mod/Sketcher/App/ExternalGeometryFacade.h"

#include <App/Application.h>
#include <Base/Color.h>
#include <Base/Parameter.h>
#include <Gui/ViewParams.h>
#include <memory>

#include "EditModeCoinManagerParameters.h"


using namespace SketcherGui;

int GeometryLayerParameters::getSubLayerIndex(const int geoId, const Sketcher::GeometryFacade* geom) const
{
    bool isConstruction = geom->getConstruction();
    bool isInternal = geom->isInternalAligned();
    bool isExternal = geoId <= Sketcher::GeoEnum::RefExt;
    if (isExternal) {
        // The ExternalGeometryFacade is not the owner of the geometry
        std::unique_ptr<Part::Geometry> geomCopy(geom->clone());
        auto egf = Sketcher::ExternalGeometryFacade::getFacade(geomCopy.get());
        if (egf->testFlag(Sketcher::ExternalGeometryExtension::Defining)) {
            return static_cast<int>(SubLayer::ExternalDefining);
        }
    }

    return static_cast<int>(
        isExternal           ? SubLayer::External
            : isInternal     ? SubLayer::Internal
            : isConstruction ? SubLayer::Construction
                             : SubLayer::Normal
    );
}

SbColor DrawingParameters::InformationColor(0.0f, 1.0f, 0.0f);  // #00FF00 -> (  0,255,  0)
SbColor DrawingParameters::GridLineColor(0.7f, 0.7f, 0.7f);

namespace
{  // Anonymous namespace to avoid making those variables global
unsigned long HColorLong = Gui::ViewParams::instance()->getAxisXColor();
Base::Color Hcolor = Base::Color(static_cast<uint32_t>(HColorLong));

unsigned long VColorLong = Gui::ViewParams::instance()->getAxisYColor();
Base::Color Vcolor = Base::Color(static_cast<uint32_t>(VColorLong));
}  // namespace
SbColor DrawingParameters::CrossColorH(Hcolor.r, Hcolor.g, Hcolor.b);
SbColor DrawingParameters::CrossColorV(Vcolor.r, Vcolor.g, Vcolor.b);

// clang-format off
SbColor DrawingParameters::InvalidSketchColor(1.0f, 0.42f, 0.0f);                           // #FF6D00 -> (255,109,  0)
SbColor DrawingParameters::FullyConstrainedColor(0.0f, 1.0f, 0.0f);                         // #00FF00 -> (  0,255,  0)
SbColor DrawingParameters::FullyConstraintInternalAlignmentColor(0.87f, 0.87f, 0.78f);      // #DEDEC8 -> (222,222,200)
SbColor DrawingParameters::InternalAlignedGeoColor(0.7f, 0.7f, 0.5f);                       // #B2B27F -> (178,178,127)
SbColor DrawingParameters::FullyConstraintElementColor(0.50f, 0.81f, 0.62f);                // #80D0A0 -> (128,208,160)
SbColor DrawingParameters::CurveColor(1.0f, 1.0f, 1.0f);                                    // #FFFFFF -> (255,255,255)
SbColor DrawingParameters::PreselectColor(10.0f / 255.0f, 200.0f / 255.0f, 1.0f);           // #0AC8FF -> ( 10,200,255)
SbColor DrawingParameters::SelectColor(0.0f, 171.0f / 255.0f, 1.0f);                        // #00ABFF -> (  0,171,255)
SbColor DrawingParameters::PreselectSelectedColor(5.0f / 255.0f, 186.0f / 255.0f, 1.0f);    // #05BAFF -> (  5,186,255)
SbColor DrawingParameters::CurveExternalColor(0.8f, 0.2f, 0.6f);                            // #CC3399 -> (204, 51,153)
SbColor DrawingParameters::CurveExternalDefiningColor(0.8f, 0.2f, 0.6f);                    // #CC3399 -> (204, 51,153)
SbColor DrawingParameters::CurveDraftColor(0.0f, 0.0f, 0.86f);                              // #0000DC -> (  0,  0,220)
SbColor DrawingParameters::FullyConstraintConstructionElementColor(0.56f, 0.66f, 0.99f);    // #8FA9FD -> (143,169,253)
// clang-format on

SbColor DrawingParameters::ConstrDimColor(1.0f, 0.149f, 0.0f);  // #FF2600 -> (255, 38,  0)
SbColor DrawingParameters::ConstrIcoColor(1.0f, 0.149f, 0.0f);  // #FF2600 -> (255, 38,  0)
SbColor DrawingParameters::NonDrivingConstrDimColor(0.0f, 0.149f, 1.0f);  // #0026FF -> (  0, 38,255)
SbColor DrawingParameters::ExprBasedConstrDimColor(1.0f, 0.5f, 0.149f);  // #FF7F26 -> (255, 127,38)
SbColor DrawingParameters::DeactivatedConstrDimColor(0.5f, 0.5f, 0.5f);  // ##7f7f7f -> (127,127,127)
SbColor DrawingParameters::CursorTextColor(0.0f, 0.0f, 1.0f);            // #0000FF -> (0,0,255)

QString DrawingParameters::labelFontName(QString::fromUtf8(""));  // Empty string by default

const MultiFieldId MultiFieldId::Invalid = MultiFieldId();

namespace
{

void rgbToHsv(const SbColor& c, float& h, float& s, float& v)
{
    const float r = c[0], g = c[1], b = c[2];
    const float maxC = std::max({r, g, b});
    const float minC = std::min({r, g, b});
    const float delta = maxC - minC;
    v = maxC;
    s = (maxC > 0.0f) ? delta / maxC : 0.0f;
    if (delta < 1e-6f) {
        h = 0.0f;  // hue undefined for grayscale; caller checks s
        return;
    }
    if (maxC == r) {
        h = 60.0f * std::fmod(((g - b) / delta) + 6.0f, 6.0f);
    }
    else if (maxC == g) {
        h = 60.0f * (((b - r) / delta) + 2.0f);
    }
    else {
        h = 60.0f * (((r - g) / delta) + 4.0f);
    }
}

SbColor hsvToRgb(float h, float s, float v)
{
    h = std::fmod(std::fmod(h, 360.0f) + 360.0f, 360.0f);
    const float c = v * s;
    const float x = c * (1.0f - std::fabs(std::fmod(h / 60.0f, 2.0f) - 1.0f));
    const float m = v - c;
    float r = 0, g = 0, b = 0;
    if (h < 60.0f)       { r = c; g = x; b = 0; }
    else if (h < 120.0f) { r = x; g = c; b = 0; }
    else if (h < 180.0f) { r = 0; g = c; b = x; }
    else if (h < 240.0f) { r = 0; g = x; b = c; }
    else if (h < 300.0f) { r = x; g = 0; b = c; }
    else                 { r = c; g = 0; b = x; }
    return SbColor(r + m, g + m, b + m);
}

SbColor unpackPrefColor(unsigned long packed)
{
    const float r = ((packed >> 24) & 0xff) / 255.0f;
    const float g = ((packed >> 16) & 0xff) / 255.0f;
    const float b = ((packed >> 8) & 0xff) / 255.0f;
    return SbColor(r, g, b);
}

}  // namespace

SbColor DrawingParameters::sketchBackgroundColor()
{
    auto hGrp = App::GetApplication().GetParameterGroupByPath(
        "User parameter:BaseApp/Preferences/View"
    );
    // Defaults match the View3DSettings gradient defaults so this stays
    // sensible even when the user has never opened the Display preferences.
    const unsigned long c1 = hGrp->GetUnsigned("BackgroundColor", 3940932863UL);
    const unsigned long c2 = hGrp->GetUnsigned("BackgroundColor2", 859006463UL);
    const unsigned long c3 = hGrp->GetUnsigned("BackgroundColor3", 2880160255UL);
    const unsigned long c4 = hGrp->GetUnsigned("BackgroundColor4", 1869583359UL);
    const SbColor a = unpackPrefColor(c1);
    const SbColor b = unpackPrefColor(c2);
    const SbColor c = unpackPrefColor(c3);
    const SbColor d = unpackPrefColor(c4);
    return SbColor(
        (a[0] + b[0] + c[0] + d[0]) * 0.25f,
        (a[1] + b[1] + c[1] + d[1]) * 0.25f,
        (a[2] + b[2] + c[2] + d[2]) * 0.25f
    );
}

SbColor DrawingParameters::contrastiveColor(const SbColor& base, const SbColor& bg)
{
    float hBase = 0, sBase = 0, vBase = 0;
    float hBg = 0, sBg = 0, vBg = 0;
    rgbToHsv(base, hBase, sBase, vBase);
    rgbToHsv(bg, hBg, sBg, vBg);

    constexpr float kGrayCutoff = 0.1f;
    float hue = 0;
    if (sBase > kGrayCutoff) {
        hue = std::fmod(hBase + 180.0f, 360.0f);
    }
    else if (sBg > kGrayCutoff) {
        hue = std::fmod(hBg + 180.0f, 360.0f);
    }
    else {
        hue = 300.0f;  // magenta fallback when both reference colors are grayscale
    }

    // Value: midpoint of base and bg keeps the highlight equidistant from
    // both in luma. Clamped into a chromatic mid-range because v=0 / v=1
    // collapse the color to black/white regardless of hue, which would
    // negate the 180-degree hue contrast we just computed and (worse)
    // vanish into a dark canvas. The clamp lets hue/saturation carry the
    // visible-against-everything burden.
    constexpr float kValueLow = 0.35f;
    constexpr float kValueHigh = 0.85f;
    const float v = std::clamp((vBase + vBg) * 0.5f, kValueLow, kValueHigh);

    return hsvToRgb(hue, 1.0f, v);
}
