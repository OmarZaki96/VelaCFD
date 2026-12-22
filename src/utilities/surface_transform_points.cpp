// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceTransformPoints`: OpenFOAM v1912's surfaceTransformPoints,
// matched black-box on its MeshedSurface (polygon) reading and OBJ writing:
//  - operations run in a fixed order: -translate, minus -origin, one
//    rotation (-rotate, else -rotate-angle, else -rollPitchYaw, else
//    -yawPitchRoll), -scale (1 or 3 values), plus -origin. The origin is
//    taken off and put back even when nothing rotates or scales;
//  - OBJ input: "v" read with strtod, "g" starts a zone (faces before any
//    group go to zone0), "f" keeps polygons of 3 or more vertices (the
//    index before '/', minus one), other records are skipped; zones that
//    reappear out of order are gathered by a stable sort; empty zones stay;
//  - STL input (also .gz): vertex occurrences merged, solids are zones
//    ("solid" when unnamed; binary files: one zone per facet attribute,
//    zone<i>), faces stably sorted by zone;
//  - OBJ output: a commented header (points, faces, zones), "v" lines at 6
//    significant digits, then per zone "g <name>" and its "f" lines.
#include "vela/utilities/surface_transform_points.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "meshed_surface_io.hpp"
#include "rotations.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "surfaceTransformPoints";

using rotations::T33;
using rotations::V3;
using namespace msurf;


std::vector<double> numbers(const std::string& opt, const std::string& text,
                            std::initializer_list<std::size_t> counts) {
    std::vector<double> v;
    for (const io::Token& t : io::tokenize(text, opt)) {
        if (t.isNumber())
            v.push_back(t.number());
        else if (!t.isPunct('(') && !t.isPunct(')'))
            throw std::runtime_error(opt + ": cannot read '" + text + "'");
    }
    for (std::size_t c : counts)
        if (v.size() == c) return v;
    throw std::runtime_error(opt + ": cannot read '" + text + "'");
}


std::string vec(const V3& v) {
    std::ostringstream os;
    os << std::setprecision(6) << '(' << v[0] << ' ' << v[1] << ' ' << v[2] << ')';
    return os.str();
}

std::string tensor(const T33& r) {
    std::ostringstream os;
    os << std::setprecision(6) << '(';
    for (int i = 0; i < 9; ++i) os << (i ? " " : "") << r[static_cast<std::size_t>(i)];
    os << ')';
    return os.str();
}

}  // namespace

int runSurfaceTransformPoints(const std::vector<std::string>& argv) {
    try {
        std::optional<std::string> translate, rotate, rotateAngle, rpy, ypr, scale, origin;
        std::vector<std::string> files;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceTransformPoints [-translate <vector>] [-origin <point>]\n"
                             "       [-rotate '((a)(b))'] [-rotate-angle '((axis) degrees)'] [-rollPitchYaw <vector>]\n"
                             "       [-yawPitchRoll <vector>] [-scale <scalar|vector>] <input> <output>\n"
                             "Translate, rotate and scale the points of a surface (OBJ or STL in, OBJ out), as\n"
                             "OpenFOAM's surfaceTransformPoints does.\n";
                return 0;
            } else if (s == "-translate" && more) {
                translate = argv[++i];
            } else if (s == "-origin" && more) {
                origin = argv[++i];
            } else if (s == "-rotate" && more) {
                rotate = argv[++i];
            } else if (s == "-rotate-angle" && more) {
                rotateAngle = argv[++i];
            } else if (s == "-rollPitchYaw" && more) {
                rpy = argv[++i];
            } else if (s == "-yawPitchRoll" && more) {
                ypr = argv[++i];
            } else if (s == "-scale" && more) {
                scale = argv[++i];
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                files.push_back(s);
            }
        }
        if (files.size() != 2)
            throw std::runtime_error("expected <input> <output> (vela surfaceTransformPoints -help)");
        if (!translate && !rotate && !rotateAngle && !rpy && !ypr && !scale)
            throw std::runtime_error(
                "No operation supplied, use at least one of the following:\n"
                "    -translate -rotate -rotate-angle -rollPitchYaw -yawPitchRoll -scale");
        const std::string in = files[0], outPath = files[1];
        const std::string inExt = extOf(in);
        if (inExt != "obj" && inExt != "stl")
            io::refuse(kTool, "reading surface format ." + inExt + " is not supported yet");
        if (fs::path(outPath).extension() != ".obj")
            io::refuse(kTool, "writing surface format " + fs::path(outPath).extension().string() +
                                  " is not supported yet (only .obj)");
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        std::cout << "Reading surf from \"" << in << "\" ...\nWriting surf to \"" << outPath << "\" ...\n";
        const std::string raw = io::readFileContents(in);
        MeshedSurface surf = inExt == "obj" ? readMeshedObj(raw, in, kTool) : readMeshedStl(raw, in, kTool);

        std::vector<V3>& pts = surf.points;
        if (translate) {
            const auto v = numbers("-translate", *translate, {3});
            const V3 t{v[0], v[1], v[2]};
            std::cout << "Translating points by " << vec(t) << "\n";
            for (V3& p : pts)
                for (int k = 0; k < 3; ++k) p[static_cast<std::size_t>(k)] += t[static_cast<std::size_t>(k)];
        }
        V3 org{};
        if (origin) {
            const auto v = numbers("-origin", *origin, {3});
            org = {v[0], v[1], v[2]};
            std::cout << "Set origin for rotations to " << vec(org) << "\n";
            for (V3& p : pts)
                for (int k = 0; k < 3; ++k) p[static_cast<std::size_t>(k)] -= org[static_cast<std::size_t>(k)];
        }
        std::optional<T33> rot;
        if (rotate) {
            const auto v = numbers("-rotate", *rotate, {6});
            rot = rotations::rotationTensor({v[0], v[1], v[2]}, {v[3], v[4], v[5]});
        } else if (rotateAngle) {
            const auto v = numbers("-rotate-angle", *rotateAngle, {4});
            std::cout << "Rotating points \n    about " << vec({v[0], v[1], v[2]}) << "\n    angle " << v[3] << "\n";
            const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
            if (std::abs(v[3]) < 1e-300 || m < 1e-15)
                rot = T33{1, 0, 0, 0, 1, 0, 0, 0, 1};
            else
                rot = rotations::axisAngle({v[0], v[1], v[2]}, v[3]);
        } else if (rpy) {
            const auto v = numbers("-rollPitchYaw", *rpy, {3});
            rot = rotations::mul(rotations::mul(rotations::rotX(v[0]), rotations::rotY(v[1])), rotations::rotZ(v[2]));
        } else if (ypr) {
            const auto v = numbers("-yawPitchRoll", *ypr, {3});
            rot = rotations::mul(rotations::mul(rotations::rotZ(v[0]), rotations::rotY(v[1])), rotations::rotX(v[2]));
        }
        if (rot) {
            std::cout << "Rotating points by " << tensor(*rot) << "\n";
            for (V3& p : pts) p = rotations::apply(*rot, p);
        }
        if (scale) {
            const auto v = numbers("-scale", *scale, {1, 3});
            const V3 sc = v.size() == 1 ? V3{v[0], v[0], v[0]} : V3{v[0], v[1], v[2]};
            std::cout << "Scaling points by " << vec(sc) << "\n";
            for (V3& p : pts)
                for (int k = 0; k < 3; ++k) p[static_cast<std::size_t>(k)] *= sc[static_cast<std::size_t>(k)];
        }
        if (origin) {
            std::cout << "Unset origin for rotations from " << vec(org) << "\n";
            for (V3& p : pts)
                for (int k = 0; k < 3; ++k) p[static_cast<std::size_t>(k)] += org[static_cast<std::size_t>(k)];
        }
        writeMeshedObj(outPath, surf);
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceTransformPoints):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
