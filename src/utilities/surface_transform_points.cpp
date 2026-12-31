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
#include <set>
#include <sstream>
#include <stdexcept>

#include "meshed_surface_io.hpp"
#include "rotations.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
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

// OpenFOAM v2412's surfaceTransformPoints: -read-scale, -recentre,
// -translate, then about -centre / -auto-centre one rotation, then
// -write-scale (-scale), then -cylToCart.
int runSurfaceTransformPoints2412(const std::vector<std::string>& argv) {
    std::map<std::string, std::string> opt;
    std::set<std::string> flags;
    std::vector<std::string> files;
    const std::set<std::string> valued{"translate",    "centre",       "origin",      "rotate",
                                       "rotate-angle", "rotate-x",     "rotate-y",    "rotate-z",
                                       "rollPitchYaw", "yawPitchRoll", "read-scale",  "write-scale",
                                       "scale",        "cylToCart",    "read-format", "write-format"};
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        const bool more = i + 1 < argv.size();
        const std::string name = s.size() > 1 && s[0] == '-' ? s.substr(1) : std::string();
        if (s == "-help" || s == "-h" || s == "--help") {
            std::cout << "Usage: vela surfaceTransformPoints [-read-scale <s>] [-recentre] [-translate <vector>]\n"
                         "       [-centre <point> | -auto-centre] [-rotate '((a)(b))' | -rotate-angle '((axis) deg)'\n"
                         "        | -rotate-x|y|z <deg> | -rollPitchYaw <vector> | -yawPitchRoll <vector>]\n"
                         "       [-write-scale <scalar|vector>] [-cylToCart '((o) (axis) (dir))'] <input> <output>\n"
                         "Transform the points of a surface as OpenFOAM v2412's surfaceTransformPoints does.\n";
            return 0;
        } else if (valued.count(name) && more) {
            const std::string key = name == "origin" ? "centre" : name == "scale" ? "write-scale" : name;
            opt[key] = argv[++i];
        } else if (name == "recentre" || name == "auto-centre" || name == "auto-origin") {
            flags.insert(name == "auto-origin" ? "auto-centre" : name);
        } else if (!name.empty()) {
            io::refuse(kTool, s + " is not supported yet (OpenFOAM v2412 dialect)");
        } else {
            files.push_back(s);
        }
    }
    if (!flags.count("recentre") &&
        opt.size() == opt.count("centre") + opt.count("read-format") + opt.count("write-format"))
        throw std::runtime_error(
            "No operation supplied, use at least one of the following:\n"
            "    -recentre -translate -rotate -rotate-angle -rotate-x -rotate-y -rotate-z -rollPitchYaw "
            "-yawPitchRoll -read-scale -write-scale -cylToCart");
    if (files.size() != 2) throw std::runtime_error("expected <input> <output> (vela surfaceTransformPoints -help)");
    const std::string in = files[0], outPath = files[1];
    const std::string inExt = opt.count("read-format") ? opt["read-format"] : extOf(in);
    const std::string outExt =
        opt.count("write-format") ? opt["write-format"] : fs::path(outPath).extension().string().substr(1);
    if (inExt != "obj" && inExt != "stl")
        io::refuse(kTool, "reading surface format ." + inExt + " is not supported yet");
    if (outExt != "obj") io::refuse(kTool, "writing surface format ." + outExt + " is not supported yet (only .obj)");

    auto vec3 = [&](const char* o) {
        const auto v = numbers(std::string("-") + o, opt.at(o), {3});
        return V3{v[0], v[1], v[2]};
    };
    // getScalingOpt: 1 or 3 values; 3 equal ones count as one; 1 alone is none.
    auto scaling = [&](const char* o) {
        std::vector<double> v;
        if (!opt.count(o)) return v;
        v = numbers(std::string("-") + o, opt.at(o), {1, 3});
        if (v.size() == 3 && v[0] == v[1] && v[0] == v[2]) v.resize(1);
        if (v.size() == 1 && v[0] == 1) v.clear();
        return v;
    };
    const std::vector<double> readScale = scaling("read-scale"), writeScale = scaling("write-scale");
    std::optional<rotations::CylToCart2412> cyl;
    if (opt.count("cylToCart")) {
        const auto v = numbers("-cylToCart", opt["cylToCart"], {9});
        std::array<double, 9> a{};
        std::copy(v.begin(), v.end(), a.begin());
        cyl.emplace(a);
    }
    if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
    std::cout << "Reading surf from \"" << in << "\" ...\nWriting surf to \"" << outPath << "\" ...\n";
    const std::string raw = io::readFileContents(in);
    MeshedSurface surf = inExt == "obj" ? readMeshedObj(raw, in, kTool) : readMeshedStl(raw, in, kTool);
    std::vector<V3>& pts = surf.points;
    auto g = [](double x) {
        std::ostringstream os;
        os << std::setprecision(6) << x;
        return os.str();
    };
    auto applyScaling = [&](const std::vector<double>& s) {
        if (s.size() == 1) {
            std::cout << "Scaling points uniformly by " << g(s[0]) << "\n";
            for (V3& p : pts)
                for (double& c : p) c *= s[0];
        } else if (s.size() == 3) {
            std::cout << "Scaling points by " << vec({s[0], s[1], s[2]}) << "\n";
            for (V3& p : pts)
                for (std::size_t k = 0; k < 3; ++k) p[k] *= s[k];
        }
    };
    auto bbCentre = [&]() {
        V3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (const V3& p : pts)
            for (std::size_t k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        return V3{0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])};
    };
    auto shift = [&](const V3& d, double sign) {
        for (V3& p : pts)
            for (std::size_t k = 0; k < 3; ++k) p[k] += sign * d[k];
    };
    applyScaling(readScale);
    if (flags.count("recentre")) {
        const V3 c = bbCentre();
        std::cout << "Adjust centre " << vec(c) << " -> (0 0 0)\n";
        for (V3& p : pts)
            for (std::size_t k = 0; k < 3; ++k) p[k] -= c[k];
    }
    if (opt.count("translate")) {
        const V3 tr = vec3("translate");
        std::cout << "Translating points by " << vec(tr) << "\n";
        for (V3& p : pts)
            for (std::size_t k = 0; k < 3; ++k) p[k] += tr[k];
    }
    std::optional<V3> centre;
    if (opt.count("centre"))
        centre = vec3("centre");
    else if (flags.count("auto-centre"))
        centre = bbCentre();
    if (centre) {
        std::cout << "Set centre of rotation to " << vec(*centre) << "\n";
        for (V3& p : pts)
            for (std::size_t k = 0; k < 3; ++k) p[k] -= (*centre)[k];
    }
    std::optional<T33> rot;
    if (opt.count("rotate")) {
        const auto v = numbers("-rotate", opt["rotate"], {6});
        rot = rotations::rotationTensor({v[0], v[1], v[2]}, {v[3], v[4], v[5]});
    } else if (opt.count("rotate-angle")) {
        const auto v = numbers("-rotate-angle", opt["rotate-angle"], {4});
        std::cout << "Rotating points \n    about " << vec({v[0], v[1], v[2]}) << "\n    angle " << g(v[3]) << "\n";
        rot = rotations::axisAngle2412({v[0], v[1], v[2]}, v[3]);
    } else {
        for (const char* ax : {"rotate-x", "rotate-y", "rotate-z"})
            if (!rot && opt.count(ax)) {
                const double a = numbers(std::string("-") + ax, opt[ax], {1})[0];
                V3 axis{0, 0, 0};
                axis[static_cast<std::size_t>(ax[7] - 'x')] = 1;
                std::cout << "Rotating points about " << ax[7] << "-axis: " << g(a) << "\n";
                rot = rotations::axisAngle2412(axis, a);
            }
        if (!rot && opt.count("rollPitchYaw")) {
            const V3 v = vec3("rollPitchYaw");
            std::cout << "Rotating points by\n    roll  " << g(v[0]) << "\n    pitch " << g(v[1]) << "\n    yaw   "
                      << g(v[2]) << "\n";
            rot = rotations::euler2412(v, true);
        } else if (!rot && opt.count("yawPitchRoll")) {
            const V3 v = vec3("yawPitchRoll");
            std::cout << "Rotating points by\n    yaw   " << g(v[0]) << "\n    pitch " << g(v[1]) << "\n    roll  "
                      << g(v[2]) << "\n";
            rot = rotations::euler2412(v, false);
        }
    }
    if (rot) {
        std::cout << "Rotating points by " << tensor(*rot) << "\n";
        for (V3& p : pts) p = rotations::apply(*rot, p);
    }
    if (centre) {
        std::cout << "Unset centre of rotation from " << vec(*centre) << "\n";
        shift(*centre, 1);
    }
    applyScaling(writeScale);
    if (cyl)
        for (V3& p : pts) p = (*cyl)(p);
    writeMeshedObj(outPath, surf);
    std::cout << "End\n\n";
    return 0;
}

}  // namespace

void foundationTransformer(const std::string& spec, const char* tool, std::array<double, 9>& T,
                           std::array<double, 3>& t, bool& transforms, bool& translates);

int runSurfaceTransformPoints(const std::vector<std::string>& argv) {
    try {
        if (!io::foundationDialect() && io::esiVersion() >= 2412) return runSurfaceTransformPoints2412(argv);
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
        if (files.size() == 3 && !translate && !rotate && !rotateAngle && !rpy && !ypr && !scale && !origin) {
            // OpenFOAM 13: surfaceTransformPoints "<transformations>" <input> <output>.
            std::array<double, 9> T{};
            std::array<double, 3> t{};
            bool transforms = false, translates = false;
            foundationTransformer(files[0], kTool, T, t, transforms, translates);
            const std::string in = files[1], outPath = files[2];
            const std::string inExt = extOf(in), outExt = fs::path(outPath).extension().string();
            if (inExt != "obj" && inExt != "stl")
                io::refuse(kTool, "reading surface format ." + inExt + " is not supported yet");
            if (outExt != ".obj" && outExt != ".stl")
                io::refuse(kTool, "writing surface format " + outExt + " is not supported yet (.obj, .stl)");
            if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
            std::cout << "Reading surf from \"" << in << "\" ...\nWriting surf to \"" << outPath << "\" ...\n";
            const std::string raw = io::readFileContents(in);
            MeshedSurface surf = inExt == "obj" ? readMeshedObj(raw, in, kTool) : readMeshedStl(raw, in, kTool);
            for (V3& p : surf.points) {
                V3 q = p;
                if (transforms)
                    for (int i = 0; i < 3; ++i)
                        q[static_cast<std::size_t>(i)] = T[3 * i] * p[0] + T[3 * i + 1] * p[1] + T[3 * i + 2] * p[2];
                if (translates)
                    for (int i = 0; i < 3; ++i) q[static_cast<std::size_t>(i)] += t[static_cast<std::size_t>(i)];
                p = q;
            }
            if (outExt == ".stl")
                msurf::writeMeshedStlAscii(outPath, surf);
            else
                writeMeshedObj(outPath, surf);
            std::cout << "End\n\n";
            return 0;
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
