// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceLambdaMuSmooth <input> <lambda> <mu> <iterations> <output>`:
// OpenFOAM v1912's surfaceLambdaMuSmooth (Taubin lambda/mu smoothing of a
// MeshedSurface), matched black-box:
//  - the used points (first-use order) move; each iteration first sets
//    p = (1 - lambda)*p + lambda*avg, then (when mu != 0)
//    p = (1 + mu)*p - mu*avg, where avg sums the other end of every edge
//    of the point (edges ascending) and divides by their count;
//  - -featureFile <file.eMesh>: feature points matched to surface points
//    as OpenFOAM's matchPoints does (both sorted by squared distance from
//    the mean surface point, tolerance 0.1) stay fixed;
//  - unused points are written unchanged.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "meshed_surface_io.hpp"
#include "primitive_patch.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/utilities/surface_convert.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "surfaceLambdaMuSmooth";
using P3 = std::array<double, 3>;

std::string vecText(const P3& v) {
    std::ostringstream os;
    os.precision(6);
    os << '(' << v[0] << ' ' << v[1] << ' ' << v[2] << ')';
    return os.str();
}

// Points of an ASCII edgeMesh (.eMesh) file: the first list after the
// FoamFile header.
std::vector<P3> readEMeshPoints(const std::string& file) {
    if (!io::fileExists(file)) throw std::runtime_error("Cannot open file " + file);
    const std::string raw = io::readFileContents(file);
    const io::TokenList toks = io::tokenize(raw, file);
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isWord("FoamFile")) {
        int depth = 0;
        for (++i; i < toks.size(); ++i) {
            if (toks[i].isWord("binary")) io::refuse(kTool, file + ": binary edgeMesh files are not supported yet");
            if (toks[i].isPunct('{')) ++depth;
            if (toks[i].isPunct('}') && --depth == 0) {
                ++i;
                break;
            }
        }
    }
    std::vector<P3> pts;
    if (i < toks.size() && toks[i].isNumber()) ++i;
    if (i >= toks.size() || !toks[i].isPunct('(')) throw std::runtime_error("cannot read the points of " + file);
    for (++i; i < toks.size() && !toks[i].isPunct(')');) {
        if (!toks[i].isPunct('(') || i + 4 >= toks.size() || !toks[i + 4].isPunct(')'))
            throw std::runtime_error("cannot read the points of " + file);
        pts.push_back({toks[i + 1].number(), toks[i + 2].number(), toks[i + 3].number()});
        i += 5;
    }
    return pts;
}

// Foam::matchPoints (the variant without directions), origin = mean of pts1.
bool matchPoints(const std::vector<P3>& pts0, const std::vector<P3>& pts1, double matchDist,
                 std::vector<int>& from0To1) {
    from0To1.assign(pts0.size(), -1);
    P3 o{0, 0, 0};
    if (!pts1.empty()) {
        for (const P3& p : pts1)
            for (int k = 0; k < 3; ++k) o[k] += p[k];
        const double n = static_cast<double>(pts1.size());
        for (int k = 0; k < 3; ++k) o[k] /= n;
    }
    auto magSqr = [&](const P3& p) {
        const double x = p[0] - o[0], y = p[1] - o[1], z = p[2] - o[2];
        return x * x + y * y + z * z;
    };
    auto sorted = [&](const std::vector<P3>& pts, std::vector<double>& val, std::vector<std::size_t>& idx) {
        std::vector<double> m(pts.size());
        for (std::size_t i = 0; i < pts.size(); ++i) m[i] = magSqr(pts[i]);
        idx.resize(pts.size());
        std::iota(idx.begin(), idx.end(), std::size_t{0});
        std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return m[a] < m[b]; });
        val.resize(pts.size());
        for (std::size_t i = 0; i < idx.size(); ++i) val[i] = m[idx[i]];
    };
    std::vector<double> m0, m1;
    std::vector<std::size_t> i0, i1;
    sorted(pts0, m0, i0);
    sorted(pts1, m1, i1);
    bool full = true;
    for (std::size_t i = 0; i < m0.size(); ++i) {
        const double dist0 = m0[i];
        const std::size_t f0 = i0[i];
        // findLower: last index with value < target, else -1 -> 0.
        const double lowVal = 0.99999 * dist0 - 2 * matchDist;
        const auto it = std::lower_bound(m1.begin(), m1.end(), lowVal);
        std::size_t start = it == m1.begin() ? 0 : static_cast<std::size_t>(it - m1.begin()) - 1;
        double minD = 1e300;
        int minI = -1;
        for (std::size_t j = start; j < m1.size() && m1[j] < 1.00001 * dist0 + 2 * matchDist; ++j) {
            const P3& a = pts0[f0];
            const P3& b = pts1[i1[j]];
            const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
            const double d = x * x + y * y + z * z;
            if (d <= matchDist * matchDist && d < minD) {
                minD = d;
                minI = static_cast<int>(i1[j]);
            }
        }
        if (minI == -1) full = false;
        from0To1[f0] = minI;
    }
    return full;
}

double readNumber(const std::string& text, const char* what) {
    const io::TokenList t = io::tokenize(text, what);
    if (t.size() != 1 || !t[0].isNumber())
        throw std::runtime_error(std::string("cannot read ") + what + " '" + text + "'");
    return t[0].number();
}

}  // namespace

int runSurfaceLambdaMuSmooth(const std::vector<std::string>& argv) {
    try {
        std::vector<std::string> args;
        std::string featureFile;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceLambdaMuSmooth [-featureFile <file.eMesh>] <input> <lambda> <mu> "
                             "<iterations> <output>\n"
                             "Smooth a surface using lambda/mu smoothing, as OpenFOAM's surfaceLambdaMuSmooth does.\n"
                             "For laplacian smoothing, set lambda to the relaxation factor and mu to zero.\n";
                return 0;
            }
            if (a == "-featureFile" && i + 1 < argv.size()) {
                featureFile = argv[++i];
                continue;
            }
            // A negative number is an argument, not an option.
            if (a.size() > 1 && a[0] == '-' && !(std::isdigit(static_cast<unsigned char>(a[1])) || a[1] == '.'))
                io::refuse(kTool, a + " is not supported yet");
            args.push_back(a);
        }
        if (args.size() != 5)
            throw std::runtime_error(
                "expected <input> <lambda> <mu> <iterations> <output> (vela surfaceLambdaMuSmooth -help)");
        const std::string in = args[0], out = args[4];
        const double lambda = readNumber(args[1], "lambda");
        const double mu = readNumber(args[2], "mu");
        const io::TokenList itTok = io::tokenize(args[3], "iterations");
        if (itTok.size() != 1 || itTok[0].type != io::Token::Type::Label)
            throw std::runtime_error("cannot read iterations '" + args[3] + "'");
        const long iters = static_cast<long>(itTok[0].labelValue);
        if (lambda < 0 || lambda > 1 || mu < 0 || mu > 1) {
            std::ostringstream os;
            os.precision(6);
            os << (lambda < 0 || lambda > 1 ? lambda : mu)
               << "\n0: no change   1: move vertices to average of neighbours";
            throw std::runtime_error(os.str());
        }
        const std::string inExt = msurf::extOf(in), outExt = msurf::extOf(out);
        if (inExt != "obj" && inExt != "stl")
            io::refuse(kTool, "reading surface format ." + inExt + " is not supported yet");
        if ((outExt != "obj" && outExt != "stl") || (out.size() > 3 && out.compare(out.size() - 3, 3, ".gz") == 0))
            io::refuse(kTool, "writing surface format ." + outExt + " is not supported yet (only .obj and .stl)");
        std::cout.precision(6);
        std::cout << "lambda      : " << lambda << "\nmu          : " << mu << "\nIters       : " << iters
                  << "\nReading surface from \"" << in << "\" ...\n";
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        const std::string raw = io::readFileContents(in);
        msurf::MeshedSurface s =
            inExt == "obj" ? msurf::readMeshedObj(raw, in, kTool) : msurf::readMeshedStl(raw, in, kTool);

        std::vector<std::vector<label>> faces(s.faces.size());
        for (std::size_t f = 0; f < s.faces.size(); ++f) faces[f].assign(s.faces[f].begin(), s.faces[f].end());
        const PrimitivePatch pp(faces);
        const std::size_t nP = pp.nPoints();
        std::vector<P3> lp(nP);
        for (std::size_t i = 0; i < nP; ++i) lp[i] = s.points[static_cast<std::size_t>(pp.meshPoints[i])];

        P3 bbMin{1e150, 1e150, 1e150}, bbMax{-1e150, -1e150, -1e150};
        for (const P3& p : lp)
            for (int k = 0; k < 3; ++k) {
                bbMin[k] = std::min(bbMin[k], p[k]);
                bbMax[k] = std::max(bbMax[k], p[k]);
            }
        std::cout << "Faces       : " << s.faces.size() << "\nVertices    : " << nP
                  << "\nBounding Box: " << vecText(bbMin) << ' ' << vecText(bbMax) << "\n";

        std::vector<char> fixed(nP, 0);
        if (!featureFile.empty()) {
            std::cout << "Reading features from \"" << featureFile << "\" ...\n";
            if (msurf::extOf(featureFile) != "eMesh")
                io::refuse(kTool, "-featureFile: only .eMesh feature files are supported yet");
            const std::vector<P3> fpts = readEMeshPoints(featureFile);
            std::vector<int> from0To1;
            if (!matchPoints(fpts, lp, 0.1, from0To1))
                std::cout
                    << "--> FOAM Warning : \n    From function void getFixedPoints(const Foam::edgeMesh&, "
                       "const Foam::pointField&, Foam::bitSet&)\n    in file surfaceLambdaMuSmooth.C at line 118\n"
                       "    Did not match all feature points to points on the surface\n";
            for (int v : from0To1)
                if (v != -1) fixed[static_cast<std::size_t>(v)] = 1;
            std::cout << "Number of fixed points on surface = " << std::count(fixed.begin(), fixed.end(), 1) << "\n";
        }

        auto average = [&]() {
            std::vector<P3> avg(nP, P3{0, 0, 0});
            for (std::size_t v = 0; v < nP; ++v) {
                if (fixed[v]) {
                    avg[v] = lp[v];
                    continue;
                }
                const std::vector<label>& pe = pp.pointEdges[v];
                for (label e : pe) {
                    const auto& ed = pp.edges[static_cast<std::size_t>(e)];
                    const std::size_t o = static_cast<std::size_t>(ed[0] == static_cast<label>(v) ? ed[1] : ed[0]);
                    for (int k = 0; k < 3; ++k) avg[v][k] += lp[o][k];
                }
                const double n = static_cast<double>(pe.size());
                for (int k = 0; k < 3; ++k) avg[v][k] /= n;
            }
            return avg;
        };
        for (long it = 0; it < iters; ++it) {
            {
                const std::vector<P3> avg = average();
                for (std::size_t v = 0; v < nP; ++v)
                    for (int k = 0; k < 3; ++k) {
                        const double a = (1 - lambda) * lp[v][k];
                        const double b = lambda * avg[v][k];
                        lp[v][k] = a + b;
                    }
            }
            if (mu != 0) {
                const std::vector<P3> avg = average();
                for (std::size_t v = 0; v < nP; ++v)
                    for (int k = 0; k < 3; ++k) {
                        const double a = (1 + mu) * lp[v][k];
                        const double b = mu * avg[v][k];
                        lp[v][k] = a - b;
                    }
            }
        }
        for (std::size_t i = 0; i < nP; ++i) s.points[static_cast<std::size_t>(pp.meshPoints[i])] = lp[i];

        std::cout << "Writing surface to \"" << out << "\" ...\n";
        if (outExt == "obj")
            msurf::writeMeshedObj(out, s);
        else
            msurf::writeMeshedStlAscii(out, s);
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceLambdaMuSmooth):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
