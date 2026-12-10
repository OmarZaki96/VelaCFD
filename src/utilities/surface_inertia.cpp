// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// surfaceInertia as OpenFOAM v1912 computes it: the solid integrals of
// Eberly's polyhedral mass properties (or the shell sum of triangle
// inertias), the tensor's eigen decomposition (closed-form cubic), and the
// re-ordering of the principal axes towards the Cartesian ones. Every
// operation keeps OpenFOAM's evaluation order, so the printed digits agree.

#include "vela/utilities/surface_inertia.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "tri_surface_io.hpp"
#include "vela/core/foam_eigen.hpp"
#include "vela/io/notices.hpp"
#include "vela/lagrangian/random.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "vela surfaceInertia";
constexpr double kSmall = 1e-15, kVSmall = 1e-300, kGreat = 1e15;

using V = std::array<double, 3>;
using T = std::array<std::array<double, 3>, 3>;

V operator+(const V& a, const V& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
V operator-(const V& a, const V& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
V operator*(double s, const V& a) { return {s * a[0], s * a[1], s * a[2]}; }
V operator*(const V& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
double dot(const V& a, const V& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V cross(const V& a, const V& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag(const V& a) { return std::sqrt(dot(a, a)); }
double sign(double s) { return s >= 0 ? 1.0 : -1.0; }

T identity() { return {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}; }
T outer(const V& a, const V& b) {
    T t;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) t[i][j] = a[i] * b[j];
    return t;
}
T operator*(double s, const T& a) {
    T t;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) t[i][j] = s * a[i][j];
    return t;
}
T operator*(const T& a, double s) {
    T t;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) t[i][j] = a[i][j] * s;
    return t;
}
T operator/(const T& a, double s) {
    T t;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) t[i][j] = a[i][j] / s;
    return t;
}
T operator+(const T& a, const T& b) {
    T t;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) t[i][j] = a[i][j] + b[i][j];
    return t;
}
T operator-(const T& a, const T& b) {
    T t;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) t[i][j] = a[i][j] - b[i][j];
    return t;
}
T inner(const T& a, const T& b) {
    T t;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) t[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
    return t;
}
T transpose(const T& a) {
    T t;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) t[i][j] = a[j][i];
    return t;
}

std::string num(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*g", precision, v);
    return buf;
}
std::string vec(const V& v, int p) { return "(" + num(v[0], p) + " " + num(v[1], p) + " " + num(v[2], p) + ")"; }
std::string ten(const T& t, int p) {
    std::string s = "(";
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) s += (i || j ? " " : "") + num(t[i][j], p);
    return s + ")";
}

void warning(int line, const std::string& msg) {
    std::cout << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file surfaceInertia.C at line "
              << line << "\n    " << msg << "\n";
}

struct Props {
    double mass = 0;
    V cM{0, 0, 0};
    T J{};
};

// momentOfInertia::massPropertiesSolid.
Props solid(const TriSurfaceData& s, double density) {
    const double r6 = 1.0 / 6.0, r24 = 1.0 / 24.0, r60 = 1.0 / 60.0, r120 = 1.0 / 120.0;
    double in[10] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    for (const auto& f : s.faces) {
        const V& v0 = s.points[f[0]];
        const V& v1 = s.points[f[1]];
        const V& v2 = s.points[f[2]];
        const V n = cross(v1 - v0, v2 - v0);
        double f1[3], f2[3], f3[3], g0[3], g1[3], g2[3];
        for (int k = 0; k < 3; ++k) {
            const double tmp0 = v0[k] + v1[k];
            f1[k] = tmp0 + v2[k];
            const double tmp1 = v0[k] * v0[k];
            const double tmp2 = tmp1 + v1[k] * tmp0;
            f2[k] = tmp2 + v2[k] * f1[k];
            f3[k] = v0[k] * tmp1 + v1[k] * tmp2 + v2[k] * f2[k];
            g0[k] = f2[k] + v0[k] * (f1[k] + v0[k]);
            g1[k] = f2[k] + v1[k] * (f1[k] + v1[k]);
            g2[k] = f2[k] + v2[k] * (f1[k] + v2[k]);
        }
        in[0] += n[0] * f1[0];
        in[1] += n[0] * f2[0];
        in[2] += n[1] * f2[1];
        in[3] += n[2] * f2[2];
        in[4] += n[0] * f3[0];
        in[5] += n[1] * f3[1];
        in[6] += n[2] * f3[2];
        in[7] += n[0] * (v0[1] * g0[0] + v1[1] * g1[0] + v2[1] * g2[0]);
        in[8] += n[1] * (v0[2] * g0[1] + v1[2] * g1[1] + v2[2] * g2[1]);
        in[9] += n[2] * (v0[0] * g0[2] + v1[0] * g1[2] + v2[0] * g2[2]);
    }
    in[0] *= r6;
    for (int k = 1; k <= 3; ++k) in[k] *= r24;
    for (int k = 4; k <= 6; ++k) in[k] *= r60;
    for (int k = 7; k <= 9; ++k) in[k] *= r120;
    Props p;
    p.mass = in[0];
    p.cM = {in[1] / p.mass, in[2] / p.mass, in[3] / p.mass};
    T& J = p.J;
    J[0][0] = in[5] + in[6];
    J[0][1] = -in[7];
    J[0][2] = -in[9];
    J[1][0] = J[0][1];
    J[1][1] = in[4] + in[6];
    J[1][2] = -in[8];
    J[2][0] = J[0][2];
    J[2][1] = J[1][2];
    J[2][2] = in[4] + in[5];
    J = J - p.mass * (dot(p.cM, p.cM) * identity() - outer(p.cM, p.cM));
    p.mass *= density;
    J = J * density;
    return p;
}

double triMag(const V& a, const V& b, const V& c) { return mag(0.5 * cross(b - a, c - a)); }

// momentOfInertia::massPropertiesShell (triangle::inertia per face).
Props shell(const TriSurfaceData& s, double density) {
    Props p;
    for (const auto& f : s.faces) {
        const V& a = s.points[f[0]];
        const V& b = s.points[f[1]];
        const V& c = s.points[f[2]];
        const double m = triMag(a, b, c);
        p.cM = p.cM + m * ((1.0 / 3.0) * ((a + b) + c));
        p.mass += m;
    }
    p.cM = {p.cM[0] / p.mass, p.cM[1] / p.mass, p.cM[2] / p.mass};
    p.mass *= density;
    T S;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) S[i][j] = 1 / 24.0 * (1.0 + (i == j ? 1.0 : 0.0));
    for (const auto& f : s.faces) {
        const V aRel = s.points[f[0]] - p.cM, bRel = s.points[f[1]] - p.cM, cRel = s.points[f[2]] - p.cM;
        const T Vt{{aRel, bRel, cRel}};
        const double a = mag(cross(s.points[f[1]] - s.points[f[0]], s.points[f[2]] - s.points[f[0]]));
        const V sum = (aRel + bRel) + cRel;
        const double q = dot(aRel, aRel) + dot(bRel, bRel) + dot(cRel, cRel) + dot(sum, sum);
        const T inertia = ((a * identity()) / 24.0 * q - a * inner(inner(transpose(Vt), S), Vt)) * density;
        p.J = p.J + inertia;
    }
    return p;
}

V readVector(const std::string& s) {
    std::string t = s;
    for (char& c : t)
        if (c == '(' || c == ')') c = ' ';
    std::istringstream in(t);
    V v;
    if (!(in >> v[0] >> v[1] >> v[2])) throw std::runtime_error("cannot read vector '" + s + "'");
    std::string rest;
    if (in >> rest) throw std::runtime_error("cannot read vector '" + s + "'");
    return v;
}

double readScalar(const std::string& s) {
    std::size_t used = 0;
    double v = 0;
    try {
        v = std::stod(s, &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (used == 0 || s.find_first_not_of(" \t", used) != std::string::npos)
        throw std::runtime_error("cannot read scalar '" + s + "'");
    return v;
}

}  // namespace

int runSurfaceInertia(const std::vector<std::string>& argv) {
    try {
        std::string input;
        bool shellProps = false, haveRef = false;
        double density = 1;
        V refPt{0, 0, 0};
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> const std::string& {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-shellProperties") {
                shellProps = true;
            } else if (s == "-density") {
                density = readScalar(value());
            } else if (s == "-referencePoint") {
                refPt = readVector(value());
                haveRef = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceInertia [-shellProperties] [-density <scalar>]\n"
                             "                           [-referencePoint <vector>] <surface>\n"
                             "Mass, centre of mass, inertia tensor and principal axes of a surface (a\n"
                             "solid body, or a thin shell with -shellProperties), as OpenFOAM's\n"
                             "surfaceInertia computes them; writes axes.obj.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else if (input.empty()) {
                input = s;
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        if (input.empty()) throw std::runtime_error("expected the input surface file");
        const TriSurfaceData surf = readTriSurface(input, kTool);
        if (surf.points.empty()) throw std::runtime_error("the surface " + input + " has no points");

        Props p = shellProps ? shell(surf, density) : solid(surf, density);
        const double m = p.mass;
        const V cM = p.cM;
        T J = p.J;
        if (m < 0) warning(114, "Negative mass detected, the surface may be inside-out.");

        auto eigen = [&](V& eVal, T& eVec) {
            double t[3][3], l[3], e[3][3];
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) t[i][j] = J[i][j];
            if (foamEigen::eigenValues(t, l) != 0)
                io::refuse(kTool, "complex eigenvalues of the inertia tensor (OpenFOAM warns and uses 0)");
            foamEigen::eigenVectors(t, l, e);
            eVal = {l[0], l[1], l[2]};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) eVec[i][j] = e[i][j];
        };
        V eVal;
        T eVec;
        eigen(eVal, eVec);
        lagrangian::CloudRandom rand(57373);
        for (int pert = 0; dot(eVal, eVal) < kVSmall && pert < 10; ++pert) {
            warning(128, "No eigenValues found, shape may have symmetry, perturbing inertia tensor diagonal");
            J[0][0] *= 1.0 + kSmall * rand.sample01();
            J[1][1] *= 1.0 + kSmall * rand.sample01();
            J[2][2] *= 1.0 + kSmall * rand.sample01();
            eigen(eVal, eVec);
        }

        bool showTransform = true;
        if (mag(cross(eVec[0], eVec[1])) > 1.0 - kSmall && mag(cross(eVec[1], eVec[2])) > 1.0 - kSmall &&
            mag(cross(eVec[2], eVec[0])) > 1.0 - kSmall) {
            eVec[2] = eVec[2] * sign(dot(cross(eVec[0], eVec[1]), eVec[2]));
            const std::array<V, 3> cart{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
            std::array<V, 3> principal{eVec[0], eVec[1], eVec[2]};
            double maxDot = -kGreat;
            int mFirst = -1, mSecond = -1;
            for (int c = 0; c < 3; ++c)
                for (int q = 0; q < 3; ++q) {
                    const double d = std::fabs(dot(cart[c], principal[q]));
                    if (d > maxDot) maxDot = d, mFirst = c, mSecond = q;
                }
            double sense = sign(dot(cart[mFirst], principal[mSecond]));
            if (sense < 0) {
                std::array<V, 3> tp = principal;
                tp[mSecond] = tp[mSecond] * -1.0;
                tp[(mSecond + 1) % 3] = principal[(mSecond + 2) % 3];
                tp[(mSecond + 2) % 3] = principal[(mSecond + 1) % 3];
                principal = tp;
                V te = eVal;
                te[(mSecond + 1) % 3] = eVal[(mSecond + 2) % 3];
                te[(mSecond + 2) % 3] = eVal[(mSecond + 1) % 3];
                eVal = te;
            }
            int delta = mSecond - mFirst;
            if (delta != 0) {
                delta += 3;
                std::array<V, 3> tp = principal;
                V te = eVal;
                for (int i = 0; i < 3; ++i) {
                    tp[i] = principal[(i + delta) % 3];
                    te[i] = eVal[(i + delta) % 3];
                }
                principal = tp;
                eVal = te;
            }
            const int matched = mFirst;
            mFirst = mSecond = -1;
            maxDot = -kGreat;
            for (int c = 0; c < 3; ++c) {
                if (c == matched) continue;
                for (int q = 0; q < 3; ++q) {
                    if (q == matched) continue;
                    const double d = std::fabs(dot(cart[c], principal[q]));
                    if (d > maxDot) maxDot = d, mFirst = c, mSecond = q;
                }
            }
            sense = sign(dot(cart[mFirst], principal[mSecond]));
            if (sense < 0 || mSecond - mFirst != 0) {
                principal[mSecond] = principal[mSecond] * -1.0;
                std::array<V, 3> tp = principal;
                tp[(matched + 1) % 3] = principal[(matched + 2) % 3] * -sense;
                tp[(matched + 2) % 3] = principal[(matched + 1) % 3] * -sense;
                principal = tp;
                V te = eVal;
                te[(matched + 1) % 3] = eVal[(matched + 2) % 3];
                te[(matched + 2) % 3] = eVal[(matched + 1) % 3];
                eVal = te;
            }
            eVec = {principal[0], principal[1], principal[2]};
        } else {
            warning(331, "Non-unique eigenvectors, cannot compute transformation from Cartesian axes");
            showTransform = false;
        }

        double area = 0;
        for (std::size_t fi = 0; fi < surf.faces.size(); ++fi) {
            const auto& f = surf.faces[fi];
            if (f[0] == f[1] || f[0] == f[2] || f[1] == f[2]) {
                const int region = fi < surf.region.size() ? surf.region[fi] : 0;
                warning(348, "Illegal triangle " + std::to_string(fi) + " vertices ((" + std::to_string(f[0]) + " " +
                                 std::to_string(f[1]) + " " + std::to_string(f[2]) + ") " + std::to_string(region) +
                                 ") coords 3(" + vec(surf.points[f[0]], 6) + " " + vec(surf.points[f[1]], 6) + " " +
                                 vec(surf.points[f[2]], 6) + ")");
            } else {
                area += triMag(surf.points[f[0]], surf.points[f[1]], surf.points[f[2]]);
            }
        }

        const int P = 12;
        std::cout << "\nDensity: " << num(density, P) << "\nMass: " << num(m, P) << "\nCentre of mass: " << vec(cM, P)
                  << "\nSurface area: " << num(area, P) << "\nInertia tensor around centre of mass: \n"
                  << ten(J, P) << "\neigenValues (principal moments): " << vec(eVal, P)
                  << "\neigenVectors (principal axes): \n"
                  << vec(eVec[0], P) << "\n"
                  << vec(eVec[1], P) << "\n"
                  << vec(eVec[2], P) << "\n";
        if (showTransform) {
            std::cout << "Transform tensor from reference state (orientation):\n"
                      << ten(transpose(eVec), P)
                      << "\nRotation tensor required to transform from the body reference frame to the global "
                         "reference frame, i.e.:\nglobalVector = orientation & bodyLocalVector\n";
            std::cout << "\nEntries for sixDoFRigidBodyDisplacement boundary condition:\n"
                      << "        mass            " << num(m, P) << ";\n"
                      << "        centreOfMass    " << vec(cM, P) << ";\n"
                      << "        momentOfInertia " << vec(eVal, P) << ";\n"
                      << "        orientation     " << ten(transpose(eVec), P) << ";\n";
        }
        if (haveRef) {
            const V d = refPt - cM;
            const T Jr = J + m * (dot(d, d) * identity() - outer(d, d));
            std::cout << "\nInertia tensor relative to " << vec(refPt, P) << ": \n" << ten(Jr, P) << "\n";
        }
        std::cout << "\nWriting scaled principal axes at centre of mass of \"" << input << "\" to \"axes.obj\"\n";
        int iMin = 0;
        for (int k = 1; k < 3; ++k)
            if (eVal[k] < eVal[iMin]) iMin = k;
        const double scale = mag(cM - surf.points[0]) / eVal[iMin];
        std::ofstream obj("axes.obj");
        if (!obj) throw std::runtime_error("cannot write axes.obj");
        auto writeV = [&](const V& v) {
            obj << "v " << num(v[0], 6) << ' ' << num(v[1], 6) << ' ' << num(v[2], 6) << "\n";
        };
        writeV(cM);
        for (int k = 0; k < 3; ++k) writeV(cM + (scale * eVal[k]) * eVec[k]);
        for (int i = 1; i < 4; ++i) obj << "l 1 " << i + 1 << "\n";
        std::cout << "\nEnd\n\n" << std::flush;
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
