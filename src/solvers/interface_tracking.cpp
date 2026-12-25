// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// interfaceTrackingFvMesh (pimpleFoam): the free-surface patch follows the
// flux through it. Rules fitted to OpenFOAM v1912 by running it on probe
// cases (no OpenFOAM source read); each one is matched to round-off:
//
//  - control points: one per surface face, created at the face centres at
//    the first move (and on a restart) and moved there by the volume the
//    surface rebuilt from them sweeps (initializeControlPointsPosition,
//    read in the v1912 source later). Each mesh update moves them along
//    motionDir by phiRel dt/(c Sf.motionDir), phiRel being the relative
//    flux through the face left by the previous outer corrector and c the
//    ddt coefficient (1 for Euler, 1 + dt/(dt + dt0) for backward);
//  - the surface points are rebuilt from the control points: an inner
//    point takes the mean of its two control points' heights, an end point
//    (on a side wall) the height on the line from the end control point
//    that meets the wall at the contact angle;
//  - point normals: Max's weights, sum of (e1 x e2)/(|e1|^2 |e2|^2) over
//    the point's face corners; points on the side walls take their face's
//    normal; edge length vectors Le = |e| (e x n_e) normalised;
//  - curvature: kappa = -(sum over the face's edges of Le).nbar / |Sf|,
//    nbar the face's mean point normal;
//  - surface velocity Us: at each mesh update Us = U_P + grad (n.d), with
//    the gradient below from the previous Us (its end values still those
//    of the previous geometry);
//  - freeSurfaceVelocity: gradient g = gt + gn n, with the edge values of
//    Us interpolated linearly after rotating each face value into the edge
//    frame (slip values on the end edges): gt = -(I - nn).sum(Le (Ue.n))/A,
//    gn = -sum(Le.Ue)/A - kappa (Us.n);
//  - freeSurfacePressure: pa + (sigma/rho) kappa - g.Cf + 2 nu (g.n).
#include "vela/solvers/interface_tracking.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "interface_tracking_fa.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/laplacian_motion.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kPi = scalar(3.14159265358979323846);

std::string readText(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(path + ": cannot open");
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

// The text after the FoamFile header.
std::string afterHeader(const std::string& text) {
    const std::size_t h = text.find("FoamFile");
    if (h == std::string::npos) return text;
    const std::size_t e = text.find('}', h);
    return e == std::string::npos ? text : text.substr(e + 1);
}

// Strips // and /* */ comments.
std::string stripComments(const std::string& s) {
    std::string out;
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (s[i] == '/' && i + 1 < s.size() && s[i + 1] == '/') {
            while (i < s.size() && s[i] != '\n') ++i;
        } else if (s[i] == '/' && i + 1 < s.size() && s[i + 1] == '*') {
            const std::size_t e = s.find("*/", i + 2);
            i = e == std::string::npos ? s.size() : e + 1;
        } else {
            out += s[i];
        }
    }
    return out;
}

// labelList file: "N(a b c)" or "N\n(\na\n...)".
std::vector<label> readLabelListFile(const std::string& path) {
    const std::string s = stripComments(afterHeader(readText(path)));
    std::istringstream in(s);
    long long n = -1;
    in >> n;
    char c = 0;
    in >> c;
    if (n < 0 || c != '(') throw std::runtime_error(path + ": not a label list");
    std::vector<label> v(static_cast<std::size_t>(n));
    for (auto& x : v) {
        long long y = 0;
        if (!(in >> y)) throw std::runtime_error(path + ": too few labels");
        x = static_cast<label>(y);
    }
    return v;
}

Vec3 unit(const Vec3& v) {
    const scalar m = mag(v);
    return m > 0 ? v / m : v;
}

// The rotation taking unit vector a onto unit vector b, applied to u.
Vec3 rotate(const Vec3& a, const Vec3& b, const Vec3& u) {
    const scalar c = dot(a, b);
    const Vec3 v = cross(a, b);
    const scalar s2 = dot(v, v);
    if (s2 < scalar(1e-300)) return u;
    return c * u + cross(v, u) + v * (dot(v, u) * (1 - c) / s2);
}

std::pair<label, label> edgeKey(label a, label b) { return a < b ? std::make_pair(a, b) : std::make_pair(b, a); }

}  // namespace

InterfaceTracking::InterfaceTracking(const fv::MeshMotion& motion, const io::Case& c, const io::Dictionary& transport,
                                     const PolyMesh& mesh, const std::vector<Patch>& fvPatches,
                                     const std::vector<label>& polyFaceOfFv, const std::string& startTime, scalar nu,
                                     std::ostream& log)
    : log_(log), caseDir_(c.dir()), nu_(nu) {
    const io::Dictionary& d = motion.meshDict();
    motionDict_ = &d;
    const std::string fsName = d.get<std::string>("fsPatchName");
    d.readIfPresent("motionDir", motionDir_);
    motionDir_ = unit(motionDir_);
    const bool normalMotion = d.getOrDefault<bool>("normalMotionDir", false);
    const bool pureFreeSurface = d.getOrDefault<bool>("pureFreeSurface", true);
    for (const char* key : {"smoothing", "rigidFreeSurface", "correctContactLineNormals"})
        if (d.getOrDefault<bool>(key, false))
            io::refuse("interfaceTracking", d.path() + "/" + key + ": not supported yet");
    std::vector<std::string> normalsCorrection;
    if (const io::Entry* e = d.findEntry("pointNormalsCorrectionPatches"); e && e->isStream()) {
        for (const auto& tok : e->stream())
            if (tok.isWord()) normalsCorrection.push_back(tok.text);
    }
    for (const char* key : {"fixedFreeSurfacePatches"}) {
        if (const io::Entry* e = d.findEntry(key); e && e->isStream()) {
            const io::TokenList& t = e->stream();
            // "()" or "0()": an empty list
            bool empty = true;
            for (const auto& tok : t) {
                if (tok.isPunct('(') || tok.isPunct(')')) continue;
                if (tok.isNumber() && tok.number() == 0) continue;
                empty = false;
            }
            if (!empty) io::refuse("interfaceTracking", d.path() + "/" + key + ": only an empty list is supported yet");
        }
    }

    for (std::size_t i = 0; i < mesh.patches.size(); ++i)
        if (mesh.patches[i].name == fsName) patchi_ = static_cast<label>(i);
    if (patchi_ < 0) throw std::runtime_error(d.path() + "/fsPatchName: no patch " + fsName);
    const Patch& pp = mesh.patches[static_cast<std::size_t>(patchi_)];
    fvStart_ = fvPatches[static_cast<std::size_t>(patchi_)].start;

    // The finite-area mesh (makeFaMesh): its faces must be the patch's, and
    // its patches name the surface's edges on the side walls.
    // (OpenFOAM v2412 layout: constant/finite-area/faMesh.)
    std::string faDir = c.dir() + "/constant/faMesh";
    if (!io::fileExists(faDir + "/faceLabels") && io::fileExists(c.dir() + "/constant/finite-area/faMesh/faceLabels")) {
        faDir = c.dir() + "/constant/finite-area/faMesh";
        faSub_ = "/finite-area";  // area fields in <time>/finite-area
    }
    if (!io::fileExists(faDir + "/faceLabels") || !io::fileExists(faDir + "/faBoundary"))
        throw std::runtime_error(faDir + ": no finite-area mesh (run makeFaMesh)");
    const std::vector<label> faceLabels = readLabelListFile(faDir + "/faceLabels");
    if (static_cast<label>(faceLabels.size()) != pp.size)
        io::refuse("interfaceTracking", faDir + "/faceLabels: the finite-area mesh must cover the patch " + fsName);
    std::map<label, label> faPatchOfPoly;  // side polyPatch -> faBoundary index
    {
        const std::string s = stripComments(afterHeader(readText(faDir + "/faBoundary")));
        static const std::regex entry(R"((\w+)\s*\{([^}]*)\})");
        static const std::regex typeRe(R"(type\s+(\w+)\s*;)");
        static const std::regex ngbRe(R"(ngbPolyPatchIndex\s+(-?\d+)\s*;)");
        for (auto it = std::sregex_iterator(s.begin(), s.end(), entry); it != std::sregex_iterator(); ++it) {
            io::PatchInfo pi;
            pi.name = (*it)[1];
            const std::string body = (*it)[2];
            std::smatch m;
            if (std::regex_search(body, m, typeRe)) pi.type = m[1];
            if (std::regex_search(body, m, ngbRe))
                faPatchOfPoly[std::stoi(m[1])] = static_cast<label>(faPatches_.size());
            faPatches_.push_back(pi);
        }
    }

    // Edges of the boundary faces: which patches use each.
    std::map<std::pair<label, label>, std::vector<label>> edgeFaces;  // -> boundary faces (PolyMesh)
    std::vector<label> patchOfFace(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& q = mesh.patches[i];
        for (label f = q.start; f < q.start + q.size; ++f) {
            patchOfFace[static_cast<std::size_t>(f)] = static_cast<label>(i);
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            for (label k = 0; k < n; ++k) edgeFaces[edgeKey(v[k], v[(k + 1) % n])].push_back(f);
        }
    }
    // The surface's spanwise edges: not shared with an empty patch.
    auto isEmptyFace = [&](label f) {
        const label i = patchOfFace[static_cast<std::size_t>(f)];
        return i >= 0 && mesh.patches[static_cast<std::size_t>(i)].type == "empty";
    };
    std::map<label, std::vector<std::pair<label, label>>> spanEdges;  // poly face -> its two spanwise edges
    for (label f = pp.start; f < pp.start + pp.size; ++f) {
        const label* v = mesh.face(f);
        const label n = mesh.faceSize(f);
        for (label k = 0; k < n; ++k) {
            const auto e = edgeKey(v[k], v[(k + 1) % n]);
            bool front = false;
            for (label g : edgeFaces[e]) front = front || isEmptyFace(g);
            if (!front) spanEdges[f].push_back(e);
        }
        if (n != 4 || spanEdges[f].size() != 2)
            io::refuse("interfaceTracking", "patch " + fsName +
                                                ": only two-dimensional free surfaces (quadrilateral faces one "
                                                "cell deep, empty front and back) are supported yet");
    }
    // Chain the faces from one end.
    auto fsFacesOf = [&](const std::pair<label, label>& e) {
        std::vector<label> r;
        for (label g : edgeFaces[e])
            if (patchOfFace[static_cast<std::size_t>(g)] == patchi_) r.push_back(g);
        return r;
    };
    std::pair<label, label> startEdge{-1, -1};
    label startFace = -1;
    for (label f = pp.start; f < pp.start + pp.size && startFace < 0; ++f)
        for (const auto& e : spanEdges[f])
            if (fsFacesOf(e).size() == 1) {
                startEdge = e;
                startFace = f;
                break;
            }
    if (startFace < 0 || normalMotion || !pureFreeSurface) {
        setupFiniteArea(c, transport, mesh, pp, fsName, faceLabels, normalsCorrection, startTime);
        return;
    }
    std::vector<label> chain;
    std::vector<std::pair<label, label>> cols{startEdge};
    for (label f = startFace; f >= 0;) {
        chain.push_back(f);
        const auto& es = spanEdges[f];
        const auto next = es[0] == cols.back() ? es[1] : es[0];
        cols.push_back(next);
        label nf = -1;
        for (label g : fsFacesOf(next))
            if (g != f) nf = g;
        f = nf;
    }
    if (static_cast<label>(chain.size()) != pp.size)
        io::refuse("interfaceTracking", "patch " + fsName + ": the free surface must be one connected strip");
    // The side patch at each end.
    for (int end = 0; end < 2; ++end) {
        const auto& e = end == 0 ? cols.front() : cols.back();
        label side = -1;
        for (label g : edgeFaces[e]) {
            const label i = patchOfFace[static_cast<std::size_t>(g)];
            if (i != patchi_ && !isEmptyFace(g)) side = i;
        }
        const auto it = faPatchOfPoly.find(side);
        if (side < 0 || it == faPatchOfPoly.end())
            throw std::runtime_error(faDir + "/faBoundary: no patch for the free-surface edge on patch " +
                                     (side < 0 ? std::string("?") : mesh.patches[static_cast<std::size_t>(side)].name));
        endPatches_[static_cast<std::size_t>(end)] = faPatches_[static_cast<std::size_t>(it->second)].name;
        const std::string& sideName = mesh.patches[static_cast<std::size_t>(side)].name;
        if (std::find(normalsCorrection.begin(), normalsCorrection.end(), sideName) != normalsCorrection.end()) {
            for (label g : edgeFaces[e])
                if (patchOfFace[static_cast<std::size_t>(g)] == side)
                    correctedEndWallFace_[static_cast<std::size_t>(end)] = g;
        }
    }
    for (const std::string& n : normalsCorrection) {
        bool found = false;
        for (const Patch& q : mesh.patches) found = found || q.name == n;
        if (!found) throw std::runtime_error(d.path() + "/pointNormalsCorrectionPatches: no patch " + n);
    }
    // FvMesh faces of the chain, and the faMesh order.
    std::map<label, label> fvOfPoly;
    for (label k = 0; k < pp.size; ++k) fvOfPoly[polyFaceOfFv[static_cast<std::size_t>(fvStart_ + k)]] = fvStart_ + k;
    std::map<label, std::size_t> chainIndex;
    for (std::size_t i = 0; i < chain.size(); ++i) {
        polyFaces_.push_back(chain[i]);
        faces_.push_back(fvOfPoly.at(chain[i]));
        chainIndex[chain[i]] = i;
    }
    for (label fl : faceLabels) {
        const auto it = chainIndex.find(fl);
        if (it == chainIndex.end())
            io::refuse("interfaceTracking", faDir + "/faceLabels: face " + std::to_string(fl) + " is not on " + fsName);
        faOrder_.push_back(it->second);
    }
    for (const auto& e : cols) columns_.push_back({e.first, e.second});

    // Contact angles (degrees) on the side walls: <start>/contactAngle.
    {
        const std::string f = c.dataDir() + "/" + startTime + faSub_ + "/contactAngle";
        if (!io::fileExists(f)) {
            // No contact angle field: the end points take the end control
            // points' height (90 degrees), as OpenFOAM v1912 does.
            hasContactAngle_ = false;
            contactAngle_ = {90, 90};
        }
    }
    if (hasContactAngle_) {
        const std::string f = c.dataDir() + "/" + startTime + faSub_ + "/contactAngle";
        contactAngleText_ = readText(f);
        const io::FieldData ca = io::readField(f);
        for (int end = 0; end < 2; ++end) {
            const io::Dictionary* pd = ca.boundaryField.findDict(endPatches_[static_cast<std::size_t>(end)]);
            if (!pd) throw std::runtime_error(f + ": no entry for " + endPatches_[static_cast<std::size_t>(end)]);
            contactAngle_[static_cast<std::size_t>(end)] =
                static_cast<scalar>(io::readPatchEntry(*pd, "value", 1, 1)[0]);
        }
    }
    // Fluid properties and gravity.
    rho_ = fv::options_detail::readDimensionedScalar(transport, "rho");
    sigma_ = fv::options_detail::readDimensionedScalar(transport, "sigma");
    {
        const std::string gf = c.dir() + "/constant/g";
        if (!io::fileExists(gf)) throw std::runtime_error(gf + " not found (interfaceTrackingFvMesh reads g)");
        io::ParseOptions po;
        po.caseDir = c.dir();
        static thread_local io::Dictionary gd;
        gd = io::readDictionary(gf, po);
        io::notices().watch(gd, gf, {{"dimensions", io::UnreadLevel::silent}});
        g_ = gd.get<Vec3>("value");
    }
    // pa of the pressure condition.
    {
        const std::string f = c.dataDir() + "/" + startTime + "/p";
        const io::FieldData pf = io::readField(f);
        const io::Dictionary* pd = pf.boundaryField.findDict(fsName);
        if (!pd || !pd->found("pa"))
            throw std::runtime_error(f + ": patch " + fsName + " needs freeSurfacePressure with pa");
        const std::vector<double> pa = io::readPatchEntry(*pd, "pa", 1, static_cast<std::size_t>(pp.size));
        pa_.assign(faces_.size(), 0);
        // pa is in patch-face order.
        for (std::size_t i = 0; i < faces_.size(); ++i)
            pa_[i] = static_cast<scalar>(pa[static_cast<std::size_t>(faces_[i] - fvStart_)]);
    }
    // Us starts at zero, also on a restart (OpenFOAM v1912 does not read
    // <start>/Us).
    Us_.assign(faces_.size(), Vec3{});
    const Geometry g = geometry(mesh);
    slipEnds(g, Us_, UsEnds_);
    // Uniform spacing along the surface (the rebuild of inner points takes
    // the plain mean of the two control points; graded strips are not
    // checked against OpenFOAM yet).
    for (std::size_t j = 1; j + 1 < columns_.size(); ++j) {
        const Vec3 p = mesh.points[static_cast<std::size_t>(columns_[j][0])];
        const Vec3 ez = unit(mesh.points[static_cast<std::size_t>(columns_[j][1])] - p);
        auto h = [&](const Vec3& v) { return v - motionDir_ * dot(v, motionDir_) - ez * dot(v, ez); };
        const scalar a = mag(h(p - g.Cf[j - 1])), b = mag(h(g.Cf[j] - p));
        if (std::abs(a - b) > scalar(1e-6) * (a + b))
            io::refuse("interfaceTracking", "patch " + fsName +
                                                ": only uniformly spaced free-surface faces are "
                                                "supported yet");
    }
    fsNetPhi_.assign(faces_.size(), 0);
    log_ << "Free surface: patch " << fsName << ", " << faces_.size() << " faces, contact angles " << contactAngle_[0]
         << " and " << contactAngle_[1] << " deg\n";
}

InterfaceTracking::~InterfaceTracking() = default;

void InterfaceTracking::setupFiniteArea(const io::Case& c, const io::Dictionary& transport, const PolyMesh& mesh,
                                        const Patch& pp, const std::string& fsName,
                                        const std::vector<label>& faceLabels,
                                        const std::vector<std::string>& normalsCorrection,
                                        const std::string& startTime) {
    const io::Dictionary& d = *motionDict_;
    if (!normalsCorrection.empty())
        io::refuse("interfaceTracking", d.path() +
                                            "/pointNormalsCorrectionPatches: only an empty list is supported "
                                            "with normalMotionDir, a surfactant or a closed surface");
    if (io::fileExists(c.dataDir() + "/" + startTime + faSub_ + "/contactAngle"))
        io::refuse("interfaceTracking", "contact angles with normalMotionDir, a surfactant or a closed surface");
    if (const io::Entry* e = d.findEntry("nonReflectingFreeSurfacePatches")) {
        bool empty = true;
        if (e->isStream())
            for (const auto& tok : e->stream())
                if (!(tok.isPunct('(') || tok.isPunct(')') || (tok.isNumber() && tok.number() == 0))) empty = false;
        if (!empty) io::refuse("interfaceTracking", d.path() + "/nonReflectingFreeSurfacePatches: not supported yet");
    }
    // v1912 pairs the faMesh faces with the patch faces by index.
    for (std::size_t k = 0; k < faceLabels.size(); ++k)
        if (faceLabels[k] != pp.start + static_cast<label>(k))
            io::refuse("interfaceTracking", "constant/faMesh/faceLabels: the finite-area faces must be the patch " +
                                                fsName + "'s, in patch order");
    hasContactAngle_ = false;
    rho_ = fv::options_detail::readDimensionedScalar(transport, "rho");
    sigma_ = fv::options_detail::readDimensionedScalar(transport, "sigma");
    {
        const std::string gf = c.dir() + "/constant/g";
        if (!io::fileExists(gf)) throw std::runtime_error(gf + " not found (interfaceTrackingFvMesh reads g)");
        io::ParseOptions po;
        po.caseDir = c.dir();
        static thread_local io::Dictionary gd;
        gd = io::readDictionary(gf, po);
        io::notices().watch(gd, gf, {{"dimensions", io::UnreadLevel::silent}});
        g_ = gd.get<Vec3>("value");
    }
    std::vector<scalar> pa(static_cast<std::size_t>(pp.size), 0);
    {
        const std::string f = c.dataDir() + "/" + startTime + "/p";
        const io::FieldData pf = io::readField(f);
        const io::Dictionary* pd = pf.boundaryField.findDict(fsName);
        if (!pd || !pd->found("pa"))
            throw std::runtime_error(f + ": patch " + fsName + " needs freeSurfacePressure with pa");
        const std::vector<double> v = io::readPatchEntry(*pd, "pa", 1, static_cast<std::size_t>(pp.size));
        for (std::size_t k = 0; k < pa.size(); ++k) pa[k] = static_cast<scalar>(v[k]);
    }
    FaFreeSurface::Surfactant surf;
    std::vector<double> Cs0{0.0};
    if (!d.getOrDefault<bool>("pureFreeSurface", true)) {
        const io::Dictionary* sd = d.findDict("surfactantProperties");
        if (!sd) throw std::runtime_error(d.path() + "/surfactantProperties: needed with pureFreeSurface false");
        surf.on = true;
        surf.soluble = sd->get<bool>("soluble");
        auto ds = [&](const char* k) { return fv::options_detail::readDimensionedScalar(*sd, k); };
        surf.bulkConc = ds("bulkConc");
        surf.saturatedConc = ds("saturatedConc");
        surf.ka = ds("adsorptionCoeff");
        surf.kb = ds("desorptionCoeff");
        surf.bulkDiffusion = ds("bulkDiffusion");
        surf.diffusion = ds("diffusion");
        surf.T = ds("temperature");
        const std::string f = c.dataDir() + "/" + startTime + faSub_ + "/Cs";
        if (!io::fileExists(f)) throw std::runtime_error(f + " not found (the surfactant concentration)");
        CsFile_ = io::readField(f);
        Cs0 = CsFile_.internal;
        if (!CsFile_.internalUniform && Cs0.size() != static_cast<std::size_t>(pp.size))
            throw std::runtime_error(f + ": expected " + std::to_string(pp.size) + " values");
    }
    std::vector<label> polyFaces;
    for (label k = 0; k < pp.size; ++k) polyFaces.push_back(pp.start + k);
    fa_ = std::make_unique<FaFreeSurface>(mesh, polyFaces, d, surf, Cs0, sigma_ / rho_, rho_, g_, nu_, pa, log_);
}

bool InterfaceTracking::solubleSurfactant() const { return fa_ && fa_->surfactant().on && fa_->surfactant().soluble; }
scalar InterfaceTracking::bulkConc() const { return fa_ ? fa_->surfactant().bulkConc : 0; }
scalar InterfaceTracking::bulkDiffusion() const { return fa_ ? fa_->surfactant().bulkDiffusion : 0; }
void InterfaceTracking::setBulkHooks(std::function<std::vector<scalar>()> patchValues,
                                     std::function<std::vector<scalar>(const std::vector<scalar>&)> solve) {
    bulkPatchValues_ = std::move(patchValues);
    bulkSolve_ = std::move(solve);
}

InterfaceTracking::Geometry InterfaceTracking::geometry(const PolyMesh& mesh) const {
    Geometry g;
    const std::size_t n = faces_.size();
    g.Cf.resize(n);
    g.Sf.resize(n);
    g.n.resize(n);
    g.A.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        faceCentreAndArea(mesh, polyFaces_[i], g.Cf[i], g.Sf[i]);
        g.A[i] = mag(g.Sf[i]);
        g.n[i] = g.Sf[i] / g.A[i];
    }
    // Point normals (Max): sum over the surface faces' corners.
    std::map<label, Vec3> pn;
    for (std::size_t i = 0; i < n; ++i) {
        const label f = polyFaces_[i];
        const label* v = mesh.face(f);
        const label m = mesh.faceSize(f);
        for (label k = 0; k < m; ++k) {
            const Vec3 p = mesh.points[static_cast<std::size_t>(v[k])];
            const Vec3 en = mesh.points[static_cast<std::size_t>(v[(k + 1) % m])] - p;
            const Vec3 ep = mesh.points[static_cast<std::size_t>(v[(k + m - 1) % m])] - p;
            Vec3 c = cross(en, ep) / (dot(en, en) * dot(ep, ep));
            if (dot(c, g.n[i]) < 0) c = -c;
            pn[v[k]] = pn[v[k]] + c;
        }
    }
    const std::size_t nc = columns_.size();
    g.ne.resize(nc);
    g.Le.resize(nc);
    g.Ce.resize(nc);
    for (std::size_t j = 0; j < nc; ++j) {
        const Vec3 a = mesh.points[static_cast<std::size_t>(columns_[j][0])];
        const Vec3 b = mesh.points[static_cast<std::size_t>(columns_[j][1])];
        g.Ce[j] = (a + b) / scalar(2);
        if (j == 0 || j == nc - 1) {
            g.ne[j] = j == 0 ? g.n[0] : g.n[n - 1];
            // pointNormalsCorrectionPatches: without the wall's normal part.
            const label wf = correctedEndWallFace_[j == 0 ? 0 : 1];
            if (wf >= 0) {
                Vec3 cw, sw;
                faceCentreAndArea(mesh, wf, cw, sw);
                const Vec3 nw = unit(sw);
                g.ne[j] = unit(g.ne[j] - nw * dot(nw, g.ne[j]));
            }
        } else {
            g.ne[j] = unit(unit(pn[columns_[j][0]]) + unit(pn[columns_[j][1]]));
        }
        const Vec3 e = b - a;
        Vec3 m = unit(cross(e, g.ne[j]));
        // towards increasing face index
        const Vec3 dir = j < n ? g.Cf[j] - g.Ce[j] : g.Ce[j] - g.Cf[n - 1];
        if (dot(m, dir) < 0) m = -m;
        g.Le[j] = mag(e) * m;
    }
    g.kappa.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 nbar = unit(g.ne[i] + g.ne[i + 1]);
        g.kappa[i] = -dot(g.Le[i + 1] - g.Le[i], nbar) / g.A[i];
    }
    return g;
}

void InterfaceTracking::slipEnds(const Geometry& g, const std::vector<Vec3>& us, Vec3 ends[2]) const {
    const std::size_t n = faces_.size();
    const Vec3 m0 = unit(g.Le[0]), m1 = unit(g.Le[n]);
    ends[0] = us[0] - m0 * dot(us[0], m0);
    ends[1] = us[n - 1] - m1 * dot(us[n - 1], m1);
}

std::vector<Vec3> InterfaceTracking::velocityGradient(const Geometry& g, const std::vector<Vec3>& us,
                                                      const Vec3 ends[2]) const {
    const std::size_t n = faces_.size();
    std::vector<Vec3> ue(n + 1);
    ue[0] = ends[0];
    ue[n] = ends[1];
    for (std::size_t j = 1; j < n; ++j) {
        const scalar dO = mag(g.Cf[j - 1] - g.Ce[j]), dN = mag(g.Cf[j] - g.Ce[j]);
        const scalar w = dN / (dO + dN);
        ue[j] = w * rotate(g.n[j - 1], g.ne[j], us[j - 1]) + (1 - w) * rotate(g.n[j], g.ne[j], us[j]);
    }
    std::vector<Vec3> grad(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 nf = g.n[i];
        const Vec3 s = g.Le[i + 1] * dot(ue[i + 1], nf) - g.Le[i] * dot(ue[i], nf);
        const Vec3 gt = -(s - nf * dot(nf, s)) / g.A[i];
        const scalar div = (dot(g.Le[i + 1], ue[i + 1]) - dot(g.Le[i], ue[i])) / g.A[i];
        const scalar gn = -div - g.kappa[i] * dot(us[i], nf);
        grad[i] = gt + gn * nf;
    }
    return grad;
}

void InterfaceTracking::setSurfaceMotion(const PolyMesh& mesh, const std::vector<scalar>& phiRel, double deltaT,
                                         double ddtCoeff, bool newStep, LaplacianMotion& motion) {
    if (fa_) {
        const Patch& pp = mesh.patches[static_cast<std::size_t>(patchi_)];
        std::vector<scalar> pr(static_cast<std::size_t>(pp.size));
        for (label k = 0; k < pp.size; ++k)
            pr[static_cast<std::size_t>(k)] = phiRel[static_cast<std::size_t>(fvStart_ + k)];
        fa_->setSurfaceMotion(mesh, pr, deltaT, ddtCoeff, newStep, patchi_, motion);
        return;
    }
    const Geometry g = geometry(mesh);
    const std::size_t n = faces_.size();
    const Vec3 d = motionDir_;
    // The surface points' heights along d from the control points.
    auto target = [&](std::size_t j, label q) {
        const Vec3 p = mesh.points[static_cast<std::size_t>(q)];
        if (j == 0 || j == n) {
            const Vec3& cp = controlPoints_[j == 0 ? 0 : n - 1];
            const scalar theta = contactAngle_[j == 0 ? 0 : 1] * kPi / 180;
            // distance to the wall in the plane of the surface's cross
            // section (normal to d and to the span)
            const Vec3 ez = unit(mesh.points[static_cast<std::size_t>(columns_[j][1])] -
                                 mesh.points[static_cast<std::size_t>(columns_[j][0])]);
            const Vec3 r = p - cp;
            const scalar h = mag(r - d * dot(r, d) - ez * dot(r, ez));
            return dot(cp, d) + h * std::cos(theta) / std::sin(theta);
        }
        return (dot(controlPoints_[j - 1], d) + dot(controlPoints_[j], d)) / 2;
    };
    if (!haveControlPoints_) {
        log_ << "Creating new control points\n";
        controlPoints_ = g.Cf;
        haveControlPoints_ = true;
        // initializeControlPointsPosition: each control point moves along d
        // by the volume that the surface rebuilt from them sweeps from the
        // current surface over its face, divided by the rebuilt face's unit
        // normal along d (a volume, not a height, as in OpenFOAM v1912 and
        // v2412).
        std::map<label, std::size_t> local;
        std::vector<Vec3> p0, p1;
        for (std::size_t j = 0; j < columns_.size(); ++j)
            for (label q : columns_[j]) {
                const Vec3 p = mesh.points[static_cast<std::size_t>(q)];
                local[q] = p0.size();
                p0.push_back(p);
                p1.push_back(p + d * (target(j, q) - dot(p, d)));
            }
        for (std::size_t i = 0; i < n; ++i) {
            const label f = polyFaces_[i];
            const label* v = mesh.face(f);
            std::vector<label> lf(static_cast<std::size_t>(mesh.faceSize(f)));
            for (std::size_t k = 0; k < lf.size(); ++k) lf[k] = static_cast<label>(local.at(v[k]));
            const scalar sv = -itFaceSweptVol(p0, p1, lf);
            Vec3 c, an;
            itFaceGeometry(p1, lf, c, an);
            const scalar dh = sv / (dot(an / mag(an), d) + scalar(1e-15));
            controlPoints_[i] = controlPoints_[i] + d * dh;
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        fsNetPhi_[i] = phiRel[static_cast<std::size_t>(faces_[i])];
        const scalar h = fsNetPhi_[i] * static_cast<scalar>(deltaT) / (static_cast<scalar>(ddtCoeff) * dot(g.Sf[i], d));
        controlPoints_[i] = controlPoints_[i] + d * h;
    }
    // The surface points from the control points.
    std::vector<label> pts;
    std::vector<Vec3> vel;
    const scalar rDt = 1 / static_cast<scalar>(deltaT);
    for (std::size_t j = 0; j < columns_.size(); ++j) {
        for (label q : columns_[j]) {
            const Vec3 p = mesh.points[static_cast<std::size_t>(q)];
            pts.push_back(q);
            vel.push_back(d * ((target(j, q) - dot(p, d)) * rDt));
        }
    }
    if (!motion.setFixedPointValues(patchi_, pts, vel))
        io::refuse("interfaceTracking",
                   "the point motion of the free-surface patch must be fixedValue "
                   "(velocityLaplacian, pointMotionU)");
}

void InterfaceTracking::meshMoved(const PolyMesh& mesh, fv::VolField<Vec3>& U, fv::VolField<scalar>& p, double deltaT) {
    auto* up = dynamic_cast<fv::MixedPatchField<Vec3>*>(&U.patchField(patchi_));
    auto* pp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(patchi_));
    if (!up || up->type() != "freeSurfaceVelocity")
        io::refuse("interfaceTracking", "U on the free-surface patch must be freeSurfaceVelocity");
    if (!pp || pp->type() != "freeSurfacePressure")
        io::refuse("interfaceTracking", "p on the free-surface patch must be freeSurfacePressure");
    if (fa_) {
        const std::size_t b0 = static_cast<std::size_t>(up->boundaryStart());
        const std::size_t ns = static_cast<std::size_t>(up->size());
        auto evaluateU = [&](const std::vector<Vec3>& grad) {
            up->refGrad().assign(grad);
            up->evaluate(U.internal().data(), U.boundary().data());
        };
        auto UPatch = [&]() {
            const std::vector<Vec3> b = U.boundary().toHost();
            return std::vector<Vec3>(b.begin() + static_cast<std::ptrdiff_t>(b0),
                                     b.begin() + static_cast<std::ptrdiff_t>(b0 + ns));
        };
        auto setU = [&](const std::vector<Vec3>& grad) { up->refGrad().assign(grad); };
        auto setP = [&](const std::vector<scalar>& v) { pp->refValue().assign(v); };
        FaFreeSurface::BulkHooks hooks{bulkPatchValues_, bulkSolve_};
        fa_->meshMoved(mesh, deltaT, false, evaluateU, UPatch, setU, setP, bulkSolve_ ? &hooks : nullptr);
        return;
    }
    const Geometry g = geometry(mesh);
    const std::size_t n = faces_.size();
    const std::size_t ns = static_cast<std::size_t>(up->size());
    auto setGradient = [&](const std::vector<Vec3>& grad, bool evaluate) {
        std::vector<Vec3> gp(ns);
        for (std::size_t i = 0; i < n; ++i) gp[static_cast<std::size_t>(faces_[i] - fvStart_)] = grad[i];
        up->refGrad().assign(gp);
        if (evaluate) up->evaluate(U.internal().data(), U.boundary().data());
    };
    // Us from the previous Us (end values of the previous geometry).
    setGradient(velocityGradient(g, Us_, UsEnds_), true);
    {
        const std::vector<Vec3> b = U.boundary().toHost();
        const std::size_t b0 = static_cast<std::size_t>(up->boundaryStart());
        for (std::size_t i = 0; i < n; ++i) Us_[i] = b[b0 + static_cast<std::size_t>(faces_[i] - fvStart_)];
    }
    slipEnds(g, Us_, UsEnds_);
    // The new gradient; the boundary values stay those of Us until U's
    // conditions are next evaluated.
    const std::vector<Vec3> grad = velocityGradient(g, Us_, UsEnds_);
    setGradient(grad, false);
    // Pressure.
    std::vector<scalar> pv(ns);
    for (std::size_t i = 0; i < n; ++i) {
        pv[static_cast<std::size_t>(faces_[i] - fvStart_)] =
            pa_[i] + sigma_ / rho_ * g.kappa[i] - dot(g_, g.Cf[i]) + 2 * nu_ * dot(grad[i], g.n[i]);
    }
    pp->refValue().assign(pv);
    // The face values follow when p's equation is next assembled (the
    // momentum predictor still sees those of the previous pressure solve).
}

std::vector<Vec3> InterfaceTracking::controlPointsFaOrder() const {
    if (fa_) return fa_->controlPoints();
    std::vector<Vec3> out;
    if (!haveControlPoints_) return out;
    for (std::size_t k = 0; k < faces_.size(); ++k) out.push_back(controlPoints_[faOrder_[k]]);
    return out;
}

void InterfaceTracking::write(const std::string& timeDir, const std::string& timeName,
                              const io::WriteOptions& opts) const {
    const bool fa = fa_ != nullptr;
    const std::size_t n = fa ? fa_->Us().size() : faces_.size();
    auto usAt = [&](std::size_t k) { return fa ? fa_->Us()[k] : Us_[faOrder_[k]]; };
    auto phiAt = [&](std::size_t k) { return fa ? fa_->fsNetPhi()[k] : fsNetPhi_[faOrder_[k]]; };
    // controlPoints (faMesh face order)
    if (fa ? fa_->haveControlPoints() : haveControlPoints_) {
        std::vector<double> xyz;
        for (std::size_t k = 0; k < n; ++k) {
            const Vec3& v = fa ? fa_->controlPoints()[k] : controlPoints_[faOrder_[k]];
            xyz.insert(xyz.end(), {v.x, v.y, v.z});
        }
        std::string s = io::fileHeader("vectorField", timeName, "controlPoints", opts);
        io::appendScalarList(s, xyz.data(), n, 3, opts);
        s += io::fileFooter();
        io::writeFileContents(timeDir + "/controlPoints", s, opts.compress);
    }
    auto areaField = [&](const std::string& name, const char* cls, int nc, const io::DimensionSet& dims,
                         std::vector<double> internal, bool uniform, const std::string& patchType) {
        io::FieldData f;
        f.name = name;
        f.className = cls;
        f.nComponents = nc;
        f.dimensions = dims;
        f.internalUniform = uniform;
        f.internal = std::move(internal);
        for (const io::PatchInfo& pi : faPatches_) {
            io::PatchFieldData pd;
            pd.name = pi.name;
            pd.type = pi.type == "empty" ? "empty" : patchType;
            pd.hasValue = pd.type == "calculated";
            pd.value = std::vector<double>(static_cast<std::size_t>(nc), 0.0);
            f.patches.push_back(pd);
        }
        return f;
    };
    // (v2412 layout: area fields in <time>/finite-area, location "<time>/finite-area")
    const std::string faLocation = timeName + faSub_;
    if (!faSub_.empty()) std::filesystem::create_directories(timeDir + faSub_);
    {
        std::vector<double> v;
        for (std::size_t k = 0; k < n; ++k) {
            const Vec3 u = usAt(k);
            v.insert(v.end(), {u.x, u.y, u.z});
        }
        io::writeField(timeDir + faSub_ + "/Us",
                       areaField("Us", "areaVectorField", 3, dimensions(0, 1, -1), v, false, "slip"), faLocation, opts);
    }
    {
        std::vector<double> v;
        for (std::size_t k = 0; k < n; ++k) v.push_back(phiAt(k));
        io::writeField(timeDir + faSub_ + "/fsNetPhi",
                       areaField("fsNetPhi", "areaScalarField", 1, dimensions(0, 3, -1), v, false, "calculated"),
                       faLocation, opts);
    }
    if (fa && fa_->surfactant().on) {
        io::DimensionSet dims;
        dims.exponents = {0, -2, 0, 0, 1, 0, 0};
        std::vector<double> v(fa_->Cs().begin(), fa_->Cs().end());
        io::writeField(timeDir + faSub_ + "/Cs", areaField("Cs", "areaScalarField", 1, dims, v, false, "zeroGradient"),
                       faLocation, opts);
    }
    if (hasContactAngle_) {
        io::FieldData ca =
            areaField("contactAngle", "areaScalarField", 1, dimensions(0, 0, 0), {0.0}, true, "calculated");
        for (io::PatchFieldData& pd : ca.patches) {
            for (int end = 0; end < 2; ++end)
                if (pd.name == endPatches_[static_cast<std::size_t>(end)])
                    pd.value = {static_cast<double>(contactAngle_[static_cast<std::size_t>(end)])};
        }
        io::writeField(timeDir + faSub_ + "/contactAngle", ca, faLocation, opts);
    }
}

}  // namespace vela::solvers
