// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/lumped_point_movement.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <thread>

#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

namespace fsys = std::filesystem;

namespace {

using Rot = std::array<double, 9>;  // row-major 3x3

struct DVec {
    double x = 0, y = 0, z = 0;
};

DVec toD(const Vec3& v) { return {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)}; }
Vec3 toV(const DVec& v) { return Vec3{static_cast<scalar>(v.x), static_cast<scalar>(v.y), static_cast<scalar>(v.z)}; }
DVec operator+(const DVec& a, const DVec& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
DVec operator-(const DVec& a, const DVec& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
DVec operator*(double s, const DVec& a) { return {s * a.x, s * a.y, s * a.z}; }
double dotD(const DVec& a, const DVec& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
DVec crossD(const DVec& a, const DVec& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
DVec rotApply(const Rot& r, const DVec& v) {
    return {r[0] * v.x + r[1] * v.y + r[2] * v.z, r[3] * v.x + r[4] * v.y + r[5] * v.z,
            r[6] * v.x + r[7] * v.y + r[8] * v.z};
}
Rot mul(const Rot& a, const Rot& b) {
    Rot c{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) c[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
    return c;
}
// Rotation by `angle` about the coordinate axis `axis` (0 x, 1 y, 2 z).
Rot axisRotation(int axis, double angle) {
    const double c = std::cos(angle), s = std::sin(angle);
    if (axis == 0) return {1, 0, 0, 0, c, -s, 0, s, c};
    if (axis == 1) return {c, 0, s, 0, 1, 0, -s, 0, c};
    return {c, -s, 0, s, c, 0, 0, 0, 1};
}

// The rotation of Euler angles `a` in the order `order` (e.g. "zxz"),
// intrinsic: R = R1(a0) R2(a1) R3(a2).
Rot eulerRotation(const std::string& order, const double (&a)[3]) {
    int ax[3];
    for (int i = 0; i < 3; ++i) ax[i] = order[static_cast<std::size_t>(i)] - 'x';
    return mul(mul(axisRotation(ax[0], a[0]), axisRotation(ax[1], a[1])), axisRotation(ax[2], a[2]));
}

DVec fromA(const LumpedPointState::V& v) { return {v[0], v[1], v[2]}; }
LumpedPointState::V toA(const DVec& v) { return {v.x, v.y, v.z}; }

std::string fmt(double x, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, x);
    return buf;
}
std::string fmtVec(const DVec& v, int p) { return fmt(v.x, p) + " " + fmt(v.y, p) + " " + fmt(v.z, p); }

// The face centre as OpenFOAM's face::centre (the triangles about the
// point average, weighted by their area magnitudes).
DVec faceCentre(const PolyMesh& mesh, label f, const std::vector<Vec3>& pts) {
    const label* v = mesh.face(f);
    const label n = mesh.faceSize(f);
    if (n == 3) {
        return (1.0 / 3.0) * (toD(pts[v[0]]) + toD(pts[v[1]]) + toD(pts[v[2]]));
    }
    DVec c{};
    for (label k = 0; k < n; ++k) c = c + toD(pts[v[k]]);
    c = (1.0 / static_cast<double>(n)) * c;
    double sumA = 0;
    DVec sumAc{};
    for (label k = 0; k < n; ++k) {
        const DVec a = toD(pts[v[k]]), b = toD(pts[v[(k + 1) % n]]);
        const double area = std::sqrt(dotD(crossD(b - a, c - a), crossD(b - a, c - a)));
        sumA += area;
        sumAc = sumAc + area * (a + b + c);
    }
    if (sumA > 1e-300) return (1.0 / (3.0 * sumA)) * sumAc;
    return c;
}

}  // namespace

struct LumpedPointMovement::Impl {
    std::ostream& log;
    int precision = 6;
    // The structure.
    DVec axis{0, 0, 1};
    std::vector<double> locations;
    double division = 0;
    double relax = 1;
    DVec centre{};
    std::vector<double> thresholds;
    std::vector<std::vector<label>> zones;  // mesh faces of each zone
    // forces
    std::string pName = "p";
    double pRef = 0, rhoRef = 1;
    // communication
    std::string commsDir, inputName, outputName, logName;
    bool plainInput = false, plainOutput = false;
    double waitInterval = 1, timeOut = 100;
    bool slaveFirst = false, logOn = false;
    std::array<double, 3> scaleIn{-1, -1, -1}, scaleOut{-1, -1, -1};  // length, force, moment
    bool initialized = false;
    // The state: lumped point positions and Euler angles.
    std::vector<DVec> points, angles;
    std::string order = "zxz";
    bool degrees = false;
    std::vector<Rot> rotations;
    LumpedPointState st, st0;

    explicit Impl(std::ostream& l) : log(l) {}

    std::string file(const std::string& name) const { return commsDir + "/" + name; }
    std::string lockFile() const { return file("OpenFOAM.lock"); }

    // threshold(): the zone of a position along the axis.
    std::size_t zoneOf(double pos) const {
        for (std::size_t i = 0; i < thresholds.size(); ++i)
            if (pos < thresholds[i]) return i;
        return thresholds.size() - 1;
    }

    void computeRotations() {
        rotations.resize(angles.size());
        for (std::size_t k = 0; k < angles.size(); ++k) {
            double a[3] = {angles[k].x, angles[k].y, angles[k].z};
            if (degrees)
                for (double& v : a) v *= M_PI / 180.0;
            rotations[k] = eulerRotation(order, a);
        }
        // The public copy of the state.
        st.points.clear();
        st.angles.clear();
        for (const DVec& v : points) st.points.push_back(toA(v));
        for (const DVec& v : angles) st.angles.push_back(toA(v));
        st.order = order;
        st.degrees = degrees;
    }

    // Displacements of points0[pts[i]] with the lumped points `lp` and their
    // rotations `rot`.
    std::vector<Vec3> displace(const std::vector<DVec>& lp, const std::vector<Rot>& rots,
                               const std::vector<Vec3>& points0, const std::vector<label>& pts) const;

    // Linear interpolation weights along the locations (one point below
    // the first location and from the last one on).
    void weights(double t, std::size_t& i0, std::size_t& i1, double& w0, double& w1, bool& single) const {
        const std::size_t n = locations.size();
        // The last location strictly below t (-1 if none).
        long lower = -1;
        for (std::size_t i = 0; i < n; ++i)
            if (locations[i] < t) lower = static_cast<long>(i);
        if (lower < 0 || lower == static_cast<long>(n) - 1) {
            single = true;
            i0 = i1 = lower < 0 ? 0 : n - 1;
            w0 = 1;
            w1 = 0;
            return;
        }
        single = false;
        i0 = static_cast<std::size_t>(lower);
        i1 = i0 + 1;
        w0 = (locations[i1] - t) / (locations[i1] - locations[i0]);
        w1 = 1.0 - w0;
    }

    void readState(const std::string& text, const std::string& where) {
        const std::vector<DVec> prevPoints = points, prevAngles = angles;
        const bool prevDegrees = degrees;
        if (plainInput) {
            std::istringstream is(text);
            std::string line;
            do {
                if (!std::getline(is, line)) break;
            } while (line.empty() || line[0] == '#');
            long count = 0;
            {
                std::istringstream ls(line);
                ls >> count;
            }
            points.assign(static_cast<std::size_t>(std::max(0L, count)), DVec{});
            angles.assign(points.size(), DVec{});
            for (std::size_t i = 0; i < points.size(); ++i) {
                if (!std::getline(is, line))
                    throw std::runtime_error(where + ": expected " + std::to_string(count) + " lines");
                std::istringstream ls(line);
                ls >> points[i].x >> points[i].y >> points[i].z >> angles[i].x >> angles[i].y >> angles[i].z;
            }
            order = "zxz";
            degrees = false;
        } else {
            const io::Dictionary d = io::parseDictionary(text, where);
            const std::vector<Vec3> p = d.get<std::vector<Vec3>>("points");
            const std::vector<Vec3> a = d.get<std::vector<Vec3>>("angles");
            points.clear();
            angles.clear();
            for (const Vec3& v : p) points.push_back(toD(v));
            for (const Vec3& v : a) angles.push_back(toD(v));
            order = d.found("order") ? d.get<std::string>("order") : std::string("zxz");
            static const char* const kOrders[] = {"xzx", "xyx", "yxy", "yzy", "zyz", "zxz",
                                                  "xzy", "xyz", "yxz", "yzx", "zyx", "zxy"};
            if (std::find_if(std::begin(kOrders), std::end(kOrders), [&](const char* o) { return order == o; }) ==
                std::end(kOrders))
                throw std::runtime_error(where + ": order " + order + " is not an Euler order");
            degrees = d.found("degrees") ? d.get<bool>("degrees") : false;
        }
        if (points.size() != locations.size() || angles.size() != points.size()) {
            throw std::runtime_error(where + ": " + std::to_string(points.size()) + " points and " +
                                     std::to_string(angles.size()) + " angles for " + std::to_string(locations.size()) +
                                     " lumped points");
        }
        if (scaleIn[0] > 0)
            for (DVec& v : points) v = scaleIn[0] * v;
        // Relaxation against the previous state (angles converted to its
        // units first).
        double convert = 1;
        if (degrees != prevDegrees) convert = prevDegrees ? M_PI / 180.0 : 180.0 / M_PI;
        for (std::size_t i = 0; i < points.size(); ++i) {
            points[i] = prevPoints[i] + relax * (points[i] - prevPoints[i]);
            const DVec pa = convert * prevAngles[i];
            angles[i] = pa + relax * (angles[i] - pa);
        }
        computeRotations();
    }

    void writeForces(std::ostream& os, bool plain, const std::vector<DVec>& forces, const std::vector<DVec>& moments,
                     const std::string& timeLine) const {
        const int p = precision;
        if (plain) {
            os << "########\n# " << timeLine << "\n# size=" << locations.size()
               << "\n# columns (points) (forces) (moments)\n";
            double sl = scaleOut[0], sf = scaleOut[1], sm = scaleOut[2];
            const bool report = sl > 0 || sf > 0 || sm > 0;
            if (!(sl > 0)) sl = 1;
            if (!(sf > 0)) sf = 1;
            if (!(sm > 0)) sm = 1;
            if (report)
                os << "# scaling points=" << fmt(sl, p) << " forces=" << fmt(sf, p) << " moments=" << fmt(sm, p)
                   << "\n";
            os << "########\n";
            for (std::size_t i = 0; i < locations.size(); ++i) {
                os << fmtVec(sl * (locations[i] * axis), p) << ' ' << fmtVec(sf * forces[i], p) << ' '
                   << fmtVec(sm * moments[i], p) << "\n";
            }
            return;
        }
        os << "////////\n// " << timeLine << "\n\n";
        const auto list = [&](const char* header, const std::vector<DVec>& v) {
            os << header << "\n" << v.size() << "\n(\n";
            for (const DVec& x : v) os << "(" << fmtVec(x, p) << ")\n";
            os << ");\n\n";
        };
        std::vector<DVec> pts;
        for (double l : locations) pts.push_back(l * axis);
        list("points", pts);
        list("forces", forces);
        list("moments", moments);
    }
};

LumpedPointMovement::LumpedPointMovement(const io::Case& c, const PolyMesh& mesh, const std::vector<label>& patchIds,
                                         const std::vector<Vec3>& points0, std::ostream& log)
    : impl_(std::make_unique<Impl>(log)) {
    Impl& m = *impl_;
    if (parallel::nRanks() > 1)
        io::refuse("lumpedPointMotion", "lumpedPointDisplacement in a decomposed run is not supported yet");
    m.precision = std::max(1, c.control().writePrecision);
    const std::string path = c.dir() + "/system/lumpedPointMovement";
    const io::Dictionary dict = io::readDictionary(path, c.parseOptions());
    io::notices().watch(dict, "system/lumpedPointMovement", {{"communication/debugTable", io::UnreadLevel::silent}});
    {
        const std::vector<double> a = dict.get<std::vector<double>>("axis");
        if (a.size() != 3) throw std::runtime_error(path + ": axis must be a vector");
        m.axis = {a[0], a[1], a[2]};
    }
    if (dict.readIfPresent("division", m.division)) m.division = std::clamp(m.division, 0.0, 1.0);
    dict.readIfPresent("relax", m.relax);
    m.locations = dict.get<std::vector<double>>("locations");
    if (m.locations.empty()) throw std::runtime_error(path + ": locations is empty");
    const std::string scheme = dict.getOrDefault<std::string>("interpolationScheme", "linear");
    if (scheme != "linear")
        io::refuse("lumpedPointMotion", path + ": interpolationScheme " + scheme + " (linear is supported)");
    std::vector<double> centre;
    const bool autoCentre = !dict.readIfPresent("centre", centre);
    if (!autoCentre) {
        if (centre.size() != 3) throw std::runtime_error(path + ": centre must be a vector");
        m.centre = {centre[0], centre[1], centre[2]};
    }
    if (const io::Dictionary* f = dict.findDict("forces")) {
        m.pName = f->getOrDefault<std::string>("p", "p");
        m.pRef = f->getOrDefault<double>("pRef", 0.0);
        m.rhoRef = f->getOrDefault<double>("rhoRef", 1.0);
    }
    const io::Dictionary& comm = dict.subDict("communication");
    m.commsDir = comm.get<std::string>("commsDir");
    for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
        const std::size_t i = m.commsDir.find(var);
        if (i != std::string::npos) m.commsDir.replace(i, std::string(var).size(), c.dir());
    }
    m.commsDir = fsys::absolute(m.commsDir).lexically_normal().string();
    m.slaveFirst = comm.getOrDefault<bool>("initByExternal", false);
    m.waitInterval = static_cast<double>(comm.getOrDefault<label>("waitInterval", 1));
    if (m.waitInterval <= 0) m.waitInterval = 1;
    m.timeOut = static_cast<double>(comm.getOrDefault<label>("timeOut", static_cast<label>(100 * m.waitInterval)));
    m.logOn = comm.getOrDefault<bool>("log", false);
    m.inputName = comm.get<std::string>("inputName");
    m.outputName = comm.get<std::string>("outputName");
    m.logName = comm.getOrDefault<std::string>("logName", "movement.log");
    const auto format = [&](const char* key) {
        const std::string f = comm.get<std::string>(key);
        if (f != "plain" && f != "dictionary")
            throw std::runtime_error(path + ": communication/" + key + " " + f + " (plain or dictionary)");
        return f == "plain";
    };
    m.plainInput = format("inputFormat");
    m.plainOutput = format("outputFormat");
    const char* const kScale[3] = {"length", "force", "moment"};
    if (const io::Dictionary* s = comm.findDict("scaleInput"))
        for (int i = 0; i < 3; ++i)
            if (s->readIfPresent(kScale[i], m.scaleIn[static_cast<std::size_t>(i)]) && !(m.scaleIn[i] > 0))
                m.scaleIn[static_cast<std::size_t>(i)] = -1;
    if (const io::Dictionary* s = comm.findDict("scaleOutput"))
        for (int i = 0; i < 3; ++i)
            if (s->readIfPresent(kScale[i], m.scaleOut[static_cast<std::size_t>(i)]) && !(m.scaleOut[i] > 0))
                m.scaleOut[static_cast<std::size_t>(i)] = -1;
    if (parallel::master()) fsys::create_directories(m.commsDir);

    // Initial state: the locations along the axis, no rotation.
    for (double l : m.locations) {
        m.points.push_back(l * m.axis);
        m.angles.push_back(DVec{});
    }
    m.computeRotations();
    m.st0 = m.st;
    m.thresholds = m.locations;
    for (std::size_t i = 1; i < m.thresholds.size(); ++i)
        m.thresholds[i - 1] = m.locations[i - 1] + m.division * (m.locations[i] - m.locations[i - 1]);

    // Bounding box of the patch points (initial positions) and the centre.
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    std::vector<char> seen(points0.size(), 0);
    for (label pi : patchIds) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                if (seen[static_cast<std::size_t>(v[k])]) continue;
                seen[static_cast<std::size_t>(v[k])] = 1;
                const DVec q = toD(points0[static_cast<std::size_t>(v[k])]);
                const double x[3] = {q.x, q.y, q.z};
                for (int d = 0; d < 3; ++d) lo[d] = std::min(lo[d], x[d]), hi[d] = std::max(hi[d], x[d]);
            }
        }
    }
    for (int d = 0; d < 3; ++d) {
        lo[d] = static_cast<double>(parallel::min(static_cast<scalar>(lo[d])));
        hi[d] = static_cast<double>(parallel::max(static_cast<scalar>(hi[d])));
    }
    if (autoCentre) {
        m.centre = {0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])};
        m.centre = m.centre - dotD(m.centre, m.axis) * m.axis;
    }

    // Zones: the patch faces by the position of their (initial) centre.
    m.zones.assign(m.thresholds.size(), {});
    std::vector<std::pair<label, std::size_t>> faces;
    for (label pi : patchIds) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
        for (label f = p.start; f < p.start + p.size; ++f)
            faces.emplace_back(f, m.zoneOf(dotD(faceCentre(mesh, f, points0), m.axis)));
    }
    std::sort(faces.begin(), faces.end());
    for (const auto& [f, z] : faces) m.zones[z].push_back(f);
}

LumpedPointMovement::~LumpedPointMovement() = default;

std::string LumpedPointMovement::description() const {
    return "lumpedPointDisplacement (" + std::to_string(impl_->locations.size()) + " lumped points)";
}

void LumpedPointMovement::exchange(const PolyMesh& mesh, functionObjects::Host* host) {
    Impl& m = *impl_;
    const bool master = parallel::master();
    if (m.initialized || !m.slaveFirst) {
        // Forces and moments on the zones (pressure on the current faces).
        const std::size_t nz = m.zones.size();
        std::vector<double> sums(6 * nz, 0.0);
        const fv::volScalarField* p = host ? host->findScalarField(m.pName) : nullptr;
        if (p) {
            std::vector<label> patchOf(static_cast<std::size_t>(mesh.nFaces() - mesh.nInternalFaces()), -1);
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& pp = mesh.patches[pi];
                for (label f = pp.start; f < pp.start + pp.size; ++f)
                    patchOf[static_cast<std::size_t>(f - mesh.nInternalFaces())] = static_cast<label>(pi);
            }
            const std::vector<scalar> pb = p->boundary().toHost();
            const auto pFace = [&](label f) {
                const label pi = patchOf[static_cast<std::size_t>(f - mesh.nInternalFaces())];
                const fv::PatchField<scalar>& pf = p->patchField(pi);
                const label k = f - mesh.patches[static_cast<std::size_t>(pi)].start;
                return static_cast<double>(pb[static_cast<std::size_t>(pf.boundaryStart() + k)]);
            };
            std::vector<LumpedPointState::V> F, M;
            forcesAndMoments(mesh, pFace, !host->compressible(), F, M);
            for (std::size_t z = 0; z < nz; ++z)
                for (int j = 0; j < 3; ++j) {
                    sums[6 * z + static_cast<std::size_t>(j)] = F[z][static_cast<std::size_t>(j)];
                    sums[6 * z + 3 + static_cast<std::size_t>(j)] = M[z][static_cast<std::size_t>(j)];
                }
        } else {
            m.log << "no pressure\n";
        }
        if (parallel::nRanks() > 1) {
            std::vector<scalar> s(sums.begin(), sums.end());
            parallel::sum(s.data(), static_cast<int>(s.size()));
            for (std::size_t i = 0; i < s.size(); ++i) sums[i] = static_cast<double>(s[i]);
        }
        std::vector<DVec> forces(nz), moments(nz);
        for (std::size_t z = 0; z < nz; ++z) {
            forces[z] = {sums[6 * z], sums[6 * z + 1], sums[6 * z + 2]};
            moments[z] = {sums[6 * z + 3], sums[6 * z + 4], sums[6 * z + 5]};
        }
        if (master) {
            std::string timeLine;
            if (host) {
                timeLine =
                    "Time index=" + std::to_string(host->timeIndex()) + " value=" + fmt(host->time(), m.precision);
            }
            {
                std::ofstream os(m.file(m.outputName));
                m.writeForces(os, m.plainOutput, forces, moments, timeLine);
            }
            {
                std::ofstream os(m.file(m.logName), std::ios::app);
                m.writeForces(os, true, forces, moments, timeLine);
            }
            // Hand over to the external program.
            if (m.logOn) m.log << "externalFileCoupler: removing lock file\n";
            std::error_code ec;
            fsys::remove(m.lockFile(), ec);
        }
    } else if (master) {
        std::error_code ec;
        fsys::remove(m.lockFile(), ec);
    }
    m.initialized = true;

    // Wait for the external program (the lock file again), then read the
    // new state.
    std::string action, state;
    if (master) {
        if (m.logOn) m.log << "externalFileCoupler: waiting for lock file to appear \"" << m.lockFile() << "\"\n";
        const auto t0 = std::chrono::steady_clock::now();
        const double poll = std::min(m.waitInterval, 0.02);
        while (!fsys::exists(m.lockFile())) {
            const double waited = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (waited > m.timeOut + m.waitInterval)
                throw std::runtime_error("lumpedPointMovement: wait time for the lock file " + m.lockFile() +
                                         " exceeded the timeOut of " + fmt(m.timeOut, 6) + " s");
            std::this_thread::sleep_for(std::chrono::duration<double>(poll));
        }
        if (m.logOn) m.log << "externalFileCoupler: found lock file \"" << m.lockFile() << "\"\n";
        std::ifstream in(m.lockFile());
        std::stringstream ss;
        ss << in.rdbuf();
        action = ss.str();
        const std::string input = m.file(m.inputName);
        std::ifstream is(input);
        if (!is) throw std::runtime_error("lumpedPointMovement: cannot read " + input);
        std::stringstream st;
        st << is.rdbuf();
        state = st.str();
    }
    parallel::broadcast(action);
    parallel::broadcast(state);
    m.readState(state, m.file(m.inputName));

    // A stop asked for in the lock file ("done" is the end time: no change).
    if (host && action.find("done") == std::string::npos) {
        const std::size_t eq = action.find('=');
        if (eq != std::string::npos) {
            std::string w;
            for (char ch : action.substr(eq + 1))
                if (!std::isspace(static_cast<unsigned char>(ch)) && ch != ';' && ch != '"') w += ch;
            if (w == "writeNow")
                host->requestStop(functionObjects::Host::StopAt::writeNow);
            else if (w == "noWriteNow")
                host->requestStop(functionObjects::Host::StopAt::noWriteNow);
            else if (w == "nextWrite")
                host->requestStop(functionObjects::Host::StopAt::nextWrite);
        }
    }
}

std::vector<Vec3> LumpedPointMovement::Impl::displace(const std::vector<DVec>& lp, const std::vector<Rot>& rots,
                                                      const std::vector<Vec3>& points0,
                                                      const std::vector<label>& pts) const {
    std::vector<Vec3> out(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const DVec p0 = toD(points0[static_cast<std::size_t>(pts[i])]);
        double where = dotD(p0, axis);
        std::size_t i0 = 0, i1 = 0;
        double w0 = 1, w1 = 0;
        bool single = false;
        weights(where, i0, i1, w0, w1, single);
        DVec origin = w0 * lp[i0];
        Rot rot{};
        for (int k = 0; k < 9; ++k) rot[static_cast<std::size_t>(k)] = w0 * rots[i0][static_cast<std::size_t>(k)];
        if (!single) {
            origin = origin + w1 * lp[i1];
            for (int k = 0; k < 9; ++k) rot[static_cast<std::size_t>(k)] += w1 * rots[i1][static_cast<std::size_t>(k)];
        } else {
            where = locations[i0];
        }
        const DVec local = (p0 - where * axis) - centre;
        out[i] = toV(((rotApply(rot, local) + origin) + centre) - p0);
    }
    return out;
}

std::vector<Vec3> LumpedPointMovement::displacements(const std::vector<Vec3>& points0,
                                                     const std::vector<label>& points) const {
    return impl_->displace(impl_->points, impl_->rotations, points0, points);
}

std::vector<Vec3> LumpedPointMovement::displacements(const LumpedPointState& s, const std::vector<Vec3>& points0,
                                                     const std::vector<label>& points) const {
    const Impl& m = *impl_;
    if (s.points.size() != m.locations.size() || s.angles.size() != s.points.size())
        throw std::runtime_error("lumpedPointMovement: a state of " + std::to_string(s.points.size()) + " points for " +
                                 std::to_string(m.locations.size()) + " lumped points");
    std::vector<DVec> lp;
    for (const auto& v : s.points) lp.push_back(fromA(v));
    return m.displace(lp, s.rotations(), points0, points);
}

const LumpedPointState& LumpedPointMovement::state0() const { return impl_->st0; }
const LumpedPointState& LumpedPointMovement::state() const { return impl_->st; }
LumpedPointState::V LumpedPointMovement::axis() const { return toA(impl_->axis); }
double LumpedPointMovement::relax() const { return impl_->relax; }
const std::vector<std::vector<label>>& LumpedPointMovement::zones() const { return impl_->zones; }
std::string LumpedPointMovement::commsDir() const { return impl_->commsDir; }
std::string LumpedPointMovement::inputFile() const { return impl_->file(impl_->inputName); }
bool LumpedPointMovement::plainInput() const { return impl_->plainInput; }
double LumpedPointMovement::waitInterval() const { return impl_->waitInterval; }
int LumpedPointMovement::precision() const { return impl_->precision; }

void LumpedPointMovement::forcesAndMoments(const PolyMesh& mesh, const std::function<double(label)>& pFace,
                                           bool kinematic, std::vector<LumpedPointState::V>& forces,
                                           std::vector<LumpedPointState::V>& moments) const {
    const Impl& m = *impl_;
    const double rhoRef = kinematic ? m.rhoRef : 1.0;
    const double pRef = m.pRef / rhoRef;
    forces.assign(m.zones.size(), {0, 0, 0});
    moments.assign(m.zones.size(), {0, 0, 0});
    for (std::size_t z = 0; z < m.zones.size(); ++z) {
        DVec F{}, M{};
        for (const label f : m.zones[z]) {
            Vec3 cf, sf;
            faceCentreAndArea(mesh, f, cf, sf);
            const DVec force = (pFace(f) - pRef) * (rhoRef * toD(sf));
            F = F + force;
            const DVec lever = (toD(cf) - m.centre) - m.points[z];
            M = M + crossD(lever, force);
        }
        forces[z] = toA(F);
        moments[z] = toA(M);
    }
}

void LumpedPointState::relax(double alpha, const LumpedPointState& prev) {
    if (prev.points.size() != points.size() || prev.angles.size() != angles.size())
        throw std::runtime_error("lumpedPointState: relaxing against a state of another size");
    double convert = 1;
    if (degrees != prev.degrees) convert = prev.degrees ? M_PI / 180.0 : 180.0 / M_PI;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const DVec p = fromA(prev.points[i]);
        points[i] = toA(p + alpha * (fromA(points[i]) - p));
    }
    for (std::size_t i = 0; i < angles.size(); ++i) {
        const DVec pa = convert * fromA(prev.angles[i]);
        angles[i] = toA(pa + alpha * (fromA(angles[i]) - pa));
    }
}

std::vector<std::array<double, 9>> LumpedPointState::rotations() const {
    std::vector<std::array<double, 9>> r(angles.size());
    for (std::size_t k = 0; k < angles.size(); ++k) {
        double a[3] = {angles[k][0], angles[k][1], angles[k][2]};
        if (degrees)
            for (double& v : a) v *= M_PI / 180.0;
        r[k] = eulerRotation(order, a);
    }
    return r;
}

namespace {

// An OpenFOAM List<vector> as Ostream writes it: N{v} when uniform (two or
// more), N(..) up to ten entries, else one entry per line.
void writeVectorList(std::ostream& os, const std::vector<LumpedPointState::V>& v, int p) {
    const auto one = [&](const LumpedPointState::V& x) { return "(" + fmtVec(fromA(x), p) + ")"; };
    bool uniform = v.size() > 1;
    for (std::size_t i = 1; uniform && i < v.size(); ++i) uniform = v[i] == v[0];
    if (uniform) {
        os << v.size() << "{" << one(v[0]) << "}";
    } else if (v.size() <= 10) {
        os << v.size() << "(";
        for (std::size_t i = 0; i < v.size(); ++i) os << (i ? " " : "") << one(v[i]);
        os << ")";
    } else {
        os << "\n" << v.size() << "\n(\n";
        for (const auto& x : v) os << one(x) << "\n";
        os << ")\n";
    }
}

std::string keyword(const std::string& k) { return k + std::string(k.size() < 15 ? 16 - k.size() : 1, ' '); }

}  // namespace

void LumpedPointState::write(std::ostream& os, bool plain, int precision, const double* time) const {
    const int p = precision;
    if (plain) {
        os << "# input for OpenFOAM\n# N, points, angles\n" << points.size() << "\n";
        for (std::size_t i = 0; i < points.size(); ++i) {
            os << fmt(points[i][0], p) << ' ' << fmt(points[i][1], p) << ' ' << fmt(points[i][2], p);
            if (i < angles.size())
                os << ' ' << fmt(angles[i][0], p) << ' ' << fmt(angles[i][1], p) << ' ' << fmt(angles[i][2], p) << "\n";
            else
                os << " 0 0 0\n";
        }
        return;
    }
    if (time) os << keyword("time") << fmt(*time, p) << ";\n";
    os << keyword("points");
    writeVectorList(os, points, p);
    os << ";\n" << keyword("angles");
    writeVectorList(os, angles, p);
    os << ";\n";
    if (order != "zxz") os << keyword("order") << order << ";\n";
    if (degrees) os << keyword("degrees") << "true;\n";
}

LumpedPointState LumpedPointState::fromDict(const io::Dictionary& d, const std::string& where) {
    LumpedPointState s;
    for (const Vec3& v : d.get<std::vector<Vec3>>("points")) s.points.push_back(toA(toD(v)));
    for (const Vec3& v : d.get<std::vector<Vec3>>("angles")) s.angles.push_back(toA(toD(v)));
    s.order = d.found("order") ? d.get<std::string>("order") : std::string("zxz");
    static const char* const kOrders[] = {"xzx", "xyx", "yxy", "yzy", "zyz", "zxz",
                                          "xzy", "xyz", "yxz", "yzx", "zyx", "zxy"};
    if (std::find_if(std::begin(kOrders), std::end(kOrders), [&](const char* o) { return s.order == o; }) ==
        std::end(kOrders))
        throw std::runtime_error(where + ": order " + s.order + " is not an Euler order");
    s.degrees = d.found("degrees") ? d.get<bool>("degrees") : false;
    return s;
}

}  // namespace vela::solvers
