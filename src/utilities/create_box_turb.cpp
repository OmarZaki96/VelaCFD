// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createBoxTurb`: OpenFOAM v1912's createBoxTurb. A box of isotropic
// turbulence from an energy spectrum (Saad et al., AIAA J. 55, 2017): nModes
// equidistant wave numbers between 2 pi/min(L) and pi/min(delta); per mode
// a random wave direction, a random direction for the mode's (discrete,
// divergence-free) velocity and a random phase, all drawn from OpenFOAM's
// Random(1234) stream:
//
//     U += 2 sqrt(E(kappa) dKappa) cos(kappa khat.C + psi) sigmahat
//
// with the same expression order, so the values are OpenFOAM's to the last
// bit on the same cell centres. Writes U, k = |U|^2/2 and div(U) (Gauss
// linear) to the start time. -createBlockMesh writes the box mesh with three
// cyclic pairs instead (blockMesh's mesh of one hex block, identical).
//
// v1912 quirks kept:
// - The wave directions use globalPosition/globalSample01 (drawn on the
//   master only and sent to all), the phase uses position (drawn on every
//   process): in a parallel run the other processes draw only phases from
//   their own Random(1234), so their phases are not the master's.
// - U's boundary values stay zero (no correctBoundaryConditions): written
//   so on calculated and processor patches, and the processor faces
//   interpolate with a zero neighbour value in div(U).
// - div(U) keeps fvc::div's patch types: extrapolatedCalculated (patch
//   internal values), cyclic, processor (the neighbour cells' values).
#include "vela/utilities/create_box_turb.hpp"

#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/block_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "createBoxTurb";
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2 * kPi;

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

struct V {
    double x = 0, y = 0, z = 0;
    double operator[](int i) const { return i == 0 ? x : i == 1 ? y : z; }
    double& operator[](int i) { return i == 0 ? x : i == 1 ? y : z; }
};
double dotV(const V& a, const V& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V toV(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }

std::string num(double v, int precision) {
    std::ostringstream os;
    os.precision(precision);
    os << v;
    return os.str();
}

// One wave mode as the master process draws it.
struct Mode {
    double kappa = 0, q = 0, psi = 0;
    V kHat, sigmaHat;
};

V randomUnitVector(lagrangian::CloudRandom& rnd) {
    const double t = -1 + rnd.sample01() * (1 - -1);
    const double phim = rnd.sample01() * kTwoPi;
    const double thetam = std::acos(t);
    return {std::sin(thetam * std::cos(phim)), std::sin(thetam * std::sin(phim)), std::cos(thetam)};
}

// A processor's mesh and fields.
struct Part {
    fs::path dir;
    std::string time;
    PolyMesh mesh;
    std::vector<io::PatchInfo> patchInfo;
    MeshGeometry geo;
    std::vector<V> U;
    std::vector<double> k, divU;
    std::vector<double> procWeight;  // per boundary face of processor patches
    std::vector<std::vector<double>> patchDiv;  // div(U) boundary values per patch
};

// A field's internalField as GeometricField writes it: "uniform X", or
// "nonuniform List<T> " then the list on its own lines and ';' on the next.
std::string internalText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& wo) {
    if (!v.empty() && allSame(v, nc)) return entryText(v, nc, type, wo) + ";\n";
    std::string s = "nonuniform List<";
    s += type;
    s += "> \n";
    io::appendScalarList(s, v.data(), v.size() / static_cast<std::size_t>(nc), nc, wo);
    // ASCII: ')' and ';' on lines of their own; binary: ");".
    if (wo.binary) {
        while (!s.empty() && s.back() == '\n') s.pop_back();
    } else if (s.back() != '\n') {
        s += '\n';
    }
    return s + ";\n";
}

std::string fieldHeader(const char* cls, const std::string& time, const std::string& name, const char* dims,
                        const io::WriteOptions& wo) {
    std::string s = io::fileHeader(cls, time, name, wo);
    // OpenFOAM writes the arch line in binary headers only, after the class.
    const std::size_t a = s.find("    arch ");
    if (a != std::string::npos) {
        const std::string archLine = s.substr(a, s.find('\n', a) + 1 - a);
        s.erase(a, archLine.size());
        if (wo.binary) {
            const std::size_t c = s.find("    class ");
            if (c != std::string::npos) s.insert(s.find('\n', c) + 1, archLine);
        }
    }
    // DimensionedField::writeData: the dimensions entry, then two new lines.
    s += "dimensions      ";
    s += dims;
    s += ";\n\n\n";
    return s;
}

void writeCreateBlockMesh(const std::string& caseDir, const V& L, const std::array<long, 3>& N) {
    std::cout << "Creating block\nCreating cells\nCreating boundary faces\nCreating patch dictionaries\n"
                 "Creating polyMesh\nWriting polyMesh\n\nEnd\n\n";
    // blockMesh of one hex block with the six faces as cyclic pairs (the
    // mesh OpenFOAM builds from the same block) in a scratch case.
    const fs::path tmp = fs::temp_directory_path() /
                         ("vela-createBoxTurb-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directories(tmp / "system");
    fs::create_directories(tmp / "constant");
    fs::copy_file(fs::path(caseDir) / "system" / "controlDict", tmp / "system" / "controlDict");
    auto g = [](double v) {
        std::ostringstream os;
        os.precision(17);
        os << v;
        return os.str();
    };
    const std::string X = g(L.x), Y = g(L.y), Z = g(L.z);
    std::ostringstream d;
    d << "FoamFile{version 2.0;format ascii;class dictionary;object blockMeshDict;}\n"
      << "vertices ( (0 0 0) (" << X << " 0 0) (" << X << " " << Y << " 0) (0 " << Y << " 0) (0 0 " << Z << ") (" << X
      << " 0 " << Z << ") (" << X << " " << Y << " " << Z << ") (0 " << Y << " " << Z << ") );\n"
      << "blocks ( hex (0 1 2 3 4 5 6 7) (" << N[0] << " " << N[1] << " " << N[2] << ") simpleGrading (1 1 1) );\n"
      << "boundary (\n"
      << " patch0 { type cyclic; neighbourPatch patch1; faces ((0 4 7 3)); }\n"
      << " patch1 { type cyclic; neighbourPatch patch0; faces ((1 2 6 5)); }\n"
      << " patch2 { type cyclic; neighbourPatch patch3; faces ((0 1 5 4)); }\n"
      << " patch3 { type cyclic; neighbourPatch patch2; faces ((3 7 6 2)); }\n"
      << " patch4 { type cyclic; neighbourPatch patch5; faces ((0 3 2 1)); }\n"
      << " patch5 { type cyclic; neighbourPatch patch4; faces ((4 5 6 7)); }\n);\n";
    { std::ofstream(tmp / "system" / "blockMeshDict") << d.str(); }
    std::ostringstream sink;
    std::streambuf* old = std::cout.rdbuf(sink.rdbuf());
    int rc = 0;
    try {
        rc = runBlockMesh({"-case", tmp.string()});
    } catch (...) {
        std::cout.rdbuf(old);
        throw;
    }
    std::cout.rdbuf(old);
    if (rc != 0) {
        std::error_code ec;
        fs::remove_all(tmp, ec);
        fatal("creating the block mesh failed");
    }
    const fs::path out = fs::path(caseDir) / "constant" / "polyMesh";
    fs::create_directories(out);
    for (const char* f : {"points", "faces", "owner", "neighbour", "boundary"}) {
        for (const std::string suffix : {"", ".gz"}) {
            const fs::path src = tmp / "constant" / "polyMesh" / (std::string(f) + suffix);
            if (!fs::exists(src)) continue;
            std::error_code ec;
            fs::remove(out / f, ec);
            fs::remove(out / (std::string(f) + ".gz"), ec);
            fs::copy_file(src, out / (std::string(f) + suffix), fs::copy_options::overwrite_existing);
        }
    }
    std::error_code ec;
    fs::remove_all(tmp, ec);
    // polyMesh::write keeps writePrecision for the points (blockMesh raises
    // it to 10 digits).
    const io::ControlDict control = io::readControlDict(caseDir);
    io::WriteOptions wo = control.writeOptions();
    if (!wo.binary) {
        bool gz = false;
        const fs::path pts = out / "points";
        std::vector<Vec3> p = io::readPoints(fs::exists(pts) ? pts.string() : pts.string() + ".gz", &gz);
        wo.pointsMinPrecision = 0;
        fs::remove(out / "points", ec);
        fs::remove(out / "points.gz", ec);
        io::writePoints(p, out.string(), "constant/polyMesh", wo);
    }
}

}  // namespace

int runCreateBoxTurb(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        bool createBlockMesh = false, parallel = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-createBlockMesh") {
                createBlockMesh = true;
            } else if (s == "-parallel") {
                parallel = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createBoxTurb [-case <dir>] [-createBlockMesh] [-parallel]\n"
                             "Create a box of isotropic turbulence from constant/createBoxTurbDict, as\n"
                             "OpenFOAM's createBoxTurb does (-parallel: every processor directory).\n";
                return 0;
            } else {
                io::refuse(kTool, s + " is not supported");
            }
        }
        if (parallel && createBlockMesh) io::refuse(kTool, "-createBlockMesh with -parallel");
        const auto cpu0 = std::clock();
        const auto wall0 = std::chrono::steady_clock::now();
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const int prec = wo.precision > 0 ? wo.precision : 6;
        std::cout << "Create time\n\n";

        io::ParseOptions popts;
        const io::Dictionary dict =
            io::readDictionary((fs::path(caseDir) / "constant" / "createBoxTurbDict").string(), popts);
        const V L = toV(dict.get<Vec3>("L"));
        const Vec3 Nv = dict.get<Vec3>("N");
        const std::array<long, 3> N = {std::lround(double(Nv.x)), std::lround(double(Nv.y)), std::lround(double(Nv.z))};
#ifdef VELA_SINGLE_PRECISION
        // The spectrum is evaluated in double precision, as in OpenFOAM.
        io::refuse(kTool, "single-precision builds (VELA_SINGLE_PRECISION); use a double-precision build");
#endif
        const auto Ek = fv::Function1<scalar>::New("Ek", dict);
        const long nModes = dict.get<label>("nModes");
        const V delta{L.x / double(N[0]), L.y / double(N[1]), L.z / double(N[2])};

        if (createBlockMesh) {
            writeCreateBlockMesh(caseDir, L, N);
            return 0;
        }

        // The cases: the case itself, or every processor directory.
        std::vector<Part> parts;
        if (parallel) {
            for (int p = 0;; ++p) {
                const fs::path d = fs::path(caseDir) / ("processor" + std::to_string(p));
                if (!fs::is_directory(d)) break;
                Part part;
                part.dir = d;
                parts.push_back(std::move(part));
            }
            if (parts.empty()) fatal("No processor directories in " + caseDir);
        } else {
            Part part;
            part.dir = caseDir;
            parts.push_back(std::move(part));
        }
        for (Part& p : parts) {
            const auto times = io::listTimes(p.dir.string());
            p.time = times.empty() ? io::timeName(control.startTime, control)
                                   : io::startTimeDir(p.dir.string(), control).name;
            const std::string pm = (p.dir / "constant" / "polyMesh").string();
            p.mesh = io::readPolyMesh(pm, nullptr, false);
            p.patchInfo = io::readBoundary(pm);
            for (const Patch& pt : p.mesh.patches) {
                if (pt.type == "cyclic" || pt.type == "processor" || pt.type == "processorCyclic" ||
                    pt.type == "empty" || !io::isConstraintPatchType(pt.type))
                    continue;
                io::refuse(kTool, "patches of type " + pt.type + " (" + pt.name + ")");
            }
            for (const Patch& pt : p.mesh.patches)
                if (pt.type == "cyclic" && pt.coupling.transform == "rotational")
                    io::refuse(kTool, "rotational cyclic patches");
            p.geo = computeGeometry(p.mesh);
        }
        std::cout << "Create mesh for time = " << parts[0].time << "\n\n";

        const double kappa0 = kTwoPi / std::min({L.x, L.y, L.z});
        const double kappaMax = kPi / std::min({delta.x, delta.y, delta.z});
        std::cout << "Wave number min/max = " << num(kappa0, prec) << ", " << num(kappaMax, prec) << "\n";
        std::cout << "Generating velocity field\n";

        // The modes as the master draws them; the other processes' phases.
        const double deltaKappa = (kappaMax - kappa0) / double(nModes - 1);
        std::vector<Mode> modes;
        lagrangian::CloudRandom master(1234), slave(1234);
        std::vector<double> slavePsi;
        for (long m = 1; m <= nModes; ++m) {
            Mode md;
            md.kappa = kappa0 + deltaKappa * double(m - 1);
            std::cout << "Processing mode:" << m << " kappaM:" << num(md.kappa, prec) << "\n";
            const double E = double(Ek->value(md.kappa));
            md.q = std::sqrt(E * deltaKappa);
            md.kHat = randomUnitVector(master);
            const double half = 0.5 * md.kappa;
            V kt{half * (md.kHat.x * delta.x), half * (md.kHat.y * delta.y), half * (md.kHat.z * delta.z)};
            for (int i = 0; i < 3; ++i) kt[i] = 2 / delta[i] * std::sin(kt[i]);
            const V zeta = randomUnitVector(master);
            V sigma{zeta.y * kt.z - zeta.z * kt.y, zeta.z * kt.x - zeta.x * kt.z, zeta.x * kt.y - zeta.y * kt.x};
            const double magKt = std::sqrt(kt.x * kt.x + kt.y * kt.y + kt.z * kt.z);
            sigma.x /= magKt;
            sigma.y /= magKt;
            sigma.z /= magKt;
            md.sigmaHat = sigma;
            md.psi = 0.5 * (-kPi + master.sample01() * (kPi - -kPi));
            if (parts.size() > 1) slavePsi.push_back(0.5 * (-kPi + slave.sample01() * (kPi - -kPi)));
            modes.push_back(md);
        }

        for (std::size_t pi = 0; pi < parts.size(); ++pi) {
            Part& p = parts[pi];
            const label nCells = p.mesh.nCells;
            p.U.assign(static_cast<std::size_t>(nCells), V{});
            std::vector<V> C(static_cast<std::size_t>(nCells));
            for (label c = 0; c < nCells; ++c) C[static_cast<std::size_t>(c)] = toV(p.geo.cellCentres[static_cast<std::size_t>(c)]);
            for (std::size_t m = 0; m < modes.size(); ++m) {
                const Mode& md = modes[m];
                const double psi = pi == 0 ? md.psi : slavePsi[m];
                const double a = 2 * md.q;
                for (label c = 0; c < nCells; ++c) {
                    const double cv = a * std::cos(md.kappa * dotV(md.kHat, C[static_cast<std::size_t>(c)]) + psi);
                    V& u = p.U[static_cast<std::size_t>(c)];
                    u.x += cv * md.sigmaHat.x;
                    u.y += cv * md.sigmaHat.y;
                    u.z += cv * md.sigmaHat.z;
                }
            }
            p.k.resize(static_cast<std::size_t>(nCells));
            for (label c = 0; c < nCells; ++c) {
                const V& u = p.U[static_cast<std::size_t>(c)];
                p.k[static_cast<std::size_t>(c)] = 0.5 * (u.x * u.x + u.y * u.y + u.z * u.z);
            }
        }

        // Processor patch partners (same faces in the same order).
        auto procNo = [](const io::PatchInfo& pi, const char* key) { return pi.dict.get<label>(key); };
        auto findPartner = [&](std::size_t me, std::size_t patchI, std::size_t& nbPart, std::size_t& nbPatch) {
            const io::PatchInfo& info = parts[me].patchInfo[patchI];
            const label nb = procNo(info, "neighbProcNo");
            if (nb < 0 || static_cast<std::size_t>(nb) >= parts.size()) fatal("bad neighbProcNo in " + info.name);
            nbPart = static_cast<std::size_t>(nb);
            const Part& o = parts[nbPart];
            std::string wantRefer;
            if (info.type == "processorCyclic") {
                const std::string refer = info.dict.get<std::string>("referPatch");
                for (const io::PatchInfo& q : parts[me].patchInfo)
                    if (q.name == refer) wantRefer = q.dict.get<std::string>("neighbourPatch");
            }
            for (std::size_t q = 0; q < o.patchInfo.size(); ++q) {
                const io::PatchInfo& oi = o.patchInfo[q];
                if (oi.type != info.type || procNo(oi, "neighbProcNo") != static_cast<label>(me)) continue;
                if (info.type == "processorCyclic" && oi.dict.get<std::string>("referPatch") != wantRefer) continue;
                nbPatch = q;
                if (o.mesh.patches[q].size != parts[me].mesh.patches[patchI].size)
                    fatal("processor patches " + info.name + " and " + oi.name + " differ in size");
                return;
            }
            fatal("no partner patch for " + info.name);
        };

        // div(U): Gauss linear, fvc::surfaceIntegrate.
        for (std::size_t pi = 0; pi < parts.size(); ++pi) {
            Part& p = parts[pi];
            const PolyMesh& m = p.mesh;
            const MeshGeometry& g = p.geo;
            const label nInt = m.nInternalFaces();
            std::vector<double> iv(static_cast<std::size_t>(m.nCells), 0.0);
            auto Sf = [&](label f) { return toV(g.faceAreas[static_cast<std::size_t>(f)]); };
            auto Cf = [&](label f) { return toV(g.faceCentres[static_cast<std::size_t>(f)]); };
            auto Cc = [&](label c) { return toV(g.cellCentres[static_cast<std::size_t>(c)]); };
            auto sub = [](const V& a, const V& b) { return V{a.x - b.x, a.y - b.y, a.z - b.z}; };
            for (label f = 0; f < nInt; ++f) {
                const label o = m.owner[static_cast<std::size_t>(f)], n = m.neighbour[static_cast<std::size_t>(f)];
                const V s = Sf(f), cf = Cf(f);
                const double own = std::abs(dotV(s, sub(cf, Cc(o)))), nei = std::abs(dotV(s, sub(Cc(n), cf)));
                const double w = nei / (own + nei);
                const V& Uo = p.U[static_cast<std::size_t>(o)];
                const V& Un = p.U[static_cast<std::size_t>(n)];
                const V uf{w * (Uo.x - Un.x) + Un.x, w * (Uo.y - Un.y) + Un.y, w * (Uo.z - Un.z) + Un.z};
                const double flux = dotV(s, uf);
                iv[static_cast<std::size_t>(o)] += flux;
                iv[static_cast<std::size_t>(n)] -= flux;
            }
            const Couplings cp = buildCouplings(m, g);
            for (std::size_t pa = 0; pa < m.patches.size(); ++pa) {
                const Patch& pt = m.patches[pa];
                if (pt.type == "empty") continue;
                std::size_t nbPart = 0, nbPatch = 0;
                if (pt.type == "processor" || pt.type == "processorCyclic") findPartner(pi, pa, nbPart, nbPatch);
                for (label i = 0; i < pt.size; ++i) {
                    const label f = pt.start + i, o = m.owner[static_cast<std::size_t>(f)];
                    const V s = Sf(f);
                    const V& Uo = p.U[static_cast<std::size_t>(o)];
                    V uf{};
                    if (pt.type == "cyclic") {
                        const label gh = cp.patchGhostStart[pa] + i;
                        const double w = cp.weight[static_cast<std::size_t>(gh)];
                        const label dn = cp.donorCells[static_cast<std::size_t>(cp.donorOffsets[static_cast<std::size_t>(gh)])];
                        const V& Un = p.U[static_cast<std::size_t>(dn)];
                        const double w1 = 1.0 - w;
                        uf = V{w * Uo.x + w1 * Un.x, w * Uo.y + w1 * Un.y, w * Uo.z + w1 * Un.z};
                    } else if (pt.type == "processor" || pt.type == "processorCyclic") {
                        const Part& o2 = parts[nbPart];
                        const label fn = o2.mesh.patches[nbPatch].start + i;
                        const V sn = toV(o2.geo.faceAreas[static_cast<std::size_t>(fn)]);
                        const double magSn = std::sqrt(dotV(sn, sn)) + 1e-300;
                        const V nn{sn.x / magSn, sn.y / magSn, sn.z / magSn};
                        const V dnb = sub(toV(o2.geo.faceCentres[static_cast<std::size_t>(fn)]),
                                          toV(o2.geo.cellCentres[static_cast<std::size_t>(o2.mesh.owner[static_cast<std::size_t>(fn)])]));
                        const double ncn = dotV(nn, dnb);
                        const double magS = std::sqrt(dotV(s, s));
                        const V nf{s.x / magS, s.y / magS, s.z / magS};
                        const double w = ncn / (dotV(nf, sub(Cf(f), Cc(o))) + ncn);
                        // The neighbour value: U's patch value, never updated (zero).
                        const double w1 = 1.0 - w;
                        uf = V{w * Uo.x + w1 * 0.0, w * Uo.y + w1 * 0.0, w * Uo.z + w1 * 0.0};
                    }
                    // calculated patches: U's patch value (zero).
                    iv[static_cast<std::size_t>(o)] += dotV(s, uf);
                }
            }
            for (label c = 0; c < m.nCells; ++c)
                iv[static_cast<std::size_t>(c)] /= double(g.cellVolumes[static_cast<std::size_t>(c)]);
            p.divU = std::move(iv);
        }
        // div(U) patch values (correctBoundaryConditions).
        for (std::size_t pi = 0; pi < parts.size(); ++pi) {
            Part& p = parts[pi];
            p.patchDiv.assign(p.mesh.patches.size(), {});
            for (std::size_t pa = 0; pa < p.mesh.patches.size(); ++pa) {
                const Patch& pt = p.mesh.patches[pa];
                std::vector<double>& v = p.patchDiv[pa];
                if (pt.type == "processor" || pt.type == "processorCyclic") {
                    std::size_t nbPart = 0, nbPatch = 0;
                    findPartner(pi, pa, nbPart, nbPatch);
                    const Part& o = parts[nbPart];
                    const Patch& q = o.mesh.patches[nbPatch];
                    for (label i = 0; i < q.size; ++i)
                        v.push_back(o.divU[static_cast<std::size_t>(o.mesh.owner[static_cast<std::size_t>(q.start + i)])]);
                } else if (pt.type != "cyclic" && pt.type != "empty") {
                    for (label i = 0; i < pt.size; ++i)
                        v.push_back(p.divU[static_cast<std::size_t>(p.mesh.owner[static_cast<std::size_t>(pt.start + i)])]);
                }
            }
        }

        // Write U, k and div(U).
        auto boundaryText = [&](const Part& p, int nc, const char* type, const std::string& valueType,
                                const std::vector<std::vector<double>>* values) {
            std::string s = "boundaryField\n{\n";
            for (std::size_t pa = 0; pa < p.mesh.patches.size(); ++pa) {
                const Patch& pt = p.mesh.patches[pa];
                s += "    " + pt.name + "\n    {\n";
                std::string t = pt.type;
                bool value = true;
                if (pt.type == "cyclic" || pt.type == "empty") {
                    value = false;
                } else if (pt.type != "processor" && pt.type != "processorCyclic") {
                    t = valueType;
                }
                s += "        type            " + t + ";\n";
                if (value) {
                    std::vector<double> v;
                    if (values)
                        v = (*values)[pa];
                    else
                        v.assign(static_cast<std::size_t>(pt.size) * static_cast<std::size_t>(nc), 0.0);
                    s += "        value           " + internalText(v, nc, type, wo);
                }
                s += "    }\n";
            }
            return s + "}\n";
        };
        for (const Part& p : parts) {
            const fs::path tdir = p.dir / p.time;
            fs::create_directories(tdir);
            std::vector<double> u;
            u.reserve(p.U.size() * 3);
            for (const V& x : p.U) {
                u.push_back(x.x);
                u.push_back(x.y);
                u.push_back(x.z);
            }
            std::string s = fieldHeader("volVectorField", p.time, "U", "[0 1 -1 0 0 0 0]", wo);
            s += "internalField   " + internalText(u, 3, "vector", wo) + "\n";
            s += boundaryText(p, 3, "vector", "calculated", nullptr);
            s += io::fileFooter();
            io::writeFileContents((tdir / "U").string(), s, wo.compress);
        }
        auto stats = [&](std::vector<double> Part::*field, const char* what) {
            double mn = std::numeric_limits<double>::max(), mx = std::numeric_limits<double>::lowest();
            std::vector<double> sums;
            long n = 0;
            for (const Part& p : parts) {
                double s = 0;
                for (double v : p.*field) {
                    mn = std::min(mn, v);
                    mx = std::max(mx, v);
                    s += v;
                }
                sums.push_back(s);
                n += static_cast<long>((p.*field).size());
            }
            // reduce(sumOp) over the tree communication: process p takes the
            // sums of p + 2^j (2^j below p's lowest set bit), in order.
            const std::size_t np = sums.size();
            std::vector<double> acc = sums;
            for (std::size_t step = 1; step < np; step *= 2)
                for (std::size_t q = 0; q + step < np; q += 2 * step) acc[q] = acc[q] + acc[q + step];
            const double avg = acc[0] / double(n);
            std::cout << "min/max/average " << what << " = " << num(mn, prec) << ", " << num(mx, prec) << ", "
                      << num(avg, prec) << "\n";
        };
        std::cout << "Generating kinetic energy field\n";
        for (const Part& p : parts) {
            std::string s = fieldHeader("volScalarField", p.time, "k", "[0 2 -2 0 0 0 0]", wo);
            s += "internalField   " + internalText(p.k, 1, "scalar", wo) + "\n";
            s += boundaryText(p, 1, "scalar", "calculated", nullptr);
            s += io::fileFooter();
            io::writeFileContents((p.dir / p.time / "k").string(), s, wo.compress);
        }
        stats(&Part::k, "k");
        std::cout << "Generating div(U) field\n";
        for (const Part& p : parts) {
            std::string s = fieldHeader("volScalarField", p.time, "div(U)", "[0 0 -1 0 0 0 0]", wo);
            s += "internalField   " + internalText(p.divU, 1, "scalar", wo) + "\n";
            s += boundaryText(p, 1, "scalar", "extrapolatedCalculated", &p.patchDiv);
            s += io::fileFooter();
            io::writeFileContents((p.dir / p.time / "div(U)").string(), s, wo.compress);
        }
        stats(&Part::divU, "div(U)");

        const double cpu = double(std::clock() - cpu0) / CLOCKS_PER_SEC;
        const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
        std::cout << "\nExecutionTime = " << num(std::round(cpu * 100) / 100, 6) << " s  ClockTime = " << std::llround(wall)
                  << " s\n\nEnd\n\n";
        if (parallel) std::cout << "Finalising parallel run\n";
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela createBoxTurb):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
