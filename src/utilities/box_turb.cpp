// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela boxTurb`: fills U of the start time with a random divergence-free
// velocity field whose spectrum is E(k) = Ea (k/k0)^4 exp(-2 (k/k0)^2), as
// OpenFOAM v1912's boxTurb (turbGen) does, and writes graphs/<time>/Ek.xy.
//
// Per wave vector K (in cell order) a random vector r and a random phase phi
// are drawn (OpenFOAM's Random(0)); the mode is s = E(|K|) (K x r)/|K x r|,
// and U = Re + Im of the inverse transform of (cos(2 pi phi) s, sin(2 pi phi)
// s), scaled by 1/sqrt(N).
#include "vela/utilities/box_turb.hpp"

#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <set>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/dns.hpp"

namespace vela::utilities {

namespace {

constexpr double kTwoPi = 6.28318530717958647692;

void printUsage() {
    std::cout << "Usage: vela boxTurb [-case <dir>]\n"
                 "Create a box of divergence-free turbulence conforming to the energy spectrum of\n"
                 "constant/boxTurbDict (Ea, k0), as OpenFOAM's boxTurb does: writes U of the start\n"
                 "time and graphs/<time>/Ek.xy.\n";
}

std::vector<Vec3> turbulentVelocity(const solvers::WaveNumberMesh& K, double Ea, double k0) {
    const std::size_t N = K.K.size();
    solvers::DnsRandom rnd(0);
    std::vector<Vec3> s(N);
    std::vector<double> phase(N);
    for (std::size_t i = 0; i < N; ++i) {
        s[i].x = rnd.scalar01();
        s[i].y = rnd.scalar01();
        s[i].z = rnd.scalar01();
        phase[i] = rnd.scalar01();
    }
    for (std::size_t i = 0; i < N; ++i) {
        Vec3 v = cross(K.K[i], s[i]);
        const double m = mag(v) + 1.0e-20;
        v = Vec3(v.x / m, v.y / m, v.z / m);
        const double r = mag(K.K[i]) / k0;
        const double e = Ea * std::pow(r, 4.0) * std::exp(-2.0 * (r * r));
        s[i] = Vec3(e * v.x, e * v.y, e * v.z);
    }
    long ntot = 1;
    for (int d = 0; d < 3; ++d) ntot *= K.nn[d];
    const double recRootN = 1.0 / std::sqrt(double(ntot));
    std::vector<Vec3> U(N);
    for (int c = 0; c < 3; ++c) {
        std::vector<std::complex<double>> f(N);
        for (std::size_t i = 0; i < N; ++i) {
            const double sc = c == 0 ? s[i].x : c == 1 ? s[i].y : s[i].z;
            f[i] = std::complex<double>(std::cos(kTwoPi * phase[i]) * sc, std::sin(kTwoPi * phase[i]) * sc);
        }
        solvers::dnsTransform(f, K.nn, +1);
        for (std::size_t i = 0; i < N; ++i) {
            const std::complex<double> v = f[i] * recRootN;
            (c == 0 ? U[i].x : c == 1 ? U[i].y : U[i].z) = v.real() + v.imag();
        }
    }
    return U;
}

}  // namespace

int runBoxTurb(const std::vector<std::string>& args) {
    std::string caseDir = ".";
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        if (a == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
        } else if (a == "-help" || a == "--help" || a == "-h") {
            printUsage();
            return 0;
        } else {
            std::cerr << "--> VelaCFD FATAL ERROR (vela boxTurb):\nunknown option " << a << "\n";
            printUsage();
            return 1;
        }
    }
    try {
        io::Case c(caseDir);
        const io::TimeDir start = io::startTimeDir(caseDir, c.control());
        std::cout << "Create time\n\nCreate mesh for time = " << start.name << "\n\n";
        const PolyMesh& mesh = c.readMesh();
        const MeshGeometry geo = computeGeometry(mesh);

        // The spectrum is written with the case's graphFormat; only raw
        // (OpenFOAM's default) is supported.
        const std::string graphFormat = c.control().dict.getOrDefault<std::string>("graphFormat", "raw");
        if (graphFormat != "raw") io::refuse("boxTurb", "graphFormat " + graphFormat + " (only raw)");

        std::cout << "Reading field U\n\n";
        if (!c.hasField("U", start.name)) throw std::runtime_error("cannot find field U in " + start.name);
        io::FieldData U = c.readField("U", start.name);
        if (U.className != "volVectorField") throw std::runtime_error("U is a " + U.className);
        // correctBoundaryConditions: only patch types whose written form
        // does not depend on the new internal values are supported.
        static const std::set<std::string> kept{"cyclic", "empty", "fixedValue"};
        for (std::size_t p = 0; p < U.patches.size(); ++p)
            if (!kept.count(U.patches[p].type))
                io::refuse("boxTurb", "U patch " + mesh.patches[p].name + " of type " + U.patches[p].type +
                                          " (supported: cyclic, empty, fixedValue)");

        std::cout << "Reading boxTurbDict\n\n";
        const io::Dictionary dict = io::readDictionary(c.dir() + "/constant/boxTurbDict", c.parseOptions());
        const double Ea = dict.get<double>("Ea");
        const double k0 = dict.get<double>("k0");

        const solvers::WaveNumberMesh K = solvers::makeWaveNumbers(mesh.points, geo.cellCentres);
        const std::vector<Vec3> u = turbulentVelocity(K, Ea, k0);

        const std::size_t nC = static_cast<std::size_t>(mesh.nCells);
        U.internal = U.internalValues(nC);  // checks the size, as reading U does
        U.internalUniform = false;
        double sum = 0;
        for (std::size_t i = 0; i < nC; ++i) {
            U.internal[3 * i] = u[i].x;
            U.internal[3 * i + 1] = u[i].y;
            U.internal[3 * i + 2] = u[i].z;
            sum += magSqr(u[i]);
        }
        std::cout << "k(" << start.name << ") = " << std::setprecision(c.control().writePrecision)
                  << 3.0 / 2.0 * (sum / double(nC)) << "\n";
        io::writeField(c.dataDir() + "/" + start.name + "/U", U, start.name, c.control().writeOptions());
        solvers::writeEnergySpectrum(u, K, c.dataDir() + "/graphs/" + start.name, c.control().writePrecision);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela boxTurb):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
