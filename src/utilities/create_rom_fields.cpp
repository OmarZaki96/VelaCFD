// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createROMfields`: OpenFOAM v2412's createROMfields utility (ROMmodel
// DMD), matched black-box from its documented behaviour:
//  - system/ROMfieldsDict (or -dict): field, object (the DMD function
//    object's name), deltaT, time (where the mode fields are), startTime
//    (default 0), modes (indices), amplitudes and eigenvalues (one complex
//    per mode), dimensions.
//  - The mode fields modeRe_<i>_<field>_<object> and modeIm_... are read
//    from the time directory `time` ("    Reading <name> (<class>)"); when
//    any is missing, or is not a volume field, nothing is written.
//  - For each selected time t (all time directories by default, 0
//    included), k = (t - startTime)/deltaT and
//        <field>:reconstructed = sum over the modes i of
//          (Re_i ar - Im_i ai) Re(lambda_i^k) - (Re_i ai + Im_i ar) Im(lambda_i^k)
//    (std::pow of the complex eigenvalue to the real power k), with
//    OpenFOAM's field operations rounded in that order, added to zero; the
//    patches are zeroGradient (constraint patches keep their type; empty,
//    symmetry and symmetryPlane write no value, processor patches the
//    values of the neighbouring processor's cells), written in the
//    controlDict's format with the given dimensions.
//  - -parallel (mpirun): each processor reconstructs its own fields.
// The modes' index list must be 0 .. n-1 (v2412 sizes its name list by the
// number of modes and indexes it with the mode index).
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/utilities/create_rom_fields.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "createROMfields";

bool isConstraint(const std::string& t) {
    return t == "empty" || t == "symmetry" || t == "symmetryPlane" || t == "wedge" || t == "cyclic" ||
           t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip" || t == "processor" ||
           t == "processorCyclic" || t == "nonConformalCyclic" || t == "nonConformalProcessorCyclic";
}

void printUsage() {
    std::cout << "Usage: vela createROMfields [-case <dir>] [-region <name>] [-dict <file>] [-time <ranges>]\n"
                 "                            [-latestTime] [-parallel]\n"
                 "Create fields from reduced-order model (DMD) data at the selected times.\n";
}

}  // namespace

int runCreateROMfields(const std::vector<std::string>& args) {
    std::string caseDir = ".", region, dictPath;
    TimeOptions topt;
    bool parallelRun = false;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= args.size()) throw std::runtime_error(a + " needs a value");
            return args[++i];
        };
        try {
            if (a == "-case") {
                caseDir = value();
            } else if (a == "-region") {
                region = value();
            } else if (a == "-dict") {
                dictPath = value();
            } else if (a == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (a == "-latestTime") {
                topt.latest = true;
            } else if (a == "-parallel") {
                parallelRun = true;
            } else if (a == "-help" || a == "-h" || a == "--help") {
                printUsage();
                return 0;
            } else {
                std::cerr << "--> VelaCFD FATAL ERROR (vela createROMfields):\nunknown option " << a << "\n";
                printUsage();
                return 1;
            }
        } catch (const std::exception& e) {
            std::cerr << "--> VelaCFD FATAL ERROR (vela createROMfields):\n" << e.what() << "\n";
            return 1;
        }
    }
    try {
        if (parallelRun) {
            int argc0 = 0;
            char** argv0 = nullptr;
            if (!parallel::init(argc0, argv0, true))
                throw std::runtime_error("-parallel: this VelaCFD was built without MPI (VELA_ENABLE_MPI)");
            if (parallel::myRank() != 0) {
                static std::ostream* null = new std::ostream(nullptr);
                std::cout.rdbuf(null->rdbuf());
            }
        }
        std::ostream& out = std::cout;
        io::Case c(caseDir, region);
        out << "Create time\n\n";
        const std::string dictFile =
            dictPath.empty() ? c.dir() + "/system/" + (region.empty() ? "" : region + "/") + "ROMfieldsDict"
                             : (fs::path(dictPath).is_absolute() ? dictPath : c.dir() + "/" + dictPath);
        out << "Reading " << fs::path(dictFile).filename().string() << "\n\n";
        const io::Dictionary dict = io::readDictionary(dictFile, c.parseOptions());
        const std::vector<io::TimeDir> times = selectTimeDirs(c.dataDir(), topt);
        if (times.empty()) throw std::runtime_error("No times selected.");
        out << "Create mesh" << (region.empty() ? "" : " " + region) << " for time = " << times.front().name
            << "\n\n";
        const PolyMesh& mesh = c.readMesh();

        const std::string model = dict.get<std::string>("ROMmodel");
        if (model != "DMD") io::refuse(kTool, dictFile + ": ROMmodel " + model + " (only DMD)");
        const std::string field = dict.get<std::string>("field");
        const std::string object = dict.get<std::string>("object");
        const double deltaT = dict.get<double>("deltaT");
        const double time = dict.get<double>("time");
        const double startTime = dict.getOrDefault<double>("startTime", 0.0);
        if (deltaT < 1e-15 || time < 1e-15 || startTime < 0)
            throw std::runtime_error(dictFile + ": out-of-range values for deltaT, time or startTime");
        const std::vector<std::int64_t> modes = dict.get<std::vector<std::int64_t>>("modes");
        if (modes.empty()) throw std::runtime_error(dictFile + ": empty list for the mode indices");
        const io::DimensionSet dims = dict.get<io::DimensionSet>("dimensions");
        const auto amps = dict.get<std::vector<std::array<double, 2>>>("amplitudes");
        const auto evals = dict.get<std::vector<std::array<double, 2>>>("eigenvalues");
        if (amps.size() != modes.size() || evals.size() != modes.size())
            throw std::runtime_error(dictFile + ": inconsistent input sizes for modes, amplitudes and eigenvalues");
        for (std::int64_t m : modes)
            if (m < 0 || m >= static_cast<long long>(modes.size()))
                io::refuse(kTool, dictFile + ": mode index " + std::to_string(m) +
                                      " outside 0.." + std::to_string(modes.size() - 1) +
                                      " (OpenFOAM v2412 indexes its list of names with it)");

        // The mode fields at `time` (its directory named as the controlDict
        // names times).
        const std::string timeName = io::timeName(time, c.control());
        auto modeName = [&](const char* kind, long long m) {
            return std::string("mode") + kind + "_" + std::to_string(m) + "_" + field + "_" + object;
        };
        std::vector<io::FieldData> re(modes.size()), im(modes.size());
        bool all = true;
        int nc = 0;
        std::string cls;
        std::vector<char> used(modes.size(), 0);
        for (std::int64_t m : modes) used[static_cast<std::size_t>(m)] = 1;
        for (const char* kind : {"Re", "Im"}) {
            for (std::size_t i = 0; i < modes.size(); ++i) {
                if (!used[i]) continue;
                const std::string n = modeName(kind, static_cast<long long>(i));
                const fs::path p = fs::path(c.dataDir()) / timeName / region / n;
                if (!fs::exists(p) && !fs::exists(p.string() + ".gz")) {
                    all = false;
                    continue;
                }
                io::FieldData d = c.readField(n, timeName);
                out << "    Reading " << n << " (" << d.className << ")\n";
                (kind[0] == 'R' ? re : im)[i] = std::move(d);
            }
        }
        for (std::size_t i = 0; all && i < modes.size(); ++i) {
            if (!used[i]) continue;
            for (const io::FieldData* d : {&re[i], &im[i]}) {
                if (d->className.rfind("vol", 0) != 0 || (!cls.empty() && d->className != cls)) all = false;
                cls = d->className;
                nc = d->nComponents;
            }
        }
        if (all && nc != 1 && nc != 3 && nc != 6 && nc != 9)
            io::refuse(kTool, "mode fields of class " + cls);

        if (all) {
            const std::size_t nCells = static_cast<std::size_t>(mesh.nCells);
            const std::size_t ncs = static_cast<std::size_t>(nc);
            std::vector<parallel::ProcessorPatch> procPatches;
            if (parallel::active()) procPatches = parallel::processorPatches(mesh, c.meshExtras());
            const io::WriteOptions wo = c.control().writeOptions();
            // The modes' values: cells, then each patch's faces.
            std::vector<std::vector<double>> reI(modes.size()), imI(modes.size());
            for (std::size_t i = 0; i < modes.size(); ++i) {
                if (!used[i]) continue;
                reI[i] = re[i].internalValues(nCells);
                imI[i] = im[i].internalValues(nCells);
            }
            for (const io::TimeDir& t : times) {
                out << "\nTime = " << t.name << "\n";
                const double k = (t.value - startTime) / deltaT;
                std::vector<double> v(nCells * ncs, 0.0);
                for (std::size_t i = 0; i < modes.size(); ++i) {
                    const std::size_t j = static_cast<std::size_t>(modes[i]);
                    const std::complex<double> ek =
                        std::pow(std::complex<double>(evals[i][0], evals[i][1]), k);
                    const double ar = amps[i][0], ai = amps[i][1], er = ek.real(), ei = ek.imag();
                    const std::vector<double>& r = reI[j];
                    const std::vector<double>& m = imI[j];
                    for (std::size_t q = 0; q < v.size(); ++q) {
                        const double a = (r[q] * ar - m[q] * ai) * er;
                        const double b = (r[q] * ai + m[q] * ar) * ei;
                        v[q] += a - b;
                    }
                }
                io::FieldData f;
                f.name = field + ":reconstructed";
                f.className = cls;
                f.nComponents = nc;
                f.dimensions = dims;
                {
                    bool uniform = nCells > 0;
                    for (std::size_t q = ncs; uniform && q < v.size(); ++q) uniform = v[q] == v[q % ncs];
                    f.internalUniform = uniform;
                    f.internal = uniform ? std::vector<double>(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(ncs))
                                         : v;
                }
                // The neighbouring processors' cell values across the
                // processor faces (by ghost slot), in chunks of 3.
                std::vector<double> nbr;
                if (!procPatches.empty() || parallel::active()) {
                    std::size_t nSlots = 0;
                    for (const auto& pp : procPatches) nSlots += static_cast<std::size_t>(pp.size);
                    nbr.assign(nSlots * ncs, 0.0);
                    for (std::size_t c0 = 0; c0 < ncs; c0 += 3) {
                        std::vector<Vec3> mine(nSlots);
                        std::size_t s = 0;
                        for (const auto& pp : procPatches)
                            for (label fi = 0; fi < pp.size; ++fi, ++s) {
                                const std::size_t cell = static_cast<std::size_t>(
                                    mesh.owner[static_cast<std::size_t>(pp.start + fi)]);
                                double x[3] = {0, 0, 0};
                                for (std::size_t d = 0; d < 3 && c0 + d < ncs; ++d) x[d] = v[cell * ncs + c0 + d];
                                mine[s] = Vec3(scalar(x[0]), scalar(x[1]), scalar(x[2]));
                            }
                        const std::vector<Vec3> got = parallel::exchangeFaceVectors(procPatches, mine);
                        for (std::size_t q = 0; q < nSlots; ++q) {
                            const double x[3] = {double(got[q].x), double(got[q].y), double(got[q].z)};
                            for (std::size_t d = 0; d < 3 && c0 + d < ncs; ++d) nbr[q * ncs + c0 + d] = x[d];
                        }
                    }
                }
                std::size_t slot = 0;
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                    const Patch& p = mesh.patches[pi];
                    io::PatchFieldData pd;
                    pd.name = p.name;
                    pd.type = isConstraint(p.type) ? p.type : "zeroGradient";
                    if (pd.type == "processor") {
                        pd.hasValue = true;
                        pd.valueUniform = false;
                        pd.value.assign(nbr.begin() + static_cast<std::ptrdiff_t>(slot * ncs),
                                        nbr.begin() + static_cast<std::ptrdiff_t>((slot + p.size) * ncs));
                        slot += static_cast<std::size_t>(p.size);
                    } else if (pd.type != "zeroGradient" && pd.type != "empty" && pd.type != "symmetry" &&
                               pd.type != "symmetryPlane") {
                        io::refuse(kTool, "patch " + p.name + " of type " + p.type);
                    }
                    f.patches.push_back(std::move(pd));
                }
                const fs::path dir = fs::path(c.dataDir()) / t.name / region;
                fs::create_directories(dir);
                io::writeField((dir / f.name).string(), f, region.empty() ? t.name : t.name + "/" + region, wo);
            }
        }
        out << "\nExecutionTime = 0 s  ClockTime = 0 s\n\nEnd\n\n";
        if (parallelRun) out << "Finalising parallel run\n";
        return 0;
    } catch (const io::UnsupportedError& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createROMfields):\n" << e.what() << "\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createROMfields):\n" << e.what() << "\n";
        return 1;
    }
}

}  // namespace vela::utilities
