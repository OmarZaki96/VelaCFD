// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela engineCompRatio`: OpenFOAM v1912's engineCompRatio, the geometric
// compression ratio of an engine case. From the start time it steps the
// engine mesh to the next bottom dead centre (crank angle -180 + n 360 at
// or above the start) and sums the cell volumes (Vmax), then to the top
// dead centre 180 degrees later (Vmin), and prints both and Vmax/Vmin.
// Each step sets deltaT to the remaining user time and repeats until the
// crank angle is within 1e-10 of the target, as v1912 does.
//
// constant/engineGeometry:
//   engineType crankConRod  user time in crank-angle degrees, rpm,
//                           conRodLength, stroke, clearance (time =
//                           angle / (6 rpm));
//   engineType freePiston   user time = time, piston position from
//                           pistonPositionTime (a Function1 of time);
//   engineMesh layered      points below the piston (+ pistonLayers) move
//                           with it, those up to the deck (the lowest point
//                           of cylinderHead) stretch linearly;
//   engineMesh static       nothing moves.
// The patches piston, liner and cylinderHead must exist. Refused:
// engineMesh fvMotionSolver (a Laplacian mesh-motion solve).
#include "vela/utilities/engine_comp_ratio.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>

#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "engineCompRatio";
constexpr double kGreat = 1e15;

// A dimensionedScalar entry: "v", "[dims] v" or "name [dims] v".
double dimensioned(const io::Dictionary& d, const std::string& key) {
    const io::TokenList& t = d.lookupStream(key);
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->type == io::Token::Type::Scalar) return it->scalarValue;
        if (it->type == io::Token::Type::Label) return static_cast<double>(it->labelValue);
        if (it->type == io::Token::Type::Punctuation && it->punct == ']') break;
    }
    throw std::runtime_error("engineCompRatio: cannot read " + key + " in constant/engineGeometry");
}

double degToRad(double deg) { return deg * (M_PI / 180.0); }

struct EngineTime {
    bool crank = false;
    double rpm = 0, conRodLength = 0, stroke = 0, clearance = 0;
    std::unique_ptr<fv::Function1<scalar>> positionTime;
    double value = 0;   // run time
    double deltaT = 0;  // run time
    // writeControl adjustableRunTime: Time::adjustDeltaT shortens steps to
    // land on write times.
    bool adjustable = false;
    std::string writeControl = "timeStep";
    double startTime = 0, writeInterval = 0;
    long long writeTimeIndex = 0, timeIndex = 0;
    // The time name, and its precision as Time::operator++ raises it.
    std::string timeFormat = "general";
    int precision = 6;
    std::string name;

    double timeToUserTime(double t) const { return crank ? timeToDeg(t) : t; }

    // Time::setDeltaT(dt) then ++runTime.
    void step(double dt) {
        deltaT = dt;
        if (adjustable) {
            const double timeToNextWrite =
                std::max(0.0, static_cast<double>(writeTimeIndex + 1) * writeInterval - (value - startTime));
            const double nSteps = timeToNextWrite / deltaT;
            if (nSteps < 2147483647.0) {
                const long long n = std::max(1LL, static_cast<long long>(std::round(nSteps)));
                const double newDeltaT = timeToNextWrite / static_cast<double>(n);
                if (newDeltaT >= deltaT)
                    deltaT = std::min(newDeltaT, 2.0 * deltaT);
                else
                    deltaT = std::max(newDeltaT, 0.2 * deltaT);
            }
        }
        const double oldTimeValue = timeToUserTime(value);
        value += deltaT;
        ++timeIndex;
        if (std::abs(value) < 10 * 1e-15 * deltaT) value = 0;
        name = io::timeName(timeToUserTime(value), timeFormat, precision);
        bool writeTime = false;
        if (writeControl == "timeStep") {
            const long long wi = static_cast<long long>(writeInterval);
            writeTime = wi != 0 && timeIndex % wi == 0;
        } else if (writeControl == "runTime" || adjustable) {
            const long long writeIndex =
                static_cast<long long>(static_cast<int>(((value - startTime) + 0.5 * deltaT) / writeInterval));
            if (writeIndex > writeTimeIndex) {
                writeTime = true;
                writeTimeIndex = writeIndex;
            }
        }
        if (writeTime) {
            // Raise the time precision until the name reads back as the new time.
            const double timeTol = std::max(std::min(std::pow(10.0, -precision), 0.1 * deltaT), 1e-15);
            const double userDeltaT = timeToUserTime(deltaT);
            const auto off = [&]() {
                return std::abs(std::strtod(name.c_str(), nullptr) - oldTimeValue - userDeltaT) > timeTol;
            };
            if (off()) {
                const int oldPrecision = precision;
                while (precision < 18 && off()) {
                    ++precision;
                    name = io::timeName(timeToUserTime(value), timeFormat, precision);
                }
                if (precision != oldPrecision) {
                    std::cout << "--> FOAM Warning : \n    From function virtual Foam::Time& Foam::Time::operator++()\n"
                                 "    in file db/Time/Time.C at line 1292\n    Increased the timePrecision from "
                              << oldPrecision << " to " << precision << " to distinguish between timeNames at time "
                              << name << "\n";
                    if (precision == 18)
                        std::cout
                            << "--> FOAM Warning : \n    From function virtual Foam::Time& Foam::Time::operator++()\n"
                               "    in file db/Time/Time.C at line 1302\n    Current time name "
                            << name
                            << "\n    The maximum time precision has been reached which might result in "
                               "overwriting previous results.\n";
                }
            }
        }
    }

    double timeToDeg(double t) const { return t * (6.0 * rpm); }
    double degToTime(double th) const { return th / (6.0 * rpm); }
    double theta() const { return crank ? timeToDeg(value) : value; }
    double deltaTheta() const { return crank ? timeToDeg(deltaT) : deltaT; }
    double userTimeToTime(double th) const { return crank ? degToTime(th) : th; }
    double pistonPosition(double th) const {
        if (!crank) return static_cast<double>(positionTime->value(static_cast<scalar>(th)));
        return (conRodLength + stroke / 2.0 + clearance) -
               (stroke * std::cos(degToRad(th)) / 2.0 +
                std::sqrt(conRodLength * conRodLength -
                          (stroke * std::sin(degToRad(th)) / 2.0) * (stroke * std::sin(degToRad(th)) / 2.0)));
    }
    double pistonDisplacement() const { return pistonPosition(theta() - deltaTheta()) - pistonPosition(theta()); }
};

double sumVolumes(const PolyMesh& mesh) {
    const MeshGeometry g = computeGeometry(mesh);
    double s = 0;
    for (double v : g.cellVolumes) s += v;
    return s;
}

}  // namespace

int runEngineCompRatio(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela engineCompRatio [-case <dir>]\n"
                             "Calculate the engine geometric compression ratio.\n";
                return 0;
            } else {
                throw std::runtime_error("engineCompRatio: unknown argument " + s);
            }
        }
        io::Case c(caseDir);
        const io::Dictionary geo = io::readDictionary(caseDir + "/constant/engineGeometry", c.parseOptions());
        const std::string engineType = geo.getOrDefault<std::string>("engineType", "crankConRod");
        const std::string meshType = geo.get<std::string>("engineMesh");
        EngineTime rt;
        std::cout << "Create engine time\n\nSelecting engine type " << engineType << "\n";
        if (engineType == "crankConRod") {
            rt.crank = true;
            rt.rpm = dimensioned(geo, "rpm");
            if (geo.findEntry("conRodLength")) rt.conRodLength = dimensioned(geo, "conRodLength");
            if (geo.findEntry("stroke")) rt.stroke = dimensioned(geo, "stroke");
            if (geo.findEntry("clearance")) rt.clearance = dimensioned(geo, "clearance");
        } else if (engineType == "freePiston") {
            rt.positionTime = fv::Function1<scalar>::New("pistonPositionTime", geo);
        } else {
            io::refuse(kTool, "engineType " + engineType + " (crankConRod and freePiston are supported)");
        }
        if (meshType != "layered" && meshType != "static")
            io::refuse(kTool, "engineMesh " + meshType + " (layered and static are supported)");
        const io::TimeDir start = io::startTimeDir(caseDir, c.control());
        // createTime reads the start time as user time (crank angle).
        rt.value = rt.userTimeToTime(start.value);
        rt.startTime = rt.value;
        {
            const io::Dictionary cd = io::readDictionary(caseDir + "/system/controlDict", c.parseOptions());
            std::string wc = cd.getOrDefault<std::string>("writeControl", "timeStep");
            if (wc == "adjustable") wc = "adjustableRunTime";
            rt.writeControl = wc;
            rt.adjustable = wc == "adjustableRunTime";
            rt.writeInterval = cd.get<double>("writeInterval");
            if (wc == "runTime" || rt.adjustable) rt.writeInterval = rt.userTimeToTime(rt.writeInterval);
            rt.timeFormat = c.control().timeFormat;
            rt.precision = c.control().timePrecision;
            rt.name = start.name;
        }
        const int prec = c.control().writeOptions().precision;
        std::cout.precision(prec > 0 ? prec : 6);
        std::cout << "Create mesh for time = " << start.name << "\n\n";

        PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir));
        {  // A moved mesh's points in the start time.
            std::error_code ec;
            const fs::path moved = fs::path(caseDir) / start.name / "polyMesh" / "points";
            if (fs::is_regular_file(moved, ec) || fs::is_regular_file(moved.string() + ".gz", ec))
                mesh.points = io::readPoints(moved.string());
        }
        std::cout << "Selecting engineMesh " << meshType << "\n";
        label piston = -1, liner = -1, head = -1;
        for (label i = 0; i < static_cast<label>(mesh.patches.size()); ++i) {
            const std::string& n = mesh.patches[static_cast<std::size_t>(i)].name;
            if (n == "piston")
                piston = i;
            else if (n == "liner")
                liner = i;
            else if (n == "cylinderHead")
                head = i;
        }
        const auto fatal = [](const std::string& msg, int line) {
            std::cout.flush();
            std::cerr << "\n\n--> FOAM FATAL ERROR: \n"
                      << msg << "\n\n    From function Foam::engineMesh::engineMesh(const Foam::IOobject&)\n"
                      << "    in file engineMesh/engineMesh/engineMesh.C at line " << line << ".\n\nFOAM exiting\n\n";
            return 1;
        };
        if (piston < 0) return fatal("cannot find piston patch", 81);
        if (liner < 0) return fatal("cannot find liner patch", 88);
        if (head < 0) return fatal("cannot find cylinderHead patch", 95);
        const auto zRange = [&](label pi, bool wantMax) {
            double v = wantMax ? -kGreat : kGreat;
            const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label* fv = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const double z = mesh.points[static_cast<std::size_t>(fv[k])].z;
                    v = wantMax ? std::max(v, z) : std::min(v, z);
                }
            }
            return v;
        };
        double pistonPosition = zRange(piston, true);
        const double deckHeight = zRange(head, false);
        double pistonLayers = 0;
        if (meshType == "layered" && geo.findEntry("pistonLayers")) pistonLayers = dimensioned(geo, "pistonLayers");
        std::cout << "deckHeight: " << deckHeight << "\npiston position: " << pistonPosition << "\n";

        const auto move = [&]() {
            if (meshType != "layered") return;
            const double deltaZ = rt.pistonDisplacement();
            std::cout << "deltaZ = " << deltaZ << "\n";
            const double pistonPlusLayers = pistonPosition + pistonLayers;
            for (Vec3& p : mesh.points) {
                if (p.z < pistonPlusLayers)
                    p.z += deltaZ;
                else if (p.z < deckHeight)
                    p.z += deltaZ * (deckHeight - p.z) / (deckHeight - pistonPlusLayers);
            }
            pistonPosition += deltaZ;
            const double pistonSpeed = deltaZ / rt.deltaT;
            std::cout << "clearance: " << deckHeight - pistonPosition << "\nPiston speed = " << pistonSpeed << " m/s\n";
        };
        const double eps = 1.0e-10, fullCycle = 360.0;
        double ca0 = -180.0, ca1 = 0.0;
        while (rt.theta() > ca0) {
            ca0 += fullCycle;
            ca1 += fullCycle;
        }
        const auto stepTo = [&](double ca) {
            while (std::abs(rt.theta() - ca) > eps) {
                rt.step(rt.userTimeToTime(ca - rt.theta()));
                std::cout << "CA = " << rt.theta() << "\n";
                move();
            }
        };
        stepTo(ca0);
        const double Vmax = sumVolumes(mesh);
        stepTo(ca1);
        const double Vmin = sumVolumes(mesh);
        std::cout << "\nVmax = " << Vmax << ", Vmin = " << Vmin << "\nVmax/Vmin = " << Vmax / Vmin << "\n";
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela engineCompRatio):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
