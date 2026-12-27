// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// mdFoam, mdEquilibrationFoam and mdInitialise (see md.hpp). The step
// summary and the averaged temperature and pressure follow OpenFOAM's
// mdTools (meanMomentumEnergyAndNMols.H, temperatureAndPressure.H).
#include "vela/solvers/md.hpp"

#include <cmath>
#include <ostream>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

namespace {
constexpr double kBoltzmann = 1.38065e-23;

io::Dictionary& mdInitialiseDict(const io::Case& c) {
    static thread_local io::Dictionary dict;
    const std::string file = c.dir() + "/system/mdInitialiseDict";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = c.dir();
    dict = io::readDictionary(file, po);
    io::notices().watch(dict, file, {});
    return dict;
}
}  // namespace

MdSolver::MdSolver(const std::string& caseDir, std::ostream& log, Mode mode)
    : IncompressibleSolver(caseDir, log, "md",
                           [mode] {
                               Setup s;
                               s.passive = true;
                               s.readU = mode != Mode::initialise;
                               s.writePhi = false;
                               return s;
                           }()),
      mode_(mode) {
    // Nothing is solved on the mesh: fvSolution's solvers are not used.
    (void)case_.fvSolution().findDict("solvers");
    polyGeometry_ = computeGeometry(*polyMesh_);
    (void)io::readPolyMesh(io::polyMeshDir(case_.dataDir()), &extras_, false);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_);
    if (mode == Mode::initialise) {
        pot_ = std::make_unique<lagrangian::MdPotential>(case_, mdInitialiseDict(case_));
    } else {
        pot_ = std::make_unique<lagrangian::MdPotential>(case_, log_);
    }
    std::vector<parallel::ProcessorPatch> procPatches;
    if (parallel::active()) procPatches = parallel::processorPatches(*polyMesh_, extras_);
    cloud_ = std::make_unique<lagrangian::MdCloud>(case_, *trackMesh_, *pot_, extras_.cellZones, startTimeName_, log_,
                                                   mode == Mode::initialise, std::move(procPatches));
    reportNotices(false);
}

MdSolver::~MdSolver() = default;

void MdSolver::writeExtraFiles(const std::string& timeDir) const {
    cloud_->write(timeDir, case_.control().writePrecision);
}

int MdSolver::run() {
    const int pr = case_.control().writePrecision;
    auto num = [pr](double x) { return lagrangian::cloudNumber(x, pr); };
    auto vec = [&num](const lagrangian::MdVec& v) { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; };
    double targetTemperature = 0;
    if (mode_ == Mode::equilibration) {
        log_ << "\nReading MD Equilibration Dictionary\n\n";
        io::ParseOptions po;
        po.caseDir = case_.dir();
        static thread_local io::Dictionary eq;
        eq = io::readDictionary(case_.dir() + "/system/mdEquilibrationDict", po);
        io::notices().watch(eq, "system/mdEquilibrationDict", {});
        targetTemperature = eq.get<double>("targetTemperature");
    }
    double meshVolume = 0;
    for (const scalar v : polyGeometry_.cellVolumes) meshVolume += double(v);
    if (parallel::active()) meshVolume = double(parallel::sum(scalar(meshVolume)));

    lagrangian::MdVec accLinearMomentum;
    double accMass = 0, accLinearKE = 0, accAngularKE = 0, accPE = 0, accRDotF = 0;
    long long accNMols = 0, accDOFs = 0;
    double averageTemperature = 0, averagePressure = 0;
    long long nAveragingSteps = 0;

    log_ << "\nStarting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        ++nAveragingSteps;
        log_ << "Time = " << time_->timeName() << "\n";
        clearSolverRecords();
        cloud_->evolve(time_->deltaT());
        profileMark("cloud");

        // meanMomentumEnergyAndNMols.H
        lagrangian::MdVec linMom, angMom;
        double maxV = 0, mass = 0, linKE = 0, angKE = 0, pe = 0, rDotF = 0;
        long long dofs = 0;
        const auto& mols = cloud_->molecules();
        const long long nMolsLocal = static_cast<long long>(mols.size());
        for (const auto& m : mols) mass += cloud_->constProps(m.id).mass;
        for (const auto& m : mols) {
            const lagrangian::MdConstProps& cp = cloud_->constProps(m.id);
            const double mm = cp.mass;
            const lagrangian::MdVec& I = cp.momentOfInertia;
            const lagrangian::MdVec w{(1.0 / I.x) * m.pi.x, (1.0 / I.y) * m.pi.y, (1.0 / I.z) * m.pi.z};
            const lagrangian::MdTensor& Q = m.Q;
            const lagrangian::MdVec piG{Q.xx * m.pi.x + Q.xy * m.pi.y + Q.xz * m.pi.z,
                                        Q.yx * m.pi.x + Q.yy * m.pi.y + Q.yz * m.pi.z,
                                        Q.zx * m.pi.x + Q.zy * m.pi.y + Q.zz * m.pi.z};
            linMom = {linMom.x + m.v.x * mm, linMom.y + m.v.y * mm, linMom.z + m.v.z * mm};
            angMom = {angMom.x + piG.x, angMom.y + piG.y, angMom.z + piG.z};
            const double vv = m.v.x * m.v.x + m.v.y * m.v.y + m.v.z * m.v.z;
            if (std::sqrt(vv) > maxV) maxV = std::sqrt(vv);
            linKE += 0.5 * mm * vv;
            angKE += 0.5 * ((w.x * I.x) * w.x + (w.y * I.y) * w.y + (w.z * I.z) * w.z);
            pe += m.potentialEnergy;
            rDotF += m.rf.xx + m.rf.yy + m.rf.zz;
            dofs += cp.degreesOfFreedom();
        }
        long long nMols = nMolsLocal;
        if (parallel::active()) {
            // The sums over every processor (reduce).
            scalar r[11] = {scalar(linMom.x), scalar(linMom.y), scalar(linMom.z), scalar(angMom.x),
                            scalar(angMom.y), scalar(angMom.z), scalar(mass),     scalar(linKE),
                            scalar(angKE),    scalar(pe),       scalar(rDotF)};
            parallel::sum(r, 11);
            linMom = {double(r[0]), double(r[1]), double(r[2])};
            angMom = {double(r[3]), double(r[4]), double(r[5])};
            mass = double(r[6]);
            linKE = double(r[7]);
            angKE = double(r[8]);
            pe = double(r[9]);
            rDotF = double(r[10]);
            maxV = double(parallel::max(scalar(maxV)));
            nMols = parallel::sum(nMolsLocal);
            dofs = parallel::sum(dofs);
        }
        auto magv = [](const lagrangian::MdVec& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); };
        if (nMols) {
            const double n = double(nMols);
            log_ << "Number of molecules in system = " << nMols << "\n"
                 << "Overall number density = " << num(double(nMols) / meshVolume) << "\n"
                 << "Overall mass density = " << num(mass / meshVolume) << "\n"
                 << "Average linear momentum per molecule = "
                 << vec(lagrangian::MdVec{linMom.x / n, linMom.y / n, linMom.z / n}) << ' ' << num(magv(linMom) / n)
                 << "\n"
                 << "Average angular momentum per molecule = " << vec(angMom) << ' ' << num(magv(angMom) / n) << "\n"
                 << "Maximum |velocity| = " << num(maxV) << "\n"
                 << "Average linear KE per molecule = " << num(linKE / n) << "\n"
                 << "Average angular KE per molecule = " << num(angKE / n) << "\n"
                 << "Average PE per molecule = " << num(pe / n) << "\n"
                 << "Average TE per molecule = " << num((linKE + angKE + pe) / n) << "\n";
        } else {
            log_ << "No molecules in system\n";
        }

        // temperatureAndPressure.H
        accLinearMomentum = {accLinearMomentum.x + linMom.x, accLinearMomentum.y + linMom.y,
                             accLinearMomentum.z + linMom.z};
        accMass += mass;
        accLinearKE += linKE;
        accAngularKE += angKE;
        accPE += pe;
        accRDotF += rDotF;
        accNMols += nMols;
        accDOFs += dofs;
        const bool writeTime = time_->writeTime();
        if (writeTime) {
            if (accNMols) {
                log_ << "calculating averages\n";
                const double m2 = accLinearMomentum.x * accLinearMomentum.x +
                                  accLinearMomentum.y * accLinearMomentum.y + accLinearMomentum.z * accLinearMomentum.z;
                averageTemperature =
                    (2.0 / (kBoltzmann * double(accDOFs)) * (accLinearKE + accAngularKE - 0.5 * m2 / accMass));
                // accumulatedNMols/nAveragingSteps is an integer division.
                averagePressure = ((double(accNMols / nAveragingSteps) * kBoltzmann * averageTemperature +
                                    accRDotF / (6.0 * double(nAveragingSteps))) /
                                   meshVolume);
                log_ << "----------------------------------------\nAveraged properties\n"
                     << "Average |velocity| = " << num(magv(accLinearMomentum) / accMass) << "\n"
                     << "Average temperature = " << num(averageTemperature) << "\n"
                     << "Average pressure = " << num(averagePressure) << "\n"
                     << "----------------------------------------\n";
            } else {
                log_ << "Not averaging temperature and pressure: no molecules in system\n";
            }
            accLinearMomentum = {};
            accMass = accLinearKE = accAngularKE = accPE = accRDotF = 0;
            accNMols = accDOFs = 0;
        }
        // temperatureEquilibration.H
        if (mode_ == Mode::equilibration && writeTime)
            cloud_->applyConstraintsAndThermostats(targetTemperature, averageTemperature);

        ++nIterations_;
        if (writeTime) {
            writeFields();
            nAveragingSteps = 0;
        }
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

MdInitialiseSolver::MdInitialiseSolver(const std::string& caseDir, std::ostream& log)
    : MdSolver(caseDir, log, Mode::initialise) {}

int MdInitialiseSolver::run() {
    cloud_->initialiseMolecules(mdInitialiseDict(case_));
    long long added = static_cast<long long>(cloud_->molecules().size());
    if (parallel::active()) added = parallel::sum(added);
    log_ << "\nTotal number of molecules added: " << added << "\n\n";
    if (parallel::master()) pot_->writeIdList(case_.dir());
    // mesh.write() with IOstream::defaultPrecision(15).
    cloud_->write(case_.dataDir() + "/" + startTimeName_, 15);
    reportNotices(true);
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
