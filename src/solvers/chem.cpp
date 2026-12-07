// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// chemFoam (OpenFOAM v1912, applications/solvers/combustion/chemFoam): the
// single-cell chemistry solver. Each time step: the chemistry over the step
// (its heat release accumulates into integratedHeat), the species
// ddt(rho, Yi) = RR_i, the enthalpy from the accumulated heat (constant
// pressure: h0 + integratedHeat; constant volume: u0 + p/rho +
// integratedHeat) and then, at constant volume, p = rho0 R T with the
// mixture's gas constant. With adjustTimeStep the next step is the
// chemistry's own time step, at most maxDeltaT.
#include "vela/solvers/chem.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

// Info and the chemFoam.out stream use the writePrecision (OpenFOAM's
// IOstream::defaultPrecision, 6 unless set).
int gPrecision = 6;

std::string fmtG(double x, int precision = gPrecision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, x);
    return buf;
}

scalar cellValue(const fv::volScalarField& f) { return f.internal().toHost()[0]; }

void setCell(fv::volScalarField& f, scalar v) {
    std::vector<scalar> h = f.internal().toHost();
    h[0] = v;
    f.internal().assign(h);
}

scalar deviceValue(const scalar* p) {
    scalar v = 0;
    mem::copyBackendToHost(&v, p, sizeof(scalar));
    return v;
}

}  // namespace

io::FieldData ChemFoamSolver::uniformField(const std::string& name, const io::DimensionSet& dims, double value) const {
    io::FieldData d;
    d.name = name;
    d.className = "volScalarField";
    d.dimensions = dims;
    d.internalUniform = true;
    d.internal = {value};
    io::PatchFieldData pd;
    pd.name = "boundary";
    pd.type = "empty";
    d.patches.push_back(pd);
    return d;
}

ChemFoamSolver::ChemFoamSolver(const std::string& caseDir, std::ostream& log) : log_(log), case_(caseDir) {
    const io::ControlDict& control = case_.control();
    if (control.writeOptions().precision > 0) gPrecision = control.writeOptions().precision;
    log_ << "Create time\n\n";
    // createControls.H: both are required.
    adjustTimeStep_ = control.dict.get<bool>("adjustTimeStep");
    maxDeltaT_ = control.dict.get<double>("maxDeltaT");

    // createSingleCellMesh.H: one unit cube, all faces in the empty patch
    // "boundary".
    log_ << "Constructing single cell mesh\n\n";
    polyMesh_ = makeBoxMesh(1, 1, 1);
    {
        Patch b;
        b.name = "boundary";
        b.type = "empty";
        b.start = polyMesh_.nInternalFaces();
        b.size = polyMesh_.nBoundaryFaces();
        polyMesh_.patches = {b};
    }
    mesh_ = std::make_unique<FvMesh>(polyMesh_);
    ctx_ = std::make_unique<fv::FvContext>(*mesh_);

    // readInitialConditions.H (first part)
    log_ << "Reading initial conditions.\n\n";
    const std::string icFile = case_.constantDir() + "/initialConditions";
    initial_ = std::make_unique<io::Dictionary>(io::readDictionary(icFile, case_.parseOptions()));
    io::notices().watch(*initial_, icFile);
    const io::Dictionary& ic = *initial_;
    p0_ = static_cast<scalar>(ic.get<double>("p"));
    T0_ = static_cast<scalar>(ic.get<double>("T"));

    // createBaseFields.H and the thermo: p and T at their initial values.
    log_ << "Creating base fields for time " << io::timeName(control.startTime, control) << "\n";
    const io::DimensionSet dimP = dimensions(1, -1, -2);
    io::DimensionSet dimT;
    dimT.exponents[3] = 1;
    p_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, uniformField("p", dimP, p0_)));
    log_ << "Reading thermophysical properties\n\n";
    const thermo::ThermoSettings ts = thermo::readThermophysicalProperties(case_);
    if (ts.type != "hePsiThermo" || ts.mixture != "reactingMixture")
        io::refuse("thermophysicalProperties",
                   "chemFoam needs hePsiThermo with reactingMixture (" + ts.type + ", " + ts.mixture + ")");
    if (ts.speciesProps.empty() || ts.speciesProps[0].energy != thermo::ThermoProperties::sensibleEnthalpy)
        io::refuse("thermophysicalProperties", "chemFoam needs the energy sensibleEnthalpy (thermo.validate h)");
    const std::size_t nSp = ts.species.size();
    std::vector<io::FieldData> Ydata;
    for (const std::string& sp : ts.species) Ydata.push_back(uniformField(sp, io::DimensionSet{}, 1.0));
    thermo_ =
        std::make_unique<thermo::FluidThermo>(*ctx_, ts, uniformField("T", dimT, T0_), *p_, Ydata, io::FieldData{});
    for (const thermo::ThermoProperties& sp : ts.speciesProps) W_.push_back(sp.W);

    // readInitialConditions.H: the composition, h0 = sum Y_i Hs_i(p, T0).
    const std::string constProp = ic.get<std::string>("constantProperty");
    if (constProp != "pressure" && constProp != "volume")
        throw std::runtime_error(icFile + ": unknown constantProperty type " + constProp +
                                 " (valid types are: pressure volume)");
    constantVolume_ = constProp == "volume";
    const std::string basis = ic.get<std::string>("fractionBasis");
    if (basis != "mass" && basis != "mole")
        throw std::runtime_error(icFile + ": unknown fractionBasis type " + basis + " (valid types are: mass or mole)");
    const io::Dictionary& fr = ic.subDict("fractions");
    std::vector<scalar> Y0(nSp, 0), X0(nSp, 0);
    if (basis == "mole") {
        for (std::size_t i = 0; i < nSp; ++i)
            if (fr.found(ts.species[i])) X0[i] = static_cast<scalar>(fr.get<double>(ts.species[i]));
        scalar mw = 0, mTot = 0;
        for (scalar x : X0) mTot += x;
        for (std::size_t i = 0; i < nSp; ++i) {
            X0[i] /= mTot;
            mw += W_[i] * X0[i];
        }
        for (std::size_t i = 0; i < nSp; ++i) Y0[i] = X0[i] * W_[i] / mw;
    } else {
        for (std::size_t i = 0; i < nSp; ++i)
            if (fr.found(ts.species[i])) Y0[i] = static_cast<scalar>(fr.get<double>(ts.species[i]));
        scalar invW = 0, mTot = 0;
        for (scalar y : Y0) mTot += y;
        for (std::size_t i = 0; i < nSp; ++i) {
            Y0[i] /= mTot;
            invW += Y0[i] / W_[i];
        }
    }
    const scalar pc = cellValue(*p_);
    h0_ = 0;
    for (std::size_t i = 0; i < nSp; ++i) {
        fv::volScalarField& Yi = thermo_->Y(static_cast<label>(i));
        Yi.internal().assign(std::vector<scalar>(1, Y0[i]));
        h0_ += Y0[i] * ts.speciesProps[i].Hs(pc, T0_);
    }
    thermo_->he().internal().assign(std::vector<scalar>(1, h0_));
    thermo_->correct();

    rho_ = std::make_unique<fv::volScalarField>(*ctx_, "rho", scalar(0), "empty");
    thermo_->rho(*rho_);
    rho0_ = cellValue(*rho_);
    u0_ = h0_ - p0_ / rho0_;
    Rspecific_ = std::make_unique<fv::volScalarField>(*ctx_, "Rspecific", p0_ / (rho0_ * T0_), "empty");

    thermo::ChemistrySettings cs = thermo::readChemistrySettings(case_, false);
    if (!cs.on) io::refuse("chemistryProperties", "chemFoam with the chemistry off");
    chemistry_ = std::make_unique<thermo::Chemistry>(*ctx_, *thermo_, cs);
    dtChem_ = static_cast<double>(chemistry_->deltaTChem(0));

    log_ << constProp << " will be held constant.\n"
         << " p   = " << fmtG(cellValue(*p_)) << " [Pa]\n"
         << " T   = " << fmtG(cellValue(thermo_->T())) << " [K] \n"
         << " rho = " << fmtG(cellValue(*rho_)) << " [kg/m3]\n\n";

    time_ = std::make_unique<RunTime>(control, control.startTime, 0);

    // createBaseFields.H writes Ydefault, p and T into the start time.
    {
        const std::string t = time_->timeName();
        const std::string dir = case_.dataDir() + "/" + t;
        std::filesystem::create_directories(dir);
        const io::WriteOptions wo = control.writeOptions();
        io::writeField(dir + "/Ydefault", uniformField("Ydefault", io::DimensionSet{}, 1.0), t, wo);
        io::writeField(dir + "/p", uniformField("p", dimP, p0_), t, wo);
        io::writeField(dir + "/T", uniformField("T", dimT, T0_), t, wo);
    }
    io::notices().report(log_);
}

void ChemFoamSolver::postProcess(const std::vector<std::string>& /*times*/) {
    io::refuse("chemFoam", "chemFoam -postProcess is not supported");
}

void ChemFoamSolver::write() {
    std::vector<io::FieldData> data;
    const io::DimensionSet dimless;
    for (label i = 0; i < thermo_->nSpecies(); ++i)
        data.push_back(toFieldData(thermo_->Y(i), uniformField(thermo_->Y(i).name(), dimless, 0)));
    io::DimensionSet dimT;
    dimT.exponents[3] = 1;
    data.push_back(toFieldData(thermo_->T(), uniformField("T", dimT, 0)));
    data.push_back(toFieldData(*p_, uniformField("p", dimensions(1, -1, -2), 0)));
    data.push_back(toFieldData(*rho_, uniformField("rho", dimensions(1, -3, 0), 0)));
    io::DimensionSet dimR = dimensions(0, 2, -2);
    dimR.exponents[3] = -1;
    data.push_back(toFieldData(*Rspecific_, uniformField("Rspecific", dimR, 0)));
    // createFields.H: phi = linearInterpolate(U) & Sf, no faces here.
    const fv::surfaceScalarField phi(*ctx_, "phi");
    data.push_back(toFieldData(phi, dimensions(0, 3, -1)));
    std::vector<const io::FieldData*> ptrs;
    for (const auto& d : data) ptrs.push_back(&d);
    case_.writeTime(time_->value(), ptrs, time_->timeIndex(), time_->deltaT());
}

int ChemFoamSolver::run() {
    log_ << "\nStarting time loop\n\n";
    std::ofstream post(case_.dir() + "/chemFoam.out");
    post << "# Time\tTemperature [K]\tPressure [Pa]\n";
    const label nSp = thermo_->nSpecies();
    linalg::LinearSolver* ySolver = nullptr;
    std::unique_ptr<linalg::LinearSolver> ySolverOwn;
    Array<scalar> qdot(1);
    while (time_->running()) {
        // setDeltaT.H
        if (adjustTimeStep_) {
            time_->setDeltaT(std::min(dtChem_, maxDeltaT_));
            log_ << "deltaT = " << fmtG(time_->deltaT()) << "\n";
        }
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        const scalar dt = static_cast<scalar>(time_->deltaT());

        // solveChemistry.H
        chemistry_->solve(dt);
        // StandardChemistryModel::solve: the step may at most double.
        dtChem_ = std::min(static_cast<double>(chemistry_->deltaTMin()), 2.0 * time_->deltaT());
        chemistry_->Qdot(qdot.data());
        const scalar rhoC = cellValue(*rho_);
        const scalar Qdot = qdot.toHost()[0] / rhoC;
        integratedHeat_ += Qdot * dt;

        // YEqn.H: ddt(rho, Yi) - RR_i = 0 for every specie. rho.oldTime() is
        // rho itself (it changes only at the end of the step).
        if (!ySolver) {
            ySolverOwn = linalg::makeSolver(fv::solverControls(io::solverDict(case_.fvSolution(), "Yi")));
            ySolver = ySolverOwn.get();
        }
        const scalar V = 1;
        for (label i = 0; i < nSp; ++i) {
            fv::volScalarField& Yi = thermo_->Y(i);
            const scalar y0 = cellValue(Yi);
            const scalar rr = deviceValue(chemistry_->RR(i));
            fv::fvScalarMatrix eqn(Yi);
            const scalar d = rhoC * V / dt, b = rhoC * y0 * V / dt + rr * V;
            mem::copyHostToBackend(eqn.ldu().diag().data(), &d, sizeof(scalar));
            eqn.source().assign(std::vector<scalar>(1, b));
            for (const linalg::SolverPerformance& perf : eqn.solve(*ySolver)) log_ << perf.str(6) << "\n";
        }

        // hEqn.H
        {
            const scalar h = constantVolume_ ? u0_ + cellValue(*p_) / rhoC + integratedHeat_ : h0_ + integratedHeat_;
            thermo_->he().internal().assign(std::vector<scalar>(1, h));
            thermo_->correct();
        }

        // pEqn.H
        thermo_->rho(*rho_);
        if (constantVolume_) {
            scalar invW = 0;
            for (label i = 0; i < nSp; ++i) invW += cellValue(thermo_->Y(i)) / W_[static_cast<std::size_t>(i)];
            const scalar R = static_cast<scalar>(thermo::universalGasConstant()) * invW;
            setCell(*Rspecific_, R);
            setCell(*p_, rho0_ * R * cellValue(thermo_->T()));
            setCell(*rho_, rho0_);
        }

        // output.H
        if (time_->writeTime()) write();
        const scalar T = cellValue(thermo_->T()), p = cellValue(*p_);
        log_ << "Qdot = " << fmtG(Qdot) << ", T = " << fmtG(T) << ", p = " << fmtG(p) << ", " << thermo_->Y(0).name()
             << " = " << fmtG(cellValue(thermo_->Y(0))) << "\n";
        post << fmtG(time_->value()) << '\t' << fmtG(T) << '\t' << fmtG(p) << '\n';
        log_ << "ExecutionTime = 0 s\n\n";
    }
    log_ << "Number of steps = " << time_->timeIndex() << "\n";
    io::notices().scanUnread();
    io::notices().report(log_);
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
