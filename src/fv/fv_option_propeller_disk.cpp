// VelaCFD - GPU-accelerated CFD solver
// Copyright (c) 2026 Omar Zaki. Licensed under the PolyForm Noncommercial
// License 1.0.0; see LICENSE for details.

// OpenFOAM 14's propellerDisk fvModel (type foundationPropellerDisk once
// translated): an actuator disk over a cell zone whose thrust T and torque Q
// follow the propeller's open-water curve Kt(J), Kq(J) at the advance ratio
// J of the zone's volume-averaged normal velocity, corrected once for the
// disk's own induced velocity. The axial and tangential force densities
// vary with the radius as r* sqrt(1 - r*) (Hough and Ordway's
// distribution), outside the hub. With `adjustment` the rotation speed n
// follows, after startTime, the balance of the hull resistance (a forces
// sub-dictionary), the skin-friction correction and the thrust.
// The momentum equation's source takes -V rho f in each cell (OpenFOAM's
// Usource += V f of the model's matrix).

#include <cmath>
#include <filesystem>
#include <fstream>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

namespace {

namespace fs = std::filesystem;

constexpr scalar pi = scalar(3.14159265358979323846);

class FoundationPropellerDisk final : public FvOption {
public:
    FoundationPropellerDisk(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        sel_.read(c, host);
        if (c.findEntry("phase"))
            io::refuse("fvModels", name_ + ": propellerDisk of one phase (`phase`) is not supported yet");
        UName_ = c.getOrDefault<std::string>("U", "U");
        setFieldNames({UName_});
        const auto& C = host.ctx.mesh().hostGeometry().cellCentres;
        const auto& V = host.ctx.mesh().hostGeometry().cellVolumes;
        if (c.findEntry("centre")) {
            centre_ = c.get<Vec3>("centre");
        } else {
            Vec3 s{};
            for (label i : sel_.cells) s += V[i] * C[i];
            centre_ = s / sel_.V;
        }
        const Vec3 nrm = c.get<Vec3>("normal");
        normal_ = nrm / mag(nrm);
        scalar n = c.get<scalar>("n");
        rotationDir_ = n > 0 ? scalar(1) : n < 0 ? scalar(-1) : scalar(0);
        n_ = std::abs(n);
        dProp_ = c.get<scalar>("dPropeller");
        dHub_ = c.get<scalar>("dHub");
        readCurve(c.subDict("propellerCurve"));
        log_ = c.getOrDefault<bool>("log", false);
        adjustment_ = c.getOrDefault<bool>("adjustment", false);
        if (adjustment_) {
            const io::Dictionary& f = c.subDict("forces");
            f.findEntry("type");
            f.findEntry("libs");
            f.findEntry("log");
            f.findEntry("writeControl");
            f.findEntry("writeInterval");
            f.findEntry("CofR");
            forcePatches_ = f.get<std::vector<std::string>>("patches");
            forceRho_ = f.getOrDefault<std::string>("rho", "rho");
            if (forceRho_ == "rhoInf") rhoInf_ = f.get<scalar>("rhoInf");
            deltaTStar_ = c.get<scalar>("deltaTStar");
            Tmin_ = c.get<scalar>("Tmin");
            sfc_ = c.get<scalar>("sfc");
            startTime_ = c.get<scalar>("startTime");
            nFraction_ = c.get<scalar>("nFraction");
            resistanceFraction_ = c.getOrDefault<scalar>("resistanceFraction", 1);
            resistanceDirection_ = c.findEntry("resistanceDirection") ? c.get<Vec3>("resistanceDirection") : normal_;
            if (!host.patchForce)
                io::refuse("fvModels", name_ +
                                           ": the propellerDisk adjustment needs patch forces, which this "
                                           "solver does not offer");
            // <time>/propellerDisk:n (typedName; READ_IF_PRESENT).
            const fs::path np = fs::path(host.dir(host.startTime)) / "propellerDisk:n";
            if (fs::exists(np)) {
                io::ParseOptions po;
                po.caseDir = host.caseDir;
                const io::Dictionary d = io::readDictionary(np.string(), po);
                const io::TokenList& t = d.lookupStream("value");
                for (auto it = t.rbegin(); it != t.rend(); ++it)
                    if (it->isNumber()) {
                        n_ = static_cast<scalar>(it->number());
                        break;
                    }
            }
        }
        nOld_ = n_;
        lastTime_ = host.time();
        // diskThickness: V_zone/(pi max|C - centre|^2).
        scalar r2 = 0;
        for (label i : sel_.cells) r2 = std::max(r2, magSqr(C[i] - centre_));
        delta_ = sel_.V / (pi * r2);
        force_ = std::vector<Vec3>(static_cast<std::size_t>(host.ctx.nCells()), Vec3{});
    }

    ~FoundationPropellerDisk() override {
        if (logFile_ && !row_.empty()) *logFile_ << row_;
    }

    void addSup(fvVectorMatrix& eqn, label) override { add(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override { add(eqn, &rho); }

    std::vector<io::FieldData> writeData() const override {
        io::FieldData out;
        out.name = "propellerDisk:force";  // typedName: the model type
        out.className = "volVectorField::Internal";
        out.nComponents = 3;
        out.dimensions.exponents = {1, -2, -2, 0, 0, 0, 0};
        bool uniform = true;
        for (const Vec3& f : force_)
            uniform = uniform && f.x == force_.front().x && f.y == force_.front().y && f.z == force_.front().z;
        out.internalUniform = uniform && !force_.empty();
        for (std::size_t i = 0; i < (out.internalUniform ? std::size_t(1) : force_.size()); ++i)
            for (scalar x : {force_[i].x, force_[i].y, force_[i].z}) out.internal.push_back(static_cast<double>(x));
        return {out};
    }

    void write(const std::string& timeDir) const override {
        if (!adjustment_) return;
        std::ofstream o(fs::path(timeDir) / "propellerDisk:n");
        o.precision(host_.writePrecision > 0 ? host_.writePrecision : 6);
        o << "FoamFile\n{\n    format      ascii;\n    class       uniformDimensionedScalarField;\n"
          << "    location    \"" << fs::path(timeDir).filename().string()
          << "\";\n    object      propellerDisk:n;\n}\n\ndimensions      [0 0 -1 0 0 0 0];\n\nvalue           " << n_
          << ";\n";
    }

private:
    CellSelection sel_;
    std::string UName_;
    Vec3 centre_{}, normal_{};
    scalar rotationDir_ = 1, n_ = 0, nOld_ = 0, dProp_ = 0, dHub_ = 0, delta_ = 0;
    std::vector<scalar> J_;
    std::vector<scalar> Kt_, Kq_;
    mutable label index_ = -1;
    bool log_ = false, adjustment_ = false;
    std::vector<std::string> forcePatches_;
    std::string forceRho_;
    scalar rhoInf_ = 1;
    scalar deltaTStar_ = 1, Tmin_ = 0, sfc_ = 0, startTime_ = 0, nFraction_ = 0, resistanceFraction_ = 1;
    Vec3 resistanceDirection_{};
    double lastTime_ = 0;
    std::vector<Vec3> force_;
    std::unique_ptr<std::ofstream> logFile_;

    void readCurve(const io::Dictionary& d) {
        const std::string t = d.get<std::string>("type");
        if (t != "table") io::refuse("fvModels", name_ + ": propellerCurve type " + t + " is not supported (table is)");
        if (d.findEntry("outOfBounds") || d.findEntry("interpolationScheme"))
            io::refuse("fvModels", name_ + ": propellerCurve outOfBounds/interpolationScheme are not supported");
        const std::string v = io::toString(d.lookupStream("values"));
        static const std::regex num(R"([-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?)");
        std::vector<scalar> x;
        for (auto it = std::sregex_iterator(v.begin(), v.end(), num); it != std::sregex_iterator(); ++it)
            x.push_back(static_cast<scalar>(std::stod(it->str())));
        if (x.size() < 3 || x.size() % 3 != 0)
            io::refuse("fvModels", name_ + ": propellerCurve values must be a list of (J (Kt Kq))");
        for (std::size_t i = 0; i < x.size(); i += 3) {
            J_.push_back(x[i]);
            Kt_.push_back(x[i + 1]);
            Kq_.push_back(x[i + 2]);
        }
    }

    // Function1s::Table with linear interpolation, clamped (OpenFOAM's
    // linearInterpolationWeights, which keeps the last interval).
    void curve(scalar J, scalar& Kt, scalar& Kq) const {
        const label n = static_cast<label>(J_.size());
        const bool keep = (index_ == -1 && J <= J_.front()) ||
                          (index_ >= 0 && index_ < n - 1 && J >= J_[index_] && J <= J_[index_ + 1]) ||
                          (index_ == n - 1 && J >= J_.back());
        if (!keep) {
            index_ = -1;
            for (label i = 0; i < n; ++i)
                if (J_[i] < J) index_ = i;
        }
        if (index_ == -1 || index_ == n - 1) {
            const label i = index_ == -1 ? 0 : n - 1;
            Kt = scalar(1) * Kt_[i];
            Kq = scalar(1) * Kq_[i];
            return;
        }
        const scalar f = (J - J_[index_]) / (J_[index_ + 1] - J_[index_]);
        const scalar w0 = 1 - f;
        Kt = w0 * Kt_[index_];
        Kt += f * Kt_[index_ + 1];
        Kq = w0 * Kq_[index_];
        Kq += f * Kq_[index_ + 1];
    }

    void correctn(scalar T, const std::vector<scalar>& rhoCells) {
        if (!(host_.time() > startTime_)) return;
        const auto& V = host_.ctx.mesh().hostGeometry().cellVolumes;
        // The forces' density averaged over the zone (rhoInf: uniform).
        scalar rho = rhoInf_;
        if (forceRho_ != "rhoInf") {
            if (rhoCells.empty())
                io::refuse("fvModels", name_ + ": the propellerDisk adjustment with forces rho " + forceRho_ +
                                           " needs a density field (set rho rhoInf)");
            scalar s = 0;
            for (label i : sel_.cells) s += V[i] * rhoCells[static_cast<std::size_t>(i)];
            rho = s / sel_.V;
        }
        const Vec3 F = host_.patchForce(forcePatches_, forceRho_, rhoInf_);
        const scalar res = -resistanceFraction_ * dot(F, resistanceDirection_);
        const scalar n = n_;
        const scalar beta = std::max(Tmin_, T * rho) / (n * n);
        const scalar diffForce = (res - sfc_ - T * rho);
        scalar deltaN = static_cast<scalar>(host_.deltaT()) * (diffForce / (2 * beta * n * deltaTStar_));
        const scalar magDeltaN = std::min(std::abs(deltaN), nFraction_ * n);
        deltaN = (deltaN > 0 ? scalar(1) : deltaN < 0 ? scalar(-1) : scalar(0)) * magDeltaN;
        n_ = nOld_ + deltaN;
    }

public:
    // Public only because it holds extended __device__ lambdas (nvcc).
    void add(fvVectorMatrix& eqn, const volScalarField* rhoField) {
        if (host_.time() != lastTime_) {
            nOld_ = n_;
            lastTime_ = host_.time();
        }
        const auto& C = host_.ctx.mesh().hostGeometry().cellCentres;
        const auto& V = host_.ctx.mesh().hostGeometry().cellVolumes;
        const std::vector<Vec3> U = eqn.psi().internal().toHost();
        std::vector<scalar> rho;
        if (rhoField) rho = rhoField->internal().toHost();
        const scalar rHub = scalar(0.5) * dHub_, rProp = scalar(0.5) * dProp_;
        const scalar A = (rProp - rHub) * (rProp - rHub) * pi;
        const scalar n = n_;
        // J: |sum V (normal & U) / V_zone / (n D)|.
        scalar VUn = 0;
        for (label i : sel_.cells) VUn += V[i] * dot(normal_, U[static_cast<std::size_t>(i)]);
        const scalar J = std::abs((VUn / sel_.V) / (n * dProp_));
        const scalar Udisk = n * dProp_ * J;
        const scalar phiDisk = Udisk * A;
        if (!(phiDisk > scalar(1e-15))) return;
        scalar Kt = 0, Kq = 0;
        curve(J, Kt, Kq);
        scalar T = Kt * (n * n) * std::pow(dProp_, 4);
        const scalar Ucorr = T / (2 * phiDisk);
        const scalar Jcorr = (Udisk - Ucorr) / (n * dProp_);
        curve(Jcorr, Kt, Kq);
        T = Kt * (n * n) * std::pow(dProp_, 4);
        const scalar Q = Kq * (n * n) * std::pow(dProp_, 5);
        if (adjustment_) correctn(T, rho);
        const scalar Ax = (scalar(105) / scalar(8.0)) * T / (delta_ * pi * (rProp - rHub) * (3 * rHub + 4 * rProp));
        const scalar At =
            (scalar(105) / scalar(8.0)) * Q / (delta_ * pi * rProp * (rProp - rHub) * (3 * rHub + 4 * rProp));
        std::vector<label> cells;
        std::vector<Vec3> src;
        Vec3 force{}, moment{};
        for (label c : sel_.cells) {
            const Vec3 r = C[c] - centre_;
            const scalar magr = mag(r);
            if (!(magr > rHub)) continue;
            const scalar rPrime = magr / rProp;
            const scalar rHubPrime = rHub / rProp;
            const scalar rStar = std::min((rPrime - rHubPrime) / (1 - rHubPrime), scalar(1));
            const scalar Faxial = Ax * rStar * std::sqrt(1 - rStar);
            const scalar Ftangential = At * rStar * std::sqrt(1 - rStar) / (rStar * (1 - rHubPrime) + rHubPrime);
            const Vec3 ro = cross(r, normal_);
            const Vec3 rotationVector = (ro / mag(ro)) * rotationDir_;
            const scalar rc = rhoField ? rho[static_cast<std::size_t>(c)] : scalar(1);
            const Vec3 f = (scalar(1) * rc) * (Faxial * normal_ + Ftangential * rotationVector);
            force_[static_cast<std::size_t>(c)] = f;
            const Vec3 Vfi = V[c] * f;
            force += Vfi;
            moment += cross(r, Vfi);
            cells.push_back(c);
            src.push_back(Vfi);
        }
        if (log_) logRow(n, J, Jcorr, Udisk, Ucorr, Kt, Kq, T, Q, force, moment);
        if (cells.empty()) return;
        Array<label> dc;
        dc.assign(cells);
        Array<Vec3> ds;
        ds.assign(src);
        const label* ci = dc.data();
        const Vec3* si = ds.data();
        Vec3* S = eqn.source().data();
        parallel_for(static_cast<label>(cells.size()), VELA_LAMBDA(label i) { S[ci[i]] -= si[i]; });
    }

private:
    // postProcessing/<name>/<startTime>/propellerDisk.dat, one row per
    // time step (the last call of the step overwrites the earlier ones).
    double rowTime_ = -1;
    std::string row_;
    void logRow(scalar n, scalar J, scalar Jcorr, scalar Udisk, scalar Ucorr, scalar Kt, scalar Kq, scalar T, scalar Q,
                const Vec3& F, const Vec3& M) {
        if (!logFile_) {
            const fs::path d = fs::path(host_.caseDir) / "postProcessing" / name_ / host_.startTime;
            fs::create_directories(d);
            logFile_ = std::make_unique<std::ofstream>(d / "propellerDisk.dat");
            *logFile_ << "# Time\tn\tJ\tJcorr\tUdisk\tUcorr\tKt\tKq\tT/rho\tQ/rho\tforce\tmoment\n";
        }
        const double t = host_.time();
        if (t != rowTime_ && !row_.empty()) {
            *logFile_ << row_;
            logFile_->flush();
        }
        rowTime_ = t;
        std::ostringstream s;
        s.precision(6);
        s << host_.num(t);
        for (scalar x : {n, J, Jcorr, Udisk, Ucorr, Kt, Kq, T, Q}) s << '\t' << x;
        s << "\t(" << F.x << ' ' << F.y << ' ' << F.z << ")\t(" << M.x << ' ' << M.y << ' ' << M.z << ")\n";
        row_ = s.str();
    }
};

}  // namespace

std::unique_ptr<FvOption> makePropellerDiskOption(const std::string& name, const std::string& type,
                                                  const io::Dictionary& dict, const OptionsHost& host) {
    if (type != "foundationPropellerDisk") return nullptr;
    return std::make_unique<FoundationPropellerDisk>(name, type, dict, host);
}

}  // namespace vela::fv
