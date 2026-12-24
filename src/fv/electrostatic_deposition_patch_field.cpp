// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/electrostatic_deposition_patch_field.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

#include "vela/core/memory.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

constexpr double kGreat = 1e15;  // OpenFOAM's GREAT in double precision
constexpr double kSmall = 1e-15;

std::vector<double> perFace(const io::Dictionary& d, const std::string& key, label n, const std::string& where,
                            bool required) {
    if (!d.found(key)) {
        if (required) throw std::runtime_error(where + ": missing entry '" + key + "'");
        return std::vector<double>(static_cast<std::size_t>(n), 0.0);
    }
    if (d.isDict(key)) io::refuse("electrostaticDeposition", where + ": " + key + " as a dictionary");
    const io::TokenList& t = d.lookupStream(key);
    if (t.empty() || !t.front().isWord() || (t.front().text != "uniform" && t.front().text != "nonuniform"))
        io::refuse("electrostaticDeposition",
                   where + ": " + key + " other than a uniform or nonuniform value (PatchFunction1)");
    const std::vector<scalar> v = readPatchValues<scalar>(d, key, n);
    std::vector<double> out(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i)
        out[static_cast<std::size_t>(i)] = double(v.size() == 1 ? v[0] : v[static_cast<std::size_t>(i)]);
    return out;
}

double nonNegative(const io::Dictionary& d, const std::string& key, double def, const std::string& where) {
    const double v = d.getOrDefault<double>(key, def);
    if (v < 0) throw std::runtime_error(where + ": " + key + " must be at least 0");
    return v;
}

std::string listText(const std::vector<double>& v) {
    char buf[64];
    bool same = !v.empty();
    for (double x : v) same = same && x == v.front();
    if (same || v.empty()) {
        std::snprintf(buf, sizeof(buf), "uniform %.17g", v.empty() ? 0.0 : v.front());
        return buf;
    }
    std::string s = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
    for (std::size_t i = 0; i < v.size(); ++i) {
        std::snprintf(buf, sizeof(buf), i ? " %.17g" : "%.17g", v[i]);
        s += buf;
    }
    return s + ")";
}

}  // namespace

ElectrostaticDepositionPatchField::ElectrostaticDepositionPatchField(const FvContext& ctx, label patchi,
                                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, spec, "electrostaticDeposition") {
    const std::string where =
        "patch " + ctx.patches()[static_cast<std::size_t>(patchi)].name + " (electrostaticDeposition)";
    if (!spec.dict) throw std::runtime_error(where + ": no dictionary");
    if (parallel::active()) io::refuse("electrostaticDeposition", where + ": decomposed runs");
    const io::Dictionary& d = *spec.dict;
    h_ = perFace(d, "h", size_, where, true);
    qcum_ = perFace(d, "qCumulative", size_, where, false);
    Vfilm_ = perFace(d, "Vfilm", size_, where, false);
    Ceff_ = perFace(d, "CoulombicEfficiency", size_, where, true);
    resistivity_ = perFace(d, "resistivity", size_, where, true);
    jMin_ = nonNegative(d, "jMin", 0, where);
    qMin_ = nonNegative(d, "qMin", 0, where);
    Rbody_ = nonNegative(d, "Rbody", 0, where);
    Vi_ = d.getOrDefault<double>("Vi", 0.0);
    Vanode_ = d.getOrDefault<double>("Vanode", kGreat);
    sigma_ = d.getOrDefault<double>("sigma", 1.0);
    if (sigma_ < kSmall) throw std::runtime_error(where + ": sigma must be at least SMALL");
    if (d.isDict("phases")) {
        const io::Dictionary& pd = d.subDict("phases");
        for (const std::string& k : pd.keys()) {
            if (!pd.isDict(k)) throw std::runtime_error(where + ": phases/" + k + " is not a dictionary");
            const double s = pd.subDict(k).get<double>("sigma");
            if (s < kSmall) throw std::runtime_error(where + ": phases/" + k + "/sigma must be at least SMALL");
            phases_.push_back(k);
            sigmas_.push_back(s);
        }
    }
}

void ElectrostaticDepositionPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    if (timeIndex_ == reg.timeIndex()) return;  // once per time step
    if (!args.internal || !args.boundary) {
        updated_ = false;
        return;
    }
    const double dt = reg.deltaT();
    const std::size_t n = static_cast<std::size_t>(size_);
    std::vector<double> sigma(n, sigma_);
    if (!phases_.empty()) {
        std::fill(sigma.begin(), sigma.end(), 0.0);
        for (std::size_t k = 0; k < phases_.size(); ++k) {
            if (!reg.scalarField(phases_[k]))
                throw std::runtime_error("electrostaticDeposition: no phase-fraction field " + phases_[k]);
            std::vector<scalar> a(n);
            if (n > 0) mem::copyBackendToHost(a.data(), patchValues(phases_[k]), n * sizeof(scalar));
            for (std::size_t i = 0; i < n; ++i) sigma[i] += double(a[i]) * sigmas_[k];
        }
    }
    // snGrad of the current wall value: deltaCoeffs (value - cell).
    std::vector<scalar> cells(static_cast<std::size_t>(ctx_.nCells())), wall(n), dc(n);
    std::vector<label> owner(n);
    if (n > 0) {
        const FvMeshView m = ctx_.mesh().view();
        mem::copyBackendToHost(cells.data(), static_cast<const scalar*>(args.internal), cells.size() * sizeof(scalar));
        mem::copyBackendToHost(wall.data(), static_cast<const scalar*>(args.boundary) + bstart_, n * sizeof(scalar));
        mem::copyBackendToHost(dc.data(), m.deltaCoeffs + start_, n * sizeof(scalar));
        mem::copyBackendToHost(owner.data(), m.owner + start_, n * sizeof(label));
    }
    std::vector<double> value(n), dh(n), jn(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double sn = double(dc[i]) * (double(wall[i]) - double(cells[static_cast<std::size_t>(owner[i])]));
        const double j = -sigma[i] * sn;
        double jp = std::max(j, 0.0);
        jp = std::round(jp * 1e8) / 1e8;
        jn[i] = jp;
        dh[i] = std::max(Ceff_[i] * (jp - jMin_) * dt, 0.0);
        qcum_[i] += jp * dt;
        if (qcum_[i] < qMin_) dh[i] = 0;
        h_[i] += dh[i];
        // The film resistance takes the clipped step; the body voltage the
        // clipped, rounded current density (both modified in place).
        Vfilm_[i] = std::min(Vfilm_[i] + jp * (resistivity_[i] * dh[i]), Vanode_);
        value[i] = std::min(Vi_ + Vfilm_[i] + jp * Rbody_, Vanode_);
    }
    std::vector<scalar> rv(n);
    for (std::size_t i = 0; i < n; ++i) rv[i] = scalar(value[i]);
    if (n > 0) refValue().assign(rv);
    timeIndex_ = reg.timeIndex();
    double hMin = 1e300, hMax = -1e300, hSum = 0;
    for (double x : h_) {
        hMin = std::min(hMin, x);
        hMax = std::max(hMax, x);
        hSum += x;
    }
    if (n == 0) hMin = hMax = 0;
    char buf[256];
    std::snprintf(buf, sizeof(buf), "    patch: %s, h: min = %.6g, max = %.6g, average = %.6g\n\n",
                  ctx_.patches()[static_cast<std::size_t>(patchi_)].name.c_str(), hMin, hMax,
                  n ? hSum / double(n) : 0.0);
    std::cout << buf;
}

std::vector<std::pair<std::string, std::string>> ElectrostaticDepositionPatchField::stateEntries() const {
    // As v2412: the PatchFunction1 values as "constant" when uniform.
    auto fn = [](const std::vector<double>& v) {
        std::string t = listText(v);
        return t.rfind("uniform ", 0) == 0 ? "constant " + t.substr(8) : t;
    };
    return {{"h", listText(h_)},
            {"CoulombicEfficiency", fn(Ceff_)},
            {"resistivity", fn(resistivity_)},
            {"qCumulative", listText(qcum_)},
            {"Vfilm", listText(Vfilm_)}};
}

std::vector<std::string> ElectrostaticDepositionPatchField::droppedEntries() const {
    // Written only when they differ from the defaults.
    std::vector<std::string> out;
    if (jMin_ == 0) out.push_back("jMin");
    if (qMin_ == 0) out.push_back("qMin");
    if (Rbody_ == 0) out.push_back("Rbody");
    if (Vi_ == 0) out.push_back("Vi");
    if (Vanode_ == kGreat) out.push_back("Vanode");
    return out;
}

}  // namespace vela::fv
