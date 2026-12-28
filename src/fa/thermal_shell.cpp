// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/thermal_shell.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_operators.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fa {

namespace {

constexpr const char* kApp = "thermalShell";

void markUsedTree(const io::Entry& e) {
    e.markUsed();
    if (e.isDict())
        for (const io::Entry* c : e.dict().entries()) markUsedTree(*c);  // (pattern keys too)
}

// faSolution equation relaxation (the "equations" sub-dictionary or the
// flat relaxationFactors form); 0 when none applies.
double equationRelaxation(const io::Dictionary& faSolution, const std::string& field) {
    const io::Entry* r = faSolution.findEntry("relaxationFactors");
    if (!r || !r->isDict()) return 0;
    const io::Dictionary* d = &r->dict();
    if (const io::Entry* eq = d->findEntry("equations"); eq && eq->isDict()) {
        d = &eq->dict();
    } else if (const io::Entry* fl = d->findEntry("fields"); fl && fl->isDict()) {
        return 0;
    }
    if (d->found(field)) return d->get<double>(field);
    if (d->found("default")) return d->get<double>("default");
    return 0;
}

// v2606's suffix hint (regionFaModel and fa::option `suffixing`, looked up in
// <model>Coeffs, then in the dictionary): a switch that is false names the
// fields without a suffix, a true one or "default" with "_<region>", any
// other word is the suffix itself. Without the entry: no suffix.
std::string suffixHint(const io::Dictionary& dict, const std::string& coeffsName, const std::string& region) {
    std::string hint;
    const io::Dictionary* coeffs = dict.findDict(coeffsName);
    if (coeffs && coeffs->found("suffixing"))
        hint = coeffs->get<std::string>("suffixing");
    else if (dict.found("suffixing"))
        hint = dict.get<std::string>("suffixing");
    else
        return "";
    bool on = false;
    if (hint == "0" || hint == "1" || io::parseSwitch(hint, on)) return (on || hint == "1") ? "_" + region : "";
    return hint == "default" ? "_" + region : hint;
}

// A word entry that v2606 renamed: the new key, else the old one (v2606
// still reads it), else the default.
std::string renamedWord(const io::Dictionary& d, const char* key, const char* oldKey, const std::string& deflt) {
    if (d.found(key)) return d.get<std::string>(key);
    if (oldKey && d.found(oldKey)) return d.get<std::string>(oldKey);
    return deflt;
}

}  // namespace

// One fa::option of the case's faOptions.
struct ShellOption {
    enum class Kind { power, flux, coefficient, contact } kind{};
    std::string name, region, field;
    bool active = true;
    std::unique_ptr<fv::Function1<scalar>> Q, h, Ta;  // power/flux: Q; coefficient: h, Ta
    double emissivity = 0;
    double contactRes = 0;        // 1/sum(t/k), 0 without layers
    long long curTimeIndex = -1;  // contactHeatFluxSource: once per time index
};

class ThermalShellOptions {
public:
    io::Dictionary dict;
    std::vector<ShellOption> list;
};

std::string ThermalShell::areaName(const io::Dictionary& dict) {
    const std::string a = dict.getOrDefault<std::string>("area", "region0");
    return a == "region0" ? std::string() : a;
}

std::shared_ptr<ThermalShellOptions> ThermalShell::readOptions(const std::string& dataDirIn, const std::string& area) {
    const std::string dataDir = caseRoot(dataDirIn);
    auto r = std::make_shared<ThermalShellOptions>();
    // As v2412 (v2606 looks under finite-area/ first): constant/, then
    // system/. A named area (v2606) has only faOptions.<area> under
    // finite-area/.
    const bool v2606 = io::esiVersion() >= 2606;
    std::vector<std::string> candidates;
    if (!area.empty()) {
        candidates = {"constant/finite-area/faOptions." + area, "system/finite-area/faOptions." + area};
    } else {
        if (v2606) candidates = {"constant/finite-area/faOptions", "system/finite-area/faOptions"};
        candidates.push_back("constant/faOptions");
        candidates.push_back("system/faOptions");
    }
    std::string path;
    for (const std::string& c : candidates)
        if (io::fileExists(dataDir + "/" + c)) {
            path = dataDir + "/" + c;
            break;
        }
    if (path.empty()) return r;
    io::ParseOptions po;
    po.caseDir = dataDir;
    r->dict = io::readDictionary(path, po);
    const io::Dictionary& d = r->dict;
    io::notices().watch(d, path);
    for (const std::string& k : d.keys()) {
        const io::Entry* e = d.findEntry(k);
        if (!e->isDict()) continue;
        const io::Dictionary& o = e->dict();
        const std::string where = "faOptions " + k;
        ShellOption s;
        s.name = k;
        const std::string type = o.get<std::string>("type");
        s.region = o.get<std::string>("region");
        s.active = o.getOrDefault<bool>("active", true);
        const std::string sel = o.get<std::string>("selectionMode");
        if (sel != "all") io::refuse(kApp, where + ": selectionMode " + sel + " (all only)");
        for (const char* key : {"timeStart", "duration"})
            if (o.found(key)) io::refuse(kApp, where + ": " + key + " (time-limited options)");
        // The shell temperature the option acts on: v2412 `T` (default T,
        // never the shell's Ts_<region>, so such an option is refused
        // below); v2606 `Ts` (old name T), default "Ts" + suffix.
        const std::string defaultTs =
            v2606 ? "Ts" + suffixHint(o, type + "Coeffs", s.region) : std::string("T");
        if (type == "externalHeatFluxSource") {
            s.field = v2606 ? renamedWord(o, "Ts", "T", defaultTs) : o.getOrDefault<std::string>("T", "T");
            s.emissivity = o.getOrDefault<double>("emissivity", 0);
            const std::string mode = o.get<std::string>("mode");
            if (mode == "power") {
                s.kind = ShellOption::Kind::power;
                s.Q = fv::Function1<scalar>::New("Q", o);
            } else if (mode == "flux") {
                s.kind = ShellOption::Kind::flux;
                s.Q = fv::Function1<scalar>::New("q", o);
            } else if (mode == "coefficient") {
                s.kind = ShellOption::Kind::coefficient;
                s.h = fv::Function1<scalar>::New("h", o);
                s.Ta = fv::Function1<scalar>::New("Ta", o);
            } else {
                throw std::runtime_error(where + ": unknown mode " + mode + " (power, flux or coefficient)");
            }
        } else if (type == "contactHeatFluxSource") {
            s.kind = ShellOption::Kind::contact;
            s.field = v2606 ? renamedWord(o, "Ts", "T", defaultTs) : o.getOrDefault<std::string>("T", "T");
            const std::string Tp = v2606 ? o.getOrDefault<std::string>("Tprimary", "T") : o.get<std::string>("Tprimary");
            if (Tp != "T") io::refuse(kApp, where + ": Tprimary " + Tp + " (the gas temperature T)");
            const std::string km = o.get<std::string>("kappaMethod");
            if (km != "fluidThermo") io::refuse(kApp, where + ": kappaMethod " + km + " (fluidThermo only)");
            if (o.found("thicknessLayers")) {
                const auto t = o.get<std::vector<double>>("thicknessLayers");
                const auto kl = o.get<std::vector<double>>("kappaLayers");
                if (kl.size() != t.size()) throw std::runtime_error(where + ": thicknessLayers/kappaLayers sizes");
                for (std::size_t i = 0; i < t.size(); ++i) s.contactRes += t[i] / kl[i];
                if (!t.empty()) s.contactRes = 1.0 / s.contactRes;
            }
        } else {
            io::refuse(kApp, where + ": faOption type " + type +
                                 " (externalHeatFluxSource and contactHeatFluxSource are supported)");
        }
        r->list.push_back(std::move(s));
    }
    return r;
}

struct ThermalShell::Impl {
    std::string where, region, qrName, area;
    bool active = true;
    std::unique_ptr<FaMesh> mesh;
    io::Dictionary faSchemes, faSolution;
    io::WriteOptions writeOpts;
    std::shared_ptr<ThermalShellOptions> options;
    double rho = 0, Cp = 0, kappa = 0;
    bool lapCorrected = true;
    int nNonOrthCorr = 0;
    double relax = 0;
    linalg::SolverControls controls;
    AreaField<double> T{}, h{};
    std::vector<double> qs;
    long long oldIndex = -1;

    void solveEnergy(const Inputs& in);
};

ThermalShell::ThermalShell(const std::string& dataDir, const std::string& startTime, const io::Dictionary& dict,
                           const std::string& where, std::shared_ptr<ThermalShellOptions> options)
    : d_(std::make_unique<Impl>()) {
    Impl& s = *d_;
    s.where = where;
    s.options = std::move(options);
    io::ParseOptions po;
    po.caseDir = dataDir;
    s.region = dict.get<std::string>("region");
    s.active = dict.get<bool>("active");
    const std::string model = dict.get<std::string>("thermalShellModel");
    if (model != "thermalShell") io::refuse(kApp, where + ": thermalShellModel " + model + " (thermalShell only)");
    s.area = areaName(dict);
    if (!s.area.empty() && io::esiVersion() < 2606)
        io::refuse(kApp, where + ": area " + s.area + " (named area meshes: v2606 cases only)");
    const std::string areaSub = s.area.empty() ? std::string() : "/" + s.area;
    s.qrName = dict.getOrDefault<std::string>("qr", "none");
    if (s.qrName == "none") s.qrName.clear();
    const double thickness = dict.getOrDefault<double>("thickness", 0);
    {
        const io::Dictionary& th = dict.subDict("thermo");
        s.rho = th.get<double>("rho");
        s.Cp = th.get<double>("Cp");
        s.kappa = th.get<double>("kappa");
        for (const char* k : {"W", "Hf", "emissivity"}) (void)th.getOrDefault<double>(k, 0);
    }
    s.mesh = std::make_unique<FaMesh>(FaMesh::read(dataDir, false, s.area));
    const FaMesh& m = *s.mesh;
    const std::string root = caseRoot(dataDir);
    for (const char* name : {"faSchemes", "faSolution"}) {
        const std::string path = root + "/system/finite-area" + areaSub + "/" + name;
        io::Dictionary& d = std::string(name) == "faSchemes" ? s.faSchemes : s.faSolution;
        d = io::readDictionary(path, po);
        io::notices().watch(d, path);
    }
    // Other terms' schemes and solvers (a shell's other models) stay unread
    // in v2412 too.
    for (const char* sec : {"ddtSchemes", "gradSchemes", "divSchemes", "laplacianSchemes", "interpolationSchemes",
                            "lnGradSchemes", "fluxRequired", "d2dt2Schemes"})
        if (const io::Entry* e = s.faSchemes.findEntry(sec)) markUsedTree(*e);
    for (const char* sec : {"solvers", "relaxationFactors"})
        if (const io::Entry* e = s.faSolution.findEntry(sec)) markUsedTree(*e);
    s.nNonOrthCorr = s.faSolution.get<int>("nNonOrthCorr");
    {
        const std::string controlPath = root + "/system/controlDict";
        const io::Dictionary cd = io::readDictionary(controlPath, po);
        s.writeOpts.binary = cd.getOrDefault<std::string>("writeFormat", "ascii") == "binary";
        s.writeOpts.compress = cd.getOrDefault<bool>("writeCompression", false);
    }
    // Field names: v2412 Ts_<region>, h_<region>, qs_<region>; v2606 the
    // entries Ts, h, qs, by default "Ts", "h", "qs" + the suffix hint.
    std::string TN = "Ts_" + s.region, hN = "h_" + s.region, qsN = "qs_" + s.region;
    if (io::esiVersion() >= 2606) {
        const std::string sfx = suffixHint(dict, model + "Coeffs", s.region);
        TN = dict.getOrDefault<std::string>("Ts", "Ts" + sfx);
        hN = dict.getOrDefault<std::string>("h", "h" + sfx);
        qsN = dict.getOrDefault<std::string>("qs", "qs" + sfx);
    }
    {
        const std::string t = "ddt(((Cps*rhos)*" + hN + ")," + TN + ")";
        const std::string v = faScheme(s.faSchemes, "ddtSchemes", t);
        if (v != "Euler") io::refuse(kApp, "faSchemes " + t + " " + v + " (Euler only)");
    }
    {
        const std::string t = "laplacian((kappas*" + hN + ")," + TN + ")";
        const std::string lap = faScheme(s.faSchemes, "laplacianSchemes", t);
        if (lap == "Gauss linear corrected")
            s.lapCorrected = true;
        else if (lap == "Gauss linear uncorrected")
            s.lapCorrected = false;
        else
            io::refuse(kApp, "faSchemes " + t + " " + lap + " (Gauss linear corrected or uncorrected)");
    }
    s.controls = faSolverControls(s.faSolution, TN);
    s.relax = equationRelaxation(s.faSolution, TN);

    const std::string fdir = startTime + "/finite-area" + areaSub;
    s.T = readAreaField<double>(dataDir, fdir, TN, m);
    s.h = readAreaField<double>(dataDir, fdir, hN, m);
    if (thickness > 0) {
        // h_ = dimensionedScalar(thickness): every face and patch value.
        std::fill(s.h.internal.begin(), s.h.internal.end(), thickness);
        for (auto& b : s.h.bf) std::fill(b.value.begin(), b.value.end(), thickness);
    }
    s.qs.assign(static_cast<std::size_t>(m.nFaces()), 0.0);
    if (io::fileExists(dataDir + "/" + fdir + "/" + qsN))
        s.qs = readAreaField<double>(dataDir, fdir, qsN, m).internal;
    for (const ShellOption& o : s.options->list)
        if (o.region == s.region && o.field != TN)
            io::refuse(kApp, "faOptions " + o.name + ": field " + o.field + " (the shell temperature " + TN + ")");
}

ThermalShell::~ThermalShell() = default;

const FaMesh& ThermalShell::mesh() const { return *d_->mesh; }
const std::string& ThermalShell::qrName() const { return d_->qrName; }
bool ThermalShell::active() const { return d_->active; }
const std::vector<double>& ThermalShell::T() const { return d_->T.internal; }

void ThermalShell::evolve(const Inputs& in) {
    Impl& s = *d_;
    if (!s.active) return;
    if (in.timeIndex != s.oldIndex) {
        s.T.oldInternal = s.T.internal;
        s.oldIndex = in.timeIndex;
    }
    for (int corr = 0; corr <= s.nNonOrthCorr; ++corr) s.solveEnergy(in);
}

void ThermalShell::Impl::solveEnergy(const Inputs& in) {
    const FaMesh& m = *mesh;
    const std::size_t nf = static_cast<std::size_t>(m.nFaces());
    // rhoCph = Cp()*rho()*h_; gamma = interpolate(kappa()*h_).
    std::vector<double> rhoCph(nf);
    for (std::size_t i = 0; i < nf; ++i) rhoCph[i] = Cp * rho * h.internal[i];
    AreaField<double> kh = h;
    for (std::size_t i = 0; i < nf; ++i) kh.internal[i] = kappa * h.internal[i];
    for (auto& b : kh.bf)
        for (double& v : b.value) v = kappa * v;
    const EdgeField<double> gamma = interpolate(kh);

    FaMatrix<double> eqn = famDdtEuler(rhoCph, rhoCph, T, in.deltaT);
    eqn -= famLaplacian(gamma, T, lapCorrected);

    // faOptions(h, rhoCph, T): a matrix the options add to.
    FaMatrix<double> opt(T);
    for (ShellOption& o : options->list) {
        if (!o.active || o.region != region) continue;
        switch (o.kind) {
            case ShellOption::Kind::power:
            case ShellOption::Kind::flux: {
                double q = o.Q->value(in.time);
                if (o.kind == ShellOption::Kind::power) {
                    double A = 0;
                    for (std::size_t i = 0; i < nf; ++i) A += m.S[i];
                    A = reduceSum(A);  // (gSum over the processors)
                    q = q / (A + 1e-300);
                }
                for (std::size_t i = 0; i < nf; ++i) opt.source[i] -= m.S[i] * q;  // eqn += Q
                break;
            }
            case ShellOption::Kind::coefficient: {
                const double Ta = o.Ta->value(in.time);
                const double hv = o.h->value(in.time);
                constexpr double sigmaSB = 5.670374419e-08;
                for (std::size_t i = 0; i < nf; ++i) {
                    double hp = hv;
                    const double hpTa = hp * Ta;
                    if (o.emissivity > 0) hp -= o.emissivity * sigmaSB * std::pow(T.internal[i], 3);
                    // eqn -= fam::SuSp(hp, T) - hpTa
                    const double d = m.S[i] * std::max(hp, 0.0);
                    double src = -(m.S[i] * std::min(hp, 0.0) * T.internal[i]);
                    src += m.S[i] * hpTa;
                    opt.diag[i] -= d;
                    opt.source[i] -= src;
                }
                break;
            }
            case ShellOption::Kind::contact: {
                if (o.curTimeIndex == in.timeIndex) break;
                // eqn += -fam::Sp(htc, T) + htc*Tw
                for (std::size_t i = 0; i < nf; ++i) {
                    double htc = in.kappaDelta[i];
                    if (o.contactRes != 0) htc += o.contactRes;
                    opt.diag[i] += -(m.S[i] * htc);
                    opt.source[i] += -(m.S[i] * (htc * in.Tprimary[i]));
                }
                o.curTimeIndex = in.timeIndex;
                break;
            }
        }
    }
    // qs + qr + options: source -= S*(qs + qr).
    for (std::size_t i = 0; i < nf; ++i) opt.source[i] -= m.S[i] * (qs[i] + (in.qr.empty() ? 0.0 : in.qr[i]));
    eqn -= opt;
    eqn.relax(relax);
    (void)eqn.solve(controls);
}

void ThermalShell::write(const std::string& timeDir, const std::string& timeName, int precision) const {
    const Impl& s = *d_;
    const std::string areaSub = s.area.empty() ? std::string() : "/" + s.area;
    const std::string dir = timeDir + "/finite-area" + areaSub;
    std::filesystem::create_directories(dir);
    io::WriteOptions opts = s.writeOpts;
    opts.precision = precision;
    const std::string loc = timeName + "/finite-area" + areaSub;
    io::writeField(dir + "/" + s.T.name, areaFieldData(s.T), loc, opts);
    io::writeField(dir + "/" + s.h.name, areaFieldData(s.h), loc, opts);
}

}  // namespace vela::fa
