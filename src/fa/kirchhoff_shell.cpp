// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/kirchhoff_shell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <map>
#include <ostream>
#include <stdexcept>

#include "vela/fa/external_file_source.hpp"
#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_operators.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::fa {

namespace {

constexpr const char* kApp = "vibrationShell";

io::DimensionSet dimsOf(std::initializer_list<double> e) {
    io::DimensionSet d;
    std::size_t i = 0;
    for (double v : e) d.exponents[i++] = v;
    return d;
}

void markUsedTree(const io::Entry& e) {
    e.markUsed();
    if (e.isDict())
        for (const io::Entry* c : e.dict().entries()) markUsedTree(*c);
}

// One time level of an area field: face values and the patch values.
struct Level {
    std::vector<double> v;
    std::vector<std::vector<double>> b;
};

Level levelOf(const AreaField<double>& f) {
    Level l;
    l.v = f.internal;
    for (const PatchField<double>& p : f.bf) l.b.push_back(p.value);
    return l;
}

void setLevel(AreaField<double>& f, const Level& l) {
    f.internal = l.v;
    for (std::size_t p = 0; p < f.bf.size(); ++p) f.bf[p].value = l.b[p];
}

// An area field with OpenFOAM's old-time bookkeeping (GeometricField
// field0Ptr_/timeIndex_): the first write access at a new time index
// stores the current values as the old level (and the old level as the
// old-old one); oldTime() creates the old level as a copy when it does not
// exist. Old levels (names ending "_0") never store on their own.
struct TimeField {
    Level cur;
    long long ti = 0;
    bool top = true;
    std::unique_ptr<TimeField> f0;

    TimeField() = default;
    TimeField(const TimeField& o) : cur(o.cur), ti(o.ti), top(o.top) {
        if (o.f0) f0 = std::make_unique<TimeField>(*o.f0);
    }
    TimeField& operator=(const TimeField&) = delete;

    void storeOldTime() {
        if (!f0) return;
        f0->storeOldTime();
        f0->cur = cur;
        f0->ti = ti;
    }
    // storeOldTimes(): every write access calls it.
    void touch(long long now) {
        if (top && f0 && ti != now) {
            storeOldTime();
            ti = now;
        }
    }
    TimeField& oldTime(long long now) {
        if (!f0) {
            f0 = std::make_unique<TimeField>();
            f0->cur = cur;
            f0->ti = ti;
            f0->top = false;
        } else {
            touch(now);
        }
        return *f0;
    }
    // operator=: write access, then the values (not the old levels).
    void assign(const Level& l, long long now) {
        touch(now);
        cur = l;
    }
};

}  // namespace

struct KirchhoffShell::Impl {
    std::string where, region;
    bool active = true;
    std::unique_ptr<FaMesh> mesh;
    io::Dictionary faSchemes, faSolution, faOptions;
    std::vector<std::unique_ptr<ExternalFileSource>> sources;
    io::WriteOptions writeOpts;
    double E = 0, nu = 0, rhoS = 0;
    double f0 = 0, f1 = 0, f2 = 0;
    int nNonOrthCorr = 1, nSubCycles = 1, logPrecision = 6;
    bool lapCorrected = true;
    // lnGradCorr(<field>) gradient per laplacian field (non-orthogonal meshes).
    std::map<std::string, CorrGrad> corrGrad;
    // Fields: w (with its patch types), ps, h; time-levelled values.
    AreaField<double> w, ps, h, a;
    AreaField<double> lapTemplate;  // calculated patches (laplaceW_, laplace2W_)
    TimeField wT, lapW, lap2W;
    Level w0, w00, lapW0, lap2W0;
    std::vector<double> acc;

    // The laplacian of a level held in a field with the given patch types;
    // the result's patch values are the face values beside them
    // (edgeIntegrate's zeroGradient patches).
    Level laplacian(AreaField<double>& tmpl, const Level& l) const {
        setLevel(tmpl, l);
        Level r;
        const auto cg = corrGrad.find(tmpl.name);
        r.v = facLaplacian(tmpl, lapCorrected, cg == corrGrad.end() ? CorrGrad::gaussLinear : cg->second);
        // (extrapolatedCalculated, corrected: the edge faces' values, the
        // neighbours' face values on processor patches)
        tmpl.internal = r.v;
        tmpl.exchangeProcessor();
        for (std::size_t p = 0; p < tmpl.bf.size(); ++p) {
            std::vector<double> b(tmpl.bf[p].value.size());
            for (std::size_t i = 0; i < b.size(); ++i)
                b[i] = tmpl.coupled(p) ? tmpl.bf[p].value[i] : r.v[tmpl.edgeFace(p, i)];
            r.b.push_back(std::move(b));
        }
        return r;
    }

    void solveDisplacement(double time, long long timeIndex, double deltaT, double deltaT0, std::ostream& log);
};

KirchhoffShell::KirchhoffShell(const std::string& dataDir, const std::string& startTime, const io::Dictionary& dict,
                               const std::vector<std::array<double, 3>>& faceCentres, const std::string& where)
    : d_(std::make_unique<Impl>()) {
    Impl& s = *d_;
    s.where = where;
    io::ParseOptions po;
    po.caseDir = dataDir;
    s.region = dict.get<std::string>("region");
    s.active = dict.get<bool>("active");
    const std::string model = dict.get<std::string>("vibrationShellModel");
    if (model != "KirchhoffShell")
        io::refuse(kApp, where + ": vibrationShellModel " + model + " (KirchhoffShell only)");
    (void)dict.get<std::string>("p");
    {
        // solidProperties: every entry is read.
        const io::Dictionary& sd = dict.subDict("solid");
        s.rhoS = readDimensionedDouble(sd, "rho");
        s.E = readDimensionedDouble(sd, "E");
        s.nu = readDimensionedDouble(sd, "nu");
        for (const char* k : {"Cp", "kappa", "Hf", "emissivity", "W"})
            if (sd.found(k)) (void)sd.lookupStream(k);
    }
    s.f0 = readDimensionedDouble(dict, "f0");
    s.f1 = readDimensionedDouble(dict, "f1");
    s.f2 = readDimensionedDouble(dict, "f2");
    if (dict.found("infoOutput")) (void)dict.lookupStream("infoOutput");

    s.mesh = std::make_unique<FaMesh>(FaMesh::read(dataDir));
    const FaMesh& m = *s.mesh;
    const std::string root = caseRoot(dataDir);
    for (const char* name : {"faSchemes", "faSolution"}) {
        const std::string path = root + "/system/finite-area/" + name;
        io::Dictionary& d = std::string(name) == "faSchemes" ? s.faSchemes : s.faSolution;
        d = io::readDictionary(path, po);
        io::notices().watch(d, path);
    }
    for (const char* sec : {"ddtSchemes", "d2dt2Schemes", "interpolationSchemes", "divSchemes", "gradSchemes",
                            "lnGradSchemes", "laplacianSchemes", "fluxRequired"}) {
        const io::Entry* e = s.faSchemes.findEntry(sec);
        if (!e || !e->isDict()) continue;
        if (std::string(sec) == "fluxRequired" || std::string(sec) == "divSchemes")
            markUsedTree(*e);
        else if (e->dict().found("default"))
            (void)e->dict().lookupStream("default");
    }
    if (const io::Entry* e = s.faSolution.findEntry("relaxationFactors")) markUsedTree(*e);
    s.nNonOrthCorr = s.faSolution.get<int>("nNonOrthCorr");
    s.nSubCycles = s.faSolution.get<int>("nSubCycles");
    {
        const std::string controlPath = root + "/system/controlDict";
        const io::Dictionary cd = io::readDictionary(controlPath, po);
        s.writeOpts.binary = cd.getOrDefault<std::string>("writeFormat", "ascii") == "binary";
        s.writeOpts.compress = cd.getOrDefault<bool>("writeCompression", false);
        s.logPrecision = cd.getOrDefault<int>("writePrecision", 6);
    }

    // faOptions (constant/, then system/; v2606 looks under finite-area/
    // first): the options of type externalFileSource applying to the
    // displacement.
    std::vector<std::string> optionDirs;
    if (io::esiVersion() >= 2606) optionDirs = {"constant/finite-area", "system/finite-area"};
    optionDirs.push_back("constant");
    optionDirs.push_back("system");
    for (const std::string& dir : optionDirs) {
        const std::string path = root + "/" + dir + "/faOptions";
        if (!std::filesystem::exists(path)) continue;
        s.faOptions = io::readDictionary(path, po);
        io::notices().watch(s.faOptions, path);
        for (const std::string& k : s.faOptions.keys()) {
            const io::Entry* e = s.faOptions.findEntry(k);
            if (!e->isDict()) continue;
            const io::Dictionary& od = e->dict();
            const std::string type = od.get<std::string>("type");
            if (type != "externalFileSource")
                io::refuse(kApp,
                           path + ": finite-area option " + k + " of type " + type + " (externalFileSource only)");
            s.sources.push_back(std::make_unique<ExternalFileSource>(root, k, od, m, faceCentres, where));
        }
        break;
    }

    // Field names: v2412 ws_<region>, h_<region>, ps_<region>; v2606 the
    // entries ws, h, ps, by default "ws", "h", "ps" + the suffix hint of
    // vibratingShellCoeffs (none without `suffixing`).
    std::string sfx = "_" + s.region;
    std::string wN = "ws_" + s.region, hN = "h_" + s.region, psN = "ps_" + s.region, aN = "as_" + s.region;
    if (io::esiVersion() >= 2606) {
        sfx = suffixHint(dict, "vibratingShellCoeffs", s.region);
        wN = dict.getOrDefault<std::string>("ws", "ws" + sfx);
        hN = dict.getOrDefault<std::string>("h", "h" + sfx);
        psN = dict.getOrDefault<std::string>("ps", "ps" + sfx);
        aN = dict.getOrDefault<std::string>("as", "as" + sfx);
    }
    const std::string lapN = "laplaceW" + sfx, lap2N = "laplace2W" + sfx;
    {
        const std::string v = faScheme(s.faSchemes, "d2dt2Schemes", "d2dt2(" + wN + ")");
        if (v != "Euler") io::refuse(kApp, "faSchemes d2dt2(" + wN + ") " + v + " (Euler only)");
        for (const std::string& t : {"ddt(" + lapN + ")", "ddt(" + wN + ")", "ddt(" + lap2N + ")"}) {
            const bool used = (t == "ddt(" + lapN + ")" && s.f0 != 0) || (t == "ddt(" + wN + ")" && s.f1 != 0) ||
                              (t == "ddt(" + lap2N + ")" && s.f2 != 0);
            if (!used) continue;
            const std::string dv = faScheme(s.faSchemes, "ddtSchemes", t);
            if (dv != "Euler") io::refuse(kApp, "faSchemes " + t + " " + dv + " (Euler only)");
        }
        int corrected = -1;
        for (const std::string& f : {wN, lapN}) {
            const std::string t = "laplacian(" + f + ")";
            const std::string lap = faScheme(s.faSchemes, "laplacianSchemes", t);
            const int c = lap == "Gauss linear corrected" ? 1 : lap == "Gauss linear uncorrected" ? 0 : -1;
            if (c < 0 || (corrected >= 0 && c != corrected))
                io::refuse(kApp, "faSchemes " + t + " " + lap + " (Gauss linear corrected or uncorrected)");
            corrected = c;
        }
        s.lapCorrected = corrected == 1;
        // The non-orthogonal correction takes its gradient from
        // gradSchemes lnGradCorr(<field>).
        if (s.lapCorrected && !m.orthogonal())
            for (const std::string& f : {wN, lapN}) {
                const std::string g = faScheme(s.faSchemes, "gradSchemes", "lnGradCorr(" + f + ")");
                if (g == "Gauss linear")
                    s.corrGrad[f] = CorrGrad::gaussLinear;
                else if (g == "leastSquares")
                    s.corrGrad[f] = CorrGrad::leastSquares;
                else
                    io::refuse(kApp, "faSchemes gradSchemes lnGradCorr(" + f + ") " + g +
                                         " on a non-orthogonal finite-area mesh (Gauss linear, leastSquares)");
            }
        if (const io::Entry* e = s.faSchemes.findEntry("gradSchemes")) markUsedTree(*e);
        if (const io::Entry* e = s.faSchemes.findEntry("lnGradSchemes")) markUsedTree(*e);
        if (const io::Entry* e = s.faSchemes.findEntry("interpolationSchemes")) markUsedTree(*e);
        const io::Dictionary& sv = io::solverDict(s.faSolution, wN);
        const std::string solver = sv.get<std::string>("solver");
        if (solver != "diagonal")
            io::refuse(kApp, "faSolution solvers " + wN + " solver " + solver +
                                 " (diagonal only: the plate matrix has no off-diagonal coefficients)");
        if (const io::Entry* e = s.faSolution.findEntry("solvers")) markUsedTree(*e);
    }

    const std::string fdir = startTime + "/finite-area";
    s.w = readAreaField<double>(dataDir, fdir, wN, m);
    s.h = readAreaField<double>(dataDir, fdir, hN, m);
    if (std::filesystem::exists(dataDir + "/" + fdir + "/" + psN))
        s.ps = readAreaField<double>(dataDir, fdir, psN, m);
    else
        s.ps = AreaField<double>(m, psN, dimsOf({1, -1, -2}), 0.0);
    if (std::filesystem::exists(dataDir + "/" + fdir + "/" + wN + "_0"))
        io::refuse(kApp, where + ": an old-time displacement " + wN + "_0 (restart of a sub-cycled plate)");
    s.a = AreaField<double>(m, aN, dimsOf({0, 1, -2}), 0.0);
    s.lapTemplate = AreaField<double>(m, lapN, dimsOf({0, -1}), 0.0);
    s.wT.cur = levelOf(s.w);
    s.lapW.cur = levelOf(s.lapTemplate);
    s.lap2W.cur = levelOf(s.lapTemplate);
    const Level zero = levelOf(s.lapTemplate);
    s.w0 = s.w00 = s.lapW0 = s.lap2W0 = zero;
    s.acc.assign(static_cast<std::size_t>(m.nFaces()), 0.0);
}

KirchhoffShell::~KirchhoffShell() = default;

const FaMesh& KirchhoffShell::mesh() const { return *d_->mesh; }

const std::vector<double>& KirchhoffShell::acceleration() const { return d_->acc; }

// KirchhoffShell::solveDisplacement at the gas time state.
void KirchhoffShell::Impl::solveDisplacement(double time, long long timeIndex, double deltaT, double deltaT0,
                                             std::ostream& log) {
    const FaMesh& m = *mesh;
    const std::size_t nf = static_cast<std::size_t>(m.nFaces());
    const std::vector<double>& S = m.S;
    // solidMass = rho h; solidD = D/solidMass, D = E h^3/(12 (1 - nu^2)).
    std::vector<double> solidMass(nf), solidD(nf);
    const double den = 12 * (1 - nu * nu);
    for (std::size_t i = 0; i < nf; ++i) {
        const double hi = h.internal[i];
        solidMass[i] = rhoS * hi;
        solidD[i] = (E * (hi * hi * hi) / den) / solidMass[i];
    }
    // Deep copies of the old levels (restored at the end).
    const TimeField tw0(wT.oldTime(timeIndex));
    const TimeField tw00(wT.oldTime(timeIndex).oldTime(timeIndex));
    const bool f0on = f0 != 0, f1on = f1 != 0, f2on = f2 != 0;
    if (nSubCycles > 1) {
        wT.oldTime(timeIndex).cur = w0;
        wT.oldTime(timeIndex).oldTime(timeIndex).cur = w00;
        if (f0on) lapW.oldTime(timeIndex).cur = lapW0;
        if (f2on) lap2W.oldTime(timeIndex).cur = lap2W0;
    }
    // subCycleTime: sub-steps with their own time indices and steps.
    double t = time, dt = deltaT, dt0 = deltaT0, dtSave = deltaT;
    long long idx = timeIndex;
    if (nSubCycles > 1) {
        t = time - deltaT;
        idx = (timeIndex - 1) * nSubCycles;
        dt = deltaT / nSubCycles;
        dt0 = deltaT0 / nSubCycles;
        dtSave = dt0;
    }
    for (int sub = 1; sub <= nSubCycles; ++sub) {
        if (nSubCycles > 1) {
            dt0 = dtSave;
            dtSave = dt;
            t += dt;
            ++idx;
        }
        lapW.assign(laplacian(w, wT.cur), idx);
        lap2W.assign(laplacian(lapTemplate, lapW.cur), idx);
        // fam::d2dt2(w) (the matrix constructor writes w first).
        wT.touch(idx);
        const double coefft = (dt + dt0) / (2 * dt);
        const double coefft00 = (dt + dt0) / (2 * dt0);
        const double coefft0 = coefft + coefft00;
        const double rDeltaT2 = 4.0 / ((dt + dt0) * (dt + dt0));
        const Level& o0 = wT.oldTime(idx).cur;
        const Level& o00 = wT.oldTime(idx).oldTime(idx).cur;
        std::vector<double> diag(nf), src(nf);
        for (std::size_t i = 0; i < nf; ++i) {
            diag[i] = (coefft * rDeltaT2) * S[i];
            src[i] = rDeltaT2 * S[i] * (coefft0 * o0.v[i] - coefft00 * o00.v[i]);
            src[i] -= S[i] * (solidD[i] * lap2W.cur.v[i]);
        }
        // == ps/solidMass + faOptions: the options' matrix takes the
        // sources, then ps/solidMass, and is subtracted.
        std::vector<double> fsrc(nf, 0.0);
        for (const auto& o : sources)
            if (o->fieldName() == w.name && o->isActive(t)) o->addSup(idx, t, solidMass, S, fsrc);
        for (std::size_t i = 0; i < nf; ++i) {
            fsrc[i] -= S[i] * (ps.internal[i] / solidMass[i]);
            src[i] -= fsrc[i];
        }
        if (f0on) {
            const double rDeltaT = 1.0 / dt;
            const Level& l0 = lapW.oldTime(idx).cur;
            for (std::size_t i = 0; i < nf; ++i)
                src[i] += S[i] * ((f0 * std::sqrt(solidD[i])) * (rDeltaT * (lapW.cur.v[i] - l0.v[i])));
        }
        if (f1on) {
            wT.touch(idx);
            const double rDeltaT = 1.0 / dt;
            const Level& w0l = wT.oldTime(idx).cur;
            for (std::size_t i = 0; i < nf; ++i) {
                diag[i] += f1 * (rDeltaT * S[i]);
                src[i] += f1 * (rDeltaT * w0l.v[i] * S[i]);
            }
        }
        if (f2on) {
            const double rDeltaT = 1.0 / dt;
            const Level& l0 = lap2W.oldTime(idx).cur;
            for (std::size_t i = 0; i < nf; ++i)
                src[i] -= S[i] * ((f2 * solidD[i]) * (rDeltaT * (lap2W.cur.v[i] - l0.v[i])));
        }
        // Diagonal solve, then the clamped edges.
        wT.touch(idx);
        for (std::size_t i = 0; i < nf; ++i) wT.cur.v[i] = src[i] / diag[i];
        setLevel(w, wT.cur);
        w.evaluate();
        wT.cur = levelOf(w);
        log << "diagonal:  Solving for " << w.name << ", Initial residual = 0, Final residual = 0, No Iterations 0\n";
        if (sub >= nSubCycles) {
            w0 = wT.oldTime(idx).cur;
            w00 = wT.oldTime(idx).oldTime(idx).cur;
            if (f0on) lapW0 = lapW.oldTime(idx).cur;
            if (f2on) lap2W0 = lap2W.oldTime(idx).cur;
            // a = fac::d2dt2(w).
            const Level& q0 = wT.oldTime(idx).cur;
            const Level& q00 = wT.oldTime(idx).oldTime(idx).cur;
            Level al;
            al.v.resize(nf);
            for (std::size_t i = 0; i < nf; ++i)
                al.v[i] = rDeltaT2 * (coefft * wT.cur.v[i] - coefft0 * q0.v[i] + coefft00 * q00.v[i]);
            for (std::size_t p = 0; p < wT.cur.b.size(); ++p) {
                std::vector<double> b(wT.cur.b[p].size());
                for (std::size_t i = 0; i < b.size(); ++i)
                    b[i] = rDeltaT2 * (coefft * wT.cur.b[p][i] - coefft0 * q0.b[p][i] + coefft00 * q00.b[p][i]);
                al.b.push_back(std::move(b));
            }
            setLevel(a, al);
            acc = al.v;
        }
    }
    double mn = std::numeric_limits<double>::max(), mx = -std::numeric_limits<double>::max();
    for (double v : wT.cur.v) {
        mn = std::min(mn, v);
        mx = std::max(mx, v);
    }
    mn = reduceMin(mn);
    mx = reduceMax(mx);
    char buf[96];
    std::snprintf(buf, sizeof(buf), "%.*g %.*g", logPrecision, mn, logPrecision, mx);
    log << w.name << " min/max   = (" << buf << ")\n";
    // Restore the old levels at the gas time index.
    wT.oldTime(timeIndex).cur = tw0.cur;
    wT.oldTime(timeIndex).oldTime(timeIndex).cur = tw00.cur;
}

void KirchhoffShell::evolve(double time, long long timeIndex, double deltaT, double deltaT0, std::ostream& log) {
    Impl& s = *d_;
    if (!s.active) return;
    log << "\nEvolving KirchhoffShell for region region0\n";
    for (int nonOrth = 0; nonOrth <= s.nNonOrthCorr; ++nonOrth)
        s.solveDisplacement(time, timeIndex, deltaT, deltaT0, log);
}

void KirchhoffShell::write(const std::string& timeDir, const std::string& timeName, int precision) const {
    const Impl& s = *d_;
    const std::string dir = timeDir + "/finite-area";
    std::filesystem::create_directories(dir);
    io::WriteOptions opts = s.writeOpts;
    opts.precision = precision;
    const std::string loc = timeName + "/finite-area";
    const auto put = [&](const io::FieldData& f) { io::writeField(dir + "/" + f.name, f, loc, opts); };
    put(areaFieldData(s.h));
    AreaField<double> w = s.w;
    setLevel(w, s.wT.cur);
    put(areaFieldData(w));
    put(areaFieldData(s.a));
}

}  // namespace vela::fa
