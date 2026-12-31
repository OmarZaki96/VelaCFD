// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/kinematic_thin_film.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_operators.hpp"
#include "vela/fa/film_ibm.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/thermo/liquid_properties.hpp"

namespace vela::fa {

namespace {

constexpr const char* kApp = "velocityFilmShell";

io::DimensionSet dimsOf(std::initializer_list<double> e) {
    io::DimensionSet d;
    std::size_t i = 0;
    for (double x : e) d.exponents[i++] = x;
    return d;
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

// The lnGrad scheme's limit coefficient (corrected 1, uncorrected 0,
// limited c).
double lnGradCoeff(const io::Dictionary& faSchemes, const std::string& term) {
    if (!faSchemes.found("lnGradSchemes")) return 1;
    const std::string v = faScheme(faSchemes, "lnGradSchemes", term);
    const double c = lnGradLimitCoeff(v);
    if (c < 0) io::refuse(kApp, "faSchemes lnGradSchemes " + term + " " + v + " (corrected, uncorrected or limited)");
    return c;
}

void markUsedTree(const io::Entry& e) {
    e.markUsed();
    if (e.isDict())
        for (const io::Entry* c : e.dict().entries()) markUsedTree(*c);  // (pattern keys too)
}

// v2412 Math::erfInv (Winitzki's approximation, a = 0.147).
double erfInv(double y) {
    constexpr double a = 0.147;
    const double k = 2.0 / (a * M_PI) + 0.5 * std::log(1.0 - y * y);
    const double h = std::log(1.0 - y * y) / a;
    const double x = std::sqrt(-k + std::sqrt(k * k - h));
    return y < 0 ? -x : x;
}

}  // namespace

struct KinematicThinFilm::Impl {
    std::string where, region;
    std::unique_ptr<FaMesh> mesh;
    io::Dictionary faSchemes, faSolution;
    io::WriteOptions writeOpts;
    // PIMPLE
    bool momentumPredictor = true;
    int nOuterCorr = 1, nCorr = 1, nFilmCorr = 1;
    double h0 = 1e-7, deltaWet = 1e-4, pRef = 0;
    bool active = true;
    P3 g{0, 0, 0};
    // Liquid
    thermo::LiquidMixture liquid;
    thermo::LiquidMixtureView liquidView;
    std::vector<double> X;
    // Fields
    AreaField<double> h, pf, Tf, rho, mu, sigma, gn;
    AreaField<P3> Uf;
    std::vector<double> phif, phi2s;
    // Schemes
    ConvectionScheme divH, divU;
    double lapCoeff = 1, lnGradPhCoeff = 1, lnGradHCoeff = 1;
    linalg::SolverControls ufControls, hControls;
    double alphaUf = 0, alphaH = 0;
    // Turbulence (laminar)
    enum class Friction { quadraticProfile, linearProfile, DarcyWeisbach, ManningStrickler } friction{};
    double Cf = 0, manningN = 0, darcyWeisbach = 0;
    // v2606 DarcyWeisbachField: a per-face friction factor read from the
    // time directory (MUST_READ, AUTO_WRITE) in place of DarcyWeisbach.
    std::string dwfName;
    AreaField<double> dwf;
    // Forces (contact angle)
    bool contactAngle = false;
    double Ccf = 0, hCrit = 1e300;
    std::unique_ptr<fv::Function1<scalar>> Utheta, Ttheta;
    double distMin = 0, distMax = 0, distMu = 0, distSigma = 1;
    lagrangian::CloudRandom rnd{0};
    std::vector<P3> lastForce, lastGradAlpha;
    // v2606 dynamicContactAngle keeps theta as a field (read if present,
    // written at write times, its patch values never evaluated): each call
    // starts from the last theta when neither Utheta nor Ttheta is given.
    bool thetaField = false;
    AreaField<double> theta;
    // Cloud coupling: the parcels' sources since the last step (per area
    // face), their rates (rhoSp, USp, pnSp) and the injection's transfers.
    std::vector<double> massSource, pnSource, rhoSp, pnSp;
    std::vector<P3> momentumSource, USp;
    std::vector<double> cloudMassTrans, cloudDiameterTrans;
    // Injection: filmSeparation with the OwenRyley model.
    bool separation = false;
    double fThreshold = 1e-8, definedPatchRadii = 0, minHbyR1 = 0, minInvR1 = 5;
    std::vector<T33> gradNHat;  // fac::grad(faceAreaNormals), internal values
    // faOptions limitHeight (selectionMode all), in the file's order.
    struct LimitHeight {
        std::string name;
        double max = 0;
    };
    std::vector<LimitHeight> limitHeights;
    // kinematicThinFilmIBM: the immersed bodies and the Ustar convection.
    std::unique_ptr<FilmIbm> ibm;
    ConvectionScheme divUstar;

    AreaField<double> calculated(const std::string& name, const io::DimensionSet& d) const {
        return AreaField<double>(*mesh, name, d, 0.0);
    }
    // Applies f(internal value i) / f(boundary value p, i) over a field.
    template <class F, class G>
    void setAll(AreaField<double>& r, F fi, G fb) const {
        for (std::size_t i = 0; i < r.internal.size(); ++i) r.internal[i] = fi(i);
        for (std::size_t p = 0; p < r.bf.size(); ++p)
            for (std::size_t i = 0; i < r.bf[p].value.size(); ++i) r.bf[p].value[i] = fb(p, i);
    }
    double distributionSample() {
        const double a = (distMin - distMu) / distSigma;
        const double b = (distMax - distMu) / distSigma;
        const double aPhi = 0.5 * (1.0 + std::erf(a / std::sqrt(2.0)));
        const double bPhi = 0.5 * (1.0 + std::erf(b / std::sqrt(2.0)));
        const double u = rnd.sample01();
        const double p = u * (bPhi - aPhi) + aPhi;
        const double x = distMu + distSigma * std::sqrt(2.0) * erfInv(2.0 * p - 1.0);
        return std::min(std::max(x, distMin), distMax);
    }

    void readModel(const io::Dictionary& dict);
    void readFaOptions(const std::string& dataDir, const io::ParseOptions& po);
    void correctLimitHeight();
    std::vector<T33> gradFaceNormals() const;
    std::vector<double> separatedMassRatio() const;
    void correctThermoFields();
    void computePf(bool correct);
    std::vector<double> laplacianH() const;
    AreaField<double> pfTimesH() const;
    std::vector<double> Cw() const;
    std::vector<P3> contactForce();
    void evolve(const std::vector<P3>& minusSnGradU, double deltaT, double time);
};

namespace {
std::vector<const KinematicThinFilm*>& filmRegistry() {
    static thread_local std::vector<const KinematicThinFilm*> films;
    return films;
}
}  // namespace

KinematicThinFilm::KinematicThinFilm(const std::string& dataDir, const std::string& startTime,
                                     const io::Dictionary& dict, const std::string& where)
    : d_(std::make_unique<Impl>()) {
    filmRegistry().push_back(this);
    Impl& s = *d_;
    s.where = where;
    io::ParseOptions po;
    po.caseDir = dataDir;
    s.region = dict.get<std::string>("region");
    s.active = dict.get<bool>("active");
    const std::string model = dict.get<std::string>("liquidFilmModel");
    if (model != "kinematicThinFilm" && model != "kinematicThinFilmIBM")
        io::refuse(kApp, where + ": liquidFilmModel " + model + " (kinematicThinFilm and kinematicThinFilmIBM only)");
    s.mesh = std::make_unique<FaMesh>(FaMesh::read(dataDir));
    const FaMesh& m = *s.mesh;
    const std::string root = caseRoot(dataDir);
    for (const char* name : {"faSchemes", "faSolution"}) {
        const std::string path = root + "/system/finite-area/" + name;
        io::Dictionary& d = std::string(name) == "faSchemes" ? s.faSchemes : s.faSolution;
        d = io::readDictionary(path, po);
        io::notices().watch(d, path);
    }
    // faSchemes::read and solution::read look up the section defaults and
    // the relaxation factors.
    for (const char* sec : {"ddtSchemes", "d2dt2Schemes", "interpolationSchemes", "divSchemes", "gradSchemes",
                            "lnGradSchemes", "laplacianSchemes", "fluxRequired"}) {
        const io::Entry* e = s.faSchemes.findEntry(sec);
        if (!e || !e->isDict()) continue;
        if (std::string(sec) == "fluxRequired")
            markUsedTree(*e);
        else if (e->dict().found("default"))
            (void)e->dict().lookupStream("default");
    }
    if (const io::Entry* e = s.faSolution.findEntry("solvers")) e->markUsed();
    if (const io::Entry* e = s.faSolution.findEntry("relaxationFactors")) markUsedTree(*e);
    {
        const io::Dictionary& p = s.faSolution.subDict("PIMPLE");
        s.momentumPredictor = p.get<bool>("momentumPredictor");
        s.nOuterCorr = p.get<int>("nOuterCorr");
        s.nCorr = p.get<int>("nCorr");
        s.nFilmCorr = p.get<int>("nFilmCorr");
        markUsedTree(*s.faSolution.findEntry("PIMPLE"));
    }
    {
        const std::string controlPath = root + "/system/controlDict";
        const io::Dictionary cd = io::readDictionary(controlPath, po);
        s.writeOpts.binary = cd.getOrDefault<std::string>("writeFormat", "ascii") == "binary";
        s.writeOpts.compress = cd.getOrDefault<bool>("writeCompression", false);
    }
    {
        std::string gFile = dataDir + "/constant/g";
        if (!io::fileExists(gFile)) gFile = root + "/constant/g";
        static thread_local io::Dictionary gd;
        gd = io::readDictionary(gFile, po);
        s.g = gd.get<P3>("value");
    }
    s.readModel(dict);
    s.readFaOptions(root, po);

    // Schemes and solvers.
    const std::string hN = "hf_" + s.region, uN = "Uf_" + s.region;
    const std::string phifN = "phif_" + s.region, phi2sN = "phi2s_" + s.region;
    for (const std::string& t : {"ddt(" + hN + "," + uN + ")", "ddt(" + hN + ")"}) {
        const std::string v = faScheme(s.faSchemes, "ddtSchemes", t);
        if (v != "Euler") io::refuse(kApp, "faSchemes " + t + " " + v + " (Euler only)");
    }
    s.divH = parseConvectionScheme(faScheme(s.faSchemes, "divSchemes", "div(" + phifN + "," + hN + ")"),
                                   "div(" + phifN + "," + hN + ")", kApp);
    s.divU = parseConvectionScheme(faScheme(s.faSchemes, "divSchemes", "div(" + phi2sN + "," + uN + ")"),
                                   "div(" + phi2sN + "," + uN + ")", kApp);
    if (model == "kinematicThinFilmIBM") {
        // regionFaIBMList: the bodies, at the start time; UEqn(Ustar)
        // takes the film's ddt and div schemes of Ustar.
        s.ibm = std::make_unique<FilmIbm>(root, m, std::stod(startTime), where);
        const std::string t = "ddt(" + hN + ",Ustar)";
        const std::string v = faScheme(s.faSchemes, "ddtSchemes", t);
        if (v != "Euler") io::refuse(kApp, "faSchemes " + t + " " + v + " (Euler only)");
        s.divUstar = parseConvectionScheme(faScheme(s.faSchemes, "divSchemes", "div(" + phi2sN + ",Ustar)"),
                                           "div(" + phi2sN + ",Ustar)", kApp);
    }
    {
        const std::string t = "laplacian(" + hN + ")";
        const std::string lap = faScheme(s.faSchemes, "laplacianSchemes", t);
        const std::string head = "Gauss linear ";
        s.lapCoeff = lap.rfind(head, 0) == 0 ? lnGradLimitCoeff(lap.substr(head.size())) : -1;
        if (s.lapCoeff < 0)
            io::refuse(kApp, "faSchemes " + t + " " + lap + " (Gauss linear corrected/uncorrected/limited only)");
    }
    s.lnGradPhCoeff = lnGradCoeff(s.faSchemes, "lnGrad((pf_" + s.region + "*" + hN + "))");
    s.lnGradHCoeff = lnGradCoeff(s.faSchemes, "lnGrad(" + hN + ")");
    for (const char* sec : {"gradSchemes", "interpolationSchemes"}) {
        const io::Entry* e = s.faSchemes.findEntry(sec);
        if (!e || !e->isDict()) continue;
        const std::string allowed = std::string(sec) == "gradSchemes" ? "Gauss linear" : "linear";
        for (const std::string& k : e->dict().keys()) {
            const std::string v = io::toString(e->dict().lookupStream(k));
            if (v != allowed)
                io::refuse(kApp, std::string("faSchemes ") + sec + " " + k + " " + v + " (" + allowed + " only)");
        }
    }
    s.ufControls = faSolverControls(s.faSolution, uN);
    s.hControls = faSolverControls(s.faSolution, hN);
    s.alphaUf = equationRelaxation(s.faSolution, uN);
    s.alphaH = equationRelaxation(s.faSolution, hN);

    // Fields (liquidFilmBase, liquidFilmModel).
    const std::string fdir = startTime + "/finite-area";
    Impl* self = &s;
    const EdgeLookup lookup = [self, phifN, phi2sN](const std::string& n) -> const std::vector<double>* {
        if (n == phifN) return &self->phif;
        if (n == phi2sN) return &self->phi2s;
        return nullptr;
    };
    s.h = readAreaField<double>(dataDir, fdir, hN, m, lookup);
    s.Uf = readAreaField<P3>(dataDir, fdir, uN, m, lookup);
    // v2412 inletOutlet rule (neg(phi)) on the film's fields.
    for (auto& b : s.h.bf) b.negFlux = true;
    for (auto& b : s.Uf.bf) b.negFlux = true;
    s.pf = s.calculated("pf_" + s.region, dimsOf({1, -1, -2}));
    if (!readEdgeScalarField(dataDir, fdir, phifN, m, s.phif)) {
        const EdgeField<P3> Ue = interpolate(s.Uf);
        s.phif.resize(Ue.size());
        for (std::size_t e = 0; e < Ue.size(); ++e) s.phif[e] = dot(Ue[e], m.Le[e]);
    }
    if (!readEdgeScalarField(dataDir, fdir, phi2sN, m, s.phi2s)) {
        AreaField<P3> hU(m, "(" + hN + "*" + uN + ")", s.Uf.dims, P3{0, 0, 0});
        for (std::size_t i = 0; i < hU.internal.size(); ++i) hU.internal[i] = s.h.internal[i] * s.Uf.internal[i];
        for (std::size_t p = 0; p < hU.bf.size(); ++p)
            for (std::size_t i = 0; i < hU.bf[p].value.size(); ++i)
                hU.bf[p].value[i] = s.h.bf[p].value[i] * s.Uf.bf[p].value[i];
        const EdgeField<P3> Ue = interpolate(hU);
        s.phi2s.resize(Ue.size());
        for (std::size_t e = 0; e < Ue.size(); ++e) s.phi2s[e] = dot(Ue[e], m.Le[e]);
    }
    // gn = g & faceAreaNormals (boundary: the edge normals).
    s.gn = s.calculated("gn", dimsOf({0, 1, -2}));
    s.setAll(
        s.gn, [&](std::size_t i) { return dot(s.g, m.Nf[i]); },
        [&](std::size_t p, std::size_t i) {
            const std::size_t e = s.gn.edgeOf(p, i);
            return dot(s.g, s.gn.coupled(p) ? m.nbrNf[e] : m.Ne[e]);
        });
    s.rho = s.calculated("rhof", dimsOf({1, -3}));
    s.mu = s.calculated("muf", dimsOf({1, -1, -1}));
    s.sigma = s.calculated("sigmaf", dimsOf({1, 0, -2}));
    const std::string TfName = "Tf_" + s.region;
    if (io::fileExists(dataDir + "/" + fdir + "/" + TfName))
        s.Tf = readAreaField<double>(dataDir, fdir, TfName, m, lookup);
    else
        s.Tf = s.calculated(TfName, dimsOf({0, 0, 0, 1}));
    if (!s.dwfName.empty()) s.dwf = readAreaField<double>(dataDir, fdir, s.dwfName, m, lookup);
    if (const io::Entry* e = dict.findEntry("T0")) {
        const double T0 = dict.get<double>("T0");
        e->markUsed();
        s.setAll(s.Tf, [&](std::size_t) { return T0; }, [&](std::size_t, std::size_t) { return T0; });
    }
    if (s.contactAngle && !io::foundationDialect() && io::esiVersion() >= 2606) {
        s.thetaField = true;
        const std::string thetaName = "dynamicContactAngle:theta";
        if (io::fileExists(dataDir + "/" + fdir + "/" + thetaName))
            s.theta = readAreaField<double>(dataDir, fdir, thetaName, m, lookup);
        else
            s.theta = s.calculated(thetaName, dimsOf({}));
    }
    s.correctThermoFields();
    const std::size_t nf = s.h.internal.size();
    for (std::vector<double>* v :
         {&s.massSource, &s.pnSource, &s.rhoSp, &s.pnSp, &s.cloudMassTrans, &s.cloudDiameterTrans})
        v->assign(nf, 0.0);
    s.momentumSource.assign(nf, P3{0, 0, 0});
    s.USp.assign(nf, P3{0, 0, 0});
    // rhoSp, USp and pnSp are relaxed (areaField::relax) with field factors.
    if (const io::Entry* r = s.faSolution.findEntry("relaxationFactors"); r && r->isDict()) {
        const io::Dictionary* d = &r->dict();
        const io::Entry* f = d->findEntry("fields");
        if (f && f->isDict()) d = &f->dict();
        for (const char* k : {"rhoSp", "USp", "pnSp"})
            if (d->found(k)) io::refuse(kApp, where + ": faSolution relaxation of " + k);
        if (f && f->isDict() && d->found("default"))
            io::refuse(kApp, where + ": faSolution field relaxation default (it relaxes rhoSp, USp and pnSp)");
    }
    if (s.separation) {
        if (mag(s.g) < 1.0e-150)
            throw std::runtime_error(where + ": OwenRyley: Gravitational acceleration must be non-zero.");
        s.gradNHat = s.gradFaceNormals();
    }
}

KinematicThinFilm::~KinematicThinFilm() {
    auto& films = filmRegistry();
    films.erase(std::remove(films.begin(), films.end(), this), films.end());
}

const std::vector<const KinematicThinFilm*>& KinematicThinFilm::instances() { return filmRegistry(); }

void KinematicThinFilm::unlist() {
    auto& films = filmRegistry();
    films.erase(std::remove(films.begin(), films.end(), this), films.end());
}

double KinematicThinFilm::courantNumber(double deltaT) const {
    const Impl& s = *d_;
    const FaMesh& m = *s.mesh;
    double co = 0;
    bool any = false;
    for (std::size_t e = 0; e < s.phif.size(); ++e) {
        const double v = (m.deltaCoeffs[e] * std::abs(s.phif[e])) / m.magLe[e];
        co = any ? std::max(co, v) : v;
        any = true;
    }
    if (!any) co = 0;
    return reduceMax(co) * deltaT;
}

void KinematicThinFilm::addSources(std::size_t face, double mass, const P3& momentum, double pressure) {
    Impl& s = *d_;
    if (face >= s.massSource.size()) throw std::logic_error(s.where + ": addSources: no area face");
    s.massSource[face] += mass;
    s.pnSource[face] += pressure;
    s.momentumSource[face] = s.momentumSource[face] + momentum;
}
const std::vector<double>& KinematicThinFilm::cloudMassTrans() const { return d_->cloudMassTrans; }
const std::vector<double>& KinematicThinFilm::cloudDiameterTrans() const { return d_->cloudDiameterTrans; }
const std::vector<double>& KinematicThinFilm::h() const { return d_->h.internal; }
const std::vector<P3>& KinematicThinFilm::Uf() const { return d_->Uf.internal; }
const std::vector<double>& KinematicThinFilm::rho() const { return d_->rho.internal; }
std::vector<double> KinematicThinFilm::Tf() const { return d_->Tf.internal; }
std::vector<double> KinematicThinFilm::Cp() const {
    const Impl& s = *d_;
    std::vector<double> c(s.Tf.internal.size());
    for (std::size_t i = 0; i < c.size(); ++i) c[i] = s.liquidView.Cp(s.pRef, s.Tf.internal[i], s.X.data());
    return c;
}

void KinematicThinFilm::Impl::readModel(const io::Dictionary& dict) {
    for (const char* k :
         {"type", "value", "refValue", "refGradient", "valueFraction", "zeroWallVelocity", "infoOutput"})
        if (const io::Entry* e = dict.findEntry(k)) e->markUsed();
    (void)dict.get<std::string>("U");
    if (dict.found("p")) io::refuse(kApp, where + ": film pressure coupling `p` (gas pressure on the film)");
    pRef = dict.get<double>("pRef");
    if (dict.found("h0")) h0 = readDimensionedDouble(dict, "h0");
    if (dict.found("deltaWet")) deltaWet = readDimensionedDouble(dict, "deltaWet");
    if (const io::Entry* e = dict.findEntry(std::string(dict.get<std::string>("liquidFilmModel")) + "Coeffs"))
        markUsedTree(*e);
    // Liquid thermo (liquidMixtureProperties).
    liquid = thermo::readLiquidMixture(dict.subDict("thermo"));
    markUsedTree(*dict.findEntry("thermo"));
    liquidView = thermo::mixtureView(liquid);
    X.assign(liquid.liquids.size(), 1.0);
    // Turbulence: laminar.
    const std::string turb = dict.get<std::string>("turbulence");
    if (turb != "laminar") io::refuse(kApp, where + ": film turbulence " + turb + " (laminar only)");
    const io::Dictionary& tc = dict.subDict("laminarCoeffs");
    const std::string fr = tc.get<std::string>("friction");
    if (fr == "quadraticProfile")
        friction = Friction::quadraticProfile;
    else if (fr == "linearProfile")
        friction = Friction::linearProfile;
    else if (fr == "DarcyWeisbach") {
        friction = Friction::DarcyWeisbach;
        // v2606 reads DarcyWeisbachField when it is given (v2412 does not
        // know it and reads DarcyWeisbach).
        if (io::esiVersion() >= 2606 && tc.found("DarcyWeisbachField"))
            dwfName = tc.get<std::string>("DarcyWeisbachField");
        else
            darcyWeisbach = tc.get<double>("DarcyWeisbach");
    } else if (fr == "ManningStrickler")
        friction = Friction::ManningStrickler, manningN = tc.get<double>("n");
    else
        io::refuse(kApp, where + ": film friction " + fr);
    const std::string shear = tc.get<std::string>("shearStress");
    if (shear != "simple") io::refuse(kApp, where + ": film shearStress " + shear + " (simple only)");
    Cf = tc.get<double>("Cf");
    if (tc.found("rho")) (void)tc.get<std::string>("rho");
    // Injection (injectionModelList): filmSeparation (OwenRyley) or none;
    // the coefficients of unlisted models are not read.
    const io::Entry* inj = dict.findEntry("injectionModels");
    if (!inj) throw std::runtime_error(where + ": missing entry 'injectionModels'");
    for (const std::string& im : dict.get<std::vector<std::string>>("injectionModels")) {
        if (im != "filmSeparation") io::refuse(kApp, where + ": film injectionModel " + im + " (filmSeparation only)");
        if (separation) io::refuse(kApp, where + ": film injectionModel filmSeparation listed twice");
        separation = true;
        const io::Dictionary& c = dict.subDict("filmSeparationCoeffs");
        const std::string model = c.get<std::string>("model");
        if (model != "OwenRyley") io::refuse(kApp, where + ": filmSeparation model " + model + " (OwenRyley only)");
        fThreshold = c.getOrDefault<double>("fThreshold", 1e-8);
        definedPatchRadii = c.getOrDefault<double>("definedPatchRadii", 0.0);
        minHbyR1 = c.getOrDefault<double>("deltaByR1Min", 0.0);
        minInvR1 = c.getOrDefault<double>("minInvR1", 5.0);
        (void)c.getOrDefault<bool>("log", true);
    }
    for (const char* k : {"filmSeparationCoeffs", "BrunDrippingInjectionCoeffs"})
        if (const io::Entry* e = dict.findEntry(k); e && !(separation && std::string(k) == "filmSeparationCoeffs"))
            markUsedTree(*e);
    // Forces.
    const std::vector<std::string> forces = dict.get<std::vector<std::string>>("forces");
    for (const std::string& f : forces) {
        if (f != "contactAngle" && f != "dynamicContactAngle") io::refuse(kApp, where + ": film force " + f);
        if (contactAngle) io::refuse(kApp, where + ": more than one contact angle force");
        contactAngle = true;
        const io::Dictionary& c = dict.subDict(f + "Coeffs");
        Ccf = c.get<double>("Ccf");
        hCrit = c.getOrDefault<double>("hCrit", 1e300);
        if (f == "contactAngle") io::refuse(kApp, where + ": film force contactAngle (dynamicContactAngle only)");
        if (c.found("Utheta")) Utheta = fv::Function1<scalar>::New("Utheta", c);
        if (c.found("Ttheta")) Ttheta = fv::Function1<scalar>::New("Ttheta", c);
        if (Utheta && Ttheta)
            throw std::runtime_error(where + ": Entries Utheta and Ttheta could not be used together");
        const io::Dictionary& dist = c.subDict("distribution");
        const std::string type = dist.get<std::string>("type");
        if (type != "normal") io::refuse(kApp, where + ": contact angle distribution " + type + " (normal only)");
        const io::Dictionary& nd = dist.subDict("normalDistribution");
        distMin = nd.get<double>("minValue");
        distMax = nd.get<double>("maxValue");
        distMu = nd.get<double>("mu");
        distSigma = nd.get<double>("sigma");
        if (distMin < 0)
            throw std::runtime_error(where + ": normalDistribution: Minimum value must be greater than zero");
        if (distMax < distMin)
            throw std::runtime_error(where +
                                     ": normalDistribution: Maximum value cannot be smaller than minimum value");
    }
}

// fa::options (constant/faOptions, else system/faOptions; the entries of
// `options` when given): limitHeight with selectionMode all. Every option
// acts on the film whatever its `region`; one on another h field is read
// and never applied.
void KinematicThinFilm::Impl::readFaOptions(const std::string& dataDir, const io::ParseOptions& po) {
    std::string path = dataDir + "/constant/faOptions";
    if (!io::fileExists(path)) path = dataDir + "/system/faOptions";
    if (!io::fileExists(path)) return;
    static thread_local io::Dictionary file;
    file = io::readDictionary(path, po);
    io::notices().watch(file, path);
    const io::Dictionary* opts = &file;
    if (const io::Entry* e = file.findEntry("options"); e && e->isDict()) opts = &e->dict();
    const std::string hName = "hf_" + region;
    for (const std::string& name : opts->keys()) {
        const io::Entry* e = opts->findEntry(name);
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        const std::string type = d.get<std::string>("type");
        if (type != "limitHeight")
            io::refuse(kApp, path + ": faOption " + name + " type " + type + " (limitHeight only)");
        (void)d.get<std::string>("region");
        const bool on = d.getOrDefault<bool>("active", true);
        const io::Dictionary& c = d.found(type + "Coeffs") ? d.subDict(type + "Coeffs") : d;
        const std::string mode = c.get<std::string>("selectionMode");
        if (mode != "all") io::refuse(kApp, path + ": faOption " + name + " selectionMode " + mode + " (all only)");
        if (c.found("timeStart")) io::refuse(kApp, path + ": faOption " + name + " timeStart/duration");
        const std::string h = c.getOrDefault<std::string>("h", "h");
        const double max = c.get<double>("max");
        if (on && h == hName) limitHeights.push_back(LimitHeight{name, max});
    }
}

// fa::limitHeight::correct(h) for each option: values above max scaled down
// to it (internal values, and the boundary values of patches that do not
// fix the value), then the boundary conditions re-evaluated if any was.
void KinematicThinFilm::Impl::correctLimitHeight() {
    for (const LimitHeight& o : limitHeights) {
        bool any = false;
        for (double& v : h.internal)
            if (v > o.max) {
                v *= o.max / std::max(v, kSmall);
                any = true;
            }
        for (auto& pfld : h.bf) {
            if (pfld.kind == BcKind::FixedValue) continue;
            for (double& v : pfld.value)
                if (v > o.max) {
                    v *= o.max / std::max(v, kSmall);
                    any = true;
                }
        }
        // v2412 sums the limited counts over the processors.
        if (parallel::any(any)) h.evaluate();
    }
}

// liquidFilmModel::correctThermoFields: the liquid's properties at (pRef,
// Tf) on faces and boundary edges, then pf = rho gn h - sigma laplacian(h).
void KinematicThinFilm::Impl::correctThermoFields() {
    const double* x = X.data();
    setAll(
        rho, [&](std::size_t i) { return liquidView.rho(pRef, Tf.internal[i], x); },
        [&](std::size_t p, std::size_t i) { return liquidView.rho(pRef, Tf.bf[p].value[i], x); });
    setAll(
        mu, [&](std::size_t i) { return liquidView.mu(pRef, Tf.internal[i], x); },
        [&](std::size_t p, std::size_t i) { return liquidView.mu(pRef, Tf.bf[p].value[i], x); });
    setAll(
        sigma, [&](std::size_t i) { return liquidView.sigma(pRef, Tf.internal[i], x); },
        [&](std::size_t p, std::size_t i) { return liquidView.sigma(pRef, Tf.bf[p].value[i], x); });
    computePf(false);
}

// fac::laplacian(h): internal values (its boundary is extrapolated from the
// edge faces).
std::vector<double> KinematicThinFilm::Impl::laplacianH() const { return facLaplacianLimited(h, lapCoeff); }

// pf = rho gn h - sigma laplacian(h) (+ pnSp + ppf, both zero without
// cloud or gas pressure coupling).
void KinematicThinFilm::Impl::computePf(bool correct) {
    const FaMesh& m = *mesh;
    const std::vector<double> lap = laplacianH();
    const std::vector<double> lapN = m.neighbourValues(lap);
    // In the PIMPLE loop (correct): + pnSp + ppf (ppf = 0: no gas pressure).
    const bool withSp = correct && !pnSp.empty();
    setAll(
        pf,
        [&](std::size_t i) {
            const double v = rho.internal[i] * gn.internal[i] * h.internal[i] - sigma.internal[i] * lap[i];
            return withSp ? v + pnSp[i] : v;
        },
        [&](std::size_t p, std::size_t i) {
            const std::size_t e = pf.edgeOf(p, i);
            const double l = pf.coupled(p) ? lapN[e] : lap[static_cast<std::size_t>(m.owner[e])];
            return rho.bf[p].value[i] * gn.bf[p].value[i] * h.bf[p].value[i] - sigma.bf[p].value[i] * l;
        });
    if (correct) pf.evaluate();
}

AreaField<double> KinematicThinFilm::Impl::pfTimesH() const {
    AreaField<double> r = calculated("(" + pf.name + "*" + h.name + ")", dimsOf({1, 0, -2}));
    setAll(
        r, [&](std::size_t i) { return pf.internal[i] * h.internal[i]; },
        [&](std::size_t p, std::size_t i) { return pf.bf[p].value[i] * h.bf[p].value[i]; });
    return r;
}

// filmTurbulenceModel::Cw.
std::vector<double> KinematicThinFilm::Impl::Cw() const {
    const std::size_t nf = h.internal.size();
    std::vector<double> c(nf, 0.0);
    for (std::size_t i = 0; i < nf; ++i) {
        switch (friction) {
            case Friction::quadraticProfile:
                c[i] = std::min(3 * mu.internal[i] / ((h.internal[i] + h0) * rho.internal[i]), 5000.0);
                break;
            case Friction::linearProfile:
                c[i] = 2 * mu.internal[i] / ((h.internal[i] + h0) * rho.internal[i]);
                break;
            case Friction::DarcyWeisbach:
                c[i] = (dwfName.empty() ? darcyWeisbach : dwf.internal[i]) * mag(g) * mag(Uf.internal[i]) /
                       rho.internal[i];
                break;
            case Friction::ManningStrickler:
                c[i] = (manningN * manningN) * mag(g) * mag(Uf.internal[i]) / std::cbrt(h.internal[i] + h0);
                break;
        }
    }
    return c;
}

// contactAngleForce::correct (dynamicContactAngle theta).
std::vector<P3> KinematicThinFilm::Impl::contactForce() {
    const FaMesh& m = *mesh;
    const std::size_t nf = h.internal.size();
    std::vector<P3> force(nf, P3{0, 0, 0});
    AreaField<double> alpha = calculated("talpha", dimsOf({}));
    setAll(
        alpha, [&](std::size_t i) { return pos0(h.internal[i] - deltaWet); },
        [&](std::size_t p, std::size_t i) { return pos0(h.bf[p].value[i] - deltaWet); });
    std::vector<double> theta = thetaField ? this->theta.internal : std::vector<double>(nf, 0.0);
    if (Utheta)
        for (std::size_t i = 0; i < nf; ++i) theta[i] = static_cast<double>(Utheta->value(mag(Uf.internal[i])));
    if (Ttheta)
        for (std::size_t i = 0; i < nf; ++i) theta[i] = static_cast<double>(Ttheta->value(Tf.internal[i]));
    for (std::size_t i = 0; i < nf; ++i) theta[i] += distributionSample();
    if (thetaField) this->theta.internal = theta;
    const AreaField<P3> gradAlpha = gaussGrad(alpha);
    for (std::size_t e = 0; e < static_cast<std::size_t>(m.nInternalEdges()); ++e) {
        const std::size_t o = static_cast<std::size_t>(m.owner[e]), n = static_cast<std::size_t>(m.neighbour[e]);
        std::size_t f = nf;
        if (alpha.internal[o] > 0.5 && alpha.internal[n] < 0.5)
            f = o;
        else if (alpha.internal[o] < 0.5 && alpha.internal[n] > 0.5)
            f = n;
        if (f == nf) continue;
        const P3 nn = normalised(gradAlpha.internal[f]);
        const double cosTheta = std::cos(theta[f] * M_PI / 180.0);
        force[f] += Ccf * nn * sigma.internal[f] * (1 - cosTheta) / m.deltaCoeffs[e] / rho.internal[f] / m.S[f];
        if (h.internal[f] > hCrit) force[f] -= mu.internal[f] * Uf.internal[f] / hCrit;
    }
    for (std::size_t p = 0; p < sigma.bf.size(); ++p) {
        if (sigma.coupled(p)) continue;
        for (std::size_t i = 0; i < sigma.bf[p].value.size(); ++i) force[sigma.edgeFace(p, i)] = P3{0, 0, 0};
    }
    lastForce = force;
    lastGradAlpha = gradAlpha.internal;
    return force;
}

void KinematicThinFilm::Impl::evolve(const std::vector<P3>& minusSnGradU, double dt, double time) {
    const FaMesh& m = *mesh;
    const std::size_t nf = h.internal.size();
    const std::size_t ne = static_cast<std::size_t>(m.nEdges());
    h.oldInternal = h.internal;
    Uf.oldInternal = Uf.internal;
    // liquidFilmModel::preEvolveRegion: the cloud transfers zeroed, the
    // parcels' sources per area and time step, divided by rho.
    std::fill(cloudMassTrans.begin(), cloudMassTrans.end(), 0.0);
    std::fill(cloudDiameterTrans.begin(), cloudDiameterTrans.end(), 0.0);
    for (std::size_t i = 0; i < nf; ++i) {
        const double rAreaDeltaT = 1.0 / dt / m.S[i];
        const double f = rAreaDeltaT / rho.internal[i];
        rhoSp[i] = massSource[i] * f;
        USp[i] = momentumSource[i] * f;
        pnSp[i] = pnSource[i] * f;
    }
    // gs = g - ns (ns & g)
    std::vector<P3> gs(nf);
    for (std::size_t i = 0; i < nf; ++i) gs[i] = g - m.Nf[i] * dot(m.Nf[i], g);
    // kinematicThinFilmIBM::preEvolveRegion: the bodies move, Ustar.
    if (ibm) ibm->correct(Uf, time);
    {
        const EdgeField<double> he = interpolate(h);
        for (std::size_t e = 0; e < ne; ++e) phi2s[e] = he[e] * phif[e];
    }
    // kinematicThinFilm::UEqn(U): ddt(h, U) + div(phi2s, U) == gs h +
    // turbulence Su(U) + forces(U) + USp.
    const auto UEqn = [&](AreaField<P3>& U, const ConvectionScheme& scheme) {
        FaMatrix<P3> UsEqn = famDdtEuler(h.internal, h.oldInternal, U, dt);
        UsEqn += famDiv(phi2s, U, convectionWeights(scheme, phi2s, U));
        {
            // == gs h + Su + forces: laminar Su = -Sp(Cf) + Cf Up - Sp(Cw) + Cw Uw
            // (Uw = 0 on a static mesh); Up = tangential(-snGrad(U) h).
            std::vector<double> sp(nf);
            const std::vector<double> cw = Cw();
            std::vector<P3> su(nf);
            for (std::size_t i = 0; i < nf; ++i) {
                P3 up = minusSnGradU[i] * h.internal[i];
                up = up - m.Nf[i] * dot(up, m.Nf[i]);
                sp[i] = Cf + cw[i];
                su[i] = gs[i] * h.internal[i] + Cf * up;
            }
            if (contactAngle) {
                const std::vector<P3> f = contactForce();
                for (std::size_t i = 0; i < nf; ++i) su[i] = su[i] + f[i];
            }
            for (std::size_t i = 0; i < nf; ++i) su[i] = su[i] + USp[i];
            UsEqn.addSp(sp);
            UsEqn.addEqSu(su);
        }
        return UsEqn;
    };
    for (int oCorr = 1; oCorr <= nOuterCorr; ++oCorr) {
        std::vector<P3> rhs(nf);
        {
            const std::vector<P3> g1 = facGrad(pfTimesH());
            const std::vector<P3> g2 = facGrad(h);
            for (std::size_t i = 0; i < nf; ++i)
                rhs[i] = (-1.0 * g1[i]) / rho.internal[i] + (pf.internal[i] * g2[i]) / rho.internal[i];
        }
        FaMatrix<P3> UsEqn = [&] {
            if (!ibm) return UEqn(Uf, divU);
            // kinematicThinFilmIBM: f = (UEqn(Ustar) - rhs) & Ustar, kept
            // on the bodies' inside and forcing faces; UEqn(Uf) == f.
            FaMatrix<P3> starEqn = UEqn(ibm->Ustar(), divUstar);
            starEqn.addEqSu(rhs);
            std::vector<P3> f = starEqn.residualPerArea();
            ibm->zeroFilter(f);
            FaMatrix<P3> e = UEqn(Uf, divU);
            e.addEqSu(f);
            return e;
        }();
        UsEqn.relax(alphaUf);
        if (momentumPredictor) {
            FaMatrix<P3> eqn = UsEqn;
            eqn.addEqSu(rhs);
            (void)eqn.solve(ufControls);
        }
        for (int corr = 1; corr <= nCorr; ++corr) {
            const std::vector<double> UsA = UsEqn.A();
            {
                const std::vector<P3> H = UsEqn.H();
                for (std::size_t i = 0; i < nf; ++i) Uf.internal[i] = H[i] / UsA[i];
                Uf.evaluate();
            }
            AreaField<double> rA = calculated("rA", dimsOf({}));
            AreaField<double> pfRA = calculated("pfRA", dimsOf({}));
            const std::vector<double> UsAN = m.neighbourValues(UsA);
            for (std::size_t i = 0; i < nf; ++i) {
                rA.internal[i] = 1.0 / (rho.internal[i] * UsA[i]);
                pfRA.internal[i] = pf.internal[i] / (rho.internal[i] * UsA[i]);
            }
            for (std::size_t p = 0; p < rA.bf.size(); ++p)
                for (std::size_t i = 0; i < rA.bf[p].value.size(); ++i) {
                    const double a = rA.coupled(p) ? UsAN[rA.edgeOf(p, i)] : UsA[rA.edgeFace(p, i)];
                    rA.bf[p].value[i] = 1.0 / (rho.bf[p].value[i] * a);
                    pfRA.bf[p].value[i] = pf.bf[p].value[i] / (rho.bf[p].value[i] * a);
                }
            {
                const EdgeField<P3> Ue = interpolate(Uf);
                const EdgeField<double> irA = interpolate(rA);
                const EdgeField<double> ipfRA = interpolate(pfRA);
                const EdgeField<double> lg1 = lnGradLimited(pfTimesH(), lnGradPhCoeff);
                const EdgeField<double> lg2 = lnGradLimited(h, lnGradHCoeff);
                for (std::size_t e = 0; e < ne; ++e)
                    phif[e] = (dot(Ue[e], m.Le[e]) - irA[e] * lg1[e] * m.magLe[e]) + ipfRA[e] * lg2[e] * m.magLe[e];
            }
            for (int nFilm = 1; nFilm <= nFilmCorr; ++nFilm) {
                FaMatrix<double> hEqn = famDdtEuler(h, dt);
                hEqn += famDiv(phif, h, convectionWeights(divH, phif, h));
                hEqn.addEqSu(rhoSp);
                hEqn.relax(alphaH);
                (void)hEqn.solve(hControls);
                correctLimitHeight();
                if (nFilm == nFilmCorr) phi2s = hEqn.flux();
            }
            // h = max(h, h0): internal values and the boundary values of the
            // patches v2412 lets assign (not fixedValue or mixed ones).
            for (double& v : h.internal) v = std::max(v, h0);
            for (auto& pfld : h.bf) {
                if (pfld.kind == BcKind::FixedValue || pfld.kind == BcKind::Mixed || pfld.kind == BcKind::InletOutlet)
                    continue;
                for (double& v : pfld.value) v = std::max(v, h0);
            }
            computePf(true);
            {
                const std::vector<P3> g1 = facGrad(pfTimesH());
                const std::vector<P3> g2 = facGrad(h);
                for (std::size_t i = 0; i < nf; ++i) {
                    const double a = 1.0 / (rho.internal[i] * UsA[i]);
                    const double b = pf.internal[i] / (rho.internal[i] * UsA[i]);
                    Uf.internal[i] = Uf.internal[i] - (a * g1[i] - b * g2[i]);
                }
                Uf.evaluate();
            }
        }
    }
    // liquidFilmModel::postEvolveRegion: the injection on the available
    // mass (filmSeparation: all of it where the film separates, as drops
    // of the film's thickness), the sources reset; then the liquid
    // properties and pf again.
    if (separation) {
        const std::vector<double> ratio = separatedMassRatio();
        for (std::size_t i = 0; i < nf; ++i) {
            const double available = (h.internal[i] - h0) * rho.internal[i] * m.S[i];
            cloudMassTrans[i] = ratio[i] * available;
            cloudDiameterTrans[i] = ratio[i] * h.internal[i];
        }
    }
    std::fill(massSource.begin(), massSource.end(), 0.0);
    std::fill(pnSource.begin(), pnSource.end(), 0.0);
    std::fill(momentumSource.begin(), momentumSource.end(), P3{0, 0, 0});
    correctThermoFields();
}

// fac::grad(faceAreaNormals) (Gauss linear: the normals interpolated to
// the edges through the edge transformations, Le (x) n integrated, the
// surface-normal part removed): internal values.
std::vector<T33> KinematicThinFilm::Impl::gradFaceNormals() const {
    const FaMesh& m = *mesh;
    AreaField<P3> n(m, "faceAreaNormals", dimsOf({}), P3{0, 0, 0}, BcKind::Calculated);
    n.internal = m.Nf;
    for (std::size_t p = 0; p < n.bf.size(); ++p)
        for (std::size_t i = 0; i < n.bf[p].value.size(); ++i) {
            const std::size_t e = n.edgeOf(p, i);
            n.bf[p].value[i] = n.coupled(p) ? m.nbrNf[e] : m.Ne[e];
        }
    const EdgeField<P3> ne = interpolate(n);
    const std::size_t nf = m.Nf.size();
    std::vector<T33> g(nf, T33{0, 0, 0, 0, 0, 0, 0, 0, 0});
    const auto outer = [](const P3& a, const P3& b) {
        return T33{a[0] * b[0], a[0] * b[1], a[0] * b[2], a[1] * b[0], a[1] * b[1],
                   a[1] * b[2], a[2] * b[0], a[2] * b[1], a[2] * b[2]};
    };
    const auto add = [](T33& a, const T33& b, double sgn) {
        for (int k = 0; k < 9; ++k) a[k] = sgn > 0 ? a[k] + b[k] : a[k] - b[k];
    };
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    for (std::size_t e = 0; e < ne.size(); ++e) {
        const T33 t = outer(m.Le[e], ne[e]);
        add(g[static_cast<std::size_t>(m.owner[e])], t, 1);
        if (e < ni) add(g[static_cast<std::size_t>(m.neighbour[e])], t, -1);
    }
    for (std::size_t i = 0; i < nf; ++i) {
        for (double& v : g[i]) v = v / m.S[i];
        // gGrad -= n*(n & gGrad)
        const P3& ni3 = m.Nf[i];
        const P3 nG{ni3[0] * g[i][0] + ni3[1] * g[i][3] + ni3[2] * g[i][6],
                    ni3[0] * g[i][1] + ni3[1] * g[i][4] + ni3[2] * g[i][7],
                    ni3[0] * g[i][2] + ni3[1] * g[i][5] + ni3[2] * g[i][8]};
        const T33 c = outer(ni3, nG);
        add(g[i], c, -1);
    }
    return g;
}

// filmSeparationModels::OwenRyleyModel::separatedMassRatio: 1 where the
// net force on the film (inertia, gravity across a curved film, surface
// tension) plus fThreshold is negative.
std::vector<double> KinematicThinFilm::Impl::separatedMassRatio() const {
    const FaMesh& m = *mesh;
    const std::size_t nf = h.internal.size();
    constexpr double rootVSmall = 1.0e-150;
    std::vector<P3> UHat(nf);
    for (std::size_t i = 0; i < nf; ++i) UHat[i] = Uf.internal[i] / (mag(Uf.internal[i]) + rootVSmall);
    // calcInvR1: UHat & (UHat & -gradNHat).
    std::vector<double> invR1(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        const T33& G = gradNHat[i];
        const P3& u = UHat[i];
        const P3 w{u[0] * -G[0] + u[1] * -G[3] + u[2] * -G[6], u[0] * -G[1] + u[1] * -G[4] + u[2] * -G[7],
                   u[0] * -G[2] + u[1] * -G[5] + u[2] * -G[8]};
        invR1[i] = dot(u, w);
        if (definedPatchRadii > 0) invR1[i] = 1.0 / std::max(1e-6, definedPatchRadii);
        if (std::fabs(invR1[i]) < 1e-6) invR1[i] = -1;
    }
    // calcCosAngle: per face, -gHat & UHat of the neighbour across its edge
    // of largest outgoing flux phi2s.
    const P3 gHat = normalised(g);
    const P3 mgHat = -gHat;
    std::vector<double> phiMax(nf, -1.0e15), cosAngle(nf, 0.0);
    for (std::size_t e = 0; e < static_cast<std::size_t>(m.nInternalEdges()); ++e) {
        const std::size_t o = static_cast<std::size_t>(m.owner[e]), n = static_cast<std::size_t>(m.neighbour[e]);
        const double phiEdge = phi2s[e];
        if (phiEdge > phiMax[o]) {
            phiMax[o] = phiEdge;
            cosAngle[o] = dot(mgHat, UHat[n]);
        }
        if (-phiEdge > phiMax[n]) {
            phiMax[n] = -phiEdge;
            cosAngle[n] = dot(mgHat, UHat[o]);
        }
    }
    // Processor edges: the neighbour's UHat from the processor patch value.
    for (std::size_t p = 0; p < Uf.bf.size(); ++p) {
        if (!Uf.coupled(p)) continue;
        for (std::size_t i = 0; i < Uf.bf[p].value.size(); ++i) {
            const std::size_t e = Uf.edgeOf(p, i);
            const std::size_t o = static_cast<std::size_t>(m.owner[e]);
            const P3& ub = Uf.bf[p].value[i];
            if (phi2s[e] > phiMax[o]) {
                phiMax[o] = phi2s[e];
                cosAngle[o] = dot(mgHat, ub / (mag(ub) + rootVSmall));
            }
        }
    }
    for (std::size_t i = 0; i < nf; ++i) {
        cosAngle[i] *= pos(invR1[i]);
        cosAngle[i] = std::min(std::max(cosAngle[i], -1.0), 1.0);
    }
    // netForce
    const double magG = mag(g);
    std::vector<double> ratio(nf, 0.0);
    for (std::size_t i = 0; i < nf; ++i) {
        double Fnet = 0;
        if (invR1[i] > minInvR1 && h.internal[i] * invR1[i] > minHbyR1) {
            const double R1 = 1.0 / (invR1[i] + rootVSmall);
            const double R2 = R1 + h.internal[i];
            const double magSqrU = dot(Uf.internal[i], Uf.internal[i]);
            const double Fi = -4.0 / 3.0 * h.internal[i] * rho.internal[i] * magSqrU * invR1[i];
            const double Fb = -0.5 * rho.internal[i] * magG * invR1[i] * (R1 * R1 - R2 * R2) * cosAngle[i];
            const double Fs = sigma.internal[i] / R2;
            Fnet = Fi + Fb + Fs;
        }
        if (Fnet + fThreshold < 0) ratio[i] = 1;
    }
    return ratio;
}

const FaMesh& KinematicThinFilm::mesh() const { return *d_->mesh; }

void KinematicThinFilm::evolve(const std::vector<P3>& minusSnGradU, double deltaT, double time) {
    if (!d_->active) return;
    if (minusSnGradU.size() != d_->h.internal.size())
        throw std::logic_error(d_->where + ": film coupling size mismatch");
    d_->evolve(minusSnGradU, deltaT, time);
}

std::vector<P3> KinematicThinFilm::Us() const {
    std::vector<P3> r(d_->Uf.internal.size());
    for (std::size_t i = 0; i < r.size(); ++i) r[i] = std::sqrt(2.0) * d_->Uf.internal[i];
    return r;
}

void KinematicThinFilm::write(const std::string& timeDir, const std::string& timeName, int precision) const {
    const Impl& s = *d_;
    const FaMesh& m = *s.mesh;
    const std::string dir = timeDir + "/finite-area";
    std::filesystem::create_directories(dir);
    io::WriteOptions opts = s.writeOpts;
    opts.precision = precision;
    const std::string loc = timeName + "/finite-area";
    const auto put = [&](const io::FieldData& f) { io::writeField(dir + "/" + f.name, f, loc, opts); };
    put(areaFieldData(s.h));
    put(areaFieldData(s.Uf));
    put(areaFieldData(s.pf));
    put(areaFieldData(s.Tf));
    put(areaFieldData(s.rho));
    if (!s.dwfName.empty()) put(areaFieldData(s.dwf));
    put(edgeFieldData(m, "phif_" + s.region, dimsOf({0, 2, -1}), s.phif));
    put(edgeFieldData(m, "phi2s_" + s.region, dimsOf({0, 3, -1}), s.phi2s));
    if (s.ibm) {
        // regionFaIBMList's Ustar (finite-area); each body writes its face
        // types into the time directory itself, the last one's remaining.
        put(areaFieldData(s.ibm->Ustar()));
        AreaField<double> ft(m, "faceType", dimsOf({}), 0.0, BcKind::ZeroGradient);
        const std::vector<int>& types = s.ibm->faceTypes();
        for (std::size_t i = 0; i < types.size(); ++i) ft.internal[i] = types[i];
        ft.evaluate();
        io::writeField(timeDir + "/faceType", areaFieldData(ft), timeName, opts);
    }
    if (s.thetaField) put(areaFieldData(s.theta));
    if (s.contactAngle && !s.lastForce.empty()) {
        AreaField<P3> f(m, "contactAngle:contactForce", dimsOf({0, 2, -2}), P3{0, 0, 0});
        f.internal = s.lastForce;
        put(areaFieldData(f));
        AreaField<P3> ga(m, "grad(talpha)", dimsOf({0, -1}), P3{0, 0, 0}, BcKind::ZeroGradient);
        ga.internal = s.lastGradAlpha;
        ga.evaluate();
        put(areaFieldData(ga));
    }
}

}  // namespace vela::fa
