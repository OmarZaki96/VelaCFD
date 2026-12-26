// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// sizeDistribution and phaseForces: OpenFOAM v1912's reactingEulerFoam
// function objects (population-balance size distributions, interfacial
// force densities of a phase).
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <stdexcept>

#include "types.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

SizeDistribution::SizeDistribution(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string mode = dict.get<std::string>("selectionMode");
    const std::string fn = dict.get<std::string>("functionType");
    const std::string ab = dict.get<std::string>("abszissaType");
    if (fn == "numberDensity")
        function_ = Function::numberDensity;
    else if (fn == "volumeDensity")
        function_ = Function::volumeDensity;
    else if (fn == "numberConcentration")
        function_ = Function::numberConcentration;
    else if (fn == "moments")
        function_ = Function::moments;
    else
        throw std::runtime_error(dict.path() + ": functionType " + fn +
                                 " is not one of numberDensity, volumeDensity, numberConcentration, moments");
    if (ab == "diameter")
        diameter_ = true;
    else if (ab == "volume")
        diameter_ = false;
    else
        throw std::runtime_error(dict.path() + ": abszissaType " + ab + " is not one of diameter, volume");
    (void)dict.getOrDefault<bool>("writeVolume", false);
    momentOrder_ = static_cast<int>(dict.getOrDefault<int>("momentOrder", 0));
    normalize_ = dict.getOrDefault<bool>("normalize", false);
    popBal_ = dict.get<std::string>("populationBalance");
    PopulationBalanceView pb;
    if (!host_.populationBalance(popBal_, pb))
        throw std::runtime_error(dict.path() + ": no population balance " + popBal_ +
                                 " (sizeDistribution needs a reacting Euler case with a population balance)");
    if (mode == "cellZone") {
        const std::string zn = dict.get<std::string>("cellZone");
        const io::Zone* zone = nullptr;
        for (const auto& z : host_.caseRef().meshExtras().cellZones)
            if (z.name == zn) zone = &z;
        if (!zone) throw std::runtime_error(dict.path() + ": unknown cellZone " + zn);
        cells_ = zone->labels;
    } else if (mode == "all") {
        cells_.resize(static_cast<std::size_t>(host_.context().mesh().nCells()));
        std::iota(cells_.begin(), cells_.end(), 0);
    } else {
        throw std::runtime_error(dict.path() + ": selectionMode " + mode + " is not one of cellZone, all");
    }
    if (parallel::sum(static_cast<long long>(cells_.size())) == 0)
        throw std::runtime_error(dict.path() + ": " + mode + ": selection has no cells");
    // v1912 opens its table twice at construction: the second (discarded)
    // stream finds the first file and makes an empty <name>_<startTime>.dat.
    (void)file(name_);
    if (parallel::master()) {
        const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / host_.fileStartTimeName();
        std::ofstream(dir / (name_ + "_" + host_.fileStartTimeName() + ".dat"));
    }
}

void SizeDistribution::write() {
    PopulationBalanceView pb;
    if (!host_.populationBalance(popBal_, pb)) throw std::runtime_error("sizeDistribution: population balance gone");
    const std::size_t N = pb.groups.size();
    // Volume-averaged number concentrations: the selected cells of every
    // processor gathered in processor order, then summed in that order.
    const auto& vol = host_.context().mesh().hostGeometry().cellVolumes;
    std::vector<scalar> V;
    V.reserve(cells_.size());
    for (label c : cells_) V.push_back(vol[static_cast<std::size_t>(c)]);
    const std::vector<scalar> Vall = parallel::allGatherv(V);
    std::vector<double> Ni(N, 0);
    double sumN = 0, sumV = 0;
    for (std::size_t i = 0; i < N; ++i) {
        const auto& g = pb.groups[i];
        const std::vector<scalar> f = g.f->internal().toHost();
        const std::vector<scalar> a = g.alpha->internal().toHost();
        std::vector<scalar> values;
        values.reserve(cells_.size());
        for (label c : cells_) {
            const std::size_t k = static_cast<std::size_t>(c);
            values.push_back(f[k] * a[k] / static_cast<scalar>(g.x));
        }
        const std::vector<scalar> all = parallel::allGatherv(values);
        double sv = 0, s = 0;
        for (std::size_t k = 0; k < all.size(); ++k) sv += double(Vall[k]) * double(all[k]);
        for (std::size_t k = 0; k < Vall.size(); ++k) s += double(Vall[k]);
        Ni[i] = sv / s;
        sumN += Ni[i];
        sumV += Ni[i] * g.x;
    }
    if (!parallel::master()) return;
    DatFile& f = file(name_);
    const char* title = function_ == Function::numberDensity         ? "Number density function"
                        : function_ == Function::volumeDensity       ? "Volume density function"
                        : function_ == Function::numberConcentration ? "Number concentration"
                                                                     : "Moments";
    f.header(title);
    std::ostream& os = f.os();
    const std::string ax = diameter_ ? "Time/diameter" : "Time/volume";
    os << "# " << ax << std::string(ax.size() < std::size_t(f.width() - 2) ? f.width() - 2 - ax.size() : 0, ' ');
    if (function_ == Function::moments) {
        for (int m = 0; m <= momentOrder_; ++m) f.word(std::to_string(m));
    } else {
        for (const auto& g : pb.groups) f << (diameter_ ? g.d : g.x);
    }
    os << "\n";
    f.time(host_.timeName());
    if (function_ == Function::moments) {
        for (int m = 0; m <= momentOrder_; ++m) {
            double r = 0;
            for (std::size_t i = 0; i < N; ++i) {
                const auto& g = pb.groups[i];
                r += std::pow(diameter_ ? g.d : g.x, double(m)) * Ni[i];
            }
            f << r;
        }
    } else {
        for (std::size_t i = 0; i < N; ++i) {
            const auto& g = pb.groups[i];
            const double delta = diameter_ ? std::pow(pb.v[i + 1] / g.formFactor, 1.0 / 3.0) -
                                                 std::pow(pb.v[i] / g.formFactor, 1.0 / 3.0)
                                           : pb.v[i + 1] - pb.v[i];
            double r = 0;
            switch (function_) {
                case Function::numberDensity:
                    r = normalize_ ? Ni[i] / delta / sumN : Ni[i] / delta;
                    break;
                case Function::volumeDensity:
                    r = normalize_ ? Ni[i] * g.x / delta / sumV : Ni[i] * g.x / delta;
                    break;
                case Function::numberConcentration:
                    r = normalize_ ? Ni[i] / sumN : Ni[i];
                    break;
                default:
                    break;
            }
            f << r;
        }
    }
    f.endRow();
}

// ============================================================== phaseForces

PhaseForces::PhaseForces(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict), phase_(dict.get<std::string>("phase")) {
    std::vector<io::FieldData> fields;
    if (!host_.phaseForces(phase_, fields))
        throw std::runtime_error(dict.path() + ": phaseForces needs a reacting Euler case (reactingTwoPhaseEulerFoam)");
}

void PhaseForces::execute() {
    fields_.clear();
    host_.phaseForces(phase_, fields_);
    const fv::FvContext& ctx = host_.context();
    const auto& patches = ctx.patches();
    const label nIF = ctx.nInternalFaces();
    for (const io::FieldData& f : fields_) {
        if (f.nComponents != 3) continue;
        std::unique_ptr<fv::volVectorField>* slot = nullptr;
        for (auto& p : published_)
            if (p->name() == f.name) slot = &p;
        if (!slot) {
            published_.push_back(std::make_unique<fv::volVectorField>(ctx, f.name, Vec3{}, "calculated"));
            slot = &published_.back();
        }
        fv::volVectorField& v = **slot;
        const std::size_t nc = static_cast<std::size_t>(ctx.nCells());
        const std::vector<double> in = f.internalValues(nc);
        std::vector<Vec3> cells(nc);
        for (std::size_t c = 0; c < nc; ++c)
            cells[c] = Vec3{static_cast<scalar>(in[3 * c]), static_cast<scalar>(in[3 * c + 1]),
                            static_cast<scalar>(in[3 * c + 2])};
        v.setInternal(cells);
        std::vector<Vec3> faces(static_cast<std::size_t>(ctx.nBoundaryFaces()));
        for (std::size_t p = 0; p < patches.size() && p < f.patches.size(); ++p) {
            const std::size_t n = static_cast<std::size_t>(patches[p].size);
            const std::vector<double> pv = f.patchValues(p, n);
            if (pv.size() != 3 * n) continue;
            const std::size_t b0 = static_cast<std::size_t>(patches[p].start - nIF);
            for (std::size_t i = 0; i < n && b0 + i < faces.size(); ++i)
                faces[b0 + i] = Vec3{static_cast<scalar>(pv[3 * i]), static_cast<scalar>(pv[3 * i + 1]),
                                     static_cast<scalar>(pv[3 * i + 2])};
        }
        v.boundary().assign(faces);
        publish(v, &f.dimensions);
    }
}

void PhaseForces::write() {
    if (fields_.empty()) host_.phaseForces(phase_, fields_);
    for (const io::FieldData& f : fields_) writeField(f);
}

// ================================================================= phaseMap

PhaseMap::PhaseMap(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    io::FieldData f;
    if (!host_.phaseMap(f)) throw std::runtime_error(dict.path() + ": phaseMap needs a multiphaseEuler case");
}

void PhaseMap::write() {
    io::FieldData f;
    if (host_.phaseMap(f)) writeField(f);
}

// ====================================================== wallBoilingProperty

WallBoilingProperty13::WallBoilingProperty13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict), field_(dict.get<std::string>("field")) {
    if (dict.found("model")) (void)dict.get<std::string>("model");
    io::FieldData f;
    if (!host_.wallBoilingProperty(field_, f))
        throw std::runtime_error(dict.path() + ": wallBoilingProperty needs an OpenFOAM 13 multiphaseEuler case with a "
                                               "wallBoiling fvModel");
}

void WallBoilingProperty13::write() {
    io::FieldData f;
    if (host_.wallBoilingProperty(field_, f)) writeField(f);
}


// ------------------------------------------- populationBalanceSizeDistribution

namespace {

// OpenFOAM 13's generatedCellZone selection of a function object: all, a
// mesh cellZone by name, or a box, sphere or cylinder zone generator tested
// on the cell centres.
bool zoneContains(const io::Dictionary& z, const std::string& type, const Vec3& p) {
    if (type == "cylinder") {
        const Vec3 p1 = z.get<Vec3>("point1"), p2 = z.get<Vec3>("point2");
        const double r = z.get<double>("radius");
        const Vec3 ax = p2 - p1;
        const double magAx2 = dot(ax, ax);
        const Vec3 d = p - p1;
        const double magda = dot(d, ax);
        return magda > 0 && magda < magAx2 && dot(d, d) - magda * magda / magAx2 < r * r;
    }
    if (type == "sphere") {
        const Vec3 c = z.get<Vec3>("centre");
        const double r = z.get<double>("radius");
        const Vec3 d = c - p;
        return dot(d, d) <= r * r;
    }
    // box: min/max or a list of boxes (each min max), bounds included.
    auto in = [&](const Vec3& lo, const Vec3& hi) {
        return p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y && p.z >= lo.z && p.z <= hi.z;
    };
    if (z.found("boxes")) {
        const auto b = z.get<std::vector<Vec3>>("boxes");
        for (std::size_t i = 0; i + 1 < b.size(); i += 2)
            if (in(b[i], b[i + 1])) return true;
        return false;
    }
    if (z.found("box")) {
        // OpenFOAM 13: box (min) (max); also accepted as ((min) (max)).
        io::TokenStream ts(z.lookupStream("box"), z.path() + "/box");
        Vec3 lo{}, hi{};
        bool wrapped = false;
        if (ts.peek().isPunct('(')) {
            const std::size_t p0 = ts.position();
            ts.next();
            wrapped = !ts.eof() && ts.peek().isPunct('(');
            if (!wrapped) ts.seek(p0);
        }
        io::readValue(ts, lo);
        io::readValue(ts, hi);
        if (wrapped) ts.expectPunct(')');
        ts.expectEnd();
        return in(lo, hi);
    }
    return in(z.get<Vec3>("min"), z.get<Vec3>("max"));
}

}  // namespace

PopulationBalanceSizeDistribution13::PopulationBalanceSizeDistribution13(Host& host, std::string name,
                                                                         const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    auto pick = [&](const char* key, std::initializer_list<const char*> names) {
        const std::string v = dict.get<std::string>(key);
        int i = 0;
        for (const char* n : names) {
            if (v == n) return i;
            ++i;
        }
        std::string all;
        for (const char* n : names) all += std::string(all.empty() ? "" : ", ") + n;
        throw std::runtime_error(dict.path() + "/" + key + ": " + v + " is not one of " + all);
    };
    popBal_ = dict.get<std::string>("populationBalance");
    fn_ = static_cast<Fn>(pick("functionType", {"numberConcentration", "numberDensity", "volumeConcentration",
                                                "volumeDensity", "areaConcentration", "areaDensity"}));
    coord_ = static_cast<Coord>(pick("coordinateType", {"volume", "area", "diameter", "projectedAreaDiameter"}));
    if (dict.found("weightType"))
        weight_ = static_cast<Weight>(
            pick("weightType", {"numberConcentration", "volumeConcentration", "areaConcentration", "cellVolume"}));
    allCoordinates_ = dict.getOrDefault<bool>("allCoordinates", false);
    normalise_ = dict.getOrDefault<bool>("normalise", false);
    logTransform_ = dict.found("logTransform") ? dict.get<bool>("logTransform")
                                               : dict.getOrDefault<bool>("geometric", false);
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw")
        io::refuse("functions", dict.path() + "/setFormat: " + format + " (raw is implemented)");
    PopulationBalanceView pb;
    if (!host_.populationBalance(popBal_, pb) || !pb.of13)
        throw std::runtime_error(dict.path() + ": no population balance " + popBal_ +
                                 " (populationBalanceSizeDistribution needs an OpenFOAM 13 multiphaseEuler case)");
    // The cell zone.
    const label nc = host_.context().mesh().nCells();
    const auto& C = host_.context().mesh().hostGeometry().cellCentres;
    const io::Entry* ze = dict.findEntry("cellZone");
    std::string zoneWord = "all";
    if (ze && !ze->isDict()) zoneWord = dict.get<std::string>("cellZone");
    if (ze && ze->isDict()) {
        const io::Dictionary& z = ze->dict();
        const std::string t = z.get<std::string>("type");
        if (t != "box" && t != "sphere" && t != "cylinder")
            io::refuse("functions", z.path() + "/type: " + t + " (box, sphere, cylinder are implemented)");
        all_ = false;
        for (label c = 0; c < nc; ++c)
            if (zoneContains(z, t, C[static_cast<std::size_t>(c)])) cells_.push_back(c);
        for (const io::Entry* e : z.entries()) e->markUsed();
    } else if (zoneWord != "all") {
        all_ = false;
        const io::Zone* zone = nullptr;
        for (const auto& cz : host_.caseRef().meshExtras().cellZones)
            if (cz.name == zoneWord) zone = &cz;
        if (!zone) throw std::runtime_error(dict.path() + ": unknown cellZone " + zoneWord);
        cells_ = zone->labels;
    }
    if (all_) {
        cells_.resize(static_cast<std::size_t>(nc));
        std::iota(cells_.begin(), cells_.end(), 0);
    }
    const auto& vol = host_.context().mesh().hostGeometry().cellVolumes;
    double v = 0;
    for (label c : cells_) v += vol[static_cast<std::size_t>(c)];
    V_ = parallel::sum(static_cast<scalar>(v));
}

double PopulationBalanceSizeDistribution13::zoneSum(const std::vector<double>& perCell) const {
    double s = 0;
    for (label c : cells_) s += perCell[static_cast<std::size_t>(c)];
    return parallel::sum(static_cast<scalar>(s));
}

// averageCoordinateValue: x itself for volume, else the weighted zone
// average of a, d or sqrt(a/pi) (the cell-volume average where the weights
// sum to zero).
double PopulationBalanceSizeDistribution13::average(const PopulationBalanceView::SizeGroup& g, Coord c,
                                                    const std::vector<scalar>& alpha,
                                                    const std::vector<scalar>& f) const {
    if (c == Coord::volume) return g.x;
    const std::size_t n = f.size();
    std::vector<double> fld(n);
    for (std::size_t k = 0; k < n; ++k)
        fld[k] = c == Coord::area       ? double(g.a[k])
                 : c == Coord::diameter ? double(g.dCell[k])
                                        : std::sqrt(double(g.a[k]) / M_PI);
    const auto& vol = host_.context().mesh().hostGeometry().cellVolumes;
    auto byVolume = [&] {
        std::vector<double> t(n);
        for (std::size_t k = 0; k < n; ++k) t[k] = double(vol[k]) * fld[k];
        return zoneSum(t) / V_;
    };
    if (weight_ == Weight::cellVolume) return byVolume();
    std::vector<double> w(n), wf(n);
    for (std::size_t k = 0; k < n; ++k) {
        const double fa = double(f[k]) * double(alpha[k]);
        w[k] = weight_ == Weight::numberConcentration   ? fa / g.x
               : weight_ == Weight::volumeConcentration ? fa
                                                        : double(g.a[k]) * double(alpha[k]);
        wf[k] = w[k] * fld[k];
    }
    const double sw = zoneSum(w);
    if (sw == 0) return byVolume();
    return zoneSum(wf) / sw;
}

void PopulationBalanceSizeDistribution13::write() {
    PopulationBalanceView pb;
    if (!host_.populationBalance(popBal_, pb))
        throw std::runtime_error("populationBalanceSizeDistribution: population balance gone");
    const std::size_t N = pb.groups.size();
    std::vector<std::vector<scalar>> f(N), alpha(N);
    for (std::size_t i = 0; i < N; ++i) {
        f[i] = pb.groups[i].f->internal().toHost();
        alpha[i] = pb.groups[i].alpha->internal().toHost();
    }
    std::vector<double> coord(N), result(N);
    for (std::size_t i = 0; i < N; ++i) coord[i] = average(pb.groups[i], coord_, alpha[i], f[i]);
    const bool density = fn_ == Fn::numberDensity || fn_ == Fn::volumeDensity || fn_ == Fn::areaDensity;
    std::vector<double> bounds(N + 1, 0);
    if (density) {
        bounds.front() = coord.front();
        bounds.back() = coord.back();
        for (std::size_t i = 1; i < N; ++i) bounds[i] = 0.5 * (coord[i] + coord[i - 1]);
        if (logTransform_)
            for (double& b : bounds) b = std::log(b);
    }
    const auto& vol = host_.context().mesh().hostGeometry().cellVolumes;
    for (std::size_t i = 0; i < N; ++i) {
        const auto& g = pb.groups[i];
        const std::size_t n = f[i].size();
        std::vector<double> t(n);
        for (std::size_t k = 0; k < n; ++k) {
            const double vf = double(vol[k]) * double(f[i][k]) * double(alpha[i][k]);
            t[k] = fn_ == Fn::numberConcentration || fn_ == Fn::numberDensity
                       ? vf / g.x
                   : fn_ == Fn::volumeConcentration || fn_ == Fn::volumeDensity
                       ? vf
                       : double(vol[k]) * double(g.a[k]) * double(f[i][k]) * double(alpha[i][k]) / g.x;
        }
        result[i] = zoneSum(t) / V_;
    }
    double s = 0;
    for (double r : result) s += r;
    if (normalise_ && s != 0)
        for (double& r : result) r /= s;
    if (density)
        for (std::size_t i = 0; i < N; ++i) result[i] /= (bounds[i + 1] - bounds[i]);

    static const char* coordNames[] = {"v", "a", "d", "dPa"};
    static const char* fnNames[] = {"N", "n", "V", "v", "A", "a"};
    std::vector<std::string> names{coordNames[static_cast<int>(coord_)], fnNames[static_cast<int>(fn_)]};
    std::vector<std::vector<double>> cols{coord, result};
    if (allCoordinates_) {
        for (int c = 0; c < 4; ++c) {
            names.push_back(coordNames[c]);
            std::vector<double> v(N);
            for (std::size_t i = 0; i < N; ++i) v[i] = average(pb.groups[i], static_cast<Coord>(c), alpha[i], f[i]);
            cols.push_back(std::move(v));
        }
    }
    if (!parallel::master()) return;
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / host_.timeName();
    fs::create_directories(dir);
    const int P = host_.caseRef().control().writePrecision;
    const std::size_t cw = static_cast<std::size_t>(P) + 7;
    std::ofstream os(dir / (name_ + ".xy"));
    os << "# ";
    for (std::size_t i = 0; i < names.size(); ++i) {
        if (i > 0) os << ' ';
        const std::size_t width = cw - (i == 0 ? 2 : 0);
        os << std::string(names[i].size() < width ? width - names[i].size() : 0, ' ') << names[i];
    }
    os << "\n" << std::setprecision(P);
    for (std::size_t r = 0; r < N; ++r) {
        for (std::size_t c = 0; c < cols.size(); ++c) {
            if (c > 0) os << ' ';
            os << std::setw(static_cast<int>(cw)) << cols[c][r];
        }
        os << "\n";
    }
}

}  // namespace vela::functionObjects
