// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// sizeDistribution and phaseForces: OpenFOAM v1912's reactingEulerFoam
// function objects (population-balance size distributions, interfacial
// force densities of a phase).
#include <cmath>
#include <fstream>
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

void PhaseForces::write() {
    std::vector<io::FieldData> fields;
    host_.phaseForces(phase_, fields);
    for (const io::FieldData& f : fields) writeField(f);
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

}  // namespace vela::functionObjects
