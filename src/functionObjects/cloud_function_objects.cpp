// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Lagrangian cloud function objects (OpenFOAM v1912 lagrangianFunctionObjects):
//   cloudInfo  parcel count, mass in system, Dmax, D10 and D32 per cloud
//              into postProcessing/<name>/<start>/<cloud>.dat;
//   dataCloud  "x y z value" of one parcel field per write into
//              postProcessing/<name>/<cloud>_<timeIndex>.dat;
//   particleDistribution  histograms of parcel fields (normalised as
//              distributionModels::general) per write;
//   icoUncoupledKinematicCloud  a kinematic cloud evolved in the flow of an
//              incompressible solver;
//   vtkCloud   the parcels as VTK poly data (.vtp) with their fields, a
//              .vtp.series file and the file/fields entries of
//              uniform/functionObjects/functionObjectProperties.
// The parcel fields are those of v1912's writeObjects
// (KinematicCloud::objects()); dataCloud and vtkCloud take the v1912
// parcel `selection` actions (all, clear, invert, ignore, add, subtract,
// subset, use; sources stride (origId) and field, accept (op value) or two
// such tests joined by and/or; vector fields test their magnitude).

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include "types.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"
#include "vtk_xml.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

bool isRegex(const std::string& n) { return n.find_first_of(".*+?[](){}|^$\\") != std::string::npos; }

bool matchesAny(const std::vector<std::string>& sel, const std::string& name) {
    for (const auto& n : sel) {
        if (n == name) return true;
        if (isRegex(n) && std::regex_match(name, std::regex(n))) return true;
    }
    return false;
}

// The host's clouds whose names match `sel`, sorted by name (v1912
// objectRegistry::sortedNames<cloud>(wordRes)).
std::vector<const lagrangian::KinematicCloud*> selectClouds(const Host& host, const std::vector<std::string>& sel) {
    std::vector<const lagrangian::KinematicCloud*> out;
    for (const lagrangian::KinematicCloud* c : host.clouds())
        if (matchesAny(sel, c->name())) out.push_back(c);
    std::sort(out.begin(), out.end(), [](auto* a, auto* b) { return a->name() < b->name(); });
    return out;
}

std::vector<std::string> cloudSelection(const io::Dictionary& dict) {
    std::vector<std::string> sel;
    dict.readIfPresent("clouds", sel);
    if (sel.empty()) sel.push_back(dict.getOrDefault<std::string>("cloud", "defaultCloud"));
    return sel;
}

std::string padded(const io::Dictionary& dict, long long index) {
    const int w = dict.getOrDefault<int>("width", 8);
    if (w < 1 || w > 31) return std::to_string(index);
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%0*lld", w, index);
    return buf;
}

std::string outputDir(const Host& host, const io::Dictionary& dict, const std::string& name) {
    std::string d;
    if (dict.readIfPresent("directory", d) && !d.empty()) {
        fs::path p(d);
        if (p.is_relative()) p = fs::path(host.caseRef().dir()) / p;
        return p.lexically_normal().string();
    }
    return (fs::path(host.caseRef().dir()) / "postProcessing" / name).lexically_normal().string();
}

// A number as an OpenFOAM Ostream writes it at precision p.
std::string ofNum(double v, int p) {
    std::ostringstream os;
    os.precision(p);
    os << v;
    return os.str();
}

}  // namespace

// ============================================================== parcel selection

void ParcelSelection::setDict(const io::Dictionary* d) {
    dict_ = d;
    if (!d) return;
    static const std::set<std::string> actions{"all", "clear", "invert", "add", "subtract", "subset", "use", "ignore"};
    for (const io::Entry* e : d->entries()) {
        if (!e->isDict()) continue;
        e->markUsed();
        const io::Dictionary& s = e->dict();
        const std::string a = s.get<std::string>("action");
        if (!actions.count(a)) throw std::runtime_error(s.path() + ": unknown action " + a);
        if (a == "all" || a == "clear" || a == "invert" || a == "ignore") continue;
        const std::string src = s.get<std::string>("source");
        if (src == "stride") {
            (void)s.get<std::int64_t>("stride");
        } else if (src == "field") {
            (void)s.get<std::string>("field");
            const std::size_t n = s.lookupStream("accept").size();
            if (n != 4 && n != 9)
                throw std::runtime_error(s.path() + "/accept: expected (op value) [and|or (op value)]");
        } else {
            throw std::runtime_error(s.path() + ": unknown source " + src);
        }
    }
}

// v1912 Detail::parcelSelection::calculateFilter. Returns false (no
// filter) for an empty selection dictionary or an empty cloud.
bool ParcelSelection::calculate(const lagrangian::KinematicCloud::Objects& o, std::ostream& log, bool doLog) {
    selected_.clear();
    if (!dict_ || dict_->empty()) return false;
    const std::size_t n = o.positions.size();
    if (doLog) log << "Applying parcel filtering to " << n << " parcels\n";
    if (n == 0) return false;
    std::vector<char>& sel = selected_;
    sel.assign(n, 0);
    auto findLabels = [&](const std::string& f) -> const std::vector<label>* {
        for (const auto& [k, v] : o.labels)
            if (k == f) return &v;
        return nullptr;
    };
    auto findScalars = [&](const std::string& f) -> const std::vector<double>* {
        for (const auto& [k, v] : o.scalars)
            if (k == f) return &v;
        return nullptr;
    };
    auto findVectors = [&](const std::string& f) -> const std::vector<Vec3>* {
        for (const auto& [k, v] : o.vectors)
            if (k == f) return &v;
        return nullptr;
    };
    enum class Action { all, clear, invert, add, subtract, subset, use, ignore };
    auto apply = [&](Action a, const std::function<bool(std::size_t)>& accept) {
        switch (a) {
            case Action::add:
            case Action::use:
                if (a == Action::use) std::fill(sel.begin(), sel.end(), 0);
                for (std::size_t k = 0; k < n; ++k)
                    if (accept(k)) sel[k] = 1;
                break;
            case Action::subtract:
                for (std::size_t k = 0; k < n; ++k)
                    if (accept(k)) sel[k] = 0;
                break;
            case Action::subset:
                for (std::size_t k = 0; k < n; ++k)
                    if (sel[k] && !accept(k)) sel[k] = 0;
                break;
            default:
                break;
        }
    };
    static const char* actionNames[] = {"all", "clear", "invert", "add", "subtract", "subset", "use", "ignore"};
    for (const io::Entry* e : dict_->entries()) {
        if (!e->isDict()) {
            io::notices().ignored(dict_->sourceName(), dict_->path() + "/" + e->keyword(), "not a dictionary");
            continue;
        }
        const io::Dictionary& d = e->dict();
        const std::string an = d.get<std::string>("action");
        Action a;
        if (an == "all")
            a = Action::all;
        else if (an == "clear")
            a = Action::clear;
        else if (an == "invert")
            a = Action::invert;
        else if (an == "add")
            a = Action::add;
        else if (an == "subtract")
            a = Action::subtract;
        else if (an == "subset")
            a = Action::subset;
        else if (an == "use")
            a = Action::use;
        else if (an == "ignore")
            a = Action::ignore;
        else
            throw std::runtime_error(d.path() + ": unknown action " + an);
        if (a == Action::all) {
            if (doLog) log << "- select all\n";
            std::fill(sel.begin(), sel.end(), 1);
            continue;
        }
        if (a == Action::clear) {
            if (doLog) log << "- clear\n";
            std::fill(sel.begin(), sel.end(), 0);
            continue;
        }
        if (a == Action::invert) {
            if (doLog) log << "- invert\n";
            for (auto& s : sel) s = !s;
            continue;
        }
        if (a == Action::ignore) continue;
        const std::string source = d.get<std::string>("source");
        if (source == "stride") {
            const std::int64_t stride = d.get<std::int64_t>("stride");
            const std::vector<label>* ids = findLabels("origId");
            if (doLog) log << "- " << actionNames[int(a)] << " stride " << stride << "\n";
            if (stride <= 0) {
                io::notices().ignored(d.sourceName(), d.path() + "/stride", "bad value " + std::to_string(stride));
            } else if (stride == 1) {
                // v1912: only add and subtract act on stride 1.
                if (a == Action::add) std::fill(sel.begin(), sel.end(), 1);
                if (a == Action::subtract) std::fill(sel.begin(), sel.end(), 0);
            } else {
                apply(a, [&](std::size_t k) { return !((*ids)[k] % stride); });
            }
        } else if (source == "field") {
            const std::string f = d.get<std::string>("field");
            const std::vector<label>* lf = findLabels(f);
            const std::vector<double>* sf = findScalars(f);
            const std::vector<Vec3>* vf = findVectors(f);
            if (doLog) log << "- " << actionNames[int(a)] << " field " << f;
            if (!lf && !sf && !vf) {
                if (doLog) log << "\n";
                io::notices().ignored(d.sourceName(), d.path(), "no scalar/vector parcel field " + f);
                continue;
            }
            // accept (op value) [and|or (op value)]
            const io::TokenList& t = d.lookupStream("accept");
            auto test = [&](std::size_t i, std::string& text) -> std::function<bool(double)> {
                if (!(t[i].type == io::Token::Type::Punctuation && t[i].punct == '(') ||
                    t[i + 1].type != io::Token::Type::Word ||
                    !(t[i + 3].type == io::Token::Type::Punctuation && t[i + 3].punct == ')'))
                    throw std::runtime_error(d.path() + "/accept: expected (op value)");
                const std::string op = t[i + 1].text;
                const io::Token& vt = t[i + 2];
                const double v = vt.type == io::Token::Type::Label ? double(vt.labelValue) : vt.scalarValue;
                std::ostringstream os;
                os << "(" << op << " " << ofNum(v, 6) << ")";
                text = os.str();
                constexpr double tol = 1e-300;  // VSMALL
                if (op == "eq" || op == "equal") return [v](double x) { return std::abs(v - x) <= tol; };
                if (op == "neq" || op == "notEqual") return [v](double x) { return std::abs(v - x) > tol; };
                if (op == "lt" || op == "less") return [v](double x) { return x < v; };
                if (op == "le" || op == "lessEq") return [v](double x) { return x <= v; };
                if (op == "gt" || op == "greater") return [v](double x) { return x > v; };
                if (op == "ge" || op == "greaterEq") return [v](double x) { return x >= v; };
                throw std::runtime_error(d.path() + "/accept: unknown operation " + op);
            };
            std::function<bool(double)> pred;
            std::string t1, t2;
            if (t.size() == 4) {
                pred = test(0, t1);
                if (doLog) log << " : " << t1;
            } else if (t.size() == 9) {
                auto p1 = test(0, t1);
                auto p2 = test(5, t2);
                const std::string logic = t[4].text;
                if (logic == "and")
                    pred = [p1, p2](double x) { return p1(x) && p2(x); };
                else if (logic == "or")
                    pred = [p1, p2](double x) { return p1(x) || p2(x); };
                else
                    throw std::runtime_error(d.path() + "/accept: expected and/or, got " + logic);
                if (doLog) log << " : " << t1 << ' ' << logic << ' ' << t2;
            } else {
                throw std::runtime_error(d.path() + "/accept: expected (op value) or (op value) and|or (op value)");
            }
            if (lf)
                apply(a, [&](std::size_t k) { return pred(double((*lf)[k])); });
            else if (sf)
                apply(a, [&](std::size_t k) { return pred((*sf)[k]); });
            else
                apply(a, [&](std::size_t k) {
                    const Vec3& u = (*vf)[k];
                    return pred(std::sqrt(double(u.x) * u.x + double(u.y) * u.y + double(u.z) * u.z));
                });
            if (doLog) log << "\n";
        } else {
            throw std::runtime_error(d.path() + ": unknown source " + source);
        }
    }
    return true;
}

// ============================================================== cloudInfo

CloudInfo::CloudInfo(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    clouds_ = dict.get<std::vector<std::string>>("clouds");
    if (const io::Dictionary* sel = dict_.findDict("selection")) selection_.setDict(sel);
    host.log() << type() << " " << name_ << ": ";
    if (!clouds_.empty()) {
        host.log() << "applying to clouds:\n";
        for (const auto& c : clouds_) {
            host.log() << "    " << c << "\n";
            DatFile& f = file(c);
            f.header("Cloud information");
            f.columns({"nParcels", "mass", "Dmax", "D10", "D32"});
        }
        host.log() << "\n";
    } else {
        host.log() << "no clouds to be processed\n\n";
    }
}

void CloudInfo::write() {
    const auto all = host_.clouds();
    for (const auto& cn : clouds_) {
        const lagrangian::KinematicCloud* cloud = nullptr;
        for (auto* c : all)
            if (c->name() == cn) cloud = c;
        if (!cloud) throw std::runtime_error("cloudInfo " + name_ + ": no cloud " + cn);
        auto s = cloud->summary();
        // v2412: with a selection, the totals are summed by hand over the
        // chosen parcels (mass pi/6 sum(n rho d^3), D10 = sum(n d)/sum(n),
        // D32 = sum(n d^3)/sum(n d^2), sums floored at VSMALL).
        // Decomposed: each processor filters its own parcels and the sums
        // are reduced (nParcels, mass and the D sums added, Dmax the
        // largest), every processor taking part even with no parcels.
        const auto o = selection_.active() ? cloud->objects() : lagrangian::KinematicCloud::Objects{};
        const bool filtered = selection_.active() && selection_.calculate(o, host_.log(), log_);
        const bool decomposed = parallel::nRanks() > 1;
        if (filtered || (decomposed && selection_.active())) {
            const std::vector<double>* d = nullptr;
            const std::vector<double>* rho = nullptr;
            const std::vector<double>* np = nullptr;
            for (const auto& [k, v] : o.scalars) {
                if (k == "d") d = &v;
                if (k == "rho") rho = &v;
                if (k == "nParticle") np = &v;
            }
            label n = 0;
            double mass = 0, dmax = 0, s0 = 0, s1 = 0, s2 = 0, s3 = 0;
            for (std::size_t i = 0; filtered && i < selection_.selected().size(); ++i) {
                if (!selection_.selected()[i]) continue;
                const double di = (*d)[i];
                const double ni = (*np)[i];
                ++n;
                mass += ni * (*rho)[i] * (di * di * di);
                dmax = std::max(dmax, di);
                s0 += ni;
                s1 += ni * di;
                s2 += ni * (di * di);
                s3 += ni * (di * di * di);
            }
            if (decomposed) {
                const std::vector<double> mine{double(n), mass, dmax, s0, s1, s2, s3};
                const std::vector<double> all = parallel::allGathervOf(mine);
                n = 0;
                mass = dmax = s0 = s1 = s2 = s3 = 0;
                for (std::size_t r = 0; r + 7 <= all.size(); r += 7) {
                    n += static_cast<label>(all[r]);
                    mass += all[r + 1];
                    dmax = std::max(dmax, all[r + 2]);
                    s0 += all[r + 3];
                    s1 += all[r + 4];
                    s2 += all[r + 5];
                    s3 += all[r + 6];
                }
            }
            constexpr double vSmall = 1e-300;
            s.nParcels = n;
            s.mass = mass * (M_PI / 6.0);
            s.Dmax = std::max(0.0, dmax);
            s.D10 = s1 / std::max(s0, vSmall);
            s.D32 = s3 / std::max(s2, vSmall);
        }
        if (log_)
            host_.log() << type() << " " << name_ << " write:\n"
                        << "    number of parcels : " << s.nParcels << "\n"
                        << "    mass in system    : " << host_.num(s.mass) << "\n"
                        << "    maximum diameter  : " << host_.num(s.Dmax) << "\n"
                        << "    D10 diameter      : " << host_.num(s.D10) << "\n"
                        << "    D32 diameter      : " << host_.num(s.D32) << "\n\n";
        DatFile& f = file(cn);
        f.time(host_.timeName());
        f.os() << "\t" << s.nParcels;
        f << s.mass << s.Dmax << s.D10 << s.D32;
        f.endRow();
    }
}

// ============================================================== dataCloud

DataCloud::DataCloud(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    precision_ = dict.getOrDefault<int>("precision", host.caseRef().control().writePrecision);
    clouds_ = cloudSelection(dict);
    field_ = dict.get<std::string>("field");
    if (const io::Dictionary* s = dict_.findDict("selection")) selection_.setDict(s);
    dir_ = outputDir(host, dict, name_);
}

void DataCloud::write() {
    const auto clouds = selectClouds(host_, clouds_);
    if (clouds.empty()) return;
    const std::string idx = "_" + padded(dict_, host_.timeIndex());
    if (log_) host_.log() << name_ << " output Time: " << host_.timeName() << "\n";
    // Decomposed (dataCloud::writeListParallel): every processor filters
    // its own parcels; the master writes its rows, then each other
    // processor's in processor order. Nothing is written when no
    // processor has a parcel to write.
    const bool decomposed = parallel::nRanks() > 1;
    for (const lagrangian::KinematicCloud* c : clouds) {
        const auto o = c->objects();
        bool filter = selection_.calculate(o, host_.log(), log_);
        if (decomposed) filter = parallel::any(filter);
        const std::size_t total = o.positions.size();
        std::vector<std::size_t> use;
        for (std::size_t k = 0; k < total; ++k)
            if (!filter || (k < selection_.selected().size() && selection_.selected()[k])) use.push_back(k);
        long long nUse = static_cast<long long>(use.size()), nAll = static_cast<long long>(total);
        if (decomposed) {
            nUse = parallel::sum(nUse);
            nAll = parallel::sum(nAll);
        }
        if (filter && log_) host_.log() << "After filtering using " << nUse << '/' << nAll << " parcels\n";
        if (nUse == 0) continue;
        const fs::path out = fs::path(dir_) / (c->name() + idx + ".dat");
        const int P = precision_;
        auto point = [&](std::ostream& os, std::size_t k) {
            const Vec3& x = o.positions[k];
            os << ofNum(x.x, P) << ' ' << ofNum(x.y, P) << ' ' << ofNum(x.z, P);
        };
        bool written = false;
        std::ostringstream body;
        for (const auto& [k, v] : o.labels)
            if (!written && k == field_) {
                for (std::size_t i : use) {
                    point(body, i);
                    body << ' ' << v[i] << "\n";
                }
                written = true;
            }
        for (const auto& [k, v] : o.scalars)
            if (!written && k == field_) {
                for (std::size_t i : use) {
                    point(body, i);
                    body << ' ' << ofNum(v[i], P) << "\n";
                }
                written = true;
            }
        for (const auto& [k, v] : o.vectors)
            if (!written && k == field_) {
                for (std::size_t i : use) {
                    point(body, i);
                    body << ' ' << ofNum(v[i].x, P) << ' ' << ofNum(v[i].y, P) << ' ' << ofNum(v[i].z, P) << "\n";
                }
                written = true;
            }
        std::string text = body.str();
        if (decomposed) {
            written = parallel::any(written);
            const std::vector<char> mine(text.begin(), text.end());
            const std::vector<char> all = parallel::allGathervOf(mine);
            text.assign(all.begin(), all.end());
            if (!parallel::master()) continue;
        }
        if (!written) continue;
        fs::create_directories(out.parent_path());
        std::ofstream os(out);
        os << "# x y z " << field_ << "\n" << text;
        if (log_) host_.log() << "    cloud  : \"" << fs::relative(out, host_.caseRef().dir()).string() << "\"\n";
    }
}

// ============================================================== vtkCloud

VtkCloud::VtkCloud(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    std::string format;
    ascii_ = dict.readIfPresent("format", format) && format == "ascii";
    precision_ = dict.getOrDefault<int>("precision", host.caseRef().control().writePrecision);
    useVerts_ = dict.getOrDefault<bool>("cellData", false);
    prune_ = dict.getOrDefault<bool>("prune", false);
    clouds_ = cloudSelection(dict);
    dict.readIfPresent("fields", fields_);
    {
        std::vector<std::string> u;
        for (const auto& f : fields_)
            if (std::find(u.begin(), u.end(), f) == u.end()) u.push_back(f);
        fields_ = u;
    }
    if (const io::Dictionary* s = dict_.findDict("selection")) selection_.setDict(s);
    dir_ = outputDir(host, dict, name_);
}

void VtkCloud::write() {
    const auto clouds = selectClouds(host_, clouds_);
    if (clouds.empty()) return;
    const std::string idx = padded(dict_, host_.timeIndex());
    fs::path casePath = fs::absolute(host_.caseRef().dir()).lexically_normal();
    if (casePath.filename().empty()) casePath = casePath.parent_path();
    const std::string caseName = casePath.filename().string();
    if (log_) host_.log() << name_ << " output Time: " << host_.timeName() << "\n";
    const bool A = ascii_;
    const int P = precision_;
    // Decomposed (vtkCloud::writeCloud): each processor filters its own
    // parcels and the master writes them all, its own first and then each
    // other processor's in processor order (writeListParallel).
    const bool decomposed = parallel::nRanks() > 1;
    for (const lagrangian::KinematicCloud* c : clouds) {
        auto o = c->objects();
        bool filter = selection_.calculate(o, host_.log(), log_);
        if (decomposed) filter = parallel::any(filter);
        const std::size_t total = o.positions.size();
        std::vector<std::size_t> use;
        for (std::size_t k = 0; k < total; ++k)
            if (!filter || (k < selection_.selected().size() && selection_.selected()[k])) use.push_back(k);
        long long nAll = static_cast<long long>(total);
        if (decomposed) {
            nAll = parallel::sum(nAll);
            lagrangian::KinematicCloud::Objects g;
            auto pick = [&](const auto& v) {
                std::remove_cv_t<std::remove_reference_t<decltype(v)>> out;
                for (std::size_t k : use) out.push_back(v[k]);
                return parallel::allGathervOf(out);
            };
            g.positions = pick(o.positions);
            for (const auto& [k, v] : o.labels) g.labels.push_back({k, pick(v)});
            for (const auto& [k, v] : o.scalars) g.scalars.push_back({k, pick(v)});
            for (const auto& [k, v] : o.vectors) g.vectors.push_back({k, pick(v)});
            o = std::move(g);
            use.resize(o.positions.size());
            for (std::size_t k = 0; k < use.size(); ++k) use[k] = k;
        }
        if (filter && log_) host_.log() << "After filtering using " << use.size() << '/' << nAll << " parcels\n";
        if (prune_ && use.empty()) continue;
        if (decomposed && !parallel::master()) continue;
        const std::string fileName = c->name() + "_" + idx + ".vtp";
        const fs::path out = fs::path(dir_) / fileName;
        fs::create_directories(out.parent_path());
        const std::size_t n = use.size();
        std::ofstream os(out);
        os << "<?xml version='1.0'?>\n<!-- case='" << caseName << "' cloud='" << c->name() << "' time='"
           << host_.timeName() << "' index='" << host_.timeIndex()
           << "' -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
              "  <PolyData>\n";
        vtkxml::writeTimeValue(os, "    ", host_.time(), A, P);
        os << "    <Piece NumberOfPoints='" << n << "'";
        if (useVerts_) os << " NumberOfVerts='" << n << "'";
        os << ">\n";
        std::vector<Vec3> pts;
        for (std::size_t k : use) pts.push_back(o.positions[k]);
        vtkxml::writePoints(os, pts, A, P);
        if (useVerts_) {
            std::vector<std::int32_t> conn(n), offs(n);
            for (std::size_t k = 0; k < n; ++k) {
                conn[k] = static_cast<std::int32_t>(k);
                offs[k] = static_cast<std::int32_t>(k + 1);
            }
            os << "      <Verts>\n";
            vtkxml::openArray(os, "Int32", "connectivity", 1, A);
            vtkxml::writeData(os, conn, A, P);
            os << "        </DataArray>\n";
            vtkxml::openArray(os, "Int32", "offsets", 1, A);
            vtkxml::writeData(os, offs, A, P);
            os << "        </DataArray>\n      </Verts>\n";
        }
        const char* tag = useVerts_ ? "CellData" : "PointData";
        os << "      <" << tag << ">\n";
        // v1912: position*/coordinate* fields dropped, then the `fields`
        // selection; label, scalar then vector fields, each sorted by name.
        auto keep = [&](const std::string& k) {
            if (k.rfind("position", 0) == 0 || k.rfind("coordinate", 0) == 0) return false;
            return fields_.empty() || matchesAny(fields_, k);
        };
        std::vector<std::string> written;
        auto sortedKeys = [&](const auto& list) {
            std::vector<std::size_t> ix;
            for (std::size_t i = 0; i < list.size(); ++i)
                if (keep(list[i].first)) ix.push_back(i);
            std::sort(ix.begin(), ix.end(),
                      [&](std::size_t a, std::size_t b) { return list[a].first < list[b].first; });
            return ix;
        };
        for (std::size_t i : sortedKeys(o.labels)) {
            std::vector<std::int32_t> v;
            for (std::size_t k : use) v.push_back(static_cast<std::int32_t>(o.labels[i].second[k]));
            vtkxml::openArray(os, "Int32", o.labels[i].first, 1, A);
            vtkxml::writeData(os, v, A, P);
            os << "        </DataArray>\n";
            written.push_back(o.labels[i].first);
        }
        for (std::size_t i : sortedKeys(o.scalars)) {
            std::vector<float> v;
            for (std::size_t k : use) v.push_back(static_cast<float>(o.scalars[i].second[k]));
            vtkxml::openArray(os, "Float32", o.scalars[i].first, 1, A);
            vtkxml::writeData(os, v, A, P);
            os << "        </DataArray>\n";
            written.push_back(o.scalars[i].first);
        }
        for (std::size_t i : sortedKeys(o.vectors)) {
            std::vector<float> v;
            for (std::size_t k : use) {
                const Vec3& u = o.vectors[i].second[k];
                v.push_back(static_cast<float>(u.x));
                v.push_back(static_cast<float>(u.y));
                v.push_back(static_cast<float>(u.z));
            }
            vtkxml::openArray(os, "Float32", o.vectors[i].first, 3, A);
            vtkxml::writeData(os, v, A, P);
            os << "        </DataArray>\n";
            written.push_back(o.vectors[i].first);
        }
        os << "      </" << tag << ">\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
        os.close();
        if (log_) host_.log() << "    cloud  : \"" << fs::relative(out, host_.caseRef().dir()).string() << "\"\n";

        // Properties: "<case>/<relative path>" and the written fields.
        Written& w = props_[c->name()];
        w.file = "<case>/" + fs::relative(out, host_.caseRef().dir()).string();
        w.fields = written;

        // <cloud>.vtp.series: entries of earlier times kept (a restart drops
        // the newer ones, as seriesWriter::load(restartTime)).
        auto& series = series_[c->name()];
        const fs::path seriesPath = fs::path(dir_) / (c->name() + ".vtp.series");
        if (series.empty() && fs::exists(seriesPath)) {
            std::ifstream is(seriesPath);
            const std::string text((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
            const std::regex re(R"rx(\{\s*"name"\s*:\s*"([^"]*)"\s*,\s*"time"\s*:\s*([^ }]+)\s*\})rx");
            for (auto it = std::sregex_iterator(text.begin(), text.end(), re); it != std::sregex_iterator(); ++it) {
                const double t = std::stod((*it)[2].str());
                if (t < host_.time() && fs::exists(fs::path(dir_) / (*it)[1].str()))
                    series.push_back({(*it)[1].str(), t});
            }
        }
        bool found = false;
        for (auto& e : series)
            if (e.first == fileName) {
                e.second = host_.time();
                found = true;
            }
        if (!found) series.push_back({fileName, host_.time()});
        std::stable_sort(series.begin(), series.end(), [](const auto& a, const auto& b) {
            return a.second < b.second || (a.second == b.second && a.first < b.first);
        });
        std::ofstream ss(seriesPath);
        ss << "{\n  \"file-series-version\" : \"1.0\",\n  \"files\" : [\n";
        for (std::size_t i = 0; i < series.size(); ++i)
            ss << "    { \"name\" : \"" << series[i].first << "\", \"time\" : " << host_.num(series[i].second) << " }"
               << (i + 1 < series.size() ? "," : "") << "\n";
        ss << "  ]\n}\n";
    }
}

std::string VtkCloud::stateEntry() const {
    if (props_.empty()) return {};
    std::string s = name_ + "\n{\n";
    for (const auto& [cloud, w] : props_) {
        s += "    " + cloud + "\n    {\n        file            \"" + w.file + "\";\n        fields          ";
        if (w.fields.empty()) {
            s += "0()";
        } else {
            s += std::to_string(w.fields.size()) + " (";
            for (const auto& f : w.fields) s += " " + f;
            s += " )";
        }
        s += ";\n    }\n";
    }
    return s + "}\n";
}

// ============================================================== particleDistribution

ParticleDistribution::ParticleDistribution(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    cloud_ = dict.get<std::string>("cloud");
    const io::TokenList& t = dict.lookupStream("nameVsBinWidth");
    // ( (name width) ... )
    std::size_t i = 0;
    auto punct = [&](char c) {
        if (i >= t.size() || t[i].type != io::Token::Type::Punctuation || t[i].punct != c)
            throw std::runtime_error(dict.path() + "/nameVsBinWidth: expected ((name width) ...)");
        ++i;
    };
    if (i < t.size() && t[i].type == io::Token::Type::Label) ++i;  // optional size
    punct('(');
    while (i < t.size() && !(t[i].type == io::Token::Type::Punctuation && t[i].punct == ')')) {
        punct('(');
        if (i + 1 >= t.size() || (t[i].type != io::Token::Type::Word && t[i].type != io::Token::Type::String))
            throw std::runtime_error(dict.path() + "/nameVsBinWidth: expected a field name");
        const std::string n = t[i].text;
        const io::Token& w = t[i + 1];
        const double v = w.type == io::Token::Type::Label ? double(w.labelValue) : w.scalarValue;
        i += 2;
        punct(')');
        bins_.push_back({n, v});
    }
    punct(')');
    dict.readIfPresent("tagField", tagField_);
    format_ = dict.get<std::string>("setFormat");
    if (format_ != "raw" && format_ != "csv")
        io::refuse("functionObjects",
                   dict.path() + ": particleDistribution setFormat " + format_ + " (raw and csv are implemented)");
    host.log() << type() << " " << name_ << " output:\n    Processing cloud : " << cloud_ << "\n\n";
}

void ParticleDistribution::write() {
    if (log_) host_.log() << type() << " " << name_ << " output:\n";
    const lagrangian::KinematicCloud* cloud = nullptr;
    for (auto* c : host_.clouds())
        if (c->name() == cloud_) cloud = c;
    if (!cloud) {
        io::notices().ignored(dict_.sourceName(), dict_.path() + "/cloud", "no cloud " + cloud_ + " in this run");
        return;
    }
    const auto o = cloud->objects();
    // v1912: a scalar tagField is looked up as a label field (fatal); any
    // other tagField is found but its grouping is discarded (shadowed).
    for (const auto& [k, v] : o.scalars)
        if (k == tagField_)
            throw std::runtime_error("particleDistribution " + name_ + ": tagField " + tagField_ +
                                     " is a scalar field, which OpenFOAM v1912 looks up as a label field and stops");
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / host_.timeName();
    const int P = host_.caseRef().control().writePrecision;
    auto generate = [&](const std::string& fName, const std::vector<double>& field, double binWidth) {
        if (field.empty()) return;
        // distributionModels::general(sampleData, binWidth, rndGen).
        double minV = 1e300, maxV = -1e300;
        for (double x : field) {
            minV = std::min(minV, x);
            maxV = std::max(maxV, x);
        }
        const auto bin0 = static_cast<std::int32_t>(std::floor(minV / binWidth));
        const auto bin1 = static_cast<std::int32_t>(std::ceil(maxV / binWidth));
        const std::int32_t nEntries = bin1 - bin0;
        std::vector<double> x, y;
        if (nEntries == 0) {
            if (log_) host_.log() << "    (" << fName << ": zero bins generated)\n";
        } else {
            x.resize(static_cast<std::size_t>(nEntries));
            y.assign(static_cast<std::size_t>(nEntries), 0.0);
            for (std::int32_t b = 0; b < nEntries; ++b) x[static_cast<std::size_t>(b)] = (bin0 + b) * binWidth;
            for (double v : field) {
                const auto b = static_cast<std::int32_t>(std::floor(v / binWidth)) - bin0;
                if (b < 0 || b >= nEntries)
                    throw std::runtime_error("particleDistribution " + name_ + ": " + fName + " = " + ofNum(v, 17) +
                                             " is a multiple of the bin width " + ofNum(binWidth, 17) +
                                             " at the top of the range: OpenFOAM v1912 writes past its bin table "
                                             "there (choose another bin width)");
                y[static_cast<std::size_t>(b)] += 1;
            }
            // general::initialise (normalisation by the trapezoidal area).
            constexpr double eps = 1e-150;  // ROOTVSMALL
            std::vector<double> integral(x.size(), 0.0);
            for (std::size_t i = 1; i < x.size(); ++i) {
                const double k = (y[i] - y[i - 1]) / (x[i] - x[i - 1] + eps);
                const double d = y[i - 1] - k * x[i - 1];
                const double y1 = x[i] * (0.5 * k * x[i] + d);
                const double y0 = x[i - 1] * (0.5 * k * x[i - 1] + d);
                const double area = y1 - y0;
                integral[i] = area + integral[i - 1];
            }
            const double sumArea = integral.back();
            for (double& v : y) v /= sumArea + eps;
        }
        fs::create_directories(dir);
        const std::string base = fName + "_" + fName;
        const fs::path out = dir / (base + (format_ == "csv" ? ".csv" : ".xy"));
        if (log_) host_.log() << "    Writing distribution of " << fName << " to \"" << out.string() << "\"\n";
        std::ofstream os(out);
        if (format_ == "csv") os << "x," << fName << "\n";
        const char* sep = format_ == "csv" ? "," : " \t";
        for (std::size_t i = 0; i < x.size(); ++i) os << ofNum(x[i], P) << sep << ofNum(y[i], P) << "\n";
    };
    for (const auto& [field, width] : bins_) {
        bool ok = false;
        for (const auto& [k, v] : o.scalars)
            if (!ok && k == field) {
                generate(field, v, width);
                ok = true;
            }
        for (const auto& [k, v] : o.vectors)
            if (!ok && k == field) {
                const char* cmpt[] = {"x", "y", "z"};
                for (int c = 0; c < 3; ++c) {
                    std::vector<double> comp;
                    for (const Vec3& u : v) comp.push_back(c == 0 ? u.x : c == 1 ? u.y : u.z);
                    generate(field + cmpt[c], comp, width);
                }
                ok = true;
            }
        if (!ok && log_)
            host_.log() << "    Unable to find field " << field << " in the " << cloud_ << " cloud database\n";
    }
}

// ============================================================== icoUncoupledKinematicCloud

IcoUncoupledKinematicCloud::IcoUncoupledKinematicCloud(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (parallel::nRanks() > 1)
        io::refuse("functionObjects", dict.path() + ": icoUncoupledKinematicCloud in decomposed runs");
    if (host.compressible() || host.nuIsField())
        io::refuse("functionObjects", dict.path() +
                                          ": icoUncoupledKinematicCloud needs an incompressible solver with a "
                                          "Newtonian transportProperties (singlePhaseTransportModel)");
    if (dict.getOrDefault<std::string>("U", "U") != "U")
        io::refuse("functionObjects", dict.path() + "/U: only the solver's velocity U");
    const std::string cloudName = dict.getOrDefault<std::string>("kinematicCloud", "kinematicCloud");
    const io::Case& c = host.caseRef();
    io::ParseOptions po;
    po.caseDir = c.dir();
    // rho of constant/transportProperties (the solver reads nu from it).
    const std::string tpFile = c.constantDir() + "/transportProperties";
    static thread_local io::Dictionary tp;
    tp = io::readDictionary(tpFile, po);
    io::notices().watch(tp, tpFile, {});
    const scalar rho = fv::options_detail::readDimensionedScalar(tp, "rho");
    // g: constant/g if present, else zero (meshObjects::gravity).
    Vec3 g{};
    const std::string gFile = c.constantDir() + "/g";
    if (io::fileExists(gFile)) {
        static thread_local io::Dictionary gd;
        gd = io::readDictionary(gFile, po);
        io::notices().watch(gd, gFile, {{"dimensions", io::UnreadLevel::silent}});
        g = gd.get<Vec3>("value");
    }
    const fv::FvContext& ctx = host.context();
    rho_ = std::make_unique<fv::volScalarField>(ctx, "rho", rho, "calculated");
    mu_ = std::make_unique<fv::volScalarField>(ctx, "mu", rho * host.nu(), "calculated");
    geometry_ = computeGeometry(host.polyMesh());
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(host.polyMesh(), geometry_);
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(cloudName, c, *trackMesh_, g, host.log());
    cloud_->readRestart(c.dataDir() + "/" + host.fileStartTimeName());
    if (const std::string un = cloud_->collisionUName(); !un.empty() && un != "U")
        io::refuse("pairCollisionCoeffs", "constant/" + cloudName + "Properties: pairCollisionCoeffs U " + un);
    const fv::volVectorField& U = host.U();
    cloud_->setCarrier(&rho_->internal(), &U.internal(), &mu_->internal(), &U.boundary());
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(host.polyMesh(), geometry_);
        if (cloud_->needsPointValues("U") && pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
        if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
        if (cloud_->needsPointValues("mu")) pointInterp_->interpolate(mu_->internal(), mu_->boundary(), muP_);
    }
    host.functionObjectClouds.push_back(cloud_.get());
}

IcoUncoupledKinematicCloud::~IcoUncoupledKinematicCloud() {
    auto& v = host_.functionObjectClouds;
    v.erase(std::remove(v.begin(), v.end(), cloud_.get()), v.end());
}

void IcoUncoupledKinematicCloud::execute() {
    // The carrier of this time step (U changes; the point values with it).
    const fv::volVectorField& U = host_.U();
    cloud_->setCarrier(&rho_->internal(), &U.internal(), &mu_->internal(), &U.boundary());
    if (pointInterp_) {
        if (cloud_->needsPointValues("U")) pointInterp_->interpolate(U.internal(), U.boundary(), UP_);
        cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr,
                               muP_.size() ? &muP_ : nullptr);
    }
    cloud_->evolve(host_.time(), host_.deltaT());
}

// The cloud is written with the solver's fields (OpenFOAM writes it as a
// registered object at the write time).
std::vector<io::FieldData> IcoUncoupledKinematicCloud::writeData() const {
    cloud_->write(host_.caseRef().dataDir() + "/" + host_.timeName(), host_.caseRef().control().writePrecision);
    return {};
}

// ============================================================== kinematicParticleCloud

namespace {
std::map<std::pair<const Host*, std::string>, KinematicParticleCloud*>& particleClouds() {
    static thread_local std::map<std::pair<const Host*, std::string>, KinematicParticleCloud*> m;
    return m;
}
}  // namespace

KinematicParticleCloud::KinematicParticleCloud(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (host.compressible() || host.nuIsField() || !host.transient())
        io::refuse("functionObjects", dict.path() +
                                          ": kinematicParticleCloud needs a transient incompressible solver with a "
                                          "uniform viscosity");
    if (host.meshMoving()) io::refuse("functionObjects", dict.path() + ": kinematicParticleCloud on a moving mesh");
    const io::Case& c = host.caseRef();
    geometry_ = computeGeometry(host.polyMesh());
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(host.polyMesh(), geometry_);
    cloud_ = std::make_unique<lagrangian::Cloud13>(name_, c, host.polyMesh(), geometry_, *trackMesh_, host.nu(),
                                                   host.fileStartTimeName());
    particleClouds()[{&host, name_}] = this;
}

KinematicParticleCloud::~KinematicParticleCloud() { particleClouds().erase({&host_, name_}); }

KinematicParticleCloud* KinematicParticleCloud::find(const Host& host, const std::string& name) {
    const auto it = particleClouds().find({&host, name});
    return it == particleClouds().end() ? nullptr : it->second;
}

void KinematicParticleCloud::execute() {
    const fv::volVectorField& U = host_.U();
    // CarrierField: without an old-time level (a frozen carrier) the
    // current values only.
    const bool old = U.nOldTimes() > 0;
    cloud_->solve(host_.time(), host_.deltaT(), host_.timeIndex(), U.internal(), U.boundary(),
                  old ? U.oldTime() : U.internal(), old ? U.oldTimeBoundary() : U.boundary());
}

void KinematicParticleCloud::write() {
    cloud_->write(host_.caseRef().dataDir() + "/" + host_.timeName(), host_.timeName(), host_.time(),
                  host_.caseRef().control().writePrecision);
}

CloudAge::CloudAge(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string cloudName = dict.get<std::string>("cloud");
    KinematicParticleCloud* c = KinematicParticleCloud::find(host, cloudName);
    if (!c)
        io::refuse("functionObjects", dict.path() + ": cloudAge of cloud " + cloudName +
                                          " (a kinematicParticleCloud function object listed before it)");
    c->cloud().addAge();
}

// ============================================================== LagrangianDistribution, cloudSurfaceDistribution

namespace {

constexpr scalar kDistVGreat = DBL_MAX / 10;        // OpenFOAM 13 vGreat
const scalar kDistRootVSmall = std::sqrt(DBL_MIN);  // OpenFOAM 13 rootVSmall

// `fields (a b)` or `field a` (exactly one of them; for weights neither).
std::vector<std::string> readFieldList(const io::Dictionary& dict, const std::string& key, bool optional) {
    const bool many = dict.found(key + "s"), one = dict.found(key);
    if (optional && !many && !one) return {};
    if (many == one)
        throw std::runtime_error(dict.path() + ": keywords " + key + "s and " + key + " both " + (many ? "" : "un") +
                                 "defined");
    if (many) return dict.get<std::vector<std::string>>(key + "s");
    return {dict.get<std::string>(key)};
}

// The particle fields a distribution can take: d and age (scalars), U.
int fieldComponents(const std::string& dictPath, const std::string& f, bool age) {
    if (f == "d" || (f == "age" && age)) return 1;
    if (f == "U") return 3;
    io::refuse("functionObjects",
               dictPath + ": distribution of Lagrangian field " + f + " (d, U" + (age ? ", age" : "") + ")");
    return 0;
}

scalar component(const lagrangian::Cloud13::Values& v, const std::string& f, int c) {
    if (f == "d") return v.d;
    if (f == "age") return v.age;
    return c == 0 ? v.U.x : c == 1 ? v.U.y : v.U.z;
}

// Linear binning to the nodes of nBins equal bins over range (OpenFOAM 13).
void binAdd(std::vector<scalar>& sum, std::pair<scalar, scalar> range, int nBins, scalar x, scalar w) {
    const scalar f = (x - range.first) / std::max(range.second - range.first, kDistRootVSmall);
    const int bini = static_cast<int>(std::min<scalar>(std::max<scalar>(std::floor(f * nBins), 0), nBins - 1));
    const scalar g = f * nBins - static_cast<scalar>(bini);
    sum[static_cast<std::size_t>(bini)] += w * (1 - g);
    sum[static_cast<std::size_t>(bini) + 1] += w * g;
}

// The PDF (trapezoidal-end normalised) and CDF of the node sums, written
// as OpenFOAM 13's raw set writer does.
void writeDistribution(const fs::path& dir, const std::string& name, std::pair<scalar, scalar> range, int nBins,
                       std::vector<scalar> pdf, int P) {
    std::vector<scalar> x;
    if (range.first == range.second) {
        x = {range.first};
        pdf = {kDistVGreat};
    } else {
        x.resize(static_cast<std::size_t>(nBins) + 1);
        for (int i = 0; i <= nBins; ++i) {
            const scalar f = static_cast<scalar>(i) / nBins;
            x[static_cast<std::size_t>(i)] = (1 - f) * range.first + f * range.second;
        }
        scalar total = 0;
        for (scalar v : pdf) total += v;
        const scalar norm = total * (range.second - range.first) / nBins;
        for (scalar& v : pdf) v /= norm;
        pdf.front() *= 2;
        pdf.back() *= 2;
    }
    std::vector<scalar> cdf(x.size(), 0);
    if (range.first == range.second) {
        cdf[0] = 1;
    } else {
        for (std::size_t i = 1; i < x.size(); ++i) cdf[i] = cdf[i - 1] + (x[i] - x[i - 1]) * (pdf[i] + pdf[i - 1]) / 2;
    }
    fs::create_directories(dir);
    std::ofstream os(dir / (name + ".xy"));
    if (!os) throw std::runtime_error("cannot write " + (dir / (name + ".xy")).string());
    const int W = P + 7;
    auto col = [&](const std::string& v, int w) {
        if (static_cast<int>(v.size()) < w) os << std::string(static_cast<std::size_t>(w) - v.size(), ' ');
        os << v;
    };
    os << "# ";
    col(name, W - 2);
    os << ' ';
    col("PDF", W);
    os << ' ';
    col("CDF", W);
    os << '\n';
    for (std::size_t i = 0; i < x.size(); ++i) {
        col(ofNum(x[i], P), W);
        os << ' ';
        col(ofNum(pdf[i], P), W);
        os << ' ';
        col(ofNum(cdf[i], P), W);
        os << '\n';
    }
}

std::string componentName(const std::string& f, int ncmpt, int c) {
    if (ncmpt == 1) return f;
    return f + "_" + (c == 0 ? "x" : c == 1 ? "y" : "z");
}

}  // namespace

LagrangianDistribution::LagrangianDistribution(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string cloudName = dict.get<std::string>("Lagrangian");
    cloud_ = KinematicParticleCloud::find(host, cloudName);
    if (!cloud_)
        io::refuse("functionObjects", dict.path() + ": LagrangianDistribution of " + cloudName +
                                          " (a kinematicParticleCloud function object listed before it)");
    fields_ = readFieldList(dict, "field", false);
    weightFields_ = readFieldList(dict, "weightField", true);
    nBins_ = dict.get<int>("nBins");
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw") io::refuse("functionObjects", dict.path() + ": setFormat " + format + " (raw)");
    const bool age = cloud_->cloud().hasAge();
    for (const std::string& f : fields_) fieldComponents(dict.path(), f, age);
    for (const std::string& f : weightFields_)
        if (fieldComponents(dict.path(), f, age) != 1)
            io::refuse("functionObjects", dict.path() + ": weight field " + f + " is not a scalar");
}

void LagrangianDistribution::write() {
    const std::vector<lagrangian::Cloud13::Values> v = cloud_->cloud().values();
    // Decomposed: the range and the bins over every process (gMin, gMax,
    // listCombineGather), written by the master.
    const bool par = parallel::active();
    const long long nAll = par ? parallel::sum(static_cast<long long>(v.size())) : static_cast<long long>(v.size());
    if (nAll == 0) return;
    std::vector<scalar> weight(v.size(), 1);
    for (const std::string& w : weightFields_)
        for (std::size_t i = 0; i < v.size(); ++i) weight[i] *= component(v[i], w, 0);
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / host_.timeName();
    const int P = host_.caseRef().control().writePrecision;
    const bool age = cloud_->cloud().hasAge();
    for (const std::string& f : fields_) {
        const int nc = fieldComponents(dict_.path(), f, age);
        for (int c = 0; c < nc; ++c) {
            std::pair<scalar, scalar> range{kDistVGreat, -kDistVGreat};
            for (const auto& p : v) {
                range.first = std::min(range.first, component(p, f, c));
                range.second = std::max(range.second, component(p, f, c));
            }
            if (par) range = {parallel::min(range.first), parallel::max(range.second)};
            std::vector<scalar> sum(static_cast<std::size_t>(nBins_) + 1, 0);
            if (range.first != range.second) {
                for (std::size_t i = 0; i < v.size(); ++i) binAdd(sum, range, nBins_, component(v[i], f, c), weight[i]);
                if (par) parallel::sum(sum.data(), static_cast<int>(sum.size()));
            }
            if (!par || parallel::master()) writeDistribution(dir, componentName(f, nc, c), range, nBins_, sum, P);
        }
    }
}

CloudSurfaceDistribution::CloudSurfaceDistribution(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string cloudName = dict.get<std::string>("cloud");
    KinematicParticleCloud* c = KinematicParticleCloud::find(host, cloudName);
    if (!c)
        io::refuse("functionObjects", dict.path() + ": cloudSurfaceDistribution of cloud " + cloudName +
                                          " (a kinematicParticleCloud function object listed before it)");
    const std::string select = dict.found("select") ? dict.get<std::string>("select") : "patch";
    if (select != "patch" || dict.found("faceZone") || dict.found("faceSet"))
        io::refuse("functionObjects", dict.path() + ": cloudSurfaceDistribution of a faceZone or faceSet (patch)");
    const std::string patch = dict.get<std::string>("patch");
    cloudName_ = cloudName;
    patchName_ = patch;
    const auto& patches = host.polyMesh().patches;
    for (std::size_t i = 0; i < patches.size(); ++i)
        if (patches[i].name == patch) patch_ = static_cast<label>(i);
    if (patch_ < 0) throw std::runtime_error(dict.path() + ": no patch " + patch);
    fields_ = readFieldList(dict, "field", false);
    weightFields_ = readFieldList(dict, "weightField", true);
    nBins_ = dict.get<int>("nBins");
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw") io::refuse("functionObjects", dict.path() + ": setFormat " + format + " (raw)");
    const bool age = c->cloud().hasAge();
    for (const std::string& f : fields_) fieldComponents(dict.path(), f, age);
    for (const std::string& f : weightFields_)
        if (fieldComponents(dict.path(), f, age) != 1)
            io::refuse("functionObjects", dict.path() + ": weight field " + f + " is not a scalar");
    // Every field's sums and ranges set up from the first execution (also
    // without particles crossing).
    sums_.resize(fields_.size());
    ranges_.resize(fields_.size());
    nSamples_.assign(fields_.size(), 0);
    for (std::size_t fi = 0; fi < fields_.size(); ++fi) {
        const std::size_t nc = fields_[fi] == "U" ? 3 : 1;
        sums_[fi].assign(nc, std::vector<scalar>(static_cast<std::size_t>(nBins_) + 1, 0));
        ranges_[fi].assign(nc, {kDistVGreat, -kDistVGreat});
    }
    // A restart continues the stored state (the cloud's
    // uniform/<name>Properties: sums, ranges and nSamples, this process's
    // own when decomposed).
    const fs::path props = fs::path(host.caseRef().dataDir()) / host.fileStartTimeName() / "Lagrangian" / cloudName /
                           "uniform" / (name_ + "Properties");
    if (fs::exists(props)) readState(props.string(), dict.path());
    c->cloud().addPatchObserver([this](label patch, const std::vector<lagrangian::Cloud13::Values>& v) {
        if (patch == patch_) add(v);
    });
}

void CloudSurfaceDistribution::readState(const std::string& file, const std::string& where) {
    static thread_local io::Dictionary d;
    d = io::readDictionary(file, host_.caseRef().parseOptions());
    io::notices().watch(d, file, {});
    auto value = [&](const std::string& k) {
        const std::string t = io::toString(d.lookupStream(k));
        std::size_t i = 0;
        return lagrangian::parseValue13(t, i, file + "/" + k);
    };
    // (readCoeffs: the stored fields are matched to the listed ones by name;
    // other bins are re-binned.)
    std::vector<std::string> stored;
    {
        const std::string t = io::toString(d.lookupStream("fields"));
        std::string w;
        bool in = false;
        for (const char ch : t) {
            if (ch == '(') {
                in = true;
                continue;
            }
            if (!in) continue;
            if (std::isspace(static_cast<unsigned char>(ch)) || ch == ')') {
                if (!w.empty()) stored.push_back(w);
                w.clear();
                continue;
            }
            w += ch;
        }
    }
    // OpenFOAM 13 reads the stored coefficients first, then the function's
    // own: a field continues by name; with any field continued, the weight
    // fields (not stored: none) and the number of bins must not change, and
    // the selected surface never.
    bool continued = false;
    for (const std::string& f : fields_)
        continued = continued || std::find(stored.begin(), stored.end(), f) != stored.end();
    const std::string sel = d.found("select") ? d.get<std::string>("select") : "patch";
    if (sel != "patch" || !d.found("patch") || d.get<std::string>("patch") != patchName_)
        throw std::runtime_error(where + ": Cannot change the selected surface at run-time (" + file + ")");
    if (continued && !weightFields_.empty())
        throw std::runtime_error(where + ": Cannot change weight fields at run-time (OpenFOAM 13 does not store "
                                         "them in " + file + ")");
    if (continued && d.get<int>("nBins") != nBins_)
        throw std::runtime_error(where + ": Cannot change the number of bins at run-time (" + file + ")");
    const lagrangian::Value13 sums = value("sums"), ranges = value("ranges"), ns = value("nSamples");
    if (sums.items.size() != stored.size() || ranges.items.size() != stored.size() ||
        ns.items.size() != stored.size())
        throw std::runtime_error(file + ": sums, ranges and nSamples for " + std::to_string(stored.size()) +
                                 " fields expected");
    for (std::size_t fi = 0; fi < fields_.size(); ++fi) {
        const auto it = std::find(stored.begin(), stored.end(), fields_[fi]);
        if (it == stored.end()) continue;
        const std::size_t si = static_cast<std::size_t>(it - stored.begin());
        const std::size_t nc = sums_[fi].size();
        // (A field stored without samples has no sums yet.)
        if (sums.items[si].items.empty()) continue;
        if (sums.items[si].items.size() != nc || ranges.items[si].items.size() != nc)
            throw std::runtime_error(file + ": field " + fields_[fi] + " has the wrong number of components");
        for (std::size_t c = 0; c < nc; ++c) {
            const auto& sc = sums.items[si].items[c].items;
            if (sc.size() != sums_[fi][c].size())
                throw std::runtime_error(file + ": field " + fields_[fi] + " has the wrong number of bins");
            for (std::size_t b = 0; b < sc.size(); ++b) sums_[fi][c][b] = sc[b].x;
            const auto& r = ranges.items[si].items[c].items;
            if (r.size() != 2) throw std::runtime_error(file + ": a range is a pair");
            ranges_[fi][c] = {r[0].x, r[1].x};
        }
        nSamples_[fi] = static_cast<long long>(ns.items[si].x);
    }
}

void CloudSurfaceDistribution::add(const std::vector<lagrangian::Cloud13::Values>& v) {
    std::vector<scalar> weight(v.size(), 1);
    for (const std::string& w : weightFields_)
        for (std::size_t i = 0; i < v.size(); ++i) weight[i] *= component(v[i], w, 0);
    for (std::size_t fi = 0; fi < fields_.size(); ++fi) {
        const std::string& f = fields_[fi];
        const int nc = f == "U" ? 3 : 1;
        for (int c = 0; c < nc; ++c) {
            auto& range = ranges_[fi][static_cast<std::size_t>(c)];
            const auto range0 = range;
            bool changed = false;
            for (const auto& p : v) {
                const scalar x = component(p, f, c);
                if (x < range.first) {
                    range.first = x;
                    changed = true;
                }
                if (x > range.second) {
                    range.second = x;
                    changed = true;
                }
            }
            // Decomposed: every process takes the range over all of them
            // when any expanded it (the old sums stay per process).
            if (parallel::active()) {
                changed = parallel::any(changed);
                if (changed) range = {parallel::min(range.first), parallel::max(range.second)};
            }
            auto& sum = sums_[fi][static_cast<std::size_t>(c)];
            if (changed && nSamples_[fi]) {
                const std::vector<scalar> sum0 = sum;
                sum.assign(sum0.size(), 0);
                for (std::size_t n0 = 0; n0 < sum0.size(); ++n0) {
                    const scalar a = static_cast<scalar>(n0) / nBins_;
                    const scalar x = (1 - a) * range0.first + a * range0.second;
                    binAdd(sum, range, nBins_, x, sum0[n0]);
                }
            }
            for (std::size_t i = 0; i < v.size(); ++i) binAdd(sum, range, nBins_, component(v[i], f, c), weight[i]);
        }
        nSamples_[fi] += static_cast<long long>(v.size());
    }
}

void CloudSurfaceDistribution::write() {
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / host_.timeName();
    const int P = host_.caseRef().control().writePrecision;
    // Decomposed: the samples and sums of every process, written by the
    // master; each process keeps its own sums in its state file.
    const bool par = parallel::active();
    for (std::size_t fi = 0; fi < fields_.size(); ++fi) {
        if ((par ? parallel::sum(nSamples_[fi]) : nSamples_[fi]) == 0) continue;
        const int nc = static_cast<int>(sums_[fi].size());
        for (int c = 0; c < nc; ++c) {
            std::vector<scalar> sum = sums_[fi][static_cast<std::size_t>(c)];
            if (par) parallel::sum(sum.data(), static_cast<int>(sum.size()));
            if (!par || parallel::master())
                writeDistribution(dir, componentName(fields_[fi], nc, c), ranges_[fi][static_cast<std::size_t>(c)],
                                  nBins_, sum, P);
        }
    }
    // The state (uniform/<name>Properties of the cloud): a dictionary
    // written as token streams, one blank line between the entries; lists
    // of contiguous values with more than one equal value as N { v }.
    auto num = [&](double v) {
        std::string t;
        io::appendScalar(t, v, P);
        return t;
    };
    auto scalars = [&](const std::vector<scalar>& v) {
        bool uniform = v.size() > 1;
        for (const scalar x : v) uniform = uniform && x == v[0];
        if (uniform) return std::to_string(v.size()) + " { " + num(v[0]) + " }";
        std::string t = std::to_string(v.size()) + " (";
        for (const scalar x : v) t += " " + num(x);
        return t + " )";
    };
    auto pairs = [&](const std::vector<std::pair<scalar, scalar>>& v) {
        auto one = [&](const std::pair<scalar, scalar>& r) { return "( " + num(r.first) + " " + num(r.second) + " )"; };
        bool uniform = v.size() > 1;
        for (const auto& r : v) uniform = uniform && r == v[0];
        if (uniform) return std::to_string(v.size()) + " { " + one(v[0]) + " }";
        std::string t = std::to_string(v.size()) + " (";
        for (const auto& r : v) t += " " + one(r);
        return t + " )";
    };
    auto entry = [](const std::string& k, const std::string& v) {
        return k + std::string(k.size() < 15 ? 16 - k.size() : 1, ' ') + v + ";\n";
    };
    std::string fl = std::to_string(fields_.size()) + " (", su = fl, ra = fl;
    for (std::size_t fi = 0; fi < fields_.size(); ++fi) {
        fl += " " + fields_[fi];
        su += " " + std::to_string(sums_[fi].size()) + " (";
        for (const auto& sc : sums_[fi]) su += " " + scalars(sc);
        su += " )";
        ra += " " + pairs(ranges_[fi]);
    }
    fl += " )";
    su += " )";
    ra += " )";
    std::string ns;
    {
        bool uniform = nSamples_.size() > 1;
        for (const long long x : nSamples_) uniform = uniform && x == nSamples_[0];
        if (uniform) {
            ns = std::to_string(nSamples_.size()) + " { " + std::to_string(nSamples_[0]) + " }";
        } else {
            ns = std::to_string(nSamples_.size()) + " (";
            for (const long long x : nSamples_) ns += " " + std::to_string(x);
            ns += " )";
        }
    }
    const std::string loc = host_.timeName() + "/Lagrangian/" + cloudName_ + "/uniform";
    const fs::path udir = fs::path(host_.caseRef().dataDir()) / loc;
    fs::create_directories(udir);
    io::WriteOptions wo;
    wo.precision = P;
    io::writeFileContents((udir / (name_ + "Properties")).string(),
                          io::fileHeader("dictionary", loc, name_ + "Properties", wo) + entry("select", "patch") +
                              "\n" + entry("patch", patchName_) + "\n" + entry("fields", fl) + "\n" +
                              entry("nBins", std::to_string(nBins_)) + "\n" + entry("sums", su) + "\n" +
                              entry("ranges", ra) + "\n" + entry("nSamples", ns) + io::fileFooter(),
                          false);
}

// ============================================================== dsmcFields

DsmcFields::DsmcFields(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {}

void DsmcFields::write() {
    auto scalarMean = [&](const std::string& n) -> const fv::volScalarField& {
        const fv::volScalarField* f = scalarField(n);
        if (!f) throw std::runtime_error("function object " + name_ + ": field " + n + " not found");
        return *f;
    };
    auto vectorMean = [&](const std::string& n) -> const fv::volVectorField& {
        const fv::volVectorField* f = vectorField(n);
        if (!f) throw std::runtime_error("function object " + name_ + ": field " + n + " not found");
        return *f;
    };
    const fv::volScalarField& rhoNF = scalarMean("rhoNMean");
    const fv::volScalarField& rhoMF = scalarMean("rhoMMean");
    const fv::volVectorField& momF = vectorMean("momentumMean");
    const fv::volScalarField& linF = scalarMean("linearKEMean");
    const fv::volScalarField& intF = scalarMean("internalEMean");
    const fv::volScalarField& iDofF = scalarMean("iDofMean");
    const fv::volVectorField& fDF = vectorMean("fDMean");

    const fv::FvContext& ctx = host_.context();
    const auto& patches = ctx.patches();
    const label nInt = ctx.nInternalFaces();
    const std::size_t nCells = static_cast<std::size_t>(ctx.nCells());
    // Cells then boundary faces; empty patches hold no values in OpenFOAM.
    std::vector<char> used;
    {
        std::vector<char> u(nCells + static_cast<std::size_t>(ctx.nBoundaryFaces()), 1);
        for (const Patch& pt : patches) {
            if (pt.type != "empty") continue;
            for (label k = 0; k < pt.size; ++k) u[nCells + static_cast<std::size_t>(pt.start - nInt + k)] = 0;
        }
        used = std::move(u);
    }
    auto all = [&](const auto& f) {
        auto v = f.internalToHost();
        v.resize(nCells);
        const auto b = f.boundaryToHost();
        v.insert(v.end(), b.begin(), b.end());
        return v;
    };
    const std::vector<scalar> rhoN = all(rhoNF), rhoM = all(rhoMF), lin = all(linF), intE = all(intF),
                              iDof = all(iDofF);
    const std::vector<Vec3> mom = all(momF), fD = all(fDF);
    const std::size_t n = rhoN.size();

    std::ostream& log = host_.log();
    double minRhoN = 1e300;
    for (std::size_t i = 0; i < n; ++i)
        if (used[i]) minRhoN = std::min(minRhoN, std::abs(static_cast<double>(rhoN[i])));
    if (parallel::active()) minRhoN = parallel::min(static_cast<scalar>(minRhoN));  // gMin
    // VSMALL (OpenFOAM 13 vSmall: the smallest normal double).
    if (!(minRhoN > (io::foundationDialect() ? std::numeric_limits<double>::min() : 1e-300))) {
        if (log_ && io::v2412Dialect()) {
            log << "dsmcFields " << name_ << " : Small value (" << host_.num(minRhoN)
                << ") in rhoNMean field - not calculating to avoid division by zero\n";
        } else if (log_) {
            // OpenFOAM prints the dimensioned min(mag(rhoNMean)).
            std::string dims;
            for (double e : dimensionsOf("rhoN").exponents) dims += (dims.empty() ? "" : " ") + host_.num(e);
            log << "Small value (min(mag(rhoNMean)) [" << dims << "] " << host_.num(minRhoN)
                << ") found in rhoNMean field. " << "Not calculating dsmcFields to avoid division by zero.\n";
        }
        return;
    }

    // OpenFOAM's expressions, operation by operation.
    const double k = thermo::kBoltzmann;
    std::vector<Vec3> U(n);
    std::vector<scalar> transT(n), intT(n), overallT(n), p(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (!used[i]) continue;
        const double rm = rhoM[i];
        const Vec3 u{static_cast<scalar>(mom[i].x / rm), static_cast<scalar>(mom[i].y / rm),
                     static_cast<scalar>(mom[i].z / rm)};
        U[i] = u;
        const double uu = double(u.x) * u.x + double(u.y) * u.y + double(u.z) * u.z;
        const double ke = double(lin[i]) - (0.5 * rm) * uu;
        transT[i] = static_cast<scalar>(2.0 / ((3.0 * k) * rhoN[i]) * ke);
        intT[i] = static_cast<scalar>((2.0 / k) * (double(intE[i]) / iDof[i]));
        overallT[i] = static_cast<scalar>(2.0 / (k * (3.0 * rhoN[i] + iDof[i])) * (ke + intE[i]));
        p[i] = static_cast<scalar>((k * rhoN[i]) * transT[i]);
    }
    // p on walls: fDMean & (Sf/|Sf|).
    const PolyMesh& mesh = host_.polyMesh();
    const MeshGeometry geo = computeGeometry(mesh);
    for (std::size_t pi = 0; pi < patches.size(); ++pi) {
        if (!isWallPatchType(patches[pi].type)) continue;
        const Patch& pp = mesh.patches[pi];
        for (label f = 0; f < pp.size; ++f) {
            const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(pp.start + f)];
            const double m = mag(Sf);
            const double nx = Sf.x / m, ny = Sf.y / m, nz = Sf.z / m;
            const std::size_t i = nCells + static_cast<std::size_t>(patches[pi].start - nInt + f);
            p[i] = static_cast<scalar>(fD[i].x * nx + fD[i].y * ny + fD[i].z * nz);
        }
    }

    auto range = [&](const auto& g) {
        double mx = -1e300, mn = 1e300;
        for (std::size_t i = 0; i < n; ++i) {
            if (!used[i]) continue;
            mx = std::max(mx, double(g(i)));
            mn = std::min(mn, double(g(i)));
        }
        return host_.num(mx) + " " + host_.num(mn);
    };
    if (log_) {
        log << "Calculating dsmcFields.\n"
            << "    Calculating UMean field.\n"
            << "    Calculating translationalT field.\n"
            << "    Calculating internalT field.\n"
            << "    Calculating overallT field.\n"
            << "    Calculating pressure field.\n"
            << "    mag(UMean) max/min : " << range([&](std::size_t i) { return mag(U[i]); }) << "\n"
            << "    translationalT max/min : " << range([&](std::size_t i) { return transT[i]; }) << "\n"
            << "    internalT max/min : " << range([&](std::size_t i) { return intT[i]; }) << "\n"
            << "    overallT max/min : " << range([&](std::size_t i) { return overallT[i]; }) << "\n"
            << "    p max/min : " << range([&](std::size_t i) { return p[i]; }) << "\n";
    }

    const io::DimensionSet dN = dimensionsOf("rhoN"), dM = dimensionsOf("rhoM"), dMom = dimensionsOf("momentum"),
                           dKE = dimensionsOf("linearKE"), dE = dimensionsOf("internalE"), dI = dimensionsOf("iDof");
    auto ratio = [](const io::DimensionSet& a, const io::DimensionSet& b) {
        io::DimensionSet r = a;
        for (std::size_t j = 0; j < r.exponents.size(); ++j) r.exponents[j] -= b.exponents[j];
        return r;
    };
    auto emit = [&](const std::string& name, const auto& values, const io::DimensionSet& dims) {
        using T = typename std::decay_t<decltype(values)>::value_type;
        fv::VolField<T> f(ctx, name, T{}, "calculated");
        f.setInternal(std::vector<T>(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(nCells)));
        f.boundary().assign(std::vector<T>(values.begin() + static_cast<std::ptrdiff_t>(nCells), values.end()));
        writeField(solvers::toFieldData(f, dims));
    };
    emit("UMean", U, ratio(dMom, dM));
    emit("translationalT", transT, ratio(dKE, dN));
    emit("internalT", intT, ratio(dE, dI));
    emit("overallT", overallT, ratio(dKE, dN));
    emit("p", p, dKE);
    if (log_) log << "dsmcFields written.\n\n";
}

}  // namespace vela::functionObjects
