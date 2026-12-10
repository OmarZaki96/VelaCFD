// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Lagrangian cloud function objects (OpenFOAM v1912 lagrangianFunctionObjects):
//   cloudInfo  parcel count, mass in system, Dmax, D10 and D32 per cloud
//              into postProcessing/<name>/<start>/<cloud>.dat;
//   dataCloud  "x y z value" of one parcel field per write into
//              postProcessing/<name>/<cloud>_<timeIndex>.dat;
//   vtkCloud   the parcels as VTK poly data (.vtp) with their fields, a
//              .vtp.series file and the file/fields entries of
//              uniform/functionObjects/functionObjectProperties.
// The parcel fields are those of v1912's writeObjects
// (KinematicCloud::objects()); dataCloud and vtkCloud take the v1912
// parcel `selection` actions (all, clear, invert, ignore, add, subtract,
// subset, use; sources stride (origId) and field, accept (op value) or two
// such tests joined by and/or; vector fields test their magnitude).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include "types.hpp"
#include "vela/io/notices.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/parallel/comm.hpp"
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
            if (n != 4 && n != 9) throw std::runtime_error(s.path() + "/accept: expected (op value) [and|or (op value)]");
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
        if (an == "all") a = Action::all;
        else if (an == "clear") a = Action::clear;
        else if (an == "invert") a = Action::invert;
        else if (an == "add") a = Action::add;
        else if (an == "subtract") a = Action::subtract;
        else if (an == "subset") a = Action::subset;
        else if (an == "use") a = Action::use;
        else if (an == "ignore") a = Action::ignore;
        else throw std::runtime_error(d.path() + ": unknown action " + an);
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
                if (logic == "and") pred = [p1, p2](double x) { return p1(x) && p2(x); };
                else if (logic == "or") pred = [p1, p2](double x) { return p1(x) || p2(x); };
                else throw std::runtime_error(d.path() + "/accept: expected and/or, got " + logic);
                if (doLog) log << " : " << t1 << ' ' << logic << ' ' << t2;
            } else {
                throw std::runtime_error(d.path() + "/accept: expected (op value) or (op value) and|or (op value)");
            }
            if (lf) apply(a, [&](std::size_t k) { return pred(double((*lf)[k])); });
            else if (sf) apply(a, [&](std::size_t k) { return pred((*sf)[k]); });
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
        const auto s = cloud->summary();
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
    if (parallel::nRanks() > 1) io::refuse("functionObjects", dict.path() + ": dataCloud in decomposed runs");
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
    for (const lagrangian::KinematicCloud* c : clouds) {
        const auto o = c->objects();
        const bool filter = selection_.calculate(o, host_.log(), log_);
        const std::size_t total = o.positions.size();
        std::vector<std::size_t> use;
        for (std::size_t k = 0; k < total; ++k)
            if (!filter || selection_.selected()[k]) use.push_back(k);
        if (filter && log_) host_.log() << "After filtering using " << use.size() << '/' << total << " parcels\n";
        if (use.empty()) continue;
        const fs::path out = fs::path(dir_) / (c->name() + idx + ".dat");
        fs::create_directories(out.parent_path());
        const int P = precision_;
        auto point = [&](std::ostream& os, std::size_t k) {
            const Vec3& x = o.positions[k];
            os << ofNum(x.x, P) << ' ' << ofNum(x.y, P) << ' ' << ofNum(x.z, P);
        };
        bool written = false;
        auto open = [&]() {
            auto os = std::make_unique<std::ofstream>(out);
            *os << "# x y z " << field_ << "\n";
            return os;
        };
        for (const auto& [k, v] : o.labels)
            if (!written && k == field_) {
                auto os = open();
                for (std::size_t i : use) {
                    point(*os, i);
                    *os << ' ' << v[i] << "\n";
                }
                written = true;
            }
        for (const auto& [k, v] : o.scalars)
            if (!written && k == field_) {
                auto os = open();
                for (std::size_t i : use) {
                    point(*os, i);
                    *os << ' ' << ofNum(v[i], P) << "\n";
                }
                written = true;
            }
        for (const auto& [k, v] : o.vectors)
            if (!written && k == field_) {
                auto os = open();
                for (std::size_t i : use) {
                    point(*os, i);
                    *os << ' ' << ofNum(v[i].x, P) << ' ' << ofNum(v[i].y, P) << ' ' << ofNum(v[i].z, P) << "\n";
                }
                written = true;
            }
        if (written && log_)
            host_.log() << "    cloud  : \"" << fs::relative(out, host_.caseRef().dir()).string() << "\"\n";
    }
}

// ============================================================== vtkCloud

VtkCloud::VtkCloud(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (parallel::nRanks() > 1) io::refuse("functionObjects", dict.path() + ": vtkCloud in decomposed runs");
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
    for (const lagrangian::KinematicCloud* c : clouds) {
        const auto o = c->objects();
        const bool filter = selection_.calculate(o, host_.log(), log_);
        const std::size_t total = o.positions.size();
        std::vector<std::size_t> use;
        for (std::size_t k = 0; k < total; ++k)
            if (!filter || selection_.selected()[k]) use.push_back(k);
        if (filter && log_) host_.log() << "After filtering using " << use.size() << '/' << total << " parcels\n";
        if (prune_ && use.empty()) continue;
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
            std::sort(ix.begin(), ix.end(), [&](std::size_t a, std::size_t b) { return list[a].first < list[b].first; });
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

}  // namespace vela::functionObjects
