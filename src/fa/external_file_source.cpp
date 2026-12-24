// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/external_file_source.hpp"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "vela/fa/fa_io.hpp"
#include "vela/fv/boundary_data.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fa {

namespace {

constexpr const char* kApp = "externalFileSource";
using D3 = std::array<double, 3>;

D3 sub(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
D3 add(const D3& a, const D3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
D3 cross(const D3& a, const D3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag(const D3& a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
double distSqr(const D3& a, const D3& b) {
    const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return x * x + y * y + z * z;
}

// face::centre and face::mag (areaNormal) of OpenFOAM.
D3 faceCentre(const std::vector<int>& f, const std::vector<D3>& p) {
    const std::size_t n = f.size();
    if (n == 3) {
        const D3 s = add(add(p[f[0]], p[f[1]]), p[f[2]]);
        return {(1.0 / 3.0) * s[0], (1.0 / 3.0) * s[1], (1.0 / 3.0) * s[2]};
    }
    D3 c{0, 0, 0};
    for (int v : f) c = add(c, p[static_cast<std::size_t>(v)]);
    for (double& x : c) x /= static_cast<double>(n);
    double sumA = 0;
    D3 sumAc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const D3& a = p[static_cast<std::size_t>(f[i])];
        const D3& b = p[static_cast<std::size_t>(f[(i + 1) % n])];
        const D3 ttc = add(add(a, b), c);
        const double ta = mag(cross(sub(a, c), sub(b, c)));
        sumA += ta;
        for (int k = 0; k < 3; ++k) sumAc[k] += ta * ttc[k];
    }
    if (sumA > 1e-300) return {sumAc[0] / (3.0 * sumA), sumAc[1] / (3.0 * sumA), sumAc[2] / (3.0 * sumA)};
    return c;
}

double faceMag(const std::vector<int>& f, const std::vector<D3>& p) {
    const std::size_t n = f.size();
    if (n == 3) {
        const D3 an = cross(sub(p[f[1]], p[f[0]]), sub(p[f[2]], p[f[0]]));
        return mag({0.5 * an[0], 0.5 * an[1], 0.5 * an[2]});
    }
    D3 c{0, 0, 0};
    for (int v : f) c = add(c, p[static_cast<std::size_t>(v)]);
    for (double& x : c) x /= static_cast<double>(n);
    D3 nrm{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const D3& a = p[static_cast<std::size_t>(f[i])];
        const D3& b = p[static_cast<std::size_t>(f[(i + 1) % n])];
        const D3 an = cross(sub(b, a), sub(c, a));
        for (int k = 0; k < 3; ++k) nrm[k] += 0.5 * an[k];
    }
    return mag(nrm);
}

// ensightReadFile: C binary (80-character strings, int32, float32) or
// ascii (non-empty lines, numbers by >>).
class EnsightFile {
public:
    EnsightFile(const std::string& path, int format /* -1 detect, 0 ascii, 1 binary */) : path_(path) {
        is_.open(path, std::ios::binary);
        if (!is_) throw std::runtime_error(kApp + std::string(": cannot open ") + path);
        if (format < 0) {
            binary_ = true;
            const std::string s = readString();
            if (s.find("Binary") != std::string::npos || s.find("binary") != std::string::npos) {
                binary_ = true;
            } else {
                binary_ = false;
                is_.clear();
                is_.seekg(0);
            }
        } else {
            binary_ = format == 1;
        }
        const std::streampos pos = is_.tellg();
        const std::string first = readString();
        if (first.rfind("BEGIN TIME STEP", 0) == 0)
            io::refuse(kApp, path + ": transient single-file ensight data (BEGIN TIME STEP)");
        is_.clear();
        is_.seekg(pos);
    }
    bool binary() const { return binary_; }
    bool good() const { return is_.good(); }
    std::string readString() {
        std::string v;
        if (binary_) {
            v.assign(80, '\0');
            is_.read(&v[0], 80);
            const std::streamsize g = is_.gcount();
            v.erase(g <= 0 ? 0 : static_cast<std::size_t>(g));
            const auto e = v.find('\0');
            if (e != std::string::npos) v.erase(e);
            while (!v.empty() && std::isspace(static_cast<unsigned char>(v.back()))) v.pop_back();
        } else {
            while (v.empty() && std::getline(is_, v)) {
                if (!v.empty() && v.back() == '\r') v.pop_back();
            }
        }
        return v;
    }
    int readInt() {
        if (binary_) {
            std::int32_t x = 0;
            is_.read(reinterpret_cast<char*>(&x), 4);
            return x;
        }
        long x = 0;
        is_ >> x;
        return static_cast<int>(x);
    }
    double readFloat() {
        if (binary_) {
            float x = 0;
            is_.read(reinterpret_cast<char*>(&x), 4);
            return static_cast<double>(x);
        }
        float x = 0;  // ensight values are floats in either format
        is_ >> x;
        return static_cast<double>(x);
    }
    void skipInts(int n) {
        for (int i = 0; i < n; ++i) (void)readInt();
    }

private:
    std::string path_;
    std::ifstream is_;
    bool binary_ = false;
};

std::vector<std::string> splitSpace(const std::string& s) {
    std::vector<std::string> r;
    std::istringstream ss(s);
    std::string t;
    while (ss >> t) r.push_back(t);
    return r;
}

// ensightCase::expand_mask: the run of '*' replaced by the zero-padded index.
std::string expandMask(const std::string& f, long index) {
    const auto b = f.find('*');
    if (b == std::string::npos) return f;
    auto e = b;
    while (e < f.size() && f[e] == '*') ++e;
    std::string num = std::to_string(index);
    if (num.size() < e - b) num.insert(0, e - b - num.size(), '0');
    return f.substr(0, b) + num + f.substr(e);
}

struct SampleTime {
    std::string name;
    double value = 0;
};

// ensightSurfaceReader: the case file, the geometry and per-element fields.
struct EnsightReader {
    std::string baseDir, meshFile;
    std::vector<std::string> fieldNames, fieldFiles;
    std::vector<long> fileNumbers;
    long timeStart = 0, timeIncrement = 1;
    std::vector<SampleTime> times;
    int format = 0;
    std::vector<D3> points;
    std::vector<std::vector<int>> faces;
    std::vector<int> blockSizes;

    explicit EnsightReader(const std::string& caseFile) {
        baseDir = std::filesystem::path(caseFile).parent_path().string();
        std::ifstream is(caseFile);
        if (!is) throw std::runtime_error(std::string(kApp) + ": cannot open " + caseFile);
        std::vector<std::string> lines;
        for (std::string l; std::getline(is, l);) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            if (l.find_first_not_of(" \t") == std::string::npos) continue;
            if (l.rfind('#', 0) == 0) continue;
            lines.push_back(l);
        }
        enum { NONE, GEOMETRY, VARIABLE, TIME } sec = NONE;
        std::vector<std::string> timeLines;
        for (const std::string& l : lines) {
            if (l.rfind("FORMAT", 0) == 0) {
                sec = NONE;
                continue;
            }
            if (l.rfind("GEOMETRY", 0) == 0) {
                sec = GEOMETRY;
                continue;
            }
            if (l.rfind("VARIABLE", 0) == 0) {
                sec = VARIABLE;
                continue;
            }
            if (l.rfind("TIME", 0) == 0) {
                sec = TIME;
                continue;
            }
            if (l.rfind("FILE", 0) == 0) {
                sec = NONE;
                continue;
            }
            const auto colon = l.find(':');
            if (sec == GEOMETRY && l.find("model") != std::string::npos && colon != std::string::npos) {
                if (l.find("change_coords_only") != std::string::npos)
                    io::refuse(kApp, caseFile + ": change_coords_only geometry");
                const auto sp = splitSpace(l.substr(colon + 1));
                if (sp.empty()) throw std::runtime_error(caseFile + ": no geometry file");
                meshFile = sp.back();
            } else if (sec == VARIABLE && colon != std::string::npos) {
                const auto pk = l.find("element");
                if (pk == std::string::npos || colon < pk) continue;
                const auto sp = splitSpace(l.substr(colon + 1));
                if (sp.size() < 2) continue;
                fieldNames.push_back(sp[sp.size() - 2]);
                fieldFiles.push_back(sp.back());
            } else if (sec == TIME) {
                timeLines.push_back(l);
            }
        }
        // TIME: time set, number of steps, filename start/increment or
        // numbers, time values (continued over lines).
        std::size_t k = 0;
        if (k < timeLines.size() && timeLines[k].find("time set") != std::string::npos) ++k;
        long nTimes = 0;
        if (k < timeLines.size()) nTimes = std::atol(splitSpace(timeLines[k++]).back().c_str());
        auto valuesAfterColon = [&](const std::string& l, const char* key) {
            const auto c = l.find(':');
            const auto p = l.find(key);
            if (c == std::string::npos || p == std::string::npos || c < p) return std::vector<std::string>{};
            return splitSpace(l.substr(c + 1));
        };
        if (k < timeLines.size() && timeLines[k].find("numbers:") != std::string::npos) {
            auto sp = valuesAfterColon(timeLines[k++], "numbers");
            while (static_cast<long>(sp.size()) < nTimes && k < timeLines.size()) {
                const auto more = splitSpace(timeLines[k++]);
                sp.insert(sp.end(), more.begin(), more.end());
            }
            for (long i = 0; i < nTimes && i < static_cast<long>(sp.size()); ++i)
                fileNumbers.push_back(std::atol(sp[static_cast<std::size_t>(i)].c_str()));
            timeStart = 0;
            timeIncrement = 0;
        } else if (k + 1 < timeLines.size()) {
            timeStart = std::atol(splitSpace(timeLines[k++]).back().c_str());
            timeIncrement = std::atol(splitSpace(timeLines[k++]).back().c_str());
        }
        if (k < timeLines.size()) {
            auto sp = valuesAfterColon(timeLines[k++], "values");
            while (static_cast<long>(sp.size()) < nTimes && k < timeLines.size()) {
                const auto more = splitSpace(timeLines[k++]);
                sp.insert(sp.end(), more.begin(), more.end());
            }
            for (long i = 0; i < nTimes && i < static_cast<long>(sp.size()); ++i) {
                SampleTime t;
                t.name = sp[static_cast<std::size_t>(i)];
                char* end = nullptr;
                t.value = std::strtod(t.name.c_str(), &end);
                times.push_back(t);
            }
        }
        if (meshFile.empty()) throw std::runtime_error(caseFile + ": no GEOMETRY model");
    }

    void readGeometry() {
        EnsightFile is(baseDir + "/" + expandMask(meshFile, 0), -1);
        format = is.binary() ? 1 : 0;
        (void)is.readString();
        (void)is.readString();
        std::string b = is.readString();
        int nodeIds = b.find("ignore") != std::string::npos ? 1 : b.find("given") != std::string::npos ? 2 : 0;
        b = is.readString();
        const int elemIds = b.find("ignore") != std::string::npos ? 1 : b.find("given") != std::string::npos ? 2 : 0;
        b = is.readString();
        if (b.find("extents") != std::string::npos) {
            for (int i = 0; i < 6; ++i) (void)is.readFloat();
            b = is.readString();
        }
        (void)is.readInt();     // part number
        (void)is.readString();  // description
        (void)is.readString();  // coordinates
        const int nPoints = is.readInt();
        if (nodeIds == 2) nodeIds = 1;
        if (nodeIds == 1) is.skipInts(nPoints);
        points.assign(static_cast<std::size_t>(nPoints), D3{0, 0, 0});
        for (int c = 0; c < 3; ++c)
            for (int i = 0; i < nPoints; ++i) points[static_cast<std::size_t>(i)][c] = is.readFloat();
        while (is.good()) {
            b = is.readString();
            if (!is.good()) break;
            if (b.find("BEGIN TIME STEP") != std::string::npos) continue;
            if (b.find("END TIME STEP") != std::string::npos) break;
            int nv = 0;
            if (b == "tria3")
                nv = 3;
            else if (b == "quad4")
                nv = 4;
            else if (b == "nsided")
                nv = -1;
            else
                break;
            const int count = is.readInt();
            blockSizes.push_back(count);
            if (elemIds == 1 || elemIds == 2) is.skipInts(count);
            const std::size_t s = faces.size();
            faces.resize(s + static_cast<std::size_t>(count));
            for (int e = 0; e < count; ++e)
                faces[s + static_cast<std::size_t>(e)].resize(static_cast<std::size_t>(nv > 0 ? nv : is.readInt()));
            for (int e = 0; e < count; ++e)
                for (int& v : faces[s + static_cast<std::size_t>(e)]) v = is.readInt() - 1;
        }
        for (const auto& f : faces)
            for (int v : f)
                if (v < 0 || v >= nPoints) throw std::runtime_error(std::string(kApp) + ": bad ensight geometry");
    }

    std::vector<double> field(std::size_t timeIndex, const std::string& name) const {
        std::size_t fi = 0;
        while (fi < fieldNames.size() && fieldNames[fi] != name) ++fi;
        if (fi == fieldNames.size())
            throw std::runtime_error(std::string(kApp) + ": no field " + name + " in the ensight data in " + baseDir);
        const long fileIndex = timeIndex < fileNumbers.size()
                                   ? fileNumbers[timeIndex]
                                   : timeStart + static_cast<long>(timeIndex) * timeIncrement;
        EnsightFile is(baseDir + "/" + expandMask(fieldFiles[fi], fileIndex), format);
        std::vector<double> r(faces.size(), 0.0);
        (void)is.readString();  // description
        (void)is.readString();  // part
        (void)is.readInt();
        std::size_t beg = 0;
        for (int n : blockSizes) {
            const std::size_t end = beg + static_cast<std::size_t>(n);
            if (beg < end) {
                const std::string s = is.readString();
                if (s.find("undef") != std::string::npos) (void)is.readFloat();
                for (std::size_t f = beg; f < end; ++f) r[f] = is.readFloat();
                beg = end;
            }
        }
        return r;
    }
};

// MappedFile's FilterField: per sample point the points within the radius
// (sorted), weights (1 - |d|/radius) times the face area of the
// neighbour's position in that list (as v2412 indexes it), normalised.
struct FilterField {
    std::vector<std::vector<std::size_t>> addr;
    std::vector<std::vector<double>> w;

    FilterField(const std::vector<D3>& pts, const std::vector<double>& magSf, double radius) {
        const double r2 = radius * radius;
        const std::size_t n = pts.size();
        addr.resize(n);
        w.resize(n);
        bool uses = false;
        for (std::size_t i = 0; i < n; ++i) {
            const D3& p0 = pts[i];
            std::vector<std::size_t> nb;
            for (std::size_t j = 0; j < n; ++j)
                if (distSqr(p0, pts[j]) <= r2) nb.push_back(j);
            if (nb.size() < 2) {
                addr[i] = {i};
                w[i] = {1.0};
                continue;
            }
            uses = true;
            addr[i] = nb;
            w[i].resize(nb.size());
            double sum = 0;
            for (std::size_t k = 0; k < nb.size(); ++k) {
                const D3& p = pts[nb[k]];
                w[i][k] = 1 - std::sqrt(distSqr(p, p0) / r2);
                w[i][k] *= magSf[k];
                sum += w[i][k];
            }
            for (double& x : w[i]) x /= sum;
        }
        if (!uses) {
            addr.clear();
            w.clear();
        }
    }

    std::vector<double> evaluate(std::vector<double> in, int sweeps) const {
        if (sweeps < 1 || addr.empty() || in.empty()) return in;
        std::vector<double> out(in.size());
        for (int s = 0; s < sweeps; ++s) {
            if (s > 0) std::swap(in, out);
            for (std::size_t p = 0; p < addr.size(); ++p) {
                double v = 0;
                for (std::size_t k = 0; k < addr[p].size(); ++k) v += w[p][k] * in[addr[p][k]];
                out[p] = v;
            }
        }
        return out;
    }
};

}  // namespace

struct ExternalFileSource::Impl {
    std::string where, name, fieldName, tableName;
    bool active = true;
    double timeStart = -1, duration = 0;
    double perturb = 1e-5, filterRadius = 0;
    int filterSweeps = 0;
    bool nearestOnly = false;
    std::unique_ptr<EnsightReader> reader;
    std::unique_ptr<fv::boundary_data::PlanarInterpolation> mapper;
    std::unique_ptr<FilterField> filter;
    std::vector<std::array<double, 3>> dest;
    long sample0 = -1, sample1 = -1;
    std::vector<double> values0, values1;
    long long curTimeIndex = -1;

    std::vector<double> sampled(long idx) const {
        std::vector<double> raw = reader->field(static_cast<std::size_t>(idx), tableName);
        if (raw.size() != mapper->sourceSize())
            throw std::runtime_error(where + ": the number of sampled values differs from the sample faces");
        if (filter) raw = filter->evaluate(std::move(raw), filterSweeps);
        return mapper->interpolate(raw, 1);
    }

    // MappedFile::value(t).
    std::vector<double> value(double t) {
        if (!mapper) {
            reader->readGeometry();
            std::vector<D3> centres(reader->faces.size());
            std::vector<double> magSf(reader->faces.size());
            for (std::size_t f = 0; f < centres.size(); ++f) {
                centres[f] = faceCentre(reader->faces[f], reader->points);
                magSf[f] = faceMag(reader->faces[f], reader->points);
            }
            if (centres.empty()) io::refuse(kApp, where + ": ensight data without faces");
            mapper = std::make_unique<fv::boundary_data::PlanarInterpolation>(centres, dest, perturb, nearestOnly);
            if (filterSweeps > 0) filter = std::make_unique<FilterField>(centres, magSf, filterRadius);
        }
        const auto& times = reader->times;
        long lo = sample0, hi = -1;
        for (long i = sample0 + 1; i < static_cast<long>(times.size()); ++i) {
            if (t < times[static_cast<std::size_t>(i)].value) break;
            lo = i;
        }
        if (lo < 0 || lo >= static_cast<long>(times.size()))
            throw std::runtime_error(where + ": cannot find starting sampling values for time " + std::to_string(t) +
                                     " in " + reader->baseDir);
        if (lo < static_cast<long>(times.size()) - 1) hi = lo + 1;
        if (sample0 != lo) {
            sample0 = lo;
            if (sample0 == sample1)
                values0 = values1;
            else
                values0 = sampled(lo);
        }
        if (sample1 != hi) {
            sample1 = hi;
            if (hi == -1)
                values1.clear();
            else
                values1 = sampled(hi);
        }
        if (sample1 == -1) return values0;
        const double beg = times[static_cast<std::size_t>(sample0)].value;
        const double end = times[static_cast<std::size_t>(sample1)].value;
        const double s = (t - beg) / (end - beg);
        std::vector<double> r(values0.size());
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = (1 - s) * values0[i] + s * values1[i];
        return r;
    }
};

ExternalFileSource::ExternalFileSource(const std::string& caseDir, const std::string& name, const io::Dictionary& dict,
                                       const FaMesh& mesh, const std::vector<std::array<double, 3>>& faceCentres,
                                       const std::string& where)
    : d_(std::make_unique<Impl>()) {
    Impl& s = *d_;
    s.where = where + ": faOption " + name;
    s.name = name;
    (void)dict.get<std::string>("type");
    (void)dict.get<std::string>("region");
    s.active = dict.getOrDefault<bool>("active", true);
    const io::Dictionary& coeffs =
        dict.found("externalFileSourceCoeffs") ? dict.subDict("externalFileSourceCoeffs") : dict;
    const std::string sel = coeffs.get<std::string>("selectionMode");
    if (sel != "all") io::refuse(kApp, s.where + ": selectionMode " + sel + " (all only)");
    if (coeffs.found("timeStart")) {
        s.timeStart = readDimensionedDouble(coeffs, "timeStart");
        s.duration = readDimensionedDouble(coeffs, "duration");
    }
    s.fieldName = dict.get<std::string>("fieldName");
    s.tableName = dict.get<std::string>("tableName");
    if (dict.found("store")) (void)dict.lookupStream("store");
    if (dict.getOrDefault<bool>("setAverage", false)) io::refuse(kApp, s.where + ": setAverage");
    if (dict.found("offset")) io::refuse(kApp, s.where + ": offset");
    s.perturb = dict.getOrDefault<double>("perturb", 1e-5);
    s.filterRadius = dict.getOrDefault<double>("filterRadius", 0);
    s.filterSweeps = dict.getOrDefault<int>("filterSweeps", 0);
    if (s.filterSweeps < 1 || s.filterRadius <= 1e-300) {
        s.filterRadius = 0;
        s.filterSweeps = 0;
    }
    if (dict.found("mapMethod")) {
        const std::string mm = dict.get<std::string>("mapMethod");
        if (!mm.empty() && mm != "nearest" && mm.rfind("planar", 0) != 0)
            throw std::runtime_error(s.where + ": unknown mapMethod " + mm + " (nearest planar)");
        s.nearestOnly = !mm.empty() && mm.rfind("planar", 0) != 0;
    }
    if (!dict.found("sampleFormat"))
        io::refuse(kApp, s.where + ": boundaryData samples (sampleFormat ensight is supported)");
    const std::string fmt = dict.get<std::string>("sampleFormat");
    if (fmt != "ensight") io::refuse(kApp, s.where + ": sampleFormat " + fmt + " (ensight only)");
    std::string file = dict.get<std::string>("sampleFile");
    for (const auto& [tag, dir] : {std::pair<std::string, std::string>{"<constant>", "constant"},
                                   std::pair<std::string, std::string>{"<system>", "system"},
                                   std::pair<std::string, std::string>{"<case>", ""}}) {
        const auto p = file.find(tag);
        if (p != std::string::npos) file.replace(p, tag.size(), dir.empty() ? caseDir : caseDir + "/" + dir);
    }
    if (!file.empty() && file[0] != '/') file = caseDir + "/" + file;
    if (dict.found("readOptions")) (void)dict.findEntry("readOptions")->markUsed();
    (void)mesh;
    s.dest = faceCentres;
    s.reader = std::make_unique<EnsightReader>(file);
}

ExternalFileSource::~ExternalFileSource() = default;

const std::string& ExternalFileSource::fieldName() const { return d_->fieldName; }

bool ExternalFileSource::isActive(double t) const {
    const Impl& s = *d_;
    return s.active && (s.timeStart < 0 || (t >= s.timeStart && t <= s.timeStart + s.duration));
}

void ExternalFileSource::addSup(long long timeIndex, double t, const std::vector<double>& solidMass,
                                const std::vector<double>& S, std::vector<double>& src) {
    Impl& s = *d_;
    if (s.curTimeIndex == timeIndex) return;
    const std::vector<double> pExt = s.value(t);
    for (std::size_t i = 0; i < src.size(); ++i) src[i] -= S[i] * (pExt[i] / solidMass[i]);
    s.curTimeIndex = timeIndex;
}

}  // namespace vela::fa
