// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/time_varying_mapped_patch_field.hpp"

#include <array>
#include <cmath>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/fv/boundary_data.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/table_file.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace bd = boundary_data;

template <class T>
struct TimeVaryingMappedPatchField<T>::State {
    std::string where, dir, fieldName;
    bool setAverage = false;
    std::unique_ptr<bd::PlanarInterpolation> mapper;
    // The points files: <dir>/<pointsName> for every sample time; OpenFOAM 14
    // prefers <dir>/<time>/<sample>/<pointsName> where there is one.
    std::string pointsName, sample, mapperFile;
    std::vector<bd::P3> Cf;
    double perturb = 1e-5;
    bool nearest = false, typeDirs = false, pointsPerTime = false;
    std::unique_ptr<Function1<T>> offset;
    std::vector<io::TimeDir> times;
    std::vector<double> magSf;
    long startIdx = -1, endIdx = -1;
    std::vector<double> startVals, endVals;
    std::array<double, 3> startAvg{}, endAvg{};
    bool evaluated = false;
    double lastTime = 0;

    // <dir>/<time>[/<sample>]
    std::string timeDir(long idx) const {
        const std::string t = dir + "/" + times[static_cast<std::size_t>(idx)].name;
        return sample.empty() ? t : t + "/" + sample;
    }
    // Prepares the interpolation from the points of a sample time (-1: of
    // all of them).
    void setMapper(long idx) {
        std::string file = dir + "/" + pointsName;
        if (idx >= 0 && pointsPerTime) {
            const std::string own = timeDir(idx) + "/" + std::filesystem::path(pointsName).filename().string();
            if (std::filesystem::exists(own)) file = own;
        }
        if (mapper && file == mapperFile) return;
        if (!std::filesystem::exists(file)) throw std::runtime_error(where + ": cannot open " + file);
        try {
            mapper = std::make_unique<bd::PlanarInterpolation>(bd::readPoints(file), Cf, perturb, nearest);
        } catch (const std::exception& e) {
            throw std::runtime_error(where + ": " + file + ": " + e.what());
        }
        mapperFile = file;
    }
};

namespace {

template <class T>
constexpr int nc() {
    return FieldTraits<T>::nComponents;
}

}  // namespace

template <class T>
TimeVaryingMappedPatchField<T>::TimeVaryingMappedPatchField(const FvContext& ctx, label patchi,
                                                            const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(
          ctx, patchi, MixedPatchField<T>::Kind::fixedValue,
          [&] {
              PatchFieldSpec<T> s = spec;
              if (s.value.empty()) s.value = {FieldTraits<T>::uniform(0)};
              return s;
          }(),
          "timeVaryingMappedFixedValue"),
      s_(std::make_unique<State>()) {
    State& s = *s_;
    const Patch& p = ctx.patches()[patchi];
    const std::string type = "timeVaryingMappedFixedValue";
    s.where = "patch " + p.name + ": " + type;
    if (!spec.dict) throw std::runtime_error(s.where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    if (d.found("coordinateSystem")) io::refuse(type, s.where + ": coordinateSystem (a local frame for the samples)");
    s.fieldName = spec.fieldName;
    if (io::foundationDialect()) {
        s.fieldName = d.getOrDefault<std::string>("fieldTable", s.fieldName);
        s.sample = d.getOrDefault<std::string>("sample", "");
        s.typeDirs = true;
        s.pointsPerTime = io::foundation14Case();
    } else if (const io::Entry* e = d.findEntry("fieldTable")) {
        // The OpenCFD condition maps the table named after its field:
        // fieldTable is not read.
        e->markUsed();
    }
    if (io::v2412Dialect() && !io::foundationDialect()) {
        // v2412 (PatchFunction1 MappedFile): a filter of the mapped values,
        // and samples read from a surface file.
        const double r = d.getOrDefault<double>("filterRadius", 0.0);
        const long sweeps = d.getOrDefault<long>("filterSweeps", 0);
        if (r > 1e-300 && sweeps >= 1)
            io::refuse(type, s.where + ": filterRadius/filterSweeps (a filter of the mapped values) is not supported");
        if (d.found("sampleFormat"))
            io::refuse(type, s.where + ": sampleFormat/sampleFile (samples from a surface file) is not supported");
    }
    s.setAverage = d.getOrDefault<bool>("setAverage", false);
    s.perturb = d.getOrDefault<double>("perturb", 1e-5);
    s.pointsName = d.getOrDefault<std::string>("points", "points");
    const std::string mapMethod = d.getOrDefault<std::string>("mapMethod", "planarInterpolation");
    if (mapMethod != "planarInterpolation" && mapMethod != "nearest")
        throw std::runtime_error(s.where + ": mapMethod should be one of 'planarInterpolation', 'nearest'");
    s.nearest = mapMethod == "nearest";
    if (d.found("offset")) s.offset = Function1<T>::New("offset", d);

    // constant/boundaryData/<patch> of the case (of the undecomposed case in
    // a decomposed run).
    namespace fs = std::filesystem;
    const std::string data = ctx.registry().dataDir();
    s.dir = data + "/constant/boundaryData/" + p.name;
    if (!fs::exists(s.dir) && parallel::active() && fs::exists(data + "/../constant/boundaryData/" + p.name))
        s.dir = data + "/../constant/boundaryData/" + p.name;
    if (io::foundationDialect() && d.found("dataDir")) {
        const std::string given = d.get<std::string>("dataDir");
        const auto in = [&](const std::string& root) {
            const std::string e = expandCasePath(given, root);
            return fs::path(e).is_absolute() ? e : root + "/" + e;
        };
        s.dir = in(data);
        if (!fs::exists(s.dir) && parallel::active() && fs::exists(in(data + "/.."))) s.dir = in(data + "/..");
    }

    const label n = p.size;
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    s.Cf.resize(static_cast<std::size_t>(n));
    s.magSf.resize(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(p.start + i);
        const Vec3& c = g.faceCentres[k];
        const Vec3& a = g.faceAreas[k];
        s.Cf[static_cast<std::size_t>(i)] = {double(c.x), double(c.y), double(c.z)};
        s.magSf[static_cast<std::size_t>(i)] =
            std::sqrt(double(a.x) * double(a.x) + double(a.y) * double(a.y) + double(a.z) * double(a.z));
    }
    if (!s.pointsPerTime) s.setMapper(-1);
    s.times = io::listTimes(s.dir);

    // Without a value entry OpenFOAM evaluates at construction.
    if (spec.value.empty()) apply(ctx.registry().time());
}

template <class T>
TimeVaryingMappedPatchField<T>::~TimeVaryingMappedPatchField() = default;

template <class T>
void TimeVaryingMappedPatchField<T>::updateCoeffs(const PatchUpdateArgs&) {
    const double t = this->ctx_.registry().time();
    if (s_->evaluated && s_->lastTime == t) return;
    apply(t);
}

template <class T>
void TimeVaryingMappedPatchField<T>::apply(double x) {
    State& s = *s_;
    constexpr int NC = nc<T>();
    // pointToPointPlanarInterpolation::findTime: searching forward from the
    // current start sample.
    long lo = s.startIdx, hi = -1;
    for (long i = s.startIdx + 1; i < static_cast<long>(s.times.size()); ++i) {
        if (s.times[static_cast<std::size_t>(i)].value > x) break;
        lo = i;
    }
    if (lo == -1) {
        std::string have;
        for (const auto& td : s.times) have += (have.empty() ? "" : " ") + td.name;
        throw std::runtime_error(s.where + ": cannot find starting sampling values for time " + std::to_string(x) +
                                 " of field " + s.fieldName + " (have sampling values for " +
                                 (have.empty() ? "no times" : have) + " in " + s.dir + ")");
    }
    if (lo < static_cast<long>(s.times.size()) - 1) hi = lo + 1;

    const auto read = [&](long idx, std::vector<double>& vals, std::array<double, 3>& avg) {
        std::string file = s.timeDir(idx) + "/" + s.fieldName;
        if (s.typeDirs && !std::filesystem::exists(file)) {
            const std::string inType = s.timeDir(idx) + (NC == 1 ? "/scalarField/" : "/vectorField/") + s.fieldName;
            if (std::filesystem::exists(inType)) file = inType;
        }
        if (s.pointsPerTime) s.setMapper(idx);
        if (!std::filesystem::exists(file)) throw std::runtime_error(s.where + ": cannot open " + file);
        std::vector<double> trailing;
        const std::vector<double> raw = bd::readList(file, NC, s.setAverage ? &trailing : nullptr);
        if (s.setAverage) {
            if (trailing.size() < static_cast<std::size_t>(NC))
                throw std::runtime_error(s.where + ": " + file +
                                         " needs the average value after its list (setAverage)");
            for (int c = 0; c < NC; ++c) avg[static_cast<std::size_t>(c)] = trailing[static_cast<std::size_t>(c)];
        }
        if (raw.size() / NC != s.mapper->sourceSize())
            throw std::runtime_error(s.where + ": number of values (" + std::to_string(raw.size() / NC) +
                                     ") differs from the number of points (" + std::to_string(s.mapper->sourceSize()) +
                                     ") in file " + file);
        vals = s.mapper->interpolate(raw, NC);
    };
    if (lo != s.startIdx) {
        s.startIdx = lo;
        if (s.startIdx == s.endIdx) {
            s.startVals = s.endVals;
            s.startAvg = s.endAvg;
        } else {
            read(lo, s.startVals, s.startAvg);
        }
    }
    if (hi != s.endIdx) {
        s.endIdx = hi;
        if (hi == -1) {
            s.endVals.clear();
        } else {
            read(hi, s.endVals, s.endAvg);
        }
    }

    const std::size_t n = s.magSf.size();
    std::vector<double> fld(n * NC);
    std::array<double, 3> wanted{};
    if (s.endIdx == -1) {
        fld = s.startVals;
        wanted = s.startAvg;
    } else {
        const double start = s.times[static_cast<std::size_t>(s.startIdx)].value;
        const double end = s.times[static_cast<std::size_t>(s.endIdx)].value;
        const double w = (x - start) / (end - start);
        for (std::size_t i = 0; i < fld.size(); ++i) fld[i] = (1 - w) * s.startVals[i] + w * s.endVals[i];
        for (int c = 0; c < NC; ++c) {
            const auto k = static_cast<std::size_t>(c);
            wanted[k] = (1 - w) * s.startAvg[k] + w * s.endAvg[k];
        }
    }

    if (s.setAverage) {
        // gSum(magSf*fld)/gSum(magSf).
        double sums[4] = {0, 0, 0, 0};
        for (std::size_t i = 0; i < n; ++i) {
            for (int c = 0; c < NC; ++c) sums[c] += s.magSf[i] * fld[i * NC + static_cast<std::size_t>(c)];
            sums[3] += s.magSf[i];
        }
        if (parallel::active()) {
            scalar buf[4] = {scalar(sums[0]), scalar(sums[1]), scalar(sums[2]), scalar(sums[3])};
            parallel::sum(buf, 4);
            for (int c = 0; c < 4; ++c) sums[c] = double(buf[c]);
        }
        double magAvg = 0, magWanted = 0;
        std::array<double, 3> avg{};
        for (int c = 0; c < NC; ++c) {
            const auto k = static_cast<std::size_t>(c);
            avg[k] = sums[c] / sums[3];
            magAvg += avg[k] * avg[k];
            magWanted += wanted[k] * wanted[k];
        }
        magAvg = std::sqrt(magAvg);
        magWanted = std::sqrt(magWanted);
        if (magAvg < 1e-300) {
            for (std::size_t i = 0; i < n; ++i)
                for (int c = 0; c < NC; ++c) {
                    const auto k = static_cast<std::size_t>(c);
                    fld[i * NC + k] += wanted[k] - avg[k];
                }
        } else {
            const double scale = magWanted / magAvg;
            for (double& v : fld) v *= scale;
        }
    }
    if (s.offset) {
        const T off = s.offset->value(x);
        for (std::size_t i = 0; i < n; ++i)
            for (int c = 0; c < NC; ++c)
                fld[i * NC + static_cast<std::size_t>(c)] += double(FieldTraits<T>::cmpt(off, c));
    }

    std::vector<T> out(n);
    for (std::size_t i = 0; i < n; ++i)
        for (int c = 0; c < NC; ++c)
            FieldTraits<T>::setCmpt(out[i], c, scalar(fld[i * NC + static_cast<std::size_t>(c)]));
    this->refValue().assign(out);
    s.evaluated = true;
    s.lastTime = x;
}

template class TimeVaryingMappedPatchField<scalar>;
template class TimeVaryingMappedPatchField<Vec3>;

}  // namespace vela::fv
