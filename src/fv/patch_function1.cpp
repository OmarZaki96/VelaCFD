// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/patch_function1.hpp"

#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "vela/fv/boundary_data.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace bd = boundary_data;

// MappedFile (boundary format) of v2412.
struct PatchFunction1Values::Table {
    std::string where, dir, fieldTable;
    bool setAverage = false;
    std::unique_ptr<bd::PlanarInterpolation> mapper;
    std::vector<io::TimeDir> times;
    std::vector<double> magSf;
    long startIdx = -1, endIdx = -1;
    std::vector<double> startVals, endVals, startAvg, endAvg;
};

PatchFunction1Values::~PatchFunction1Values() = default;

PatchFunction1Values::PatchFunction1Values(const FvContext& ctx, label patchi, const io::Dictionary& d,
                                           const std::string& key, int nc, const std::string& type,
                                           const std::string& where)
    : nc_(nc) {
    const Patch& p = ctx.patches()[patchi];
    const label n = p.size;
    const io::Dictionary* sub = d.findDict(key);
    if (!sub) {
        constant_ = io::readPatchFunction1Constant(d, key, nc, static_cast<std::size_t>(n));
        if (constant_.size() == static_cast<std::size_t>(nc) && n != 1) {
            std::vector<double> all(static_cast<std::size_t>(n * nc));
            for (std::size_t k = 0; k < all.size(); ++k) all[k] = constant_[k % static_cast<std::size_t>(nc)];
            constant_.swap(all);
        }
        return;
    }
    const std::string at = where + "/" + key;
    const std::string pfType = sub->get<std::string>("type");
    if (pfType != "mappedFile")
        io::refuse(type, at + ": PatchFunction1 type " + pfType +
                             " (uniform, nonuniform, constant and mappedFile are "
                             "supported)");
    for (const char* k : {"sampleFormat", "offset", "coordinateSystem"})
        if (sub->found(k)) io::refuse(type, at + ": mappedFile " + k);
    if (sub->getOrDefault<double>("filterRadius", 0) > 0 && sub->getOrDefault<long>("filterSweeps", 0) > 0)
        io::refuse(type, at + ": mappedFile filterRadius/filterSweeps");
    for (const char* k : {"filterRadius", "filterSweeps"})
        if (const io::Entry* e = sub->findEntry(k)) e->markUsed();
    table_ = std::make_unique<Table>();
    Table& s = *table_;
    s.where = at;
    s.fieldTable = sub->getOrDefault<std::string>("fieldTable", key);
    if (s.fieldTable.empty()) s.fieldTable = key;
    s.setAverage = sub->getOrDefault<bool>("setAverage", false);
    const double perturb = sub->getOrDefault<double>("perturb", 1e-5);
    const std::string pointsName = sub->getOrDefault<std::string>("points", "points");
    const std::string mapMethod = sub->getOrDefault<std::string>("mapMethod", "");
    if (!mapMethod.empty() && mapMethod != "nearest" && mapMethod.rfind("planar", 0) != 0)
        throw std::runtime_error(at + ": unknown mapMethod type " + mapMethod + " (nearest planar)");
    const bool nearestOnly = !mapMethod.empty() && mapMethod.rfind("planar", 0) != 0;

    namespace fs = std::filesystem;
    const std::string data = ctx.registry().dataDir();
    s.dir = data + "/constant/boundaryData/" + p.name;
    if (!fs::exists(s.dir) && parallel::active() && fs::exists(data + "/../constant/boundaryData/" + p.name))
        s.dir = data + "/../constant/boundaryData/" + p.name;

    const MeshGeometry& g = ctx.mesh().hostGeometry();
    std::vector<bd::P3> Cf(static_cast<std::size_t>(n));
    s.magSf.resize(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(p.start + i);
        const Vec3& c = g.faceCentres[k];
        const Vec3& a = g.faceAreas[k];
        Cf[static_cast<std::size_t>(i)] = {double(c.x), double(c.y), double(c.z)};
        s.magSf[static_cast<std::size_t>(i)] =
            std::sqrt(double(a.x) * double(a.x) + double(a.y) * double(a.y) + double(a.z) * double(a.z));
    }
    const std::string pointsFile = s.dir + "/" + pointsName;
    if (!fs::exists(pointsFile)) throw std::runtime_error(at + ": cannot open " + pointsFile);
    try {
        s.mapper = std::make_unique<bd::PlanarInterpolation>(bd::readPoints(pointsFile), Cf, perturb, nearestOnly);
    } catch (const std::exception& e) {
        throw std::runtime_error(at + ": " + pointsFile + ": " + e.what());
    }
    s.times = io::listTimes(s.dir);
}

std::vector<double> PatchFunction1Values::value(double x) {
    if (!table_) return constant_;
    Table& s = *table_;
    const int NC = nc_;
    // instant::findRange from the current start sample.
    long lo = s.startIdx, hi = -1;
    for (long i = s.startIdx + 1; i < static_cast<long>(s.times.size()); ++i) {
        if (x < s.times[static_cast<std::size_t>(i)].value) break;
        lo = i;
    }
    if (lo < 0) {
        std::string have;
        for (const auto& td : s.times) have += (have.empty() ? "" : " ") + td.name;
        throw std::runtime_error(s.where + ": cannot find starting sampling values for time " + std::to_string(x) +
                                 " (have sampling values for " + (have.empty() ? "no times" : have) + " in " + s.dir +
                                 ")");
    }
    if (lo < static_cast<long>(s.times.size()) - 1) hi = lo + 1;

    const auto read = [&](long idx, std::vector<double>& vals, std::vector<double>& avg) {
        const std::string file = s.dir + "/" + s.times[static_cast<std::size_t>(idx)].name + "/" + s.fieldTable;
        if (!std::filesystem::exists(file)) throw std::runtime_error(s.where + ": cannot open " + file);
        std::vector<double> trailing;
        const std::vector<double> raw = bd::readList(file, NC, s.setAverage ? &trailing : nullptr);
        avg.assign(static_cast<std::size_t>(NC), 0.0);
        if (s.setAverage) {
            if (trailing.size() < static_cast<std::size_t>(NC))
                throw std::runtime_error(s.where + ": " + file +
                                         " needs the average value after its list (setAverage)");
            for (int c = 0; c < NC; ++c) avg[static_cast<std::size_t>(c)] = trailing[static_cast<std::size_t>(c)];
        }
        if (raw.size() / static_cast<std::size_t>(NC) != s.mapper->sourceSize())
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
        if (hi == -1)
            s.endVals.clear();
        else
            read(hi, s.endVals, s.endAvg);
    }

    const std::size_t n = s.magSf.size();
    std::vector<double> fld;
    std::vector<double> wanted(static_cast<std::size_t>(NC), 0.0);
    if (s.endIdx == -1) {
        fld = s.startVals;
        wanted = s.startAvg;
    } else {
        const double beg = s.times[static_cast<std::size_t>(s.startIdx)].value;
        const double end = s.times[static_cast<std::size_t>(s.endIdx)].value;
        const double w = (x - beg) / (end - beg);
        fld.resize(s.startVals.size());
        for (std::size_t i = 0; i < fld.size(); ++i) fld[i] = (1 - w) * s.startVals[i] + w * s.endVals[i];
        for (int c = 0; c < NC; ++c) {
            const auto k = static_cast<std::size_t>(c);
            wanted[k] = (1 - w) * s.startAvg[k] + w * s.endAvg[k];
        }
    }
    if (s.setAverage) {
        if (parallel::active()) io::refuse("mappedFile", s.where + ": setAverage in a decomposed run");
        std::vector<double> sums(static_cast<std::size_t>(NC), 0.0);
        double sumA = 0;
        for (std::size_t i = 0; i < n; ++i) {
            for (int c = 0; c < NC; ++c)
                sums[static_cast<std::size_t>(c)] += s.magSf[i] * fld[i * NC + static_cast<std::size_t>(c)];
            sumA += s.magSf[i];
        }
        // mag of a symmTensor counts the off-diagonal components twice.
        const auto magOf = [NC](const std::vector<double>& v) {
            double m = 0;
            for (int c = 0; c < NC; ++c) {
                const double w = (NC == 6 && (c == 1 || c == 2 || c == 4)) ? 2.0 : 1.0;
                m += w * v[static_cast<std::size_t>(c)] * v[static_cast<std::size_t>(c)];
            }
            return std::sqrt(m);
        };
        std::vector<double> avg(static_cast<std::size_t>(NC));
        for (int c = 0; c < NC; ++c) avg[static_cast<std::size_t>(c)] = sums[static_cast<std::size_t>(c)] / sumA;
        const double magAvg = magOf(avg);
        if (magAvg < 1e-300) {
            for (std::size_t i = 0; i < n; ++i)
                for (int c = 0; c < NC; ++c) {
                    const auto k = static_cast<std::size_t>(c);
                    fld[i * NC + k] += wanted[k] - avg[k];
                }
        } else {
            const double scale = magOf(wanted) / magAvg;
            for (double& v : fld) v *= scale;
        }
    }
    return fld;
}

}  // namespace vela::fv
