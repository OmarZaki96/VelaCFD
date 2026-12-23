// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Helpers shared by the finite-area solvers (finite_area.cpp,
// savage_hutter.cpp): log number format, dictionary reading as OpenFOAM's
// solution/faSchemes classes do it, the start-time RunTime and faSolution
// equation relaxation.
#pragma once

#include <algorithm>
#include <cstdint>
#include <ctime>
#include <initializer_list>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/fa/fa_math.hpp"
#include "vela/functionObjects/area_write.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers::fa_common {

inline double cpuNow() { return static_cast<double>(std::clock()) / CLOCKS_PER_SEC; }

inline std::string num(double v, int precision) {
    std::string s;
    io::appendScalar(s, v, precision);
    return s;
}

inline io::DimensionSet dimsOf(std::initializer_list<double> e) {
    io::DimensionSet d;
    std::size_t i = 0;
    for (double x : e) d.exponents[i++] = x;
    return d;
}

inline functionObjects::AreaFieldValues scalarValues(const std::string& name, const std::vector<double>& v) {
    return {name, 1, v};
}
inline functionObjects::AreaFieldValues vectorValues(const std::string& name, const std::vector<fa::P3>& v) {
    functionObjects::AreaFieldValues f{name, 3, {}};
    f.values.reserve(3 * v.size());
    for (const fa::P3& x : v) f.values.insert(f.values.end(), x.begin(), x.end());
    return f;
}

// After the first time step: entries no code has read are reported (and
// stop the run under -strict).
inline void reportNotices(std::ostream& log, bool& scanned) {
    if (scanned) return;
    scanned = true;
    io::notices().scanUnread();
    io::notices().report(log);
}
// faSchemes::read reads each section's default (and fluxRequired) whether
// or not a term falls back on it.
inline void readSchemeDefaults(const io::Dictionary& faSchemes) {
    for (const char* sec : {"ddtSchemes", "d2dt2Schemes", "interpolationSchemes", "divSchemes", "gradSchemes",
                            "lnGradSchemes", "laplacianSchemes", "fluxRequired"}) {
        const io::Entry* e = faSchemes.findEntry(sec);
        if (!e || !e->isDict()) continue;
        if (std::string(sec) == "fluxRequired") {
            for (const std::string& k : e->dict().keys()) (void)e->dict().lookupStream(k);
        } else if (e->dict().found("default")) {
            (void)e->dict().lookupStream("default");
        }
    }
}
inline void markUsedTree(const io::Entry& e) {
    e.markUsed();
    if (e.isDict())
        for (const io::Entry* c : e.dict().entries()) markUsedTree(*c);  // (pattern keys too)
}
// What OpenFOAM's solution class reads when fvSolution/faSolution is
// constructed: the solvers dictionary (looked up per field later) and the
// relaxation factors, all of them.
inline void readSolutionCommon(const io::Dictionary& d) {
    if (const io::Entry* e = d.findEntry("solvers")) e->markUsed();
    if (const io::Entry* e = d.findEntry("relaxationFactors")) markUsedTree(*e);
    // cache { grad(h); }: v2412's finite-area gradScheme recalculates a
    // cached gradient whenever its field changed (upToDate), so on these
    // static area meshes caching gives the same values.
    if (const io::Entry* e = d.findEntry("cache")) markUsedTree(*e);
}
// v2412 keeps the finite-area files of a single area region under
// finite-area/: system/finite-area/{faSchemes,faSolution} and
// <time>/finite-area/<area or edge field>; the volume fields stay in
// <time>. Chosen by the files present, as FaMesh::read chooses
// constant/finite-area/faMesh (a v1912 system/faSchemes wins without a
// v2412 banner).
inline bool finiteAreaSubdir(const io::Case& c) {
    const std::string sys = c.dir() + "/system/";
    return io::fileExists(sys + "finite-area/faSchemes") &&
           (io::esiVersion() >= 2412 || !io::fileExists(sys + "faSchemes"));
}


// Reads system/<name> (system/finite-area/<name> in the v2412 layout)
// into `d` (a member, so the unread scan can see it).
inline void readSystemDict(const io::Case& c, const char* name, io::Dictionary& d) {
    const std::string path = c.dir() + (finiteAreaSubdir(c) ? "/system/finite-area/" : "/system/") + name;
    d = io::readDictionary(path, c.parseOptions());
    io::notices().watch(d, path);
}

// Time at the start time: a restart continues OpenFOAM's time index (and,
// with adjustTimeStep, the written time step) from <time>/uniform/time.
inline std::unique_ptr<RunTime> startRunTime(const io::Case& c, const io::TimeDir& t0) {
    const io::ControlDict& control = c.control();
    long long index = 0;
    double dt = 0, dt0 = 0;
    const std::string tf = c.dataDir() + "/" + t0.name + "/uniform/time";
    if (io::fileExists(tf)) {
        io::ParseOptions po;
        po.caseDir = c.dir();
        const io::Dictionary d = io::readDictionary(tf, po);
        std::int64_t idx = 0;
        if (d.readIfPresent("index", idx)) index = std::max<long long>(0, idx);
        d.readIfPresent("deltaT", dt);
        d.readIfPresent("deltaT0", dt0);
    }
    auto t = std::make_unique<RunTime>(control, t0.value, index);
    if (control.dict.getOrDefault<bool>("adjustTimeStep", false) && dt > 0) t->setRestartDeltaT(dt, dt0 > 0 ? dt0 : dt);
    return t;
}

// solution::relaxEquation / equationRelaxationFactor of faSolution: the
// "equations" sub-dictionary, or the flat relaxationFactors dictionary
// (v1912 backward-compatible form); the field name, else "default".
inline double equationRelaxation(const io::Dictionary& faSolution, const std::string& field) {
    const io::Entry* r = faSolution.findEntry("relaxationFactors");
    if (!r || !r->isDict()) return 0;
    const io::Dictionary* d = &r->dict();
    if (const io::Entry* eq = d->findEntry("equations"); eq && eq->isDict()) {
        d = &eq->dict();
    } else if (const io::Entry* fl = d->findEntry("fields"); fl && fl->isDict()) {
        return 0;  // only field relaxation given: no equation relaxation
    }
    if (d->found(field)) return d->get<double>(field);
    if (d->found("default")) return d->get<double>("default");
    return 0;
}

}  // namespace vela::solvers::fa_common
