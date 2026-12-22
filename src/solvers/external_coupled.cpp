// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/external_coupled.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <unordered_map>

#include "vela/core/memory.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

namespace fsys = std::filesystem;

// One patch group of one set of regions: the patches (region, patch index)
// in file order and the fields written and read.
struct ExternalCoupled::Group {
    std::string dir;  // <commsDir>/<regions>/<group>
    std::vector<std::pair<int, label>> patches;
    std::vector<std::string> writeFields, readFields;
};

namespace {

std::string fmtNum(double x, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, x);
    return buf;
}

fv::MixedPatchField<scalar>& coupledPatch(fv::VolField<scalar>& f, label patchi, const std::string& where) {
    auto* m = dynamic_cast<fv::MixedPatchField<scalar>*>(&f.patchField(patchi));
    const std::string type = f.patchField(patchi).type();
    if (!m ||
        (type != "fixedValue" && type != "mixed" && type != "externalCoupled" && type != "externalCoupledTemperature"))
        io::refuse("externalCoupled", where + ": a " + type +
                                          " condition (externalCoupled exchanges fixedValue, mixed, "
                                          "externalCoupled and externalCoupledTemperature conditions in VelaCFD)");
    return *m;
}

const fv::ExternalCoupledMixedPatchField* externalPatch(const fv::PatchField<scalar>& pf) {
    return dynamic_cast<const fv::ExternalCoupledMixedPatchField*>(&pf);
}

}  // namespace

ExternalCoupled::ExternalCoupled(const io::Case& c, const std::string& name, const io::Dictionary& dict,
                                 const std::vector<RegionAccess>& regions, std::ostream& log, int precision,
                                 bool timeControlled)
    : log_(log), name_(name), precision_(precision), regions_(regions) {
    if (parallel::nRanks() > 1)
        io::refuse("externalCoupled", "function object " + name + ": decomposed runs are not supported yet");
    commsDir_ = dict.get<std::string>("commsDir");
    for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
        const std::size_t i = commsDir_.find(var);
        if (i != std::string::npos) commsDir_.replace(i, std::string(var).size(), c.dir());
    }
    commsDir_ = fsys::absolute(commsDir_).lexically_normal().string();
    waitInterval_ = dict.getOrDefault<double>("waitInterval", 1.0);
    timeOut_ = dict.getOrDefault<double>("timeOut", 100 * waitInterval_);
    initByExternal_ = dict.get<bool>("initByExternal");
    calcFrequency_ = std::max<label>(1, dict.getOrDefault<label>("calcFrequency", 1));
    logOn_ = dict.getOrDefault<bool>("log", false);
    // executeControl/executeInterval: the caller's time control when it has
    // one (single-region solvers' function object list).
    for (const char* k : {"executeControl", "executeInterval"}) {
        if (dict.found(k) && !timeControlled)
            io::refuse("externalCoupled", "function object " + name + ": " + k + " (calcFrequency is supported)");
    }
    for (const char* k : {"libs", "type", "enabled", "log"})
        if (const io::Entry* e = dict.findEntry(k)) e->markUsed();

    const io::Dictionary* rd = dict.findDict("regions");
    if (!rd) throw std::runtime_error("function object " + name + ": regions not found");
    log_ << "externalCoupled: initialize\n    directory: \"" << commsDir_
         << "\"\n    slave-first: " << (initByExternal_ ? "true" : "false") << "\n";
    log_ << "externalCoupled: Communicating with regions:\n";
    for (const io::Entry* re : rd->entries()) {
        if (!re->isDict()) continue;
        re->markUsed();
        // The regions the key selects, in alphabetical order (the directory
        // name joins them with '_').
        std::vector<int> sel;
        for (int i = 0; i < static_cast<int>(regions_.size()); ++i)
            if (re->matches(regions_[static_cast<std::size_t>(i)].name)) sel.push_back(i);
        std::sort(sel.begin(), sel.end(), [&](int a, int b) {
            return regions_[static_cast<std::size_t>(a)].name < regions_[static_cast<std::size_t>(b)].name;
        });
        if (sel.empty()) throw std::runtime_error("function object " + name + ": no region matches " + re->keyword());
        std::string regDir;
        for (int i : sel) regDir += (regDir.empty() ? "" : "_") + regions_[static_cast<std::size_t>(i)].name;
        log_ << "Region: " << regDir << "\n";
        // v1912: a single-region case's own region (region0) adds no
        // directory level.
        if (sel.size() == 1 && regDir == "region0") regDir.clear();
        for (const io::Entry* ge : re->dict().entries()) {
            if (!ge->isDict()) continue;
            ge->markUsed();
            auto g = std::make_unique<Group>();
            g->dir = commsDir_ + (regDir.empty() ? "" : "/" + regDir) + "/" + ge->keyword();
            ge->dict().readIfPresent("writeFields", g->writeFields);
            ge->dict().readIfPresent("readFields", g->readFields);
            for (int ri : sel) {
                const RegionAccess& r = regions_[static_cast<std::size_t>(ri)];
                const std::vector<io::PatchInfo> infos = io::readBoundary(r.polyMeshDir);
                const auto& patches = r.ctx->patches();
                for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
                    bool match = ge->matches(patches[static_cast<std::size_t>(pi)].name);
                    for (const io::PatchInfo& in : infos)
                        if (in.name == patches[static_cast<std::size_t>(pi)].name)
                            for (const std::string& grp : in.groups) match = match || ge->matches(grp);
                    if (match) g->patches.emplace_back(ri, pi);
                }
            }
            if (g->patches.empty())
                throw std::runtime_error("function object " + name + ": no patch matches " + ge->keyword());
            log_ << "    patchGroup: " << ge->keyword() << "\t\n        Reading fields: " << g->readFields.size()
                 << "(";
            for (std::size_t i = 0; i < g->readFields.size(); ++i) log_ << (i ? " " : "") << g->readFields[i];
            log_ << ")\n        Writing fields: " << g->writeFields.size() << "(";
            for (std::size_t i = 0; i < g->writeFields.size(); ++i) log_ << (i ? " " : "") << g->writeFields[i];
            log_ << ")\n";
            // Check the conditions of the fields read now.
            for (const std::string& fn : g->readFields) {
                for (const auto& [ri, pi] : g->patches) {
                    const RegionAccess& r = regions_[static_cast<std::size_t>(ri)];
                    fv::VolField<scalar>* f = r.field(r.owner, fn);
                    if (!f)
                        io::refuse("externalCoupled", "region " + r.name + ": field " + fn +
                                                          " (scalar fields of the region's solver are supported)");
                    coupledPatch(*f, pi,
                                 "region " + r.name + ", field " + fn + ", patch " +
                                     r.ctx->patches()[static_cast<std::size_t>(pi)].name);
                }
            }
            for (const std::string& fn : g->writeFields) {
                for (const auto& [ri, pi] : g->patches) {
                    const RegionAccess& r = regions_[static_cast<std::size_t>(ri)];
                    fv::VolField<scalar>* f = r.field(r.owner, fn);
                    if (!f)
                        io::refuse("externalCoupled", "region " + r.name + ": field " + fn +
                                                          " (scalar fields of the region's solver are supported)");
                    const auto* ep = externalPatch(f->patchField(pi));
                    if (ep && ep->temperature() && !r.heatFlux)
                        io::refuse("externalCoupledTemperature",
                                   "region " + r.name + ", patch " +
                                       r.ctx->patches()[static_cast<std::size_t>(pi)].name +
                                       ": externalCoupledTemperature reports the wall heat flux of single-region "
                                       "compressible solvers (rhoPimpleFoam, rhoSimpleFoam, ...) in VelaCFD");
                }
            }
            groups_.push_back(std::move(g));
        }
    }
    log_ << "\n";
}

ExternalCoupled::~ExternalCoupled() = default;

std::string ExternalCoupled::lockFile() const { return commsDir_ + "/OpenFOAM.lock"; }

void ExternalCoupled::removeLock() {
    if (logOn_) log_ << "externalCoupled: removing lock file\n";
    std::error_code ec;
    fsys::remove(lockFile(), ec);
}

void ExternalCoupled::waitForLock() {
    if (logOn_) log_ << "externalCoupled: waiting for lock file to appear \"" << lockFile() << "\"\n";
    // Poll often; report the waited time in whole waitIntervals as OpenFOAM.
    const auto t0 = std::chrono::steady_clock::now();
    const double poll = std::min(waitInterval_, 0.02);
    long long reported = 0;
    for (;;) {
        if (fsys::exists(lockFile())) {
            // The external program may still be writing it: read it once
            // it has content or after a short grace.
            std::ifstream in(lockFile());
            std::stringstream ss;
            ss << in.rdbuf();
            const std::string s = ss.str();
            if (logOn_) log_ << "externalCoupled: found lock file \"" << lockFile() << "\"\n";
            if (s.find("action=writeNow") != std::string::npos) {
                stop_ = Stop::writeNow;
            } else if (s.find("action=nextWrite") != std::string::npos) {
                stop_ = Stop::nextWrite;
            } else if (s.find("action=noWriteNow") != std::string::npos) {
                stop_ = Stop::noWriteNow;
            }
            if (stop_ != Stop::none && logOn_) log_ << "externalCoupled: lock file " << s << "\n";
            return;
        }
        const double waited = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        while (logOn_ && (reported + 1) * waitInterval_ <= waited) {
            ++reported;
            log_ << "externalCoupled: wait time = " << fmtNum(reported * waitInterval_, 6) << "\n";
        }
        if (waited > timeOut_)
            throw std::runtime_error("externalCoupled: wait time for the lock file " + lockFile() +
                                     " exceeded the timeOut of " + fmtNum(timeOut_, 6) + " s");
        std::this_thread::sleep_for(std::chrono::duration<double>(poll));
    }
}

void ExternalCoupled::removeFiles(const char* ext, const char* who) {
    log_ << "externalCoupled: removing data files written by " << who << "\n";
    for (const auto& g : groups_) {
        const auto& fields = std::string(ext) == ".out" ? g->writeFields : g->readFields;
        for (const std::string& f : fields) {
            std::error_code ec;
            fsys::remove(g->dir + "/" + f + ext, ec);
        }
    }
}

// <field>.out per face, the patches in group order: "value snGrad" for a
// fixedValue patch, "value snGrad refValue refGradient valueFraction" for a
// mixed or externalCoupled one, "area T qDot htc" for an
// externalCoupledTemperature one. The first externalCoupled(Temperature)
// patch of the file writes its header line before its values, as v1912.
void ExternalCoupled::writeData() {
    for (const auto& g : groups_) {
        for (const std::string& fn : g->writeFields) {
            const std::string file = g->dir + "/" + fn + ".out";
            log_ << "externalCoupled: writing data to \"" << file << "\"\n";
            fsys::create_directories(g->dir);
            std::ofstream out(file);
            if (!out) throw std::runtime_error("externalCoupled: cannot write " + file);
            bool headerDone = false;
            for (const auto& [ri, pi] : g->patches) {
                const RegionAccess& r = regions_[static_cast<std::size_t>(ri)];
                fv::VolField<scalar>& f = *r.field(r.owner, fn);
                const fv::PatchField<scalar>& pf = f.patchField(pi);
                const fv::ExternalCoupledMixedPatchField* ep = externalPatch(pf);
                if (ep && !headerDone) {
                    out << (ep->temperature() ? (ep->fluidOutput() ? "# Values: area Tfluid qDot htc"
                                                                   : "# Values: area Twall qDot htc")
                                              : "# Values: value snGrad refValue refGrad valueFraction")
                        << '\n';
                    headerDone = true;
                }
                const label n = pf.size();
                if (n == 0) continue;
                const std::vector<scalar> ci = f.internal().toHost();
                std::vector<scalar> b(static_cast<std::size_t>(n)), dc(static_cast<std::size_t>(n)),
                    magSf(static_cast<std::size_t>(n));
                std::vector<label> own(static_cast<std::size_t>(n));
                const FvMeshView m = r.ctx->mesh().view();
                mem::copyBackendToHost(b.data(), f.boundary().data() + pf.boundaryStart(), sizeof(scalar) * n);
                mem::copyBackendToHost(dc.data(), m.deltaCoeffs + pf.start(), sizeof(scalar) * n);
                mem::copyBackendToHost(magSf.data(), m.magSf + pf.start(), sizeof(scalar) * n);
                mem::copyBackendToHost(own.data(), m.owner + pf.start(), sizeof(label) * n);
                if (ep && ep->temperature()) {
                    // v1912 externalCoupledTemperature: qDot = alphaEff
                    // snGrad(he); htc = |qDot|/|Twall - Tfluid| where that
                    // difference exceeds 1e-3, else 0.
                    std::vector<scalar> q;
                    r.heatFlux(r.owner, pi, q);
                    for (label i = 0; i < n; ++i) {
                        const std::size_t k = static_cast<std::size_t>(i);
                        const scalar Tw = b[k];
                        const scalar Tf = ep->userReference() ? ep->Tref() : ci[static_cast<std::size_t>(own[k])];
                        const scalar dT = std::abs(Tw - Tf);
                        const scalar htc = dT > scalar(1e-3) ? (q[k] >= 0 ? q[k] : -q[k]) / dT : scalar(0);
                        out << fmtNum(magSf[k], precision_) << ' ' << fmtNum(ep->fluidOutput() ? Tf : Tw, precision_)
                            << ' ' << fmtNum(q[k], precision_) << ' ' << fmtNum(htc, precision_) << '\n';
                    }
                    continue;
                }
                // snGrad: OpenFOAM's for the condition (mixed from its
                // coefficients, others from the value).
                const auto* mx = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf);
                std::vector<scalar> rv, rg, vf;
                const bool mixed = mx && (pf.type() == "mixed" || ep);
                if (mixed) {
                    rv = mx->refValue().toHost();
                    rg = mx->refGrad().toHost();
                    vf = mx->valueFraction().toHost();
                }
                for (label i = 0; i < n; ++i) {
                    const std::size_t k = static_cast<std::size_t>(i);
                    const scalar c = ci[static_cast<std::size_t>(own[k])];
                    const scalar sg = mixed ? vf[k] * (rv[k] - c) * dc[k] + (1 - vf[k]) * rg[k] : (b[k] - c) * dc[k];
                    out << fmtNum(b[k], precision_) << ' ' << fmtNum(sg, precision_);
                    if (mixed)
                        out << ' ' << fmtNum(rv[k], precision_) << ' ' << fmtNum(rg[k], precision_) << ' '
                            << fmtNum(vf[k], precision_);
                    out << '\n';
                }
            }
        }
    }
}

// <field>.in per face: "refValue refGradient valueFraction" for a fixedValue
// patch (refValue is the value) and an externalCoupledTemperature one,
// "value snGrad refValue refGradient valueFraction" for a mixed or
// externalCoupled one (the last three are used).
void ExternalCoupled::readData() {
    for (const auto& g : groups_) {
        for (const std::string& fn : g->readFields) {
            const std::string file = g->dir + "/" + fn + ".in";
            log_ << "externalCoupled: reading data from \"" << file << "\"\n";
            std::ifstream in(file);
            if (!in) throw std::runtime_error("externalCoupled: cannot read " + file);
            std::vector<std::vector<double>> rows;
            std::string line;
            while (std::getline(in, line)) {
                const std::size_t s = line.find_first_not_of(" \t\r");
                if (s == std::string::npos || line[s] == '#') continue;
                std::istringstream ls(line);
                std::vector<double> v;
                double x;
                while (ls >> x) v.push_back(x);
                rows.push_back(std::move(v));
            }
            std::size_t next = 0;
            for (const auto& [ri, pi] : g->patches) {
                const RegionAccess& r = regions_[static_cast<std::size_t>(ri)];
                fv::VolField<scalar>& f = *r.field(r.owner, fn);
                fv::MixedPatchField<scalar>& pf = coupledPatch(f, pi, "region " + r.name + ", field " + fn);
                const label n = pf.size();
                if (next + static_cast<std::size_t>(n) > rows.size())
                    throw std::runtime_error("externalCoupled: " + file + " has " + std::to_string(rows.size()) +
                                             " values, fewer than the patches' faces");
                const fv::ExternalCoupledMixedPatchField* ep = externalPatch(pf);
                const bool temperature = ep && ep->temperature();
                const bool mixed = pf.type() == "mixed" || ep;
                const std::size_t cols = temperature ? 3 : mixed ? 5 : 3, c0 = temperature ? 0 : mixed ? 2 : 0;
                std::vector<scalar> rv(static_cast<std::size_t>(n)), rg(rv.size()), vf(rv.size());
                for (std::size_t k = 0; k < rv.size(); ++k) {
                    const std::vector<double>& row = rows[next + k];
                    if (row.size() < cols)
                        throw std::runtime_error("externalCoupled: " + file + ": row " + std::to_string(next + k + 1) +
                                                 " of " + r.name + " patch " +
                                                 r.ctx->patches()[static_cast<std::size_t>(pi)].name + " has " +
                                                 std::to_string(row.size()) + " values, expected " +
                                                 std::to_string(cols) + " for a " + pf.type() + " condition");
                    rv[k] = static_cast<scalar>(row[c0]);
                    rg[k] = static_cast<scalar>(row[c0 + 1]);
                    vf[k] = static_cast<scalar>(row[c0 + 2]);
                }
                next += static_cast<std::size_t>(n);
                pf.refValue().assign(rv);
                if (mixed) {
                    pf.refGrad().assign(rg);
                    pf.valueFraction().assign(vf);
                }
            }
            if (next != rows.size())
                throw std::runtime_error("externalCoupled: " + file + " has " + std::to_string(rows.size()) +
                                         " values for " + std::to_string(next) + " faces");
            // The new boundary values, as OpenFOAM's operator== / evaluate.
            for (const auto& r : regions_) {
                if (fv::VolField<scalar>* f = r.field(r.owner, fn)) f->correctBoundaryConditions();
            }
        }
    }
}

// patchPoints and patchFaces of each group (when missing): per patch the
// local points (numbered in order of first appearance in the faces) and the
// faces in those local numbers.
void ExternalCoupled::writeGeometry() {
    for (const auto& g : groups_) {
        const std::string pFile = g->dir + "/patchPoints", fFile = g->dir + "/patchFaces";
        // v1912 writes the geometry only when neither file exists.
        if (fsys::exists(pFile) || fsys::exists(fFile)) continue;
        fsys::create_directories(g->dir);
        log_ << "externalCoupled: writing geometry to \"" << g->dir << "\"\n";
        std::ofstream po(pFile), fo(fFile);
        if (!po || !fo) throw std::runtime_error("externalCoupled: cannot write " + g->dir + "/patch*");
        po << "// Group: " << fsys::path(g->dir).filename().string() << "\n";
        fo << "// Group: " << fsys::path(g->dir).filename().string() << "\n";
        int meshRegion = -1;
        PolyMesh mesh;
        for (const auto& [ri, pi] : g->patches) {
            const RegionAccess& r = regions_[static_cast<std::size_t>(ri)];
            if (meshRegion != ri) {
                mesh = io::readPolyMesh(r.polyMeshDir, nullptr, false);
                meshRegion = ri;
            }
            const std::string& pname = r.ctx->patches()[static_cast<std::size_t>(pi)].name;
            const Patch* pp = nullptr;
            for (const Patch& p : mesh.patches)
                if (p.name == pname) pp = &p;
            if (!pp) throw std::runtime_error("externalCoupled: patch " + pname + " not in " + r.polyMeshDir);
            std::unordered_map<label, label> local;
            std::vector<label> order;
            std::ostringstream faces;
            for (label f = pp->start; f < pp->start + pp->size; ++f) {
                const label* v = mesh.face(f);
                const label nv = mesh.faceSize(f);
                faces << nv << '(';
                for (label j = 0; j < nv; ++j) {
                    auto [it, added] = local.emplace(v[j], static_cast<label>(order.size()));
                    if (added) order.push_back(v[j]);
                    faces << (j ? " " : "") << it->second;
                }
                faces << ")\n";
            }
            log_ << "externalCoupled: mesh " << r.name << ", patch " << pname << ": writing " << order.size()
                 << " points to \"" << pFile << "\"\n";
            log_ << "externalCoupled: mesh " << r.name << ", patch " << pname << ": writing " << pp->size
                 << " faces to \"" << fFile << "\"\n";
            po << "// Patch: " << r.name << ' ' << pname << "\n" << order.size() << "\n(\n";
            for (label p : order) {
                const Vec3& x = mesh.points[static_cast<std::size_t>(p)];
                po << '(' << fmtNum(x.x, precision_) << ' ' << fmtNum(x.y, precision_) << ' ' << fmtNum(x.z, precision_)
                   << ")\n";
            }
            po << ")\n\n";
            fo << "// Patch: " << r.name << ' ' << pname << "\n" << pp->size << "\n(\n" << faces.str() << ")\n\n";
        }
    }
}

void ExternalCoupled::execute() {
    const bool due = calls_ % calcFrequency_ == 0;
    ++calls_;
    if (!due) return;
    performCoupling(-1);
}

void ExternalCoupled::execute(label timeIndex) {
    if (!initialised_ || timeIndex >= lastTrigger_ + calcFrequency_) performCoupling(timeIndex);
}

void ExternalCoupled::performCoupling(label timeIndex) {
    if (!initialised_) writeGeometry();
    if (initByExternal_ && !initialised_) {
        // The external program provides the first values (OpenFOAM removes
        // the lock file and waits for it first here too).
        removeLock();
        waitForLock();
        readData();
    }
    initialised_ = true;
    writeData();
    removeLock();
    waitForLock();
    removeFiles(".out", "master");
    readData();
    lastTrigger_ = timeIndex;
}

void ExternalCoupled::end() {
    removeFiles(".out", "master");
    removeFiles(".in", "slave");
    std::ofstream(lockFile()) << "status=done\n";
    if (logOn_) log_ << "externalCoupled: lock file status=done\n";
}

}  // namespace vela::solvers
