// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// mapFields: the listed fields mapped onto the mesh of another region of the
// case (constant/<mapRegion>/polyMesh), written to <time>/<mapRegion>/.
#include <algorithm>
#include <array>
#include <filesystem>
#include <map>
#include <ostream>
#include <set>
#include <stdexcept>
#include <type_traits>

#include "types.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/mesh_to_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/shared_points.hpp"
#include "vela/parallel/split_ami.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vtp_surface.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

// Decomposed runs: every processor's part of the mesh gathered as one
// (disconnected) mesh: the cells in rank order; internal faces first, then
// the faces of each non-processor patch in rank order (the patches keep
// their indices), then every processor-patch face in one last patch (each
// side owned by its own cell). The geometry is each processor's own.
// Collective.
void gatherMesh(const PolyMesh& m, const MeshGeometry& g, PolyMesh& out, MeshGeometry& go) {
    label nPatches = 0;  // non-processor patches (the same list on every processor)
    while (nPatches < static_cast<label>(m.patches.size()) &&
           m.patches[static_cast<std::size_t>(nPatches)].type != "processor")
        ++nPatches;
    std::vector<label> head{m.nCells, m.nPoints(), m.nFaces(), m.nInternalFaces()};
    for (label p = 0; p < nPatches; ++p) head.push_back(m.patches[static_cast<std::size_t>(p)].size);
    const std::vector<label> heads = parallel::allGathervOf(head);
    const std::size_t hs = head.size();
    const int nr = parallel::nRanks();
    std::vector<label> sizes(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) sizes[static_cast<std::size_t>(f)] = m.faceSize(f);
    const std::vector<Vec3> points = parallel::allGathervOf(m.points);
    const std::vector<label> faceSizes = parallel::allGathervOf(sizes);
    const std::vector<label> verts = parallel::allGathervOf(m.faceVertices);
    const std::vector<label> owner = parallel::allGathervOf(m.owner);
    const std::vector<label> neighbour = parallel::allGathervOf(m.neighbour);
    const std::vector<Vec3> fc = parallel::allGathervOf(g.faceCentres), fa = parallel::allGathervOf(g.faceAreas);
    go.cellCentres = parallel::allGathervOf(g.cellCentres);
    go.cellVolumes = parallel::allGathervOf(g.cellVolumes);
    // Per rank: first cell, point, face, internal face and vertex.
    std::vector<std::size_t> c0(nr + 1, 0), p0(c0), f0(c0), i0(c0), v0(c0);
    for (int r = 0; r < nr; ++r) {
        const label* h = &heads[hs * static_cast<std::size_t>(r)];
        c0[r + 1] = c0[r] + static_cast<std::size_t>(h[0]);
        p0[r + 1] = p0[r] + static_cast<std::size_t>(h[1]);
        f0[r + 1] = f0[r] + static_cast<std::size_t>(h[2]);
        i0[r + 1] = i0[r] + static_cast<std::size_t>(h[3]);
        std::size_t nv = 0;
        for (std::size_t f = f0[r]; f < f0[r + 1]; ++f) nv += static_cast<std::size_t>(faceSizes[f]);
        v0[r + 1] = v0[r] + nv;
    }
    std::vector<std::size_t> vStart(f0[nr] + 1, 0);  // gathered face -> first vertex
    for (std::size_t f = 0; f < f0[nr]; ++f) vStart[f + 1] = vStart[f] + static_cast<std::size_t>(faceSizes[f]);
    out = PolyMesh{};
    out.points = points;
    out.nCells = static_cast<label>(c0[nr]);
    out.faceOffsets.push_back(0);
    auto addFace = [&](int r, std::size_t f) {  // f: gathered face index of rank r
        for (std::size_t k = vStart[f]; k < vStart[f + 1]; ++k)
            out.faceVertices.push_back(verts[k] + static_cast<label>(p0[r]));
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        out.owner.push_back(owner[f] + static_cast<label>(c0[r]));
        go.faceCentres.push_back(fc[f]);
        go.faceAreas.push_back(fa[f]);
    };
    for (int r = 0; r < nr; ++r) {
        for (std::size_t i = 0; i < i0[r + 1] - i0[r]; ++i) {
            addFace(r, f0[r] + i);
            out.neighbour.push_back(neighbour[i0[r] + i] + static_cast<label>(c0[r]));
        }
    }
    for (label p = 0; p < nPatches; ++p) {
        Patch q = m.patches[static_cast<std::size_t>(p)];
        q.start = out.nFaces();
        for (int r = 0; r < nr; ++r) {
            const label* h = &heads[hs * static_cast<std::size_t>(r)];
            label start = h[3];
            for (label k = 0; k < p; ++k) start += h[4 + k];
            for (label k = 0; k < h[4 + p]; ++k) addFace(r, f0[r] + static_cast<std::size_t>(start + k));
        }
        q.size = out.nFaces() - q.start;
        out.patches.push_back(std::move(q));
    }
    Patch proc;
    proc.name = "processorFaces";
    proc.type = "processor";
    proc.start = out.nFaces();
    for (int r = 0; r < nr; ++r) {
        const label* h = &heads[hs * static_cast<std::size_t>(r)];
        label start = h[3];
        for (label k = 0; k < nPatches; ++k) start += h[4 + k];
        for (label f = start; f < h[2]; ++f) addFace(r, f0[r] + static_cast<std::size_t>(f));
    }
    proc.size = out.nFaces() - proc.start;
    out.patches.push_back(std::move(proc));
}

}  // namespace

MapFields::MapFields(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    region_ = dict.get<std::string>("mapRegion");
    const std::string method = dict.get<std::string>("mapMethod");
    if (method != "cellVolumeWeight" && method != "correctedCellVolumeWeight") {
        io::refuse("functionObjects", dict.path() + ": mapFields mapMethod " + method +
                                          " (only cellVolumeWeight and correctedCellVolumeWeight; OpenFOAM v1912's "
                                          "mapNearest crashes and direct needs identical meshes)");
    }
    corrected_ = method == "correctedCellVolumeWeight";
    std::string patchMethod = "faceAreaWeightAMI";
    dict.readIfPresent("patchMapMethod", patchMethod);
    if (patchMethod != "faceAreaWeightAMI") {
        io::refuse("functionObjects",
                   dict.path() + ": mapFields patchMapMethod " + patchMethod + " (only faceAreaWeightAMI)");
    }
    // consistent no: patchMap pairs a patch here with a patch of the mapped
    // region; cuttingPatches of the region take their cells' values.
    const bool consistent = dict.get<bool>("consistent");
    std::map<std::string, std::string> patchMap;  // region patch -> patch here
    std::set<std::string> cutting;
    if (!consistent) {
        const auto pm = dict.get<std::vector<std::string>>("patchMap");
        if (pm.size() % 2 != 0) throw std::runtime_error(dict.path() + "/patchMap: an odd number of patch names");
        for (std::size_t i = 0; i < pm.size(); i += 2) patchMap[pm[i + 1]] = pm[i];
        for (const std::string& c : dict.get<std::vector<std::string>>("cuttingPatches")) cutting.insert(c);
    }
    fields_ = dict.get<std::vector<std::string>>("fields");
    for (const std::string& f : fields_)
        if (f.find_first_of("\"*.()|[]") != std::string::npos)
            io::refuse("functionObjects", dict.path() + ": mapFields field patterns (" + f + ")");

    std::ostream& log = host.log();
    if (log_) log << name_ << ":\n    Reading mesh " << region_ << "\n";
    // OpenFOAM v1912 reads the region's schemes and solution settings and
    // drops the function object (with a warning) without them.
    for (const std::string& file : std::array<std::string, 2>{"fvSchemes", "fvSolution"}) {
        const std::string path = host.caseRef().dir() + "/system/" + region_ + "/" + file;
        if (!fs::exists(path)) {
            throw std::runtime_error(dict.path() + ": mapFields needs " + path +
                                     " (OpenFOAM v1912 drops the function object without it)");
        }
    }
    // Decomposed runs: this processor's part of the region's (decomposed)
    // mesh, mapped from the whole of this mesh (gathered on every
    // processor), as OpenFOAM v1912's decomposed run.
    io::MeshExtras extras;
    targetMesh_ = io::readPolyMesh(host.caseRef().dataDir() + "/constant/" + region_ + "/polyMesh", &extras);
    tgtProc_ = parallel::processorPatches(targetMesh_, extras);
    const PolyMesh& tgt = targetMesh_;
    tgtCells_ = tgt.nCells;
    const bool par = parallel::nRanks() > 1;
    MeshGeometry gs = computeGeometry(host.polyMesh());
    PolyMesh gathered;
    if (par) {
        MeshGeometry gg;
        gatherMesh(host.polyMesh(), gs, gathered, gg);
        gs = std::move(gg);
    }
    const PolyMesh& src = par ? gathered : host.polyMesh();
    const MeshGeometry gt = computeGeometry(tgt);
    if (log_) {
        log << "    Creating mesh to mesh interpolation\nCreating mesh-to-mesh addressing for " << region_
            << " and region0 regions using " << method << "\n";
    }
    // Each cell of the mapped region from the cells of this mesh it overlaps.
    cells_ = cellOverlapVolumes(tgt, gt, src, gs);
    // The region with the mapped fields for the function objects after this
    // one (v2412 stores them in the region's registry; decomposed runs:
    // this processor's part, coupled across its processor patches).
    if (!host.mappedRegions.count(region_)) {
        auto mr = std::make_shared<MappedRegion>();
        mr->polyMesh = std::make_unique<PolyMesh>(targetMesh_);
        if (par) {
            const MeshGeometry g = computeGeometry(*mr->polyMesh);
            Couplings cp = buildCouplings(*mr->polyMesh, g, std::vector<char>(mr->polyMesh->patches.size(), 0));
            const label haloOffset = parallel::addProcessorCouplings(cp, *mr->polyMesh, g, tgtProc_);
            mr->mesh = std::make_unique<FvMesh>(*mr->polyMesh, std::move(cp));
            mr->ctx = std::make_unique<fv::FvContext>(*mr->mesh);
            if (!tgtProc_.empty())
                mr->ctx->setProcessorHalo(
                    std::make_shared<const parallel::ProcessorHalo>(
                        tgtProc_, parallel::processorFaceCells(*mr->polyMesh, tgtProc_), mr->polyMesh->nCells),
                    haloOffset);
        } else {
            mr->mesh = std::make_unique<FvMesh>(*mr->polyMesh);
            mr->ctx = std::make_unique<fv::FvContext>(*mr->mesh);
        }
        mr->schemes = std::make_unique<fv::FvSchemes>(mr->schemesDict);
        RegionHost::Region r;
        r.name = region_;
        r.mesh = mr->polyMesh.get();
        r.context = mr->ctx.get();
        r.schemes = mr->schemes.get();
        MappedRegion* raw = mr.get();
        r.scalar = [raw](const std::string& n) -> const fv::volScalarField* {
            const auto it = raw->scalars.find(n);
            return it == raw->scalars.end() ? nullptr : it->second.get();
        };
        r.vector = [raw](const std::string& n) -> const fv::volVectorField* {
            const auto it = raw->vectors.find(n);
            return it == raw->vectors.end() ? nullptr : it->second.get();
        };
        mr->host = std::make_unique<RegionHost>(host, std::move(r));
        host.mappedRegions[region_] = mr;
    }
    mapped_ = host.mappedRegions.count(region_) ? host.mappedRegions[region_] : nullptr;
    if (corrected_) {
        for (const Vec3& c : gs.cellCentres)
            srcCentres_.insert(srcCentres_.end(), {double(c.x), double(c.y), double(c.z)});
    }
    double total = 0;
    for (double v : cells_.amounts) total += v;
    if (par) total = double(parallel::sum(scalar(total)));
    if (log_) log << "    Overlap volume: " << host.num(total) << "\n";

    // Each patch of the mapped region from the patch of the same name here.
    for (const Patch& pt : tgt.patches) {
        PatchMap pm;
        pm.name = pt.name;
        pm.size = pt.size;
        pm.start = pt.start;
        pm.empty = pt.type == "empty";
        if (pt.type == "processor") {  // the mapped values of the neighbour cells
            pm.processor = true;
            patches_.push_back(std::move(pm));
            continue;
        }
        if (isCoupledPatchType(pt.type) || pt.type == "processorCyclic") {
            io::refuse("functionObjects", dict.path() + ": mapFields onto the coupled patch " + pt.name);
        }
        std::string from = pt.name;
        if (!consistent) {
            const auto m = patchMap.find(pt.name);
            if (m != patchMap.end()) {
                from = m->second;
            } else if (cutting.count(pt.name) && !pm.empty) {
                pm.cutting = true;
                patches_.push_back(std::move(pm));
                continue;
            } else if (pm.empty) {
                patches_.push_back(std::move(pm));
                continue;
            } else {
                io::refuse(
                    "functionObjects",
                    dict.path() + ": mapFields: patch " + pt.name + " of region " + region_ +
                        " is in neither patchMap nor cuttingPatches (OpenFOAM v1912 writes uninitialised values)");
            }
        }
        const auto it =
            std::find_if(src.patches.begin(), src.patches.end(), [&](const Patch& p) { return p.name == from; });
        if (it == src.patches.end()) {
            throw std::runtime_error(dict.path() + ": mapFields: patch " + from + " is not a patch of this mesh" +
                                     (consistent ? " (consistent mapping needs the same patches)" : ""));
        }
        if (!pm.empty && isCoupledPatchType(it->type)) {
            io::refuse("functionObjects", dict.path() + ": mapFields from the coupled patch " + pt.name);
        }
        const long long nTgtFaces = par ? parallel::sum(static_cast<long long>(pt.size)) : pt.size;
        if (log_) {
            log << "Creating AMI between source patch " << pt.name << " and target patch " << from
                << " using faceAreaWeightAMI\n    AMI: Creating addressing and weights between " << nTgtFaces
                << " source faces and " << it->size << " target faces\n";
        }
        pm.overlaps = patchOverlapAreas(tgt, gt, pt, src, gs, *it);
        // faceAreaWeightAMI weights: overlap area over the face area, on
        // both sides (logged as sum(weights) per face).
        std::vector<double> tgtSum(static_cast<std::size_t>(it->size), 0.0);
        double mn = 1e300, mx = -1e300, sum = 0;
        for (label i = 0; i < pt.size; ++i) {
            const double a = double(mag(gt.faceAreas[pt.start + i]));
            double s = 0;
            for (label k = pm.overlaps.offsets[i]; k < pm.overlaps.offsets[i + 1]; ++k) {
                const label j = pm.overlaps.items[k];
                tgtSum[static_cast<std::size_t>(j)] +=
                    pm.overlaps.amounts[k] / double(mag(gs.faceAreas[it->start + j]));
                pm.overlaps.amounts[k] /= a;
                s += pm.overlaps.amounts[k];
            }
            mn = std::min(mn, s);
            mx = std::max(mx, s);
            sum += s;
        }
        if (par) {
            mn = double(parallel::min(scalar(mn)));
            mx = double(parallel::max(scalar(mx)));
            sum = double(parallel::sum(scalar(sum)));
            std::vector<scalar> t(tgtSum.begin(), tgtSum.end());
            parallel::sum(t.data(), static_cast<int>(t.size()));
            tgtSum.assign(t.begin(), t.end());
        }
        if (log_ && nTgtFaces > 0 && it->size > 0) {
            log << "    AMI: Patch source sum(weights) min:" << host.num(mn) << " max:" << host.num(mx)
                << " average:" << host.num(sum / double(nTgtFaces)) << "\n";
            const auto [tmn, tmx] = std::minmax_element(tgtSum.begin(), tgtSum.end());
            double tsum = 0;
            for (double v : tgtSum) tsum += v;
            log << "    AMI: Patch target sum(weights) min:" << host.num(*tmn) << " max:" << host.num(*tmx)
                << " average:" << host.num(tsum / double(tgtSum.size())) << "\n";
        }
        pm.sourcePatch = static_cast<label>(it - src.patches.begin());
        patches_.push_back(std::move(pm));
    }
}

template <class T>
io::FieldData MapFields::map(const fv::VolField<T>& f, int nc) const {
    const fv::FvContext& ctx = f.context();
    const bool par = parallel::nRanks() > 1;
    std::vector<T> in = f.internalToHost();
    const std::vector<T> bnd = f.boundaryToHost();
    const label nInt = ctx.mesh().nInternalFaces();
    if (par) in = parallel::allGathervOf(in);  // the gathered mesh's cells
    auto comps = [](const T& x, double* out) {
        if constexpr (std::is_same_v<T, Vec3>) {
            out[0] = x.x;
            out[1] = x.y;
            out[2] = x.z;
        } else {
            out[0] = double(x);
        }
    };
    io::FieldData d;
    d.name = f.name();
    d.className = nc == 1 ? "volScalarField" : "volVectorField";
    d.nComponents = nc;
    d.dimensions = dimensionsOf(f.name());
    d.internalUniform = false;
    d.internal.assign(static_cast<std::size_t>(tgtCells_) * nc, 0.0);
    // correctedCellVolumeWeight: each overlap takes the source value
    // extrapolated with its gradient to the overlap centroid.
    std::vector<GradType<T>> grad;
    if (corrected_) {
        grad = fv::fvc::grad(f, host_.schemes().grad("grad(" + f.name() + ")")).internalToHost();
        if (par) grad = parallel::allGathervOf(grad);
    }
    double x[3];
    for (label c = 0; c < tgtCells_; ++c) {
        // OpenFOAM's meshToMesh: weights normalised by their sum first, then
        // the weighted values summed (exact for a single overlap).
        double vs = 0, acc[3] = {0, 0, 0};
        for (label k = cells_.offsets[c]; k < cells_.offsets[c + 1]; ++k) vs += cells_.amounts[k];
        for (label k = cells_.offsets[c]; k < cells_.offsets[c + 1]; ++k) {
            const std::size_t j = static_cast<std::size_t>(cells_.items[k]);
            comps(in[j], x);
            if (corrected_) {
                double dx[3];
                for (int i = 0; i < 3; ++i) dx[i] = cells_.centroids[3 * std::size_t(k) + i] - srcCentres_[3 * j + i];
                const auto& G = grad[j];
                if constexpr (std::is_same_v<T, Vec3>) {
                    // grad(U) & dx, as OpenFOAM v1912 (not dx & grad(U)).
                    x[0] += G.xx * dx[0] + G.xy * dx[1] + G.xz * dx[2];
                    x[1] += G.yx * dx[0] + G.yy * dx[1] + G.yz * dx[2];
                    x[2] += G.zx * dx[0] + G.zy * dx[1] + G.zz * dx[2];
                } else {
                    x[0] += dx[0] * G.x + dx[1] * G.y + dx[2] * G.z;
                }
            }
            const double w = cells_.amounts[k] / vs;
            for (int j = 0; j < nc; ++j) acc[j] += w * x[j];
        }
        if (vs > 0)
            for (int j = 0; j < nc; ++j) d.internal[static_cast<std::size_t>(c) * nc + j] = acc[j];
    }
    // Processor patches: the mapped values of the cells across them.
    std::vector<Vec3> across;
    if (!tgtProc_.empty()) {
        std::vector<Vec3> own;
        for (const parallel::ProcessorPatch& pp : tgtProc_) {
            for (label i = 0; i < pp.size; ++i) {
                const std::size_t c = static_cast<std::size_t>(targetMesh_.owner[pp.start + i]) * nc;
                own.push_back(Vec3{scalar(d.internal[c]), nc == 3 ? scalar(d.internal[c + 1]) : scalar(0),
                                   nc == 3 ? scalar(d.internal[c + 2]) : scalar(0)});
            }
        }
        across = parallel::exchangeFaceVectors(tgtProc_, own);
    }
    for (const PatchMap& pm : patches_) {
        io::PatchFieldData p;
        p.name = pm.name;
        if (pm.processor) {
            p.type = "processor";
            p.hasValue = true;
            p.valueUniform = false;
            const auto it = std::find_if(tgtProc_.begin(), tgtProc_.end(),
                                         [&](const parallel::ProcessorPatch& q) { return q.start == pm.start; });
            for (label i = 0; i < pm.size; ++i) {
                const Vec3& v = across[static_cast<std::size_t>(it->ghostStart + i)];
                p.value.push_back(double(v.x));
                if (nc == 3) p.value.insert(p.value.end(), {double(v.y), double(v.z)});
            }
            d.patches.push_back(std::move(p));
            continue;
        }
        if (pm.cutting) {
            // A cutting patch: the mapped values of its cells.
            p.type = "calculated";
            p.hasValue = true;
            p.valueUniform = false;
            for (label i = 0; i < pm.size; ++i) {
                const std::size_t c = static_cast<std::size_t>(targetMesh_.owner[pm.start + i]);
                p.value.insert(p.value.end(), d.internal.begin() + c * nc, d.internal.begin() + (c + 1) * nc);
            }
            d.patches.push_back(std::move(p));
            continue;
        }
        if (pm.empty) {
            p.type = "empty";
            d.patches.push_back(std::move(p));
            continue;
        }
        p.type = "calculated";
        p.hasValue = true;
        p.valueUniform = false;
        p.value.assign(static_cast<std::size_t>(pm.size) * nc, 0.0);
        const Patch& sp = ctx.patches()[static_cast<std::size_t>(pm.sourcePatch)];
        const label b0 = sp.start - nInt;
        std::vector<T> src(bnd.begin() + b0, bnd.begin() + b0 + sp.size);
        if (par) src = parallel::allGathervOf(src);  // the gathered patch's faces
        for (label i = 0; i < pm.size; ++i) {
            for (label k = pm.overlaps.offsets[i]; k < pm.overlaps.offsets[i + 1]; ++k) {
                comps(src[static_cast<std::size_t>(pm.overlaps.items[k])], x);
                for (int j = 0; j < nc; ++j)
                    p.value[static_cast<std::size_t>(i) * nc + j] += pm.overlaps.amounts[k] * x[j];
            }
        }
        d.patches.push_back(std::move(p));
    }
    return d;
}

void MapFields::run(bool doWrite) {
    std::ostream& log = host_.log();
    if (log_) log << "mapFields " << name_ << (doWrite ? " write:\n" : " execute:\n");
    std::vector<std::string> done;
    for (const std::string& name : fields_) {
        io::FieldData d;
        if (const fv::volScalarField* s = scalarField(name)) {
            d = map(*s, 1);
        } else if (const fv::volVectorField* v = vectorField(name)) {
            d = map(*v, 3);
        } else {
            continue;
        }
        done.push_back(name);
        if (mapped_) {
            if (scalarField(name))
                mapped_->scalars[name] =
                    std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(*mapped_->ctx, d));
            else
                mapped_->vectors[name] =
                    std::make_unique<fv::volVectorField>(solvers::makeVolField<Vec3>(*mapped_->ctx, d));
        }
        if (doWrite && host_.writeTime()) {
            const io::Case& c = host_.caseRef();
            const fs::path dir = fs::path(c.dataDir()) / host_.timeName() / region_;
            std::error_code ec;
            fs::create_directories(dir, ec);
            io::writeField((dir / d.name).string(), d, host_.timeName() + "/" + region_, c.control().writeOptions());
        }
    }
    if (log_) {
        for (const std::string& n : done) log << "    " << n << (doWrite ? ": written" : ": interpolated");
        log << "\n";
    }
}

}  // namespace vela::functionObjects

// ============================================================== AMIWeights

namespace vela::functionObjects {

AMIWeights::AMIWeights(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    writeFields_ = dict.getOrDefault<bool>("writeFields", false);
    // OpenFOAM writeFile entries: the table can be switched off; the time
    // column is the user time either way outside the engine solvers.
    writeToFile_ = dict.getOrDefault<bool>("writeToFile", true);
    if (!dict.getOrDefault<bool>("useUserTime", true) && host.timeToUserTime(1) != 1)
        io::refuse("functionObjects", dict.path() + ": AMIWeights useUserTime false in a run with a user time");
    if (writeFields_ && !io::v2412Dialect())
        io::refuse("functionObjects", dict.path() + ": AMIWeights writeFields yes (v1912's weight-sum VTK files)");
    const PolyMesh& m = host.polyMesh();
    for (std::size_t i = 0; i < m.patches.size(); ++i) {
        const Patch& p = m.patches[i];
        if (p.type == "cyclicACMI" || p.type == "cyclicPeriodicAMI") {
            io::refuse("functionObjects", dict.path() + ": AMIWeights with the " + p.type + " patch " + p.name);
        }
        if (p.type != "cyclicAMI") continue;
        // The owner side of each pair (the lower patch index), as OpenFOAM.
        for (std::size_t j = 0; j < m.patches.size(); ++j)
            if (m.patches[j].name == p.coupling.neighbourPatch && j > i)
                pairs_.push_back({static_cast<label>(i), static_cast<label>(j)});
    }
}

void AMIWeights::writeWeightField(label patch, const std::vector<double>& weightSum, const std::string& side) const {
    // v2412 AMIWeights::writeWeightField: the patch's local points (in
    // order of first use by its faces) and faces, the sums as cell data.
    // Decomposed (PatchTools::gatherAndMerge with globalMeshData::
    // mergePoints): each processor's patch points numbered in turn
    // (globalPPoints); a point shared with other processors is kept once,
    // on the copy of its lowest processor if that copy is on the patch,
    // else on the copy of lowest such number; the kept points in processor
    // order, each processor's in its patch order; the faces in processor
    // order. `weightSum` holds every processor's faces (processor order).
    const PolyMesh& m = host_.polyMesh();
    const Patch& pp = m.patches[static_cast<std::size_t>(patch)];
    std::vector<label> local(static_cast<std::size_t>(m.nPoints()), -1);
    std::vector<label> meshPoints;
    std::vector<label> conn, offsets;
    for (label f = pp.start; f < pp.start + pp.size; ++f) {
        for (const label* q = m.face(f); q != m.face(f) + m.faceSize(f); ++q) {
            label& l = local[static_cast<std::size_t>(*q)];
            if (l < 0) {
                l = static_cast<label>(meshPoints.size());
                meshPoints.push_back(*q);
            }
            conn.push_back(l);
        }
        offsets.push_back(static_cast<label>(conn.size()));
    }
    std::vector<Vec3> pts;
    if (parallel::nRanks() > 1) {
        const auto sz = [](long long i) { return static_cast<std::size_t>(i); };
        const parallel::SharedPoints shared(m, parallel::processorPatches(m, host_.caseRef().meshExtras()));
        std::map<label, long long> gidOf;
        for (std::size_t k = 0; k < shared.points().size(); ++k) gidOf[shared.points()[k]] = shared.gids()[k];
        const int me = parallel::myRank();
        const std::vector<long long> nPP = parallel::allGather(static_cast<long long>(meshPoints.size()));
        long long ppOffset = 0;
        for (int r = 0; r < me; ++r) ppOffset += nPP[sz(r)];
        // Copies on the patch: (gid, global patch point, copy of the lowest processor).
        std::vector<long long> mine;
        for (std::size_t l = 0; l < meshPoints.size(); ++l) {
            const auto it = gidOf.find(meshPoints[l]);
            if (it == gidOf.end()) continue;
            const long long self = (static_cast<long long>(me) << 32) + meshPoints[l];
            mine.insert(mine.end(), {it->second, ppOffset + static_cast<long long>(l), self == it->second ? 1 : 0});
        }
        const std::vector<long long> all = parallel::allGathervOf(mine);
        std::map<long long, long long> masterOf;  // gid -> global patch point of the kept copy
        std::map<long long, bool> fromLowest;
        for (std::size_t k = 0; k + 2 < all.size(); k += 3) {
            const long long gid = all[k], g = all[k + 1];
            const bool lowest = all[k + 2] != 0;
            auto it = masterOf.find(gid);
            if (it == masterOf.end()) {
                masterOf[gid] = g;
                fromLowest[gid] = lowest;
            } else if (!fromLowest[gid] && (lowest || g < it->second)) {
                it->second = g;
                fromLowest[gid] = lowest;
            }
        }
        // Kept points of this processor, numbered after the earlier ones'.
        std::vector<char> kept(meshPoints.size(), 1);
        for (std::size_t l = 0; l < meshPoints.size(); ++l) {
            const auto it = gidOf.find(meshPoints[l]);
            if (it != gidOf.end()) kept[l] = masterOf[it->second] == ppOffset + static_cast<long long>(l);
        }
        long long nKept = 0;
        for (char c : kept) nKept += c;
        const std::vector<long long> nK = parallel::allGather(nKept);
        long long kOffset = 0;
        for (int r = 0; r < me; ++r) kOffset += nK[sz(r)];
        std::vector<long long> unique(meshPoints.size(), -1);
        std::vector<long long> keptMap;  // (global patch point, unique index) of shared kept points
        std::vector<double> keptXYZ;
        long long n = kOffset;
        for (std::size_t l = 0; l < meshPoints.size(); ++l) {
            if (!kept[l]) continue;
            unique[l] = n;
            if (gidOf.count(meshPoints[l])) keptMap.insert(keptMap.end(), {ppOffset + static_cast<long long>(l), n});
            const Vec3& x = m.points[static_cast<std::size_t>(meshPoints[l])];
            keptXYZ.insert(keptXYZ.end(),
                           {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
            ++n;
        }
        const std::vector<long long> allKept = parallel::allGathervOf(keptMap);
        std::map<long long, long long> uniqueOfMaster;
        for (std::size_t k = 0; k + 1 < allKept.size(); k += 2) uniqueOfMaster[allKept[k]] = allKept[k + 1];
        for (std::size_t l = 0; l < meshPoints.size(); ++l)
            if (unique[l] < 0) unique[l] = uniqueOfMaster.at(masterOf.at(gidOf.at(meshPoints[l])));
        std::vector<long long> gconn;
        for (label q : conn) gconn.push_back(unique[static_cast<std::size_t>(q)]);
        std::vector<long long> sizes;
        for (std::size_t i = 0; i < offsets.size(); ++i) sizes.push_back(offsets[i] - (i ? offsets[i - 1] : 0));
        const std::vector<long long> allConn = parallel::allGathervOf(gconn);
        const std::vector<long long> allSizes = parallel::allGathervOf(sizes);
        const std::vector<double> allXYZ = parallel::allGathervOf(keptXYZ);
        if (!parallel::master()) return;
        conn.assign(allConn.begin(), allConn.end());
        offsets.clear();
        label at = 0;
        for (long long k : allSizes) offsets.push_back(at += static_cast<label>(k));
        for (std::size_t k = 0; k + 2 < allXYZ.size(); k += 3)
            pts.push_back(Vec3{static_cast<scalar>(allXYZ[k]), static_cast<scalar>(allXYZ[k + 1]),
                               static_cast<scalar>(allXYZ[k + 2])});
    } else {
        for (label q : meshPoints) pts.push_back(m.points[static_cast<std::size_t>(q)]);
    }
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / host_.timeName();
    fs::create_directories(dir);
    writeVtp(dir / (pp.name + "_" + side + ".vtp"), host_.timeName(), host_.time(),
             host_.caseRef().control().writePrecision, false, pts, conn, offsets, false,
             {VtpArray{"weightsSum", 1, weightSum}}, 4);
}

void AMIWeights::write() {
    const PolyMesh& m = host_.polyMesh();
    const MeshGeometry g = computeGeometry(m);
    if (!file_ && writeToFile_) {
        file_ = &file("AMIWeights");
        file_->header("AMI");
        // Decomposed runs add whether the pair is distributed (split
        // between processors), as OpenFOAM v1912.
        std::vector<std::string> cols{"Patch", "nbr_patch"};
        if (parallel::nRanks() > 1) cols.push_back("distributed");
        const std::vector<std::string> stats{"src_min_weight",     "src_max_weight",     "src_average_weight",
                                             "src_min_neighbours", "src_max_neighbours", "src_average_neighbours",
                                             "tgt_min_weight",     "tgt_max_weight",     "tgt_average_weight",
                                             "tgt_min_neighbours", "tgt_max_neighbours", "tgt_average_neighbours"};
        cols.insert(cols.end(), stats.begin(), stats.end());
        file_->columns(cols);
    }
    std::ostream& log = host_.log();
    if (log_) log << "AMIWeights " << name_ << " write:\n";
    for (const auto& [a, b] : pairs_) {
        // Decomposed runs: the statistics of the whole pair (both halves
        // gathered from every processor), as OpenFOAM v1912.
        AmiFaceStats st[2];
        bool distributed = false;
        if (parallel::nRanks() > 1) {
            const label na = m.patches[static_cast<std::size_t>(a)].size,
                        nb = m.patches[static_cast<std::size_t>(b)].size;
            const long long ga = parallel::sum(static_cast<long long>(na));
            const long long gb = parallel::sum(static_cast<long long>(nb));
            distributed = !parallel::any(ga + gb > 0 && na == ga && nb == gb);
            const parallel::GatheredAmiPair pair = parallel::gatherAmiPair(m, g, a, b);
            st[0] = amiFaceStats(pair.mesh, pair.geometry, 0);
            st[1] = amiFaceStats(pair.mesh, pair.geometry, 1);
            if (writeFields_) {
                writeWeightField(a, st[0].weightSum, "src");
                writeWeightField(b, st[1].weightSum, "tgt");
            }
        } else {
            st[0] = amiFaceStats(m, g, a);
            st[1] = amiFaceStats(m, g, b);
            if (writeFields_) {
                writeWeightField(a, st[0].weightSum, "src");
                writeWeightField(b, st[1].weightSum, "tgt");
            }
        }
        struct Summary {
            double wMin, wMax, wAve, nAve;
            label nMin, nMax;
        } s[2];
        for (int k = 0; k < 2; ++k) {
            const auto& w = st[k].weightSum;
            const auto& n = st[k].nNeighbours;
            s[k] = {0, 0, 0, 0, 0, 0};
            if (w.empty()) continue;
            s[k].wMin = *std::min_element(w.begin(), w.end());
            s[k].wMax = *std::max_element(w.begin(), w.end());
            s[k].nMin = *std::min_element(n.begin(), n.end());
            s[k].nMax = *std::max_element(n.begin(), n.end());
            double sw = 0, sn = 0;
            for (std::size_t i = 0; i < w.size(); ++i) {
                sw += w[i];
                sn += double(n[i]);
            }
            s[k].wAve = sw / double(w.size());
            s[k].nAve = sn / double(w.size());
        }
        const std::string& pa = m.patches[static_cast<std::size_t>(a)].name;
        const std::string& pb = m.patches[static_cast<std::size_t>(b)].name;
        if (file_) {
            std::ostream& os = file_->os();
            os << host_.timeName() << "\t" << pa << "\t" << pb;
            if (parallel::nRanks() > 1) os << "\t" << (distributed ? "true" : "false");
            for (int k = 0; k < 2; ++k) {
                os << "\t" << file_->fmt(s[k].wMin) << "\t" << file_->fmt(s[k].wMax) << "\t" << file_->fmt(s[k].wAve)
                   << "\t" << s[k].nMin << "\t" << s[k].nMax << "\t" << file_->fmt(s[k].nAve);
            }
            // (v2606 ends the row with the last value; v1912 and v2412 with
            // a tab.)
            if (io::esiVersion() < 2606 || io::foundationDialect()) os << "\t";
            os << std::endl;
        }
        if (log_) {
            auto cell = [](const std::string& v) {
                std::string c = v.size() < 21 ? std::string(21 - v.size(), ' ') + v : v;
                return c + " |";
            };
            auto row = [&](const std::string& label, double x0, double x1) {
                std::string l = "        " + label;
                l.resize(21, ' ');
                log << l << "|" << cell(host_.num(x0)) << cell(host_.num(x1)) << " \n";
            };
            log << "    Patches: \n        Source: " << pa << "\n        Target: " << pb << "\n";
            if (parallel::nRanks() > 1)
                log << "        Parallel distributed: " << (distributed ? "true" : "false") << "\n";
            log << "\n";
            log << std::string(21, ' ') << "|" << cell(pa) << cell(pb) << " \n";
            row("min(weight)", s[0].wMin, s[1].wMin);
            row("max(weight)", s[0].wMax, s[1].wMax);
            row("ave(weight)", s[0].wAve, s[1].wAve);
            row("min(address)", double(s[0].nMin), double(s[1].nMin));
            row("max(address)", double(s[0].nMax), double(s[1].nMax));
            row("ave(address)", s[0].nAve, s[1].nAve);
            log << "\n";
        }
    }
}

}  // namespace vela::functionObjects
