// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// vtkWrite function object (clean-room, matched black-box to OpenFOAM v1912
// output): VTK XML unstructured grid of the cells, poly data of the patches.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <type_traits>

#include "../utilities/mesh_subset.hpp"
#include "cell_shapes.hpp"
#include "point_interpolation.hpp"
#include "types.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/topo_sources.hpp"
#include "vtk_xml.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

constexpr std::uint8_t vtkTetra = 10, vtkHexahedron = 12, vtkWedge = 13, vtkPyramid = 14, vtkPolyhedron = 42;

// The regions of one multi-region vtkWrite (OpenFOAM v2412 `regions`): the
// files each region wrote at the current time, for <case>-regions_<index>.vtm,
// and the series of those files.
struct RegionGroup {
    long long index = -1;
    struct Block {
        std::string internal;
        std::vector<std::pair<std::string, std::string>> patches;
    };
    std::map<std::string, Block> blocks;  // by region name (OpenFOAM's sorted order)
    std::vector<std::pair<std::string, std::string>> series;
};
std::map<std::string, RegionGroup>& regionGroups() {
    static std::map<std::string, RegionGroup> g;
    return g;
}

void writeRegionsVtm(const fs::path& path, const std::string& timeName, double t, const RegionGroup& g, int P) {
    std::ofstream os(path);
    os << "<?xml version='1.0'?>\n<!-- time='" << timeName
       << "' -->\n<VTKFile type='vtkMultiBlockDataSet' version='1.0' byte_order='LittleEndian' "
          "header_type='UInt64'>\n  <vtkMultiBlockDataSet>\n";
    for (const auto& [region, b] : g.blocks) {
        os << "    <Block name='" << region << "'>\n";
        if (!b.internal.empty()) os << "      <DataSet name='internal' file='" << b.internal << "' />\n";
        if (!b.patches.empty()) {
            os << "      <Block name='boundary'>\n";
            for (const auto& [n, f] : b.patches) os << "        <DataSet name='" << n << "' file='" << f << "' />\n";
            os << "      </Block>\n";
        }
        os << "    </Block>\n";
    }
    os << "  </vtkMultiBlockDataSet>\n";
    vtkxml::writeTimeValue(os, "  ", t, true, P);
    os << "</VTKFile>\n";
}

void writeSeries(const fs::path& path, const std::vector<std::pair<std::string, std::string>>& series) {
    std::ofstream os(path);
    os << "{\n  \"file-series-version\" : \"1.0\",\n  \"files\" : [\n";
    for (std::size_t i = 0; i < series.size(); ++i) {
        os << "    { \"name\" : \"" << series[i].second << "\", \"time\" : " << series[i].first << " }"
           << (i + 1 < series.size() ? "," : "") << "\n";
    }
    os << "  ]\n}\n";
}

}  // namespace

VtkWrite::VtkWrite(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    region_ = dict.getOrDefault<std::string>("vtkWriteRegion", "");
    group_ = dict.getOrDefault<std::string>("vtkWriteGroup", "");
    if (dict.getOrDefault<bool>("legacy", false))
        io::refuse("functionObjects", dict.path() + ": vtkWrite legacy format");
    // Names or regular expressions (OpenFOAM wordRes): a pattern selects
    // every registered volume field whose whole name matches it.
    fields_ = dict.get<std::vector<std::string>>("fields");
    // In a region of a multi-region case a pattern selects the fields this
    // region keeps, which are fewer than OpenFOAM registers (it also writes
    // intermediates such as K, dpdt, gh, h and thermo:alpha).
    if (!region_.empty() && std::any_of(fields_.begin(), fields_.end(), [](const std::string& f) { return isPattern(f); }))
        io::notices().approximated(dict.sourceName(), "functions/" + group_ + "/fields",
                                   group_ +
                                       " (vtkWrite of several regions): a field pattern writes the fields VelaCFD "
                                       "keeps for each region, not every field OpenFOAM registers there");
    const std::string format = dict.getOrDefault<std::string>("format", "binary");
    if (format != "ascii" && format != "binary") {
        throw std::runtime_error(dict.path() + ": vtkWrite format " + format + " (ascii or binary)");
    }
    ascii_ = format == "ascii";
    internal_ = dict.getOrDefault<bool>("internal", true);
    boundary_ = dict.getOrDefault<bool>("boundary", true);
    interpolate_ = dict.getOrDefault<bool>("interpolate", false);
    writeIds_ = dict.getOrDefault<bool>("writeIds", false);
    precision_ = dict.getOrDefault<int>("precision", host.caseRef().control().writePrecision);
    const bool decompose = dict.getOrDefault<bool>("decompose", false);

    const PolyMesh& mesh = host.polyMesh();
    if (dict.found("patches")) {
        // A region of a multi-region vtkWrite takes the patches of the
        // selection it has (OpenFOAM v2412 selects per region).
        std::vector<std::string> missing;
        patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"), false,
                                 region_.empty() ? nullptr : &missing);
        std::sort(patches_.begin(), patches_.end());
    } else {
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) patches_.push_back(static_cast<label>(i));
    }
    patches_.erase(std::remove_if(patches_.begin(), patches_.end(),
                                  [&](label i) {
                                      const std::string& t = mesh.patches[static_cast<std::size_t>(i)].type;
                                      return t == "empty" || t == "processor";
                                  }),
                   patches_.end());

    if (dict.found("selection")) makeSubset(dict.subDict("selection"));
    const PolyMesh& outMesh = sub_ ? sub_->mesh : mesh;

    // Cell shapes.
    const label nCells = outMesh.nCells;
    std::vector<std::vector<label>> cellFaces;
    if (sub_) {
        // fvMeshSubset builds the subset from the original cells' face
        // lists, renumbered: each cell keeps its original face order.
        const std::vector<std::vector<label>> orig = shapes::cellFaces(mesh);
        std::vector<label> newFace(static_cast<std::size_t>(mesh.nFaces()), -1);
        for (const auto& [f, nf] : sub_->faceBack) newFace[static_cast<std::size_t>(f)] = nf.first;
        cellFaces.resize(sub_->cellMap.size());
        for (std::size_t i = 0; i < sub_->cellMap.size(); ++i) {
            for (label f : orig[static_cast<std::size_t>(sub_->cellMap[i])])
                cellFaces[i].push_back(newFace[static_cast<std::size_t>(f)]);
        }
    } else {
        cellFaces = shapes::cellFaces(outMesh);
    }
    std::vector<label> pts;
    for (label c = 0; c < nCells; ++c) {
        const std::vector<label>& cf = cellFaces[static_cast<std::size_t>(c)];
        std::uint8_t type = 0;
        const shapes::Kind kind = shapes::shape(outMesh, c, cf, pts);
        if (kind == shapes::Kind::poly || std::find(pts.begin(), pts.end(), label(-1)) != pts.end()) {
            // Polyhedra (and degenerate hexahedra, v1912's wedges and
            // tetWedges) as VTK face streams: the sorted unique points,
            // then nFaces and each face's size and points (as stored for
            // the owner, reversed for the neighbour).
            if (decompose) {
                io::refuse("functionObjects",
                           dict.path() + ": vtkWrite decompose of polyhedral cells (cell " + std::to_string(c) + ")");
            }
            if (parallel::nRanks() > 1) {
                io::refuse("functionObjects", dict.path() + ": vtkWrite of polyhedral cells in a decomposed run");
            }
            if (faceOffsets_.empty()) faceOffsets_.assign(static_cast<std::size_t>(nCells), -1);
            std::vector<label> uniq;
            faces_.push_back(static_cast<std::int32_t>(cf.size()));
            for (label f : cf) {
                const label* fp = outMesh.face(f);
                const label n = outMesh.faceSize(f);
                faces_.push_back(static_cast<std::int32_t>(n));
                const bool own = outMesh.owner[static_cast<std::size_t>(f)] == c;
                for (label i = 0; i < n; ++i) faces_.push_back(static_cast<std::int32_t>(own ? fp[i] : fp[n - 1 - i]));
                uniq.insert(uniq.end(), fp, fp + n);
            }
            std::sort(uniq.begin(), uniq.end());
            uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
            for (label p : uniq) conn_.push_back(static_cast<std::int32_t>(p));
            offsets_.push_back(static_cast<std::int32_t>(conn_.size()));
            types_.push_back(vtkPolyhedron);
            faceOffsets_[static_cast<std::size_t>(c)] = static_cast<std::int32_t>(faces_.size());
            continue;
        }
        switch (kind) {
            case shapes::Kind::hex:
                type = vtkHexahedron;
                break;
            case shapes::Kind::prism:
                type = vtkWedge;
                break;
            case shapes::Kind::pyramid:
                type = vtkPyramid;
                break;
            case shapes::Kind::tet:
                type = vtkTetra;
                break;
            case shapes::Kind::poly:
                break;  // handled above
        }
        for (label p : pts) conn_.push_back(static_cast<std::int32_t>(p));
        offsets_.push_back(static_cast<std::int32_t>(conn_.size()));
        types_.push_back(type);
    }
    if (interpolate_) cellPoint_ = std::make_unique<CellPointInterpolation>(outMesh);
}

VtkWrite::~VtkWrite() = default;

// `selection`: cells chosen by topoSet cell sources and the actions use
// (clear, then add), add, subtract, subset (intersect) and invert, as
// v1912's vtkWrite. The output is then the mesh subset (fvMeshSubset:
// cells, used points and internal faces in original order, the patches'
// kept faces, exposed faces in a last empty patch that is not written).
void VtkWrite::makeSubset(const io::Dictionary& selection) {
    if (parallel::nRanks() > 1)
        io::refuse("functionObjects", selection.path() + ": vtkWrite selection in a decomposed run");
    const PolyMesh& mesh = host_.polyMesh();
    const io::MeshExtras& extras = host_.caseRef().meshExtras();
    const MeshGeometry geo = computeGeometry(mesh);
    utilities::TopoContext tc;
    tc.mesh = &mesh;
    tc.extras = &extras;
    tc.geometry = &geo;
    tc.polyMeshDir = host_.caseRef().meshDir();
    tc.timeDir = (fs::path(host_.caseRef().dir()) / host_.timeName()).string();
    const std::size_t nc = static_cast<std::size_t>(mesh.nCells);
    std::vector<char> keep(nc, 0);
    for (const std::string& key : selection.keys()) {
        if (!selection.isDict(key)) continue;  // v1912 warns and ignores
        const io::Dictionary& d = selection.subDict(key);
        const std::string action = d.get<std::string>("action");
        if (action == "invert") {
            for (char& k : keep) k = !k;
            continue;
        }
        if (action != "use" && action != "add" && action != "subtract" && action != "subset") {
            throw std::runtime_error(d.path() + "/action: " + action + " (use, add, subtract, subset or invert)");
        }
        std::string source = d.get<std::string>("source");
        if (source.size() < 6 || source.compare(source.size() - 6, 6, "ToCell") != 0) source += "ToCell";
        if (utilities::topoSourceKind(source) != utilities::SetKind::cell)
            throw std::runtime_error(d.path() + "/source: " + source + " is not a cell source");
        const io::Dictionary& info = d.isDict("sourceInfo") ? d.subDict("sourceInfo") : d;
        std::vector<char> sel(nc, 0);
        utilities::applyTopoSource(source, info, tc, sel);
        if (action == "use") keep.assign(nc, 0);
        for (std::size_t c = 0; c < nc; ++c) {
            if (action == "subtract") {
                if (sel[c]) keep[c] = 0;
            } else if (action == "subset") {
                keep[c] = keep[c] && sel[c];
            } else if (sel[c]) {
                keep[c] = 1;
            }
        }
    }
    sub_ = std::make_unique<utilities::MeshSubset>();
    utilities::MeshSubset& sub = *sub_;
    utilities::subsetCells(mesh, keep, sub);
    std::vector<utilities::SubsetFace> exposed;
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        const bool o = keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
        const bool n = keep[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
        if (o != n) exposed.push_back({f, n});
    }
    auto& faces = sub.faces;
    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
        utilities::SubsetPatch sp;
        sp.patch = mesh.patches[q];
        if (q < extras.patches.size()) sp.info = extras.patches[q];
        sp.orig = static_cast<int>(q);
        sp.patch.start = static_cast<label>(faces.size());
        for (label i = 0; i < mesh.patches[q].size; ++i) {
            const label f = mesh.patches[q].start + i;
            if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])]) faces.push_back({f, false});
        }
        sp.patch.size = static_cast<label>(faces.size()) - sp.patch.start;
        sub.patches.push_back(sp);
    }
    utilities::SubsetPatch sp;
    sp.patch.name = "oldInternalFaces";
    sp.patch.type = "empty";
    sp.patch.start = static_cast<label>(faces.size());
    faces.insert(faces.end(), exposed.begin(), exposed.end());
    sp.patch.size = static_cast<label>(faces.size()) - sp.patch.start;
    sp.info.name = sp.patch.name;
    sp.info.type = sp.patch.type;
    sub.patches.push_back(sp);
    utilities::finishSubset(mesh, extras, sub);
}

namespace {

using namespace vtkxml;

// A piece of a file: points, cells (or polygons) and their data.
struct Piece {
    std::vector<Vec3> points;
    std::vector<std::int32_t> conn, offsets;
    std::vector<std::uint8_t> types;
    std::vector<Array> cells, pointData;
};

// Decomposed runs: the processors' pieces one after the other, in rank
// order, points not merged (as OpenFOAM v1912). Collective.
void gather(Piece& p) {
    if (parallel::nRanks() == 1) return;
    const std::vector<long long> nPts = parallel::allGather(static_cast<long long>(p.points.size()));
    const std::vector<long long> nConn = parallel::allGather(static_cast<long long>(p.conn.size()));
    long long po = 0, co = 0;
    for (int r = 0; r < parallel::myRank(); ++r) {
        po += nPts[static_cast<std::size_t>(r)];
        co += nConn[static_cast<std::size_t>(r)];
    }
    for (std::int32_t& c : p.conn) c += static_cast<std::int32_t>(po);
    for (std::int32_t& o : p.offsets) o += static_cast<std::int32_t>(co);
    p.points = parallel::allGathervOf(p.points);
    p.conn = parallel::allGathervOf(p.conn);
    p.offsets = parallel::allGathervOf(p.offsets);
    p.types = parallel::allGathervOf(p.types);
    for (Array& a : p.cells) a.values = parallel::allGathervOf(a.values);
    for (Array& a : p.pointData) a.values = parallel::allGathervOf(a.values);
}

void append(std::vector<float>& out, scalar v) { out.push_back(static_cast<float>(v)); }
void append(std::vector<float>& out, const Vec3& v) {
    out.push_back(static_cast<float>(v.x));
    out.push_back(static_cast<float>(v.y));
    out.push_back(static_cast<float>(v.z));
}

}  // namespace

void VtkWrite::write() {
    const PolyMesh& baseMesh = host_.polyMesh();
    const PolyMesh& mesh = sub_ ? sub_->mesh : baseMesh;
    const auto& pl = host_.context().patches();
    const label nIntFv = host_.context().nInternalFaces();
    // Boundary value index of face k of patch pi: the solver's (FvMesh)
    // numbering, or the subset's own boundary numbering.
    const auto bIndex = [&](label pi, label k) -> std::size_t {
        if (sub_)
            return static_cast<std::size_t>(mesh.patches[static_cast<std::size_t>(pi)].start - mesh.nInternalFaces() +
                                            k);
        return static_cast<std::size_t>(pl[static_cast<std::size_t>(pi)].start - nIntFv + k);
    };
    // Values on the subset: cells by the cell map, boundary faces from their
    // original patch face (exposed faces: the kept cell's value).
    const auto toSubset = [&](auto& cells, auto& boundary) {
        if (!sub_) return;
        const utilities::MeshSubset& sb = *sub_;
        auto c2 = cells;
        c2.resize(sb.cellMap.size());
        for (std::size_t i = 0; i < sb.cellMap.size(); ++i) c2[i] = cells[static_cast<std::size_t>(sb.cellMap[i])];
        auto b2 = boundary;
        b2.assign(sb.faces.size() - static_cast<std::size_t>(sb.nInternal),
                  typename std::remove_reference_t<decltype(cells)>::value_type{});
        const label bInt = baseMesh.nInternalFaces();
        for (std::size_t j = static_cast<std::size_t>(sb.nInternal); j < sb.faces.size(); ++j) {
            const label f = sb.faces[j].orig;
            auto& out = b2[j - static_cast<std::size_t>(sb.nInternal)];
            if (f < bInt) {
                const label o = baseMesh.owner[static_cast<std::size_t>(f)];
                const label kept = sb.faces[j].flip ? baseMesh.neighbour[static_cast<std::size_t>(f)] : o;
                out = cells[static_cast<std::size_t>(kept)];
                continue;
            }
            for (std::size_t q = 0; q < baseMesh.patches.size(); ++q) {
                const Patch& p = baseMesh.patches[q];
                if (f >= p.start && f < p.start + p.size) {
                    out = boundary[static_cast<std::size_t>(pl[q].start - nIntFv + (f - p.start))];
                    break;
                }
            }
        }
        cells = std::move(c2);
        boundary = std::move(b2);
    };
    const bool A = ascii_;
    const int P = precision_;
    fs::path casePath = fs::absolute(host_.caseRef().dir()).lexically_normal();
    if (casePath.filename().empty()) casePath = casePath.parent_path();
    const std::string caseName = casePath.filename().string();
    char idx[32];
    std::snprintf(idx, sizeof(idx), "%08lld", host_.timeIndex());
    const std::string base = caseName + "_" + idx;
    // A region of a multi-region vtkWrite: postProcessing/<group>/<region>.
    const std::string outName = group_.empty() ? name_ : group_;
    const fs::path top = fs::path(host_.caseRef().dir()) / "postProcessing" / outName;
    const fs::path dir = region_.empty() ? top : top / region_;
    const fs::path shown = region_.empty() ? fs::path("postProcessing") / name_
                                           : fs::path("postProcessing") / outName / region_;
    const bool master = parallel::master();
    if (master) fs::create_directories(dir / base);
    const std::string& tn = host_.timeName();
    const double t = host_.time();

    // Fields: scalars, then vectors, each sorted by name.
    std::vector<std::string> scalars, vectors;
    selectVolFields(fields_, scalars, vectors, "vtkWrite");
    struct Host2 {
        std::string name;
        int nc;
        std::vector<scalar> sc, sb, sp;
        std::vector<Vec3> vc, vb, vp;
    };
    std::vector<Host2> data;
    for (const std::string& f : scalars) {
        const fv::volScalarField& x = *scalarField(f);
        Host2 h{f, 1, x.internalToHost(), x.boundaryToHost(), {}, {}, {}, {}};
        toSubset(h.sc, h.sb);
        if (interpolate_ && internal_) h.sp = cellPoint_->pointValues(h.sc, h.sb);
        data.push_back(std::move(h));
    }
    for (const std::string& f : vectors) {
        const fv::volVectorField& x = *vectorField(f);
        Host2 h{f, 3, {}, {}, {}, x.internalToHost(), x.boundaryToHost(), {}};
        toSubset(h.vc, h.vb);
        if (interpolate_ && internal_) h.vp = cellPoint_->pointValues(h.vc, h.vb);
        data.push_back(std::move(h));
    }

    RegionGroup* group = region_.empty() ? nullptr : &regionGroups()[top.string()];
    // The group's first region of this time prints the heading.
    if (log_ && (!group || group->index != host_.timeIndex())) host_.log() << outName << " output Time: " << tn << "\n";
    if (group && group->index != host_.timeIndex()) {
        group->index = host_.timeIndex();
        group->blocks.clear();
    }
    std::string internalFile;
    if (internal_) {
        internalFile = base + "/internal.vtu";
        if (log_)
            host_.log() << "    Internal  : \"" << (shown / internalFile).string() << "\"\n";
        Piece piece{mesh.points, conn_, offsets_, types_, {}, {}};
        for (const Host2& h : data) {
            Array a{h.name, h.nc, {}};
            if (h.nc == 1)
                for (scalar v : h.sc) append(a.values, v);
            else
                for (const Vec3& v : h.vc) append(a.values, v);
            piece.cells.push_back(std::move(a));
            if (interpolate_) {
                Array p{h.name, h.nc, {}};
                if (h.nc == 1)
                    for (scalar v : h.sp) append(p.values, v);
                else
                    for (const Vec3& v : h.vp) append(p.values, v);
                piece.pointData.push_back(std::move(p));
            }
        }
        // Ids: the global running cell index, and in decomposed runs the processor.
        std::vector<std::int32_t> ids, procs;
        if (writeIds_) {
            const long long nc = static_cast<long long>(types_.size());
            long long first = 0;
            const std::vector<long long> counts = parallel::allGather(nc);
            for (int r = 0; r < parallel::myRank(); ++r) first += counts[static_cast<std::size_t>(r)];
            for (long long c = 0; c < nc; ++c) ids.push_back(static_cast<std::int32_t>(first + c));
            if (parallel::nRanks() > 1) {
                procs.assign(types_.size(), static_cast<std::int32_t>(parallel::myRank()));
                ids = parallel::allGathervOf(ids);
                procs = parallel::allGathervOf(procs);
            }
        }
        gather(piece);
        if (master) {
            std::ofstream os(dir / internalFile);
            os << "<?xml version='1.0'?>\n<!-- case='" << caseName << "' region='"
               << (region_.empty() ? std::string("region0") : region_) << "' time='" << tn << "' index='"
               << host_.timeIndex()
               << "' -->\n<VTKFile type='UnstructuredGrid' version='0.1' byte_order='LittleEndian' "
                  "header_type='UInt64'>\n  <UnstructuredGrid>\n";
            writeTimeValue(os, "    ", t, A, P);
            os << "    <Piece NumberOfPoints='" << piece.points.size() << "' NumberOfCells='" << piece.types.size()
               << "'>\n";
            writePoints(os, piece.points, A, P);
            os << "      <Cells>\n";
            openArray(os, "Int32", "connectivity", 1, A);
            vtkxml::writeData(os, piece.conn, A, P);
            os << "        </DataArray>\n";
            openArray(os, "Int32", "offsets", 1, A);
            vtkxml::writeData(os, piece.offsets, A, P);
            os << "        </DataArray>\n";
            openArray(os, "UInt8", "types", 1, A);
            vtkxml::writeData(os, piece.types, A, P);
            os << "        </DataArray>\n";
            if (!faces_.empty()) {
                openArray(os, "Int32", "faces", 1, A);
                vtkxml::writeData(os, faces_, A, P);
                os << "        </DataArray>\n";
                openArray(os, "Int32", "faceoffsets", 1, A);
                vtkxml::writeData(os, faceOffsets_, A, P);
                os << "        </DataArray>\n";
            }
            os << "      </Cells>\n";
            if (!procs.empty()) {
                // procID follows cellID (writeIds in decomposed runs).
                os << "      <CellData>\n";
                openArray(os, "Int32", "cellID", 1, A);
                vtkxml::writeData(os, ids, A, P);
                os << "        </DataArray>\n";
                openArray(os, "Int32", "procID", 1, A);
                vtkxml::writeData(os, procs, A, P);
                os << "        </DataArray>\n";
                for (const Array& a : piece.cells) {
                    openArray(os, "Float32", a.name, a.nc, A);
                    vtkxml::writeData(os, a.values, A, P);
                    os << "        </DataArray>\n";
                }
                os << "      </CellData>\n";
            } else {
                writeArrays(os, "CellData", piece.cells, "cellID", writeIds_ ? &ids : nullptr, A, P);
            }
            writeArrays(os, "PointData", piece.pointData, "", nullptr, A, P);
            os << "    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
        }
    }

    std::vector<std::pair<std::string, std::string>> patchFiles;
    if (boundary_) {
        if (master) fs::create_directories(dir / base / "boundary");
        for (label pi : patches_) {
            const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
            const std::string file = base + "/boundary/" + p.name + ".vtp";
            patchFiles.push_back({p.name, file});
            if (log_)
                host_.log() << "    Boundary  : \"" << (shown / file).string() << "\"\n";
            // Local points in order of first appearance.
            std::map<label, std::int32_t> local;
            std::vector<label> global;
            std::vector<std::int32_t> conn, offs;
            for (label k = 0; k < p.size; ++k) {
                const label f = p.start + k;
                const label* fp = mesh.face(f);
                for (label i = 0; i < mesh.faceSize(f); ++i) {
                    auto [it, added] = local.emplace(fp[i], static_cast<std::int32_t>(global.size()));
                    if (added) global.push_back(fp[i]);
                    conn.push_back(it->second);
                }
                offs.push_back(static_cast<std::int32_t>(conn.size()));
            }
            std::vector<Vec3> pts;
            for (label g : global) pts.push_back(mesh.points[static_cast<std::size_t>(g)]);
            std::vector<Array> cellArrays, pointArrays;
            for (const Host2& h : data) {
                Array a{h.name, h.nc, {}};
                for (label k = 0; k < p.size; ++k) {
                    const std::size_t b = bIndex(pi, k);
                    if (h.nc == 1)
                        append(a.values, h.sb[b]);
                    else
                        append(a.values, h.vb[b]);
                }
                cellArrays.push_back(std::move(a));
                if (interpolate_) {
                    // Face to point: weights 1/|x_point - Cf|.
                    std::vector<double> w(global.size(), 0.0), s(global.size(), 0.0);
                    std::vector<Vec3> v(global.size(), Vec3{});
                    for (label k = 0; k < p.size; ++k) {
                        const label f = p.start + k;
                        Vec3 cf, sf;
                        faceCentreAndArea(mesh, f, cf, sf);
                        const std::size_t b = bIndex(pi, k);
                        for (std::int32_t i = k ? offs[static_cast<std::size_t>(k - 1)] : 0;
                             i < offs[static_cast<std::size_t>(k)]; ++i) {
                            const std::size_t lp = static_cast<std::size_t>(conn[static_cast<std::size_t>(i)]);
                            const double wi = 1.0 / static_cast<double>(mag(pts[lp] - cf));
                            w[lp] += wi;
                            if (h.nc == 1)
                                s[lp] += wi * static_cast<double>(h.sb[b]);
                            else
                                v[lp] = v[lp] + static_cast<scalar>(wi) * h.vb[b];
                        }
                    }
                    Array q{h.name, h.nc, {}};
                    for (std::size_t i = 0; i < global.size(); ++i) {
                        if (h.nc == 1)
                            append(q.values, static_cast<scalar>(s[i] / w[i]));
                        else
                            append(q.values, v[i] / static_cast<scalar>(w[i]));
                    }
                    pointArrays.push_back(std::move(q));
                }
            }
            // Decomposed runs: each processor's faces with its own point
            // values (patch points are not shared between processors).
            Piece piece{std::move(pts),        std::move(conn),       std::move(offs), {},
                        std::move(cellArrays), std::move(pointArrays)};
            gather(piece);
            if (!master) continue;
            std::ofstream os(dir / file);
            os << "<?xml version='1.0'?>\n<!-- patch='" << p.name << "' time='" << tn << "' index='"
               << host_.timeIndex()
               << "' -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
                  "  <PolyData>\n";
            writeTimeValue(os, "    ", t, A, P);
            os << "    <Piece NumberOfPoints='" << piece.points.size() << "' NumberOfPolys='" << piece.offsets.size()
               << "'>\n";
            writePoints(os, piece.points, A, P);
            os << "      <Polys>\n";
            openArray(os, "Int32", "connectivity", 1, A);
            vtkxml::writeData(os, piece.conn, A, P);
            os << "        </DataArray>\n";
            openArray(os, "Int32", "offsets", 1, A);
            vtkxml::writeData(os, piece.offsets, A, P);
            os << "        </DataArray>\n      </Polys>\n";
            std::vector<std::int32_t> ids(piece.offsets.size(), static_cast<std::int32_t>(pi));
            writeArrays(os, "CellData", piece.cells, "patchID", writeIds_ ? &ids : nullptr, A, P);
            writeArrays(os, "PointData", piece.pointData, "", nullptr, A, P);
            os << "    </Piece>\n  </PolyData>\n</VTKFile>\n";
        }
        std::vector<std::pair<std::string, std::string>> inner;
        for (const auto& [n, f] : patchFiles) inner.push_back({n, f.substr(base.size() + 1)});
        if (master) writeVtm(dir / base / "boundary.vtm", tn, t, "", inner, P);
    }
    if (log_) {
        auto list = [&](const char* type, const std::vector<std::string>& names) {
            if (names.empty()) return;
            host_.log() << "    " << type << "(";
            for (std::size_t i = 0; i < names.size(); ++i) host_.log() << (i ? " " : "") << names[i];
            host_.log() << ")\n";
        };
        list("volScalarField", scalars);
        list("volVectorField", vectors);
        if (interpolate_) {
            list("volScalarField->point", scalars);
            list("volVectorField->point", vectors);
        }
    }
    if (!master) return;
    writeVtm(dir / (base + ".vtm"), tn, t, internalFile, patchFiles, P);

    // The series of this run's files.
    series_.erase(std::remove_if(series_.begin(), series_.end(), [&](const auto& e) { return e.first == tn; }),
                  series_.end());
    series_.push_back({tn, base + ".vtm"});
    writeSeries(dir / (caseName + ".vtm.series"), series_);
    if (!group) return;
    // The group's files: every region written so far at this time, with
    // paths from postProcessing/<group>.
    RegionGroup::Block& b = group->blocks[region_];
    b.internal = internalFile.empty() ? "" : region_ + "/" + internalFile;
    b.patches.clear();
    for (const auto& [n, f] : patchFiles) b.patches.push_back({n, region_ + "/" + f});
    const std::string gbase = caseName + "-regions_" + idx;
    writeRegionsVtm(top / (gbase + ".vtm"), tn, t, *group, P);
    auto& gs = group->series;
    gs.erase(std::remove_if(gs.begin(), gs.end(), [&](const auto& e) { return e.first == tn; }), gs.end());
    gs.push_back({tn, gbase + ".vtm"});
    writeSeries(top / (caseName + "-regions.vtm.series"), gs);
}

}  // namespace vela::functionObjects
