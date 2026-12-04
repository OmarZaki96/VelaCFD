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

#include "point_interpolation.hpp"
#include "types.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vtk_xml.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

constexpr std::uint8_t vtkTetra = 10, vtkHexahedron = 12, vtkWedge = 13, vtkPyramid = 14;

// Points of face f, ordered with the normal pointing into cell c when
// `inward` (out of it otherwise).
std::vector<label> orientedFace(const PolyMesh& mesh, label f, label c, bool inward) {
    const label* p = mesh.face(f);
    std::vector<label> v(p, p + mesh.faceSize(f));
    const bool outward = mesh.owner[static_cast<std::size_t>(f)] == c;  // owner faces point out of the cell
    if (outward == inward) std::reverse(v.begin() + 1, v.end());
    return v;
}

// The vertex joined to v by an edge of the cell's faces that is not in `base`.
label across(const PolyMesh& mesh, const std::vector<label>& faces, label v, const std::vector<label>& base) {
    for (label f : faces) {
        const label* p = mesh.face(f);
        const label n = mesh.faceSize(f);
        for (label i = 0; i < n; ++i) {
            if (p[i] != v) continue;
            for (label nb : {p[(i + 1) % n], p[(i + n - 1) % n]}) {
                if (std::find(base.begin(), base.end(), nb) == base.end()) return nb;
            }
        }
    }
    return -1;
}

}  // namespace

VtkWrite::VtkWrite(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (parallel::nRanks() > 1) io::refuse("functionObjects", dict.path() + ": vtkWrite in parallel runs");
    if (dict.getOrDefault<bool>("legacy", false))
        io::refuse("functionObjects", dict.path() + ": vtkWrite legacy format");
    for (const std::string& f : dict.get<std::vector<std::string>>("fields")) {
        if (f.find_first_of(".*+?|()[]^$\\") != std::string::npos) {
            io::refuse("functionObjects", dict.path() + ": vtkWrite field patterns (" + f + "); list the field names");
        }
        fields_.push_back(f);
    }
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
    dict.getOrDefault<bool>("decompose", false);  // no polyhedra are written (refused below)

    const PolyMesh& mesh = host.polyMesh();
    if (dict.found("patches")) {
        patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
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

    // Cell shapes.
    const label nCells = mesh.nCells;
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
    // Owner faces first, then neighbour faces (the order OpenFOAM's shape
    // matching starts from).
    for (label f = 0; f < mesh.nFaces(); ++f)
        cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
        cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    for (label c = 0; c < nCells; ++c) {
        const std::vector<label>& cf = cellFaces[static_cast<std::size_t>(c)];
        int tris = 0, quads = 0;
        for (label f : cf) {
            const label n = mesh.faceSize(f);
            tris += n == 3;
            quads += n == 4;
        }
        const int nf = static_cast<int>(cf.size());
        std::vector<label> pts;
        std::uint8_t type = 0;
        auto firstOf = [&](label size) {
            for (label f : cf)
                if (mesh.faceSize(f) == size) return f;
            return label(-1);
        };
        if (nf == 6 && quads == 6) {  // hexahedron: base normal towards the top
            pts = orientedFace(mesh, cf[0], c, true);
            for (label k = 0; k < 4; ++k) pts.push_back(across(mesh, cf, pts[static_cast<std::size_t>(k)], pts));
            type = vtkHexahedron;
        } else if (nf == 5 && tris == 2 && quads == 3) {  // wedge: base normal away from the top
            pts = orientedFace(mesh, firstOf(3), c, false);
            const std::vector<label> base = pts;
            for (label k = 0; k < 3; ++k) pts.push_back(across(mesh, cf, base[static_cast<std::size_t>(k)], base));
            type = vtkWedge;
        } else if (nf == 5 && tris == 4 && quads == 1) {  // pyramid: base normal towards the apex
            pts = orientedFace(mesh, firstOf(4), c, true);
            pts.push_back(across(mesh, cf, pts[0], pts));
            type = vtkPyramid;
        } else if (nf == 4 && tris == 4) {  // tetrahedron
            pts = orientedFace(mesh, cf[0], c, true);
            pts.push_back(across(mesh, cf, pts[0], pts));
            type = vtkTetra;
        } else {
            io::refuse("functionObjects", dict.path() + ": vtkWrite of polyhedral cells (cell " + std::to_string(c) +
                                              " has " + std::to_string(nf) + " faces)");
        }
        if (std::find(pts.begin(), pts.end(), label(-1)) != pts.end()) {
            io::refuse("functionObjects", dict.path() + ": vtkWrite of a degenerate cell " + std::to_string(c));
        }
        for (label p : pts) conn_.push_back(static_cast<std::int32_t>(p));
        offsets_.push_back(static_cast<std::int32_t>(conn_.size()));
        types_.push_back(type);
    }
    if (interpolate_) cellPoint_ = std::make_unique<CellPointInterpolation>(mesh);
}

namespace {

struct Array {
    std::string name;
    int nc = 1;
    std::vector<float> values;
};

void openArray(std::ostream& os, const char* type, const std::string& name, int nc, bool ascii) {
    os << "        <DataArray type='" << type << "' Name='" << name << "'";
    if (nc > 1) os << " NumberOfComponents='" << nc << "'";
    os << " format='" << (ascii ? "ascii" : "binary") << "'>\n";
}

void writeArrays(std::ostream& os, const char* tag, const std::vector<Array>& arrays, const char* idName,
                 const std::vector<std::int32_t>* ids, bool ascii, int P) {
    if (arrays.empty() && !ids) return;
    os << "      <" << tag << ">\n";
    if (ids) {
        openArray(os, "Int32", idName, 1, ascii);
        vtkxml::writeData(os, *ids, ascii, P);
        os << "        </DataArray>\n";
    }
    for (const Array& a : arrays) {
        openArray(os, "Float32", a.name, a.nc, ascii);
        vtkxml::writeData(os, a.values, ascii, P);
        os << "        </DataArray>\n";
    }
    os << "      </" << tag << ">\n";
}

void writeTimeValue(std::ostream& os, const char* indent, double t, bool ascii, int P) {
    os << indent << "<FieldData>\n"
       << indent << "  <DataArray type='Float32' Name='TimeValue' NumberOfTuples='1' format='"
       << (ascii ? "ascii" : "binary") << "'>\n";
    vtkxml::writeData(os, std::vector<float>{static_cast<float>(t)}, ascii, P);
    os << indent << "  </DataArray>\n" << indent << "</FieldData>\n";
}

void writePoints(std::ostream& os, const std::vector<Vec3>& pts, bool ascii, int P) {
    os << "      <Points>\n";
    openArray(os, "Float32", "Points", 3, ascii);
    std::vector<float> xyz;
    xyz.reserve(3 * pts.size());
    for (const Vec3& x : pts) {
        xyz.push_back(static_cast<float>(x.x));
        xyz.push_back(static_cast<float>(x.y));
        xyz.push_back(static_cast<float>(x.z));
    }
    vtkxml::writeData(os, xyz, ascii, P);
    os << "        </DataArray>\n      </Points>\n";
}

void append(std::vector<float>& out, scalar v) { out.push_back(static_cast<float>(v)); }
void append(std::vector<float>& out, const Vec3& v) {
    out.push_back(static_cast<float>(v.x));
    out.push_back(static_cast<float>(v.y));
    out.push_back(static_cast<float>(v.z));
}

void writeVtm(const fs::path& path, const std::string& timeName, double t, const std::string& internal,
              const std::vector<std::pair<std::string, std::string>>& patches, int P) {
    std::ofstream os(path);
    os << "<?xml version='1.0'?>\n<!-- time='" << timeName
       << "' -->\n<VTKFile type='vtkMultiBlockDataSet' version='1.0' byte_order='LittleEndian' "
          "header_type='UInt64'>\n  <vtkMultiBlockDataSet>\n";
    if (!internal.empty()) os << "    <DataSet name='internal' file='" << internal << "' />\n";
    if (!patches.empty()) {
        os << "    <Block name='boundary'>\n";
        for (const auto& [n, f] : patches) os << "      <DataSet name='" << n << "' file='" << f << "' />\n";
        os << "    </Block>\n";
    }
    os << "  </vtkMultiBlockDataSet>\n";
    writeTimeValue(os, "  ", t, true, P);
    os << "</VTKFile>\n";
}

}  // namespace

void VtkWrite::write() {
    const PolyMesh& mesh = host_.polyMesh();
    const MeshGeometry& geo = host_.context().mesh().hostGeometry();
    const auto& pl = host_.context().patches();
    const label nIntFv = host_.context().nInternalFaces();
    const bool A = ascii_;
    const int P = precision_;
    fs::path casePath = fs::absolute(host_.caseRef().dir()).lexically_normal();
    if (casePath.filename().empty()) casePath = casePath.parent_path();
    const std::string caseName = casePath.filename().string();
    char idx[32];
    std::snprintf(idx, sizeof(idx), "%08lld", host_.timeIndex());
    const std::string base = caseName + "_" + idx;
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_;
    fs::create_directories(dir / base);
    const std::string& tn = host_.timeName();
    const double t = host_.time();

    // Fields: scalars, then vectors, each sorted by name.
    std::vector<std::string> scalars, vectors;
    for (const std::string& f : fields_) {
        if (scalarField(f))
            scalars.push_back(f);
        else if (vectorField(f))
            vectors.push_back(f);
        else
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "vtkWrite: field " + f + " not found");
    }
    std::sort(scalars.begin(), scalars.end());
    std::sort(vectors.begin(), vectors.end());
    scalars.erase(std::unique(scalars.begin(), scalars.end()), scalars.end());
    vectors.erase(std::unique(vectors.begin(), vectors.end()), vectors.end());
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
        if (interpolate_ && internal_) h.sp = cellPoint_->pointValues(h.sc, h.sb);
        data.push_back(std::move(h));
    }
    for (const std::string& f : vectors) {
        const fv::volVectorField& x = *vectorField(f);
        Host2 h{f, 3, {}, {}, {}, x.internalToHost(), x.boundaryToHost(), {}};
        if (interpolate_ && internal_) h.vp = cellPoint_->pointValues(h.vc, h.vb);
        data.push_back(std::move(h));
    }

    if (log_) host_.log() << name_ << " output Time: " << tn << "\n";
    std::string internalFile;
    if (internal_) {
        internalFile = base + "/internal.vtu";
        if (log_)
            host_.log() << "    Internal  : \"" << (fs::path("postProcessing") / name_ / internalFile).string()
                        << "\"\n";
        std::ofstream os(dir / internalFile);
        os << "<?xml version='1.0'?>\n<!-- case='" << caseName << "' region='region0' time='" << tn << "' index='"
           << host_.timeIndex()
           << "' -->\n<VTKFile type='UnstructuredGrid' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
              "  <UnstructuredGrid>\n";
        writeTimeValue(os, "    ", t, A, P);
        os << "    <Piece NumberOfPoints='" << mesh.points.size() << "' NumberOfCells='" << types_.size() << "'>\n";
        writePoints(os, mesh.points, A, P);
        os << "      <Cells>\n";
        openArray(os, "Int32", "connectivity", 1, A);
        vtkxml::writeData(os, conn_, A, P);
        os << "        </DataArray>\n";
        openArray(os, "Int32", "offsets", 1, A);
        vtkxml::writeData(os, offsets_, A, P);
        os << "        </DataArray>\n";
        openArray(os, "UInt8", "types", 1, A);
        vtkxml::writeData(os, types_, A, P);
        os << "        </DataArray>\n      </Cells>\n";
        std::vector<Array> cellArrays, pointArrays;
        for (const Host2& h : data) {
            Array a{h.name, h.nc, {}};
            if (h.nc == 1)
                for (scalar v : h.sc) append(a.values, v);
            else
                for (const Vec3& v : h.vc) append(a.values, v);
            cellArrays.push_back(std::move(a));
            if (interpolate_) {
                Array p{h.name, h.nc, {}};
                if (h.nc == 1)
                    for (scalar v : h.sp) append(p.values, v);
                else
                    for (const Vec3& v : h.vp) append(p.values, v);
                pointArrays.push_back(std::move(p));
            }
        }
        std::vector<std::int32_t> ids;
        if (writeIds_)
            for (std::size_t c = 0; c < types_.size(); ++c) ids.push_back(static_cast<std::int32_t>(c));
        writeArrays(os, "CellData", cellArrays, "cellID", writeIds_ ? &ids : nullptr, A, P);
        writeArrays(os, "PointData", pointArrays, "", nullptr, A, P);
        os << "    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
    }

    std::vector<std::pair<std::string, std::string>> patchFiles;
    if (boundary_) {
        fs::create_directories(dir / base / "boundary");
        for (label pi : patches_) {
            const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
            const std::string file = base + "/boundary/" + p.name + ".vtp";
            patchFiles.push_back({p.name, file});
            if (log_)
                host_.log() << "    Boundary  : \"" << (fs::path("postProcessing") / name_ / file).string() << "\"\n";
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
            const label fvStart = pl[static_cast<std::size_t>(pi)].start - nIntFv;
            std::vector<Array> cellArrays, pointArrays;
            for (const Host2& h : data) {
                Array a{h.name, h.nc, {}};
                for (label k = 0; k < p.size; ++k) {
                    const std::size_t b = static_cast<std::size_t>(fvStart + k);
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
                        const Vec3 cf = geo.faceCentres[static_cast<std::size_t>(f)];
                        const std::size_t b = static_cast<std::size_t>(fvStart + k);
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
            std::ofstream os(dir / file);
            os << "<?xml version='1.0'?>\n<!-- patch='" << p.name << "' time='" << tn << "' index='"
               << host_.timeIndex()
               << "' -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
                  "  <PolyData>\n";
            writeTimeValue(os, "    ", t, A, P);
            os << "    <Piece NumberOfPoints='" << pts.size() << "' NumberOfPolys='" << offs.size() << "'>\n";
            writePoints(os, pts, A, P);
            os << "      <Polys>\n";
            openArray(os, "Int32", "connectivity", 1, A);
            vtkxml::writeData(os, conn, A, P);
            os << "        </DataArray>\n";
            openArray(os, "Int32", "offsets", 1, A);
            vtkxml::writeData(os, offs, A, P);
            os << "        </DataArray>\n      </Polys>\n";
            std::vector<std::int32_t> ids(offs.size(), static_cast<std::int32_t>(pi));
            writeArrays(os, "CellData", cellArrays, "patchID", writeIds_ ? &ids : nullptr, A, P);
            writeArrays(os, "PointData", pointArrays, "", nullptr, A, P);
            os << "    </Piece>\n  </PolyData>\n</VTKFile>\n";
        }
        std::vector<std::pair<std::string, std::string>> inner;
        for (const auto& [n, f] : patchFiles) inner.push_back({n, f.substr(base.size() + 1)});
        writeVtm(dir / base / "boundary.vtm", tn, t, "", inner, P);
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
    writeVtm(dir / (base + ".vtm"), tn, t, internalFile, patchFiles, P);

    // The series of this run's files.
    series_.erase(std::remove_if(series_.begin(), series_.end(), [&](const auto& e) { return e.first == tn; }),
                  series_.end());
    series_.push_back({tn, base + ".vtm"});
    std::ofstream os(dir / (caseName + ".vtm.series"));
    os << "{\n  \"file-series-version\" : \"1.0\",\n  \"files\" : [\n";
    for (std::size_t i = 0; i < series_.size(); ++i) {
        os << "    { \"name\" : \"" << series_[i].second << "\", \"time\" : " << series_[i].first << " }"
           << (i + 1 < series_.size() ? "," : "") << "\n";
    }
    os << "  ]\n}\n";
}

}  // namespace vela::functionObjects
