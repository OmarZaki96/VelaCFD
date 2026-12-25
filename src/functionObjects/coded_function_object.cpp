// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// coded function object: codeData, codeRead, codeExecute, codeWrite and
// codeEnd of the case compiled against VelaCFD's subset of the OpenFOAM
// interface (vela_coded_api.H) and run on the host. The code sees the mesh
// (cell centres and volumes, the boundary patches), the fields of the run
// (copied to the host for each call), the time (and can set the next time
// step) and can write volume fields.
#include <algorithm>
#include <cctype>
#include <cstring>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "types.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

// OpenFOAM 13 expands $variables of the function object's dictionary in the
// code (stringOps::inplaceExpandCodeString): in codeRead the code reads the
// value from `dict` (substituted here exactly), elsewhere a single-token
// value is read back from its text written in scientific notation with 6
// digits (Foam::read<type>("...")), a longer one is written in place.
// Unknown names stay as they are.
std::string expandCodeVariables13(const std::string& code, const io::Dictionary& dict, bool exact) {
    std::string s = code;
    std::size_t beg = 0;
    while ((beg = s.find('$', beg)) != std::string::npos && beg + 1 < s.size()) {
        if (beg > 0 && s[beg - 1] == '\\') {
            ++beg;
            continue;
        }
        std::size_t p = beg + 1;
        std::string type;
        if (s[p] == '<') {
            const std::size_t e = s.find('>', p);
            if (e == std::string::npos) break;
            type = s.substr(p + 1, e - p - 1);
            p = e + 1;
        }
        std::size_t end;  // one past the variable
        std::string name;
        if (p < s.size() && s[p] == '{') {
            const std::size_t e = s.find('}', p);
            if (e == std::string::npos) break;
            name = s.substr(p + 1, e - p - 1);
            end = e + 1;
        } else {
            end = p;
            while (end < s.size() && (std::isalnum(static_cast<unsigned char>(s[end])) || s[end] == '/' ||
                                      s[end] == '!' || s[end] == '.' || s[end] == ':' || s[end] == '_'))
                ++end;
            name = s.substr(p, end - p);
        }
        const io::Entry* e = name.empty() ? nullptr : dict.findScoped(name, false);
        if (!e || e->isDict()) {
            beg = end;
            continue;
        }
        const auto& toks = e->stream();
        std::ostringstream buf;
        auto write = [&](const io::Token& t) {
            if (t.type == io::Token::Type::Scalar) {
                if (exact) {
                    buf << std::setprecision(17) << t.scalarValue;
                } else {
                    buf << std::scientific << std::setprecision(6) << t.scalarValue;
                }
            } else if (t.type == io::Token::Type::String) {
                buf << '"' << t.text << '"';
            } else {
                buf << t.toString();
            }
        };
        if (toks.size() == 1) {
            const io::Token& t = toks[0];
            if (type.empty())
                type = t.type == io::Token::Type::Scalar  ? "scalar"
                       : t.type == io::Token::Type::Label ? "label"
                       : t.type == io::Token::Type::Word  ? "word"
                                                          : "string";
            if (type == "word" || type == "string") {
                buf << "Foam::word(\"" << t.text << "\")";
            } else {
                buf << "Foam::" << type << "(";
                write(t);
                buf << ")";
            }
        } else {
            for (std::size_t k = 0; k < toks.size(); ++k) {
                if (k) buf << ' ';
                write(toks[k]);
            }
        }
        const std::string v = buf.str();
        s.replace(beg, end - beg, v);
        beg += v.size();
    }
    return s;
}

}  // namespace

CodedFunctionObject::CodedFunctionObject(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    using fv::coded::codeEntry;
    fv::coded::Source src;
    src.kind = fv::coded::Source::Kind::functionObject;
    src.name = dict.getOrDefault<std::string>("name", name_);
    src.codeData = codeEntry(dict, "codeData");
    src.codeRead = codeEntry(dict, "codeRead");
    src.codeExecute = codeEntry(dict, "codeExecute");
    src.codeWrite = codeEntry(dict, "codeWrite");
    src.codeEnd = codeEntry(dict, "codeEnd");
    src.codeInclude = codeEntry(dict, "codeInclude");
    src.localCode = codeEntry(dict, "localCode");
    if (io::foundationDialect()) {
        for (std::string* c :
             {&src.codeData, &src.codeExecute, &src.codeWrite, &src.codeEnd, &src.codeInclude, &src.localCode})
            *c = expandCodeVariables13(*c, dict, false);
        src.codeRead = expandCodeVariables13(src.codeRead, dict, true);
    }
    std::string file = dict.sourceName().empty() ? std::string("system/controlDict") : dict.sourceName();
    if (const std::string dir = host.caseRef().dir() + "/"; file.rfind(dir, 0) == 0) file.erase(0, dir.size());
    src.where = file + ", functions/" + name_;
    src.caseDir = host.caseRef().dir();
    // Sub-dictionaries (coeffs, codeContext, ...) hold data for the code,
    // which reads what it needs: their entries are not reported as unread.
    {
        auto markAll = [](const io::Dictionary& d, auto& self) -> void {
            for (const io::Entry* e : d.entries()) {
                e->markUsed();
                if (e->isDict()) self(e->dict(), self);
            }
        };
        for (const io::Entry* e : dict.entries())
            if (e->isDict()) {
                e->markUsed();
                markAll(e->dict(), markAll);
            }
    }
    // Include paths alone (-I$(LIB_SRC)/finiteVolume/lnInclude) change
    // nothing: the headers they reach map to VelaCFD's interface.
    {
        const std::string opts = codeEntry(dict, "codeOptions");
        std::istringstream words(opts);
        bool onlyIncludes = true;
        for (std::string w; words >> w;)
            if (w.rfind("-I", 0) != 0 && w != "\\") onlyIncludes = false;
        if (!onlyIncludes)
            io::notices().ignored(dict, "codeOptions",
                                  "VelaCFD compiles the code against its own interface header; compiler options "
                                  "for OpenFOAM libraries do not apply");
    }
    // OpenFOAM 13's codeFields names the fields foamPostProcess reads for
    // the code; VelaCFD's function objects look them up in the run.
    codeEntry(dict, "codeFields");
    io::notices().ignored(dict, "codeLibs", "VelaCFD does not link OpenFOAM libraries into coded function objects");
    // v1912 does not read `code` in a function object.
    if (codeEntry(dict, "code").find_first_not_of(" \t\r\n") != std::string::npos)
        io::notices().ignored(dict, "code", "OpenFOAM v1912's coded function object does not run `code`");
    if (src.codeData.empty() && src.codeRead.empty() && src.codeExecute.empty() && src.codeWrite.empty() &&
        src.codeEnd.empty()) {
        host.log() << "--> FOAM Warning : function object " << name_
                   << ": No critical \"code\" prefixed keywords found.\n";
    }
    libName_ = src.name;
    entry_ = fv::coded::load(src, host.log());
    call(VELA_CODED_FO_READ);
}

CodedFunctionObject::~CodedFunctionObject() {
    if (!instance_) return;
    try {
        call(VELA_CODED_FO_DESTROY);
    } catch (...) {
    }
}

// Host-side copies of a field for one call.
struct CodedFunctionObject::Buffers {
    std::vector<std::vector<double>> store;
    std::vector<std::string> dictTexts;
};

void CodedFunctionObject::updateGeometry() {
    const PolyMesh& mesh = host_.polyMesh();
    // Moving meshes: recomputed when the points move.
    auto same = [&] {
        if (mesh.points.size() != points_.size()) return false;
        for (std::size_t i = 0; i < points_.size(); ++i) {
            const Vec3 &a = mesh.points[i], &b = points_[i];
            if (a.x != b.x || a.y != b.y || a.z != b.z) return false;
        }
        return true;
    };
    if (geometryValid_ && same()) return;
    points_ = mesh.points;
    const MeshGeometry geo = computeGeometry(mesh);
    const fv::FvContext& ctx = host_.context();
    const auto& patches = ctx.patches();
    const label nInt = ctx.nInternalFaces();
    const std::size_t nCells = static_cast<std::size_t>(ctx.nCells());
    C_.assign(3 * nCells, 0.0);
    V_.assign(nCells, 0.0);
    for (std::size_t c = 0; c < nCells; ++c) {
        C_[3 * c] = geo.cellCentres[c].x;
        C_[3 * c + 1] = geo.cellCentres[c].y;
        C_[3 * c + 2] = geo.cellCentres[c].z;
        V_[c] = geo.cellVolumes[c];
    }
    const std::size_t nB = static_cast<std::size_t>(ctx.nBoundaryFaces());
    Cf_.assign(3 * nB, 0.0);
    Sf_.assign(3 * nB, 0.0);
    patchNames_.clear();
    patchTypes_.clear();
    patchStart_.clear();
    patchSize_.clear();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const Patch& fp = patches[i];
        const Patch& pp = mesh.patches[i];
        const long off = fp.start - nInt;
        // OpenFOAM's empty patches have no faces.
        const long n = fp.type == "empty" ? 0 : fp.size;
        for (long k = 0; k < n; ++k) {
            const std::size_t b = static_cast<std::size_t>(off + k), f = static_cast<std::size_t>(pp.start + k);
            const Vec3 cf = geo.faceCentres[f], sf = geo.faceAreas[f];
            Cf_[3 * b] = cf.x;
            Cf_[3 * b + 1] = cf.y;
            Cf_[3 * b + 2] = cf.z;
            Sf_[3 * b] = sf.x;
            Sf_[3 * b + 1] = sf.y;
            Sf_[3 * b + 2] = sf.z;
        }
        patchNames_.push_back(fp.name);
        patchTypes_.push_back(fp.type);
        patchStart_.push_back(off);
        patchSize_.push_back(n);
    }
    zoneNames_.clear();
    zoneStart_.assign(1, 0);
    zoneCells_.clear();
    for (const io::Zone& z : host_.caseRef().meshExtras().cellZones) {
        zoneNames_.push_back(z.name);
        zoneCells_.insert(zoneCells_.end(), z.labels.begin(), z.labels.end());
        zoneStart_.push_back(static_cast<long>(zoneCells_.size()));
    }
    magSfAll_.resize(geo.faceAreas.size());
    for (std::size_t f = 0; f < magSfAll_.size(); ++f) magSfAll_[f] = mag(geo.faceAreas[f]);
    faceZoneNames_.clear();
    faceZoneStart_.assign(1, 0);
    faceZoneFaces_.clear();
    faceZoneFlip_.clear();
    for (const io::Zone& z : host_.caseRef().meshExtras().faceZones) {
        faceZoneNames_.push_back(z.name);
        for (std::size_t k = 0; k < z.labels.size(); ++k) {
            faceZoneFaces_.push_back(z.labels[k]);
            faceZoneFlip_.push_back(k < z.flipMap.size() && z.flipMap[k] ? 1 : 0);
        }
        faceZoneStart_.push_back(static_cast<long>(faceZoneFaces_.size()));
    }
    geometryValid_ = true;
}

namespace {
CodedFunctionObject* self(void* host) { return static_cast<CodedFunctionObject*>(host); }
}  // namespace

int CodedFunctionObject::lookupField(void* host, const char* name, int* nc, const double** cells,
                                     const double** boundary, const double** dims) {
    return self(host)->lookup(name, nc, cells, boundary, dims);
}

int CodedFunctionObject::writeFieldCb(void* host, const char* name, int nc, const double* cells, const double* boundary,
                                      const double* dims, int runField) {
    return self(host)->write(name, nc, cells, boundary, dims, runField);
}

int CodedFunctionObject::storeFieldCb(void* host, const char* name, int nc, const double* cells, double* boundary) {
    return self(host)->store(name, nc, cells, boundary);
}

void CodedFunctionObject::setDeltaTCb(void* host, double dt) {
    if (!self(host)->host_.setDeltaT(dt))
        throw std::runtime_error("setDeltaT: this run does not let function objects set the time step");
}

void CodedFunctionObject::writeAndEndCb(void* host) { self(host)->host_.requestStop(Host::StopAt::now); }

double CodedFunctionObject::userTimeCb(void* host, double t, int toUser) {
    const Host& h = self(host)->host_;
    return toUser ? h.timeToUserTime(t) : h.userTimeToTime(t);
}

const char* CodedFunctionObject::dictEntryCb(void* host, const char* key) {
    CodedFunctionObject& s = *self(host);
    // Scoped keys: "a/b" looks b up in sub-dictionary a; "a/" asks whether
    // sub-dictionary a exists (an empty text when it does).
    std::string k = key;
    const io::Dictionary* d = &s.dict_;
    for (std::size_t slash; (slash = k.find('/')) != std::string::npos;) {
        d = d->findDict(k.substr(0, slash));
        if (!d) return nullptr;
        k.erase(0, slash + 1);
    }
    if (k.empty()) return "";
    const io::Entry* e = d->findEntry(k);
    if (!e || e->isDict()) return nullptr;
    e->markUsed();
    s.buffers_->dictTexts.push_back(io::toString(e->stream()));
    return s.buffers_->dictTexts.back().c_str();
}

int CodedFunctionObject::registerFieldCb(void* host, const char* name, int nc, const double* cells, const double* dims,
                                         const char* patchType) {
    return self(host)->registerField(name, nc, cells, dims, patchType);
}

int CodedFunctionObject::gradFieldCb(void* host, const char* name, int* nc, const double** cells,
                                     const double** boundary) {
    return self(host)->gradient(name, nc, cells, boundary);
}

int CodedFunctionObject::gradValuesCb(void* host, const char* name, int nc, const double* cells, const double* boundary,
                                      const double** gradCells, const double** gradBoundary) {
    return self(host)->gradValues(name, nc, cells, boundary, gradCells, gradBoundary);
}

int CodedFunctionObject::writeIOFieldCb(void* host, const char* instance, const char* name, int nc, long n,
                                        const double* values) {
    const Host& h = self(host)->host_;
    if (nc != 1 && nc != 3 && nc != 9) return 0;
    const std::string where = *instance ? std::string(instance) : h.timeName();
    std::filesystem::path dir = std::filesystem::path(h.caseRef().dataDir()) / where;
    if (const std::string region = h.regionName(); !region.empty()) dir /= region;
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    const io::WriteOptions opts = h.caseRef().control().writeOptions();
    const char* cls = nc == 1 ? "scalarField" : nc == 3 ? "vectorField" : "tensorField";
    std::string out = io::fileHeader(cls, where, name, opts);
    // OpenFOAM writes an ASCII list of equal values as N{value}.
    bool uniform = !opts.binary && n > 1;
    for (long i = 1; uniform && i < n; ++i)
        for (int k = 0; k < nc; ++k)
            if (values[i * nc + k] != values[k]) uniform = false;
    if (uniform) {
        std::string v;
        for (int k = 0; k < nc; ++k) {
            if (k) v += ' ';
            io::appendScalar(v, values[k], opts.precision);
        }
        out += std::to_string(n) + "{" + (nc == 1 ? v : "(" + v + ")") + "}";
    } else {
        out += "\n";
        io::appendScalarList(out, values, static_cast<std::size_t>(n), nc, opts);
    }
    out += io::fileFooter();
    io::writeFileContents((dir / name).string(), out, opts.compress);
    return 1;
}

int CodedFunctionObject::surfaceFieldCb(void* host, const char* name, int op, const double** faces,
                                        const double** dims) {
    return self(host)->surfaceField(name, op, faces, dims);
}

int CodedFunctionObject::surfaceField(const char* name, int op, const double** faces, const double** dims) {
    // Values of the FvMesh faces moved to their polyMesh face (zero on the
    // faces the FvMesh leaves out: empty patches).
    const fv::FvContext& ctx = host_.context();
    const std::vector<label>& poly = ctx.mesh().polyFaces();
    const PolyMesh& pm = host_.polyMesh();
    const std::vector<char> active = [&] {
        std::vector<char> a(static_cast<std::size_t>(ctx.nFaces()), 1);
        for (const Patch& p : ctx.patches())
            if (p.type == "empty")
                for (label k = 0; k < p.size; ++k) a[static_cast<std::size_t>(p.start + k)] = 0;
        return a;
    }();
    auto toPoly = [&](const std::vector<scalar>& v) {
        std::vector<double> r(static_cast<std::size_t>(pm.nFaces()), 0.0);
        for (std::size_t f = 0; f < v.size() && f < poly.size(); ++f)
            if (active[f] && poly[f] >= 0 && poly[f] < pm.nFaces()) r[static_cast<std::size_t>(poly[f])] = v[f];
        return r;
    };
    std::vector<double> out;
    io::DimensionSet d;
    if (op == 0) {
        const fv::volScalarField* f = scalarField(name);
        if (!f) return 0;
        out = toPoly(fv::fvc::interpolate(*f).toHost());
        d = dimensionsOf(name);
    } else {
        const std::string n(name);
        const fv::surfaceScalarField* sf = n == host_.phi().name() ? &host_.phi() : host_.findSurfaceField(n);
        if (!sf) return 0;
        out = toPoly(sf->toHost());
        d = host_.compressible() || n.rfind("rhoPhi", 0) == 0 ? io::DimensionSet{{1, 0, -1}}
                                                              : io::DimensionSet{{0, 3, -1}};
    }
    std::vector<double> dv(d.exponents.begin(), d.exponents.end());
    buffers_->store.push_back(std::move(out));
    *faces = buffers_->store.back().data();
    buffers_->store.push_back(std::move(dv));
    *dims = buffers_->store.back().data();
    return 1;
}

int CodedFunctionObject::lookup(const char* name, int* nc, const double** cells, const double** boundary,
                                const double** dims) {
    const std::size_t nCells = static_cast<std::size_t>(host_.context().nCells());
    auto keep = [&](std::vector<double> v) -> const double* {
        buffers_->store.push_back(std::move(v));
        return buffers_->store.back().data();
    };
    const io::DimensionSet d = dimensionsOf(name);
    std::vector<double> dv(d.exponents.begin(), d.exponents.end());
    dv.resize(7, 0.0);
    if (const fv::volScalarField* f = scalarField(name)) {
        std::vector<scalar> in = f->internalToHost();
        in.resize(nCells);
        const std::vector<scalar> b = f->boundaryToHost();
        *nc = 1;
        *cells = keep(std::vector<double>(in.begin(), in.end()));
        *boundary = keep(std::vector<double>(b.begin(), b.end()));
        *dims = keep(dv);
        return 1;
    }
    if (const fv::volVectorField* f = vectorField(name)) {
        std::vector<Vec3> in = f->internalToHost();
        in.resize(nCells);
        const std::vector<Vec3> b = f->boundaryToHost();
        auto flat = [](const std::vector<Vec3>& v) {
            std::vector<double> r;
            r.reserve(3 * v.size());
            for (const Vec3& x : v) r.insert(r.end(), {double(x.x), double(x.y), double(x.z)});
            return r;
        };
        *nc = 3;
        *cells = keep(flat(in));
        *boundary = keep(flat(b));
        *dims = keep(dv);
        return 1;
    }
    // Symmetric-tensor fields of the run (turbulenceFields R, fieldAverage
    // Prime2Mean, a Reynolds-stress model's R) exist but are not handed to
    // coded code: 6 components, no values.
    bool symm = host_.functionObjectSymmTensors.count(name) || host_.functionObjectDeviceSymmTensors.count(name);
    if (!symm && std::string(name) == "R") {
        try {
            symm = dynamic_cast<const models::ReynoldsStress*>(&host_.turbulence()) != nullptr;
        } catch (const std::exception&) {
        }
    }
    if (symm) {
        *nc = 6;
        *cells = nullptr;
        *boundary = nullptr;
        *dims = keep(dv);
        return 1;
    }
    return 0;
}

namespace {
template <class F>
struct ValueOf;
template <class T>
struct ValueOf<const fv::VolField<T>*> {
    using type = T;
};
template <class T>
std::vector<T> unflatten(const double* x, std::size_t n) {
    std::vector<T> r(n);
    for (std::size_t i = 0; i < n; ++i) {
        if constexpr (std::is_same_v<T, Vec3>)
            r[i] = Vec3{static_cast<scalar>(x[3 * i]), static_cast<scalar>(x[3 * i + 1]),
                        static_cast<scalar>(x[3 * i + 2])};
        else
            r[i] = static_cast<scalar>(x[i]);
    }
    return r;
}
template <class T>
void flatten(const std::vector<T>& v, double* out) {
    for (std::size_t i = 0; i < v.size(); ++i) {
        if constexpr (std::is_same_v<T, Vec3>) {
            out[3 * i] = v[i].x;
            out[3 * i + 1] = v[i].y;
            out[3 * i + 2] = v[i].z;
        } else {
            out[i] = v[i];
        }
    }
}
}  // namespace

int CodedFunctionObject::gradValues(const char* name, int nc, const double* cells, const double* boundary,
                                    const double** gradCells, const double** gradBoundary) {
    // A field the code made: calculated patches holding its boundary
    // values (empty patches have none).
    const fv::FvContext& ctx = host_.context();
    const std::size_t nCells = static_cast<std::size_t>(ctx.nCells());
    const std::size_t nB = static_cast<std::size_t>(ctx.nBoundaryFaces());
    int ncOut = 0;
    if (nc == 1) {
        fv::volScalarField f(ctx, name, scalar(0), "calculated");
        f.setInternal(unflatten<scalar>(cells, nCells));
        f.boundary().assign(unflatten<scalar>(boundary, nB));
        return gradient(f, &ncOut, gradCells, gradBoundary);
    }
    if (nc == 3) {
        fv::volVectorField f(ctx, name, Vec3{}, "calculated");
        f.setInternal(unflatten<Vec3>(cells, nCells));
        f.boundary().assign(unflatten<Vec3>(boundary, nB));
        return gradient(f, &ncOut, gradCells, gradBoundary);
    }
    return 0;
}

int CodedFunctionObject::gradient(const char* name, int* nc, const double** cells, const double** boundary) {
    if (const fv::volScalarField* f = scalarField(name)) return gradient(*f, nc, cells, boundary);
    if (const fv::volVectorField* f = vectorField(name)) return gradient(*f, nc, cells, boundary);
    return 0;
}

template <class F>
int CodedFunctionObject::gradient(const F& field, int* nc, const double** cells, const double** boundary) {
    auto keep = [&](std::vector<double> v) -> const double* {
        buffers_->store.push_back(std::move(v));
        return buffers_->store.back().data();
    };
    const std::size_t nCells = static_cast<std::size_t>(host_.context().nCells());
    const fv::GradScheme scheme = host_.schemes().grad("grad(" + field.name() + ")");
    if constexpr (std::is_same_v<F, fv::volScalarField>) {
        const auto G = fv::fvc::grad(field, scheme);
        auto flat = [](std::vector<Vec3> v, std::size_t n) {
            if (n) v.resize(n);
            std::vector<double> r;
            r.reserve(3 * v.size());
            for (const Vec3& x : v) r.insert(r.end(), {double(x.x), double(x.y), double(x.z)});
            return r;
        };
        *nc = 3;
        *cells = keep(flat(G.internalToHost(), nCells));
        *boundary = keep(flat(G.boundaryToHost(), 0));
        return 1;
    } else {
        const auto G = fv::fvc::grad(field, scheme);
        auto flat = [](std::vector<Tensor> v, std::size_t n) {
            if (n) v.resize(n);
            std::vector<double> r;
            r.reserve(9 * v.size());
            for (const Tensor& t : v)
                r.insert(r.end(), {double(t.xx), double(t.xy), double(t.xz), double(t.yx), double(t.yy), double(t.yz),
                                   double(t.zx), double(t.zy), double(t.zz)});
            return r;
        };
        *nc = 9;
        *cells = keep(flat(G.internalToHost(), nCells));
        *boundary = keep(flat(G.boundaryToHost(), 0));
        return 1;
    }
}

int CodedFunctionObject::registerField(const char* name, int nc, const double* cells, const double* dims,
                                       const char* patchType) {
    const std::string type = patchType ? patchType : "calculated";
    if (type != "calculated" && type != "zeroGradient") return 0;
    if (scalarField(name) || vectorField(name)) return 0;
    const fv::FvContext& ctx = host_.context();
    const std::size_t nCells = static_cast<std::size_t>(ctx.nCells());
    io::DimensionSet d;
    for (int i = 0; i < 7; ++i) d.exponents[static_cast<std::size_t>(i)] = dims[i];
    if (nc == 1) {
        auto f = std::make_unique<fv::volScalarField>(ctx, name, scalar(0), type);
        f->setInternal(unflatten<scalar>(cells, nCells));
        f->correctBoundaryConditions();
        publish(*f, &d);
        storedScalars_[name] = std::move(f);
    } else {
        auto f = std::make_unique<fv::volVectorField>(ctx, name, Vec3{}, type);
        f->setInternal(unflatten<Vec3>(cells, nCells));
        f->correctBoundaryConditions();
        publish(*f, &d);
        storedVectors_[name] = std::move(f);
    }
    return 1;
}

void CodedFunctionObject::releaseMesh() {
    // The stored fields lived on the old mesh (the list drops what was
    // published); the code makes them again on the new one.
    storedScalars_.clear();
    storedVectors_.clear();
    geometryValid_ = false;
}

int CodedFunctionObject::store(const char* name, int nc, const double* cells, double* boundary) {
    const std::size_t nCells = static_cast<std::size_t>(host_.context().nCells());
    // A field of the run that the code changes (OpenFOAM's primitiveFieldRef
    // + correctBoundaryConditions): the solver sees the new values.
    auto apply = [&](auto* f) {
        using T = typename ValueOf<decltype(f)>::type;
        auto& m = const_cast<fv::VolField<T>&>(*f);
        m.setInternal(unflatten<T>(cells, nCells));
        m.correctBoundaryConditions();
        flatten(m.boundaryToHost(), boundary);
        return 1;
    };
    if (nc == 1) {
        if (const fv::volScalarField* f = scalarField(name)) return apply(f);
    } else if (const fv::volVectorField* f = vectorField(name)) {
        return apply(f);
    }
    return 0;
}

int CodedFunctionObject::write(const char* name, int nc, const double* cells, const double* boundary,
                               const double* dims, int mode) {
    const fv::FvContext& ctx = host_.context();
    // mode 3: an IOField (a plain list of dims[0] values of nc components,
    // class scalarField/vectorField/tensorField, no dimensions or patches).
    if (mode == 3) {
        const std::size_t n = static_cast<std::size_t>(dims[0]);
        const char* cls = nc == 1   ? "scalarField"
                          : nc == 3 ? "vectorField"
                          : nc == 6 ? "symmTensorField"
                                    : "tensorField";
        const io::Case& cs = host_.caseRef();
        const io::WriteOptions wo = cs.control().writeOptions();
        std::filesystem::path dir = std::filesystem::path(cs.dataDir()) / host_.timeName();
        if (const std::string region = host_.regionName(); !region.empty()) dir /= region;
        std::error_code ec;
        std::filesystem::create_directories(dir, ec);
        // OpenFOAM 13 IOField: UList::writeList layout, "N{v}" for two or
        // more equal values and short lists inline, both ending at their
        // bracket, a blank line before the long form.
        std::string s = io::fileHeader(cls, host_.timeName(), name, wo);
        const std::size_t at = s.size();
        const std::size_t w = static_cast<std::size_t>(nc);
        bool uniform = !wo.binary && n >= 2;
        for (std::size_t i = 1; uniform && i < n; ++i) uniform = std::equal(cells + i * w, cells + (i + 1) * w, cells);
        if (uniform) {
            s += std::to_string(n) + "{";
            if (nc != 1) s += '(';
            for (std::size_t k = 0; k < w; ++k) {
                if (k) s += ' ';
                io::appendScalar(s, cells[k], wo.precision);
            }
            if (nc != 1) s += ')';
            s += '}';
        } else {
            io::appendScalarList(s, cells, n, nc, wo);
            io::foundationListGap(s, at, wo.binary);
            if (!wo.binary && s.size() > at && s.find('\n', at) == s.size() - 1) s.pop_back();
        }
        s += io::fileFooter();
        io::writeFileContents((dir / name).string(), s, wo.compress);
        return 1;
    }
    // mode 1: a field of the run; 2: a new field with zeroGradient patches
    // (evaluated here); 0: calculated patches with the code's values.
    const bool runField = mode == 1;
    const bool zeroGradient = mode == 2;
    if (runField) {
        // Written with its own boundary conditions (types of the start
        // time's file when there is one).
        const bool hasFile = host_.caseRef().hasField(name, host_.startTimeName());
        auto put = [&](const auto* f) {
            using T = typename ValueOf<decltype(f)>::type;
            auto& m = const_cast<fv::VolField<T>&>(*f);
            m.setInternal(unflatten<T>(cells, static_cast<std::size_t>(ctx.nCells())));
            m.boundary().assign(unflatten<T>(boundary, static_cast<std::size_t>(ctx.nBoundaryFaces())));
            if (hasFile)
                writeField(solvers::toFieldData(m, readStartField(name)));
            else
                writeField(solvers::toFieldData(m, dimensionsOf(name)));
            return 1;
        };
        if (nc == 1) {
            if (const fv::volScalarField* f = scalarField(name)) return put(f);
        } else if (const fv::volVectorField* f = vectorField(name)) {
            return put(f);
        }
    }
    // "constant/<name>": a field the code made in the constant instance.
    std::string inst;
    if (const char* slash = std::strchr(name, '/')) {
        inst.assign(name, slash);
        name = slash + 1;
    }
    auto writeField = [&](const io::FieldData& data) { FunctionObject::writeField(data, inst); };
    const std::size_t nCells = static_cast<std::size_t>(ctx.nCells());
    const std::size_t nB = static_cast<std::size_t>(ctx.nBoundaryFaces());
    io::DimensionSet d;
    for (int i = 0; i < 7; ++i) d.exponents[static_cast<std::size_t>(i)] = dims[i];
    if (nc == 1) {
        fv::volScalarField f(ctx, name, scalar(0), zeroGradient ? "zeroGradient" : "calculated");
        std::vector<scalar> in(nCells), b(nB);
        for (std::size_t i = 0; i < nCells; ++i) in[i] = static_cast<scalar>(cells[i]);
        for (std::size_t i = 0; i < nB; ++i) b[i] = static_cast<scalar>(boundary[i]);
        f.setInternal(in);
        if (zeroGradient)
            f.correctBoundaryConditions();
        else
            f.boundary().assign(b);
        writeField(solvers::toFieldData(f, d));
    } else if (nc == 9) {
        auto ten = [](const double* x) {
            Tensor t;
            for (int k = 0; k < 9; ++k) t[k] = static_cast<scalar>(x[k]);
            return t;
        };
        std::vector<Tensor> in(nCells), b(nB);
        for (std::size_t i = 0; i < nCells; ++i) in[i] = ten(cells + 9 * i);
        for (std::size_t i = 0; i < nB; ++i) b[i] = ten(boundary + 9 * i);
        fv::volTensorField f(ctx, name, Tensor{}, "calculated");
        f.setInternal(in);
        f.boundary().assign(b);
        writeField(solvers::toFieldData(f, d));
    } else {
        std::vector<Vec3> in(nCells), b(nB);
        auto vec = [](const double* x) {
            return Vec3{static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2])};
        };
        for (std::size_t i = 0; i < nCells; ++i) in[i] = vec(cells + 3 * i);
        for (std::size_t i = 0; i < nB; ++i) b[i] = vec(boundary + 3 * i);
        fv::volVectorField f(ctx, name, Vec3{}, zeroGradient ? "zeroGradient" : "calculated");
        f.setInternal(in);
        if (zeroGradient)
            f.correctBoundaryConditions();
        else
            f.boundary().assign(b);
        writeField(solvers::toFieldData(f, d));
    }
    return 1;
}

void CodedFunctionObject::call(int kind) {
    updateGeometry();
    Buffers buffers;
    buffers_ = &buffers;
    VelaCodedContext c{};
    c.kind = kind;
    c.nComponents = 1;
    c.nCells = static_cast<long>(host_.context().nCells());
    c.C = C_.data();
    c.V = V_.data();
    c.patchName = libName_.c_str();
    c.fieldName = "";
    c.host = this;
    c.instance = &instance_;
    c.nBoundaryFaces = static_cast<long>(host_.context().nBoundaryFaces());
    c.boundaryCf = Cf_.data();
    c.boundarySf = Sf_.data();
    std::vector<const char*> names, types;
    for (const std::string& s : patchNames_) names.push_back(s.c_str());
    for (const std::string& s : patchTypes_) types.push_back(s.c_str());
    c.nPatches = static_cast<int>(names.size());
    c.patchNames = names.data();
    c.patchTypes = types.data();
    c.patchStart = patchStart_.data();
    c.patchSize = patchSize_.data();
    c.lookupField = &CodedFunctionObject::lookupField;
    c.writeField = &CodedFunctionObject::writeFieldCb;
    c.storeField = &CodedFunctionObject::storeFieldCb;
    c.setDeltaT = &CodedFunctionObject::setDeltaTCb;
    c.userTime = &CodedFunctionObject::userTimeCb;
    c.dictEntry = &CodedFunctionObject::dictEntryCb;
    c.endTime = host_.endTime();
    std::vector<const char*> zoneNames;
    for (const std::string& z : zoneNames_) zoneNames.push_back(z.c_str());
    c.nCellZones = static_cast<int>(zoneNames.size());
    c.cellZoneNames = zoneNames.data();
    c.cellZoneStart = zoneStart_.data();
    c.cellZoneCells = zoneCells_.data();
    c.registerField = &CodedFunctionObject::registerFieldCb;
    c.writeAndEnd = &CodedFunctionObject::writeAndEndCb;
    c.gradField = &CodedFunctionObject::gradFieldCb;
    c.gradValues = &CodedFunctionObject::gradValuesCb;
    c.writeIOField = &CodedFunctionObject::writeIOFieldCb;
    c.surfaceField = &CodedFunctionObject::surfaceFieldCb;
    c.nAllFaces = static_cast<long>(host_.polyMesh().nFaces());
    c.nInternalFaces = static_cast<long>(host_.polyMesh().nInternalFaces());
    c.magSfAll = magSfAll_.data();
    std::vector<const char*> faceZoneNames;
    for (const std::string& z : faceZoneNames_) faceZoneNames.push_back(z.c_str());
    c.nFaceZones = static_cast<int>(faceZoneNames.size());
    c.faceZoneNames = faceZoneNames.data();
    c.faceZoneStart = faceZoneStart_.data();
    c.faceZoneFaces = faceZoneFaces_.data();
    c.faceZoneFlip = faceZoneFlip_.data();
    if (caseDirAbs_.empty()) {
        caseDirAbs_ = std::filesystem::absolute(host_.caseRef().dir()).lexically_normal().string();
        while (caseDirAbs_.size() > 1 && caseDirAbs_.back() == '/') caseDirAbs_.pop_back();
        const std::filesystem::path gp = std::filesystem::path(host_.caseRef().dir()) / "constant" / "g";
        if (std::filesystem::exists(gp)) {
            const io::Dictionary gd = io::readDictionary(gp.string());
            const io::Entry* e = gd.findEntry("value");
            if (e && e->isStream()) {
                std::vector<double> v;
                for (const auto& t : e->stream())
                    if (t.isNumber()) v.push_back(t.number());
                if (v.size() >= 3) g_.assign(v.end() - 3, v.end());
            }
        }
    }
    c.caseDir = caseDirAbs_.c_str();
    c.rank = parallel::myRank();
    c.writePrecision = host_.caseRef().control().writePrecision;
    c.g = g_.empty() ? nullptr : g_.data();
    c.writeTime = host_.writeTime() ? 1 : 0;
    if (io::foundationDialect()) c.infoPrecision = host_.caseRef().control().writePrecision;
    const char* what[] = {"", "", "", "", "", "read", "execute", "write", "end", "destroy"};
    try {
        fv::coded::run(entry_, c, "function object " + name_ + " (" + what[kind] + ")", host_.time(), host_.deltaT(),
                       host_.deltaT0(), host_.timeIndex(), host_.timeName());
    } catch (...) {
        buffers_ = nullptr;
        throw;
    }
    buffers_ = nullptr;
}

void CodedFunctionObject::execute() { call(VELA_CODED_FO_EXECUTE); }
void CodedFunctionObject::write() { call(VELA_CODED_FO_WRITE); }
void CodedFunctionObject::end() { call(VELA_CODED_FO_END); }

}  // namespace vela::functionObjects
