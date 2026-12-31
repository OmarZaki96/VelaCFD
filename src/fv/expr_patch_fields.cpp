// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// exprFixedValue / exprMixed, written from the OpenFOAM v1912 user
// documentation and checked against it (tests/solvers/expr_bc_validation.sh).
// The expressions are those of the setExprFields/setExprBoundaryFields
// utilities (src/utilities/vol_expr), with the run's fields known by name.
#include "vela/core/distributed.hpp"
#include "vela/fv/expr_patch_fields.hpp"

#include <cctype>
#include <stdexcept>
#include <type_traits>

#include "../utilities/vol_expr.hpp"
#include "vela/core/fill.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

namespace {

namespace ex = utilities::expr;

template <class V>
std::vector<V> hostRange(const V* p, label n) {
    std::vector<V> h(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(h.data(), p, sizeof(V) * static_cast<std::size_t>(n));
    return h;
}

void put(std::vector<double>& out, const scalar& v) { out.push_back(static_cast<double>(v)); }
void put(std::vector<double>& out, const Vec3& v) {
    out.push_back(static_cast<double>(v.x));
    out.push_back(static_cast<double>(v.y));
    out.push_back(static_cast<double>(v.z));
}

template <class V>
std::vector<double> flatten(const std::vector<V>& v) {
    std::vector<double> out;
    out.reserve(v.size() * (std::is_same_v<V, Vec3> ? 3 : 1));
    for (const V& x : v) put(out, x);
    return out;
}

// The values of a vol field (device cell and boundary arrays) for an
// expression: on patch `patch` the patch values, else the cells and every
// patch (empty patches none).
template <class V>
void volValues(const FvContext& ctx, const V* internal, const V* boundary, int patch, ex::VolValue& out) {
    out.kind = std::is_same_v<V, Vec3> ? ex::Kind::vector : ex::Kind::scalar;
    const label nIn = ctx.nInternalFaces();
    const auto& patches = ctx.patches();
    if (patch >= 0) {
        const Patch& p = patches[static_cast<std::size_t>(patch)];
        out.cells = flatten(hostRange(boundary + (p.start - nIn), p.size));
        return;
    }
    out.cells = flatten(hostRange(internal, ctx.nCells()));
    for (const Patch& p : patches) {
        std::vector<V> pv;
        if (p.type != "empty") pv = hostRange(boundary + (p.start - nIn), p.size);
        out.patches.push_back(flatten(pv));
    }
    out.known.assign(out.patches.size(), 1);
}

}  // namespace

template <class T>
struct ExprPatchField<T>::Impl {
    std::string fieldName;
    std::string valueExpr, gradExpr, fracExpr;
    std::vector<std::string> variables;
    std::vector<std::vector<double>> faceCentres;  // the volume driver's pos() patch slices
};

template <class T>
ExprPatchField<T>::~ExprPatchField() = default;

namespace {
// OpenFOAM's defaults for exprMixed: refValue = value (or the cells next to
// the patch, refused here), refGradient 0, valueFraction 1.
template <class T>
PatchFieldSpec<T> exprSpec(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& in, bool mixed) {
    PatchFieldSpec<T> s = in;
    const std::string where = "patch " + ctx.patches()[patchi].name + ": " + in.type;
    if (s.value.empty() && ctx.patches()[patchi].size > 0)
        io::refuse("boundary conditions", where +
                                              " without a value entry (OpenFOAM then starts from the cells next to "
                                              "the patch)");
    if (mixed) {
        if (s.refValue.empty()) s.refValue = s.value;
        if (s.refGradient.empty()) s.refGradient = {T{}};
        if (s.valueFraction.empty()) s.valueFraction = {scalar(1)};
    }
    return s;
}
}  // namespace

template <class T>
ExprPatchField<T>::ExprPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool mixed)
    : MixedPatchField<T>(ctx, patchi, mixed ? MixedPatchField<T>::Kind::mixed : MixedPatchField<T>::Kind::fixedValue,
                         exprSpec(ctx, patchi, spec, mixed), spec.type),
      mixed_(mixed),
      impl_(std::make_unique<Impl>()) {
    const std::string where = "patch " + ctx.patches()[patchi].name + ": " + spec.type;
    if (!spec.dict) throw std::runtime_error(where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    // exprDriver::readDict / fvExprDriver::readDict entries Vela does not
    // implement.
    for (const char* k : {"storedVariables", "delayedVariables", "globalScopes", "timelines", "lookuptables",
                          "lookuptables2D", "functionPlugins"})
        if (d.found(k)) io::refuse("boundary conditions", where + ": " + k);
    for (const char* k : {"debug", "debugScanner", "debugParser", "evalOnConstruct", "searchInMemory", "searchFiles",
                          "cacheReadFields", "patchType"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();
    if (d.getOrDefault<bool>("evalOnConstruct", false))
        io::refuse("boundary conditions", where + ": evalOnConstruct (solvers evaluate the conditions anyway)");
    if (d.found("valueExpr"))
        impl_->valueExpr = ex::expandExpression(d.get<std::string>("valueExpr"), d, nullptr, 6, spec.type.c_str());
    if (mixed) {
        if (d.found("gradientExpr"))
            impl_->gradExpr =
                ex::expandExpression(d.get<std::string>("gradientExpr"), d, nullptr, 6, spec.type.c_str());
        if (d.found("fractionExpr")) {
            const std::string f = d.get<std::string>("fractionExpr");
            // v1912 ignores a fraction expression "0" (the value fraction is
            // then 1).
            if (!f.empty() && f != "0") impl_->fracExpr = ex::expandExpression(f, d, nullptr, 6, spec.type.c_str());
        }
        if (impl_->valueExpr.empty() && impl_->gradExpr.empty())
            throw std::runtime_error(where + ": The valueExpr was not defined!");
    } else if (impl_->valueExpr.empty()) {
        throw std::runtime_error(where + ": The valueExpr was not defined!");
    }
    impl_->fieldName = spec.fieldName;
    if (d.found("variables")) impl_->variables = ex::variableStrings(d, nullptr, 6, spec.type.c_str());
}

template <class T>
ExprPatchField<T>::ExprPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec,
                                  const io::Dictionary& d)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, exprSpec(ctx, patchi, spec, false),
                         spec.type),
      impl_(std::make_unique<Impl>()) {
    const std::string where = "patch " + ctx.patches()[patchi].name + ": " + spec.type + " uniformValue expression";
    // PatchFunction1Types::PatchExprField reads the exprDriver entries.
    for (const char* k : {"storedVariables", "delayedVariables", "globalScopes", "timelines", "lookuptables",
                          "lookuptables2D", "functionPlugins"})
        if (d.found(k)) io::refuse("boundary conditions", where + ": " + k);
    for (const char* k :
         {"type", "debug", "debug.scanner", "debug.parser", "searchInMemory", "searchFiles", "cacheReadFields"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();
    if (!d.found("expression")) throw std::runtime_error(where + ": no expression");
    impl_->valueExpr = ex::expandExpression(d.get<std::string>("expression"), d, nullptr, 6, "expression");
    impl_->fieldName = spec.fieldName;
    if (d.found("variables")) impl_->variables = ex::variableStrings(d, nullptr, 6, "expression");
}

namespace {
// Evaluates expressions on patch `patchi` of the condition of field `self`
// (exprFixedValue and the PatchFunction1 `expression`).
template <class T>
class PatchEvaluator {
public:
    PatchEvaluator(const FvContext& ctx, label patchi, const std::string& self, const PatchUpdateArgs& args,
                   std::vector<std::vector<double>>& faceCentres, const std::string& where)
        : ctx_(ctx), patchi_(patchi), self_(self), args_(args), faceCentres_(faceCentres), where_(where) {}
    // The values of `text` on the patch's faces, after the `variables`.
    std::vector<double> operator()(const std::string& text, const std::vector<std::string>& variables,
                                   ex::Kind kind) const;

private:
    const FvContext& ctx_;
    label patchi_;
    const std::string& self_;
    const PatchUpdateArgs& args_;
    std::vector<std::vector<double>>& faceCentres_;
    std::string where_;
};

template <class T>
std::vector<double> PatchEvaluator<T>::operator()(const std::string& text, const std::vector<std::string>& variables,
                                                  ex::Kind kind) const {
    const FvContext& ctx = ctx_;
    const std::string& where = where_;
    const PatchUpdateArgs& args = args_;
    const PolyMesh* pm = ctx.registry().polyMesh();
    if (!pm) io::refuse("boundary conditions", where + " in this solver (no mesh for the expressions)");
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    // FvMesh numbering (hostGeometry and ctx.patches() starts are shifted by
    // the coupled faces; pm's are not).
    std::vector<label> starts;
    for (const Patch& p : ctx.patches()) starts.push_back(p.start);
    if (faceCentres_.empty()) {
        for (std::size_t pi = 0; pi < pm->patches.size(); ++pi) {
            const Patch& p = pm->patches[pi];
            std::vector<double> c;
            if (p.type != "empty")
                for (label i = 0; i < p.size; ++i) put(c, g.faceCentres[static_cast<std::size_t>(starts[pi] + i)]);
            faceCentres_.push_back(std::move(c));
        }
    }
    ex::VolContext ec;
    ec.mesh = pm;
    ec.geom = &g;
    ec.geomPatchStarts = &starts;
    ec.time = ctx.registry().time();
    ec.faceCentres = &faceCentres_;
    ec.tool = "expression boundary condition";
    ec.patch = static_cast<int>(patchi_);
    ec.remoteVariables = true;
    const std::string& self = self_;
    ec.field = [&ctx, &args, &self](const std::string& name, int patch, ex::VolValue& out) {
        const FieldRegistry& r = ctx.registry();
        if (const VolField<scalar>* f = r.scalarField(name)) {
            volValues(ctx, f->internal().data(), f->boundary().data(), patch, out);
            return true;
        }
        if (const VolField<Vec3>* f = r.vectorField(name)) {
            volValues(ctx, f->internal().data(), f->boundary().data(), patch, out);
            return true;
        }
        // The condition's own field (fields of function objects are not
        // registered).
        if (name == self && args.boundary && (patch >= 0 || args.internal)) {
            volValues(ctx, static_cast<const T*>(args.internal), static_cast<const T*>(args.boundary), patch, out);
            return true;
        }
        if (patch >= 0) {
            if (const SurfaceField<scalar>* f = r.surfaceScalar(name)) {
                const Patch& p = ctx.patches()[static_cast<std::size_t>(patch)];
                out.kind = ex::Kind::scalar;
                out.cells = flatten(hostRange(f->boundaryData() + (p.start - ctx.nInternalFaces()), p.size));
                return true;
            }
        }
        return false;
    };
    ex::VolDriver driver(ec);
    driver.addVariables(variables);
    const ex::VolValue v = driver.parse(text);
    if (v.kind != kind)
        throw std::runtime_error(where + ": the expression \"" + text + "\" is not a " +
                                 (kind == ex::Kind::vector ? "vector" : "scalar") + " field");
    return v.cells;
}

template <class T>
std::vector<T> toValues(const std::vector<double>& c, label n) {
    std::vector<T> out(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        if constexpr (std::is_same_v<T, Vec3>)
            out[i] = Vec3(static_cast<scalar>(c[3 * i]), static_cast<scalar>(c[3 * i + 1]),
                          static_cast<scalar>(c[3 * i + 2]));
        else
            out[i] = static_cast<T>(c[static_cast<std::size_t>(i)]);
    }
    return out;
}
}  // namespace

template <class T>
void ExprPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    const FvContext& ctx = this->ctx_;
    const std::string where = "patch " + ctx.patches()[this->patchi_].name + ": " + this->type();
    const PatchEvaluator<T> eval(ctx, this->patchi_, impl_->fieldName, args, impl_->faceCentres, where);
    const label n = this->size_;
    constexpr ex::Kind want = std::is_same_v<T, Vec3> ? ex::Kind::vector : ex::Kind::scalar;
    const auto evaluate = [&](const std::string& text, ex::Kind kind) { return eval(text, impl_->variables, kind); };
    const auto toT = [&](const std::vector<double>& c) { return toValues<T>(c, n); };
    // Decomposed runs: every process evaluates, also with no faces here,
    // because sum/average/weightAverage/remote variables reduce over all.
    if (n == 0 && !dist::active()) return;
    if (impl_->valueExpr.empty())
        fillArray(this->refValue(), n, T{});
    else
        this->refValue().assign(toT(evaluate(impl_->valueExpr, want)));
    if (!mixed_) return;
    bool evalGrad = !impl_->gradExpr.empty();
    if (impl_->fracExpr.empty() || impl_->fracExpr == "1") {
        evalGrad = false;
        fillArray(this->valueFraction(), n, scalar(1));
    } else {
        const std::vector<double> f = evaluate(impl_->fracExpr, ex::Kind::scalar);
        std::vector<scalar> vf(f.begin(), f.end());
        this->valueFraction().assign(vf);
    }
    if (evalGrad)
        this->refGrad().assign(toT(evaluate(impl_->gradExpr, want)));
    else
        fillArray(this->refGrad(), n, T{});
}

// ------------------------------------------------------------- uniformMixed
template <class T>
struct UniformMixedPatchField<T>::Impl {
    // One PatchFunction1: a Function1 of time or an expression.
    template <class X>
    struct Part {
        std::unique_ptr<Function1<X>> f1;
        std::string expr;
        std::vector<std::string> variables;
        bool present() const { return f1 || !expr.empty(); }
    };
    Part<T> value, gradient;
    Part<scalar> fraction;
    std::string fieldName;
    std::vector<std::vector<double>> faceCentres;
};

template <class T>
UniformMixedPatchField<T>::~UniformMixedPatchField() = default;

namespace {
template <class X, class P>
void readPart(const io::Dictionary& d, const std::string& key, P& part, const std::string& where) {
    const io::Entry* e = d.findEntry(key);
    if (!e) return;
    if (e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "expression") {
        const io::Dictionary& f = e->dict();
        e->markUsed();
        for (const char* k : {"storedVariables", "delayedVariables", "globalScopes", "timelines", "lookuptables",
                              "lookuptables2D", "functionPlugins"})
            if (f.found(k)) io::refuse("boundary conditions", where + ": " + key + "/" + k);
        for (const char* k :
             {"debug", "debug.scanner", "debug.parser", "searchInMemory", "searchFiles", "cacheReadFields"})
            if (const io::Entry* x = f.findEntry(k)) x->markUsed();
        if (!f.found("expression")) throw std::runtime_error(where + ": " + key + " has no expression");
        part.expr = ex::expandExpression(f.get<std::string>("expression"), f, nullptr, 6, "expression");
        if (part.expr.empty()) throw std::runtime_error(where + ": " + key + " has an empty expression");
        if (f.found("variables")) part.variables = ex::variableStrings(f, nullptr, 6, "expression");
        return;
    }
    part.f1 = Function1<X>::New(key, d);
}
}  // namespace

template <class T>
UniformMixedPatchField<T>::UniformMixedPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::mixed, exprSpec(ctx, patchi, spec, true),
                         "uniformMixed"),
      impl_(std::make_unique<Impl>()) {
    const std::string where = "patch " + ctx.patches()[patchi].name + ": uniformMixed";
    if (!spec.dict) throw std::runtime_error(where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    readPart<T>(d, "uniformValue", impl_->value, where);
    readPart<T>(d, "uniformGradient", impl_->gradient, where);
    if (impl_->value.present() && impl_->gradient.present()) {
        readPart<scalar>(d, "uniformValueFraction", impl_->fraction, where);
        if (!impl_->fraction.present())
            throw std::runtime_error(where + ": uniformValueFraction is needed with uniformValue and uniformGradient");
    } else if (!impl_->value.present() && !impl_->gradient.present()) {
        throw std::runtime_error(where + ": Require either or both: uniformValue and uniformGradient");
    }
    impl_->fieldName = spec.fieldName;
}

template <class T>
void UniformMixedPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    const FvContext& ctx = this->ctx_;
    const label n = this->size_;
    if (n == 0 && !dist::active()) return;  // expressions reduce over every process
    const std::string where = "patch " + ctx.patches()[this->patchi_].name + ": uniformMixed";
    const PatchEvaluator<T> eval(ctx, this->patchi_, impl_->fieldName, args, impl_->faceCentres, where);
    const scalar t = ctx.registry().time();
    constexpr ex::Kind want = std::is_same_v<T, Vec3> ? ex::Kind::vector : ex::Kind::scalar;
    const auto partValues = [&](const auto& part, ex::Kind kind, auto zero) {
        using X = decltype(zero);
        if (part.f1) return std::vector<X>(static_cast<std::size_t>(n), part.f1->value(t));
        return toValues<X>(eval(part.expr, part.variables, kind), n);
    };
    if (impl_->value.present()) {
        this->refValue().assign(partValues(impl_->value, want, T{}));
        if (impl_->gradient.present())
            this->valueFraction().assign(partValues(impl_->fraction, ex::Kind::scalar, scalar(0)));
        else
            fillArray(this->valueFraction(), n, scalar(1));
    } else {
        fillArray(this->refValue(), n, T{});
        fillArray(this->valueFraction(), n, scalar(0));
    }
    if (impl_->gradient.present())
        this->refGrad().assign(partValues(impl_->gradient, want, T{}));
    else
        fillArray(this->refGrad(), n, T{});
}

template class UniformMixedPatchField<scalar>;
template class UniformMixedPatchField<Vec3>;
template class ExprPatchField<scalar>;
template class ExprPatchField<Vec3>;

namespace {

// The cells next to patch p of a field's (device) cell values.
template <class V>
std::vector<double> nextToPatch(const FvContext& ctx, const PolyMesh& pm, const Patch& p, const V* internal) {
    const std::vector<V> cells = hostRange(internal, ctx.nCells());
    std::vector<V> out(static_cast<std::size_t>(p.size));
    for (label i = 0; i < p.size; ++i)
        out[static_cast<std::size_t>(i)] =
            cells[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(p.start + i)])];
    return flatten(out);
}

// fvPatchField::snGrad of patch field pf (cells `internal`, boundary
// `boundary`, device arrays) on its patch.
template <class V>
std::vector<double> patchSnGrad(const FvContext& ctx, const PolyMesh& pm, const PatchField<V>& pf, label patchi,
                                const V* internal, const V* boundary) {
    const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
    const label nIn = ctx.nInternalFaces();
    std::vector<V> out(static_cast<std::size_t>(p.size), V{});
    if (pf.snGradZero() || p.size == 0) return flatten(out);
    if (pf.snGradFromValue()) {
        const std::vector<V> b = hostRange(boundary + (p.start - nIn), p.size);
        const std::vector<scalar> dc = hostRange(ctx.mesh().view().deltaCoeffs + p.start, p.size);
        const std::vector<V> cells = hostRange(internal, ctx.nCells());
        for (label i = 0; i < p.size; ++i) {
            const std::size_t k = static_cast<std::size_t>(i);
            out[k] = dc[k] * (b[k] - cells[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(p.start + i)])]);
        }
        return flatten(out);
    }
    Array<V> all(ctx.nBoundaryFaces());
    pf.snGrad(internal, all.data());
    return flatten(hostRange(all.data() + (p.start - nIn), p.size));
}

// Marks entry `key` of d and everything under it as read.
void markAllUsed(const io::Dictionary& d, const std::string& key) {
    if (const io::Entry* e = d.findEntry(key)) e->markUsed();
    if (const io::Dictionary* sub = d.findDict(key))
        for (const std::string& k : sub->keys()) markAllUsed(*sub, k);
}

// The names an expression calls as functions (`name(` or `fn:name(`).
bool callsFunction(const std::string& text, const std::string& name) {
    for (std::size_t at = text.find(name); at != std::string::npos; at = text.find(name, at + 1)) {
        const bool startOk = at == 0 || !(std::isalnum(static_cast<unsigned char>(text[at - 1])) ||
                                          text[at - 1] == '_' || text[at - 1] == '.');
        std::size_t e = at + name.size();
        while (e < text.size() && std::isspace(static_cast<unsigned char>(text[e]))) ++e;
        if (startOk && e < text.size() && text[e] == '(') return true;
    }
    return false;
}

}  // namespace

template <class T>
struct PatchExpression<T>::Impl {
    const FvContext* ctx;
    label patchi;
    std::string fieldName, where, expr;
    std::vector<std::string> variables;
    mutable std::vector<std::vector<double>> faceCentres;
};

template <class T>
PatchExpression<T>::~PatchExpression() = default;

template <class T>
PatchExpression<T>::PatchExpression(const FvContext& ctx, label patchi, const io::Dictionary& d, std::string fieldName,
                                    std::string where)
    : impl_(std::make_unique<Impl>()) {
    Impl& m = *impl_;
    m.ctx = &ctx;
    m.patchi = patchi;
    m.fieldName = std::move(fieldName);
    m.where = std::move(where);
    for (const char* k : {"storedVariables", "delayedVariables", "globalScopes", "timelines", "lookuptables",
                          "lookuptables2D", "functionPlugins"})
        if (d.found(k)) io::refuse("PatchFunction1", m.where + ": expression with " + k);
    for (const char* k : {"debug", "debugScanner", "debugParser", "searchInMemory", "searchFiles", "cacheReadFields"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();
    if (!d.found("expression")) throw std::runtime_error(m.where + ": The expression was not defined!");
    // A quoted string or #{ ... #} (expressions::exprString).
    std::string text;
    {
        const io::Entry* e = d.findEntry("expression");
        io::TokenStream ts(e->stream(), d.path() + "/expression");
        const io::Token t = ts.next();
        if (!(t.isString() || t.isWord() || t.type == io::Token::Type::Verbatim) || !ts.eof())
            throw std::runtime_error(m.where + ": expression must be a string or #{ ... #}");
        text = t.text;
        e->markUsed();
    }
    m.expr = ex::expandExpression(text, d, nullptr, 6, "expression");
    if (m.expr.empty()) throw std::runtime_error(m.where + ": The expression was not defined!");
    if (d.found("variables")) m.variables = ex::variableStrings(d, nullptr, 6, "expression");
    // Function1 entries the expression may call (exprDriver::readDict).
    for (const char* k : {"functions<scalar>", "functions<vector>"}) {
        const io::Dictionary* fd = d.findDict(k);
        if (!fd) continue;
        for (const std::string& name : fd->keys()) {
            bool called = callsFunction(m.expr, name);
            for (const std::string& v : m.variables) called = called || callsFunction(v, name);
            if (called)
                io::refuse("PatchFunction1", m.where + ": expression calling its " + std::string(k) + " entry " + name);
        }
        // Not called: constructing them would change nothing.
        markAllUsed(d, k);
    }
}

template <class T>
std::vector<T> PatchExpression<T>::evaluate(const PatchUpdateArgs& args, const PatchField<T>& self, double x) const {
    const Impl& m = *impl_;
    const FvContext& ctx = *m.ctx;
    const PolyMesh* pm = ctx.registry().polyMesh();
    if (!pm) io::refuse("PatchFunction1", m.where + " in this solver (no mesh for the expression)");
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    std::vector<label> starts;  // FvMesh numbering, as hostGeometry
    for (const Patch& p : ctx.patches()) starts.push_back(p.start);
    if (m.faceCentres.empty()) {
        for (std::size_t pi = 0; pi < pm->patches.size(); ++pi) {
            const Patch& p = pm->patches[pi];
            std::vector<double> c;
            if (p.type != "empty")
                for (label i = 0; i < p.size; ++i) put(c, g.faceCentres[static_cast<std::size_t>(starts[pi] + i)]);
            m.faceCentres.push_back(std::move(c));
        }
    }
    const FieldRegistry& r = ctx.registry();
    ex::VolContext ec;
    ec.mesh = pm;
    ec.geom = &g;
    ec.time = r.time();
    ec.faceCentres = &m.faceCentres;
    ec.geomPatchStarts = &starts;
    ec.tool = "PatchFunction1 expression";
    ec.patch = static_cast<int>(m.patchi);
    ec.remoteVariables = true;
    ec.hasTimeStep = true;
    ec.deltaT = r.deltaT();
    ec.arg = x;
    const std::string& own = m.fieldName;
    ec.field = [&ctx, &args, &own](const std::string& name, int patch, ex::VolValue& out) {
        const FieldRegistry& reg = ctx.registry();
        if (name == own && args.boundary && (patch >= 0 || args.internal)) {
            volValues(ctx, static_cast<const T*>(args.internal), static_cast<const T*>(args.boundary), patch, out);
            return true;
        }
        if (const VolField<scalar>* f = reg.scalarField(name)) {
            volValues(ctx, f->internal().data(), f->boundary().data(), patch, out);
            return true;
        }
        if (const VolField<Vec3>* f = reg.vectorField(name)) {
            volValues(ctx, f->internal().data(), f->boundary().data(), patch, out);
            return true;
        }
        if (patch >= 0) {
            if (const SurfaceField<scalar>* f = reg.surfaceScalar(name)) {
                const Patch& p = ctx.patches()[static_cast<std::size_t>(patch)];
                out.kind = ex::Kind::scalar;
                out.cells = flatten(hostRange(f->boundaryData() + (p.start - ctx.nInternalFaces()), p.size));
                return true;
            }
        }
        return false;
    };
    const label patchi = m.patchi;
    ec.patchField = [&ctx, &args, &own, &self, pm, patchi](const std::string& name, bool snGrad, ex::VolValue& out) {
        const FieldRegistry& reg = ctx.registry();
        const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
        if (name == own && args.internal && args.boundary) {
            out.kind = std::is_same_v<T, Vec3> ? ex::Kind::vector : ex::Kind::scalar;
            const T* in = static_cast<const T*>(args.internal);
            out.cells = snGrad ? patchSnGrad(ctx, *pm, self, patchi, in, static_cast<const T*>(args.boundary))
                               : nextToPatch(ctx, *pm, p, in);
            return true;
        }
        if (const VolField<scalar>* f = reg.scalarField(name)) {
            out.kind = ex::Kind::scalar;
            out.cells = snGrad ? patchSnGrad(ctx, *pm, f->patchField(patchi), patchi, f->internal().data(),
                                             f->boundary().data())
                               : nextToPatch(ctx, *pm, p, f->internal().data());
            return true;
        }
        if (const VolField<Vec3>* f = reg.vectorField(name)) {
            out.kind = ex::Kind::vector;
            out.cells = snGrad ? patchSnGrad(ctx, *pm, f->patchField(patchi), patchi, f->internal().data(),
                                             f->boundary().data())
                               : nextToPatch(ctx, *pm, p, f->internal().data());
            return true;
        }
        return false;
    };
    ex::VolDriver driver(ec);
    driver.addVariables(m.variables);
    const ex::VolValue v = driver.parse(m.expr);
    constexpr ex::Kind want = std::is_same_v<T, Vec3> ? ex::Kind::vector : ex::Kind::scalar;
    if (v.kind != want)
        throw std::runtime_error(m.where + ": the expression is not a " +
                                 (want == ex::Kind::vector ? std::string("vector") : std::string("scalar")) + " field");
    const label n = ctx.patches()[static_cast<std::size_t>(m.patchi)].size;
    std::vector<T> out(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        if constexpr (std::is_same_v<T, Vec3>)
            out[i] = Vec3(static_cast<scalar>(v.cells[3 * i]), static_cast<scalar>(v.cells[3 * i + 1]),
                          static_cast<scalar>(v.cells[3 * i + 2]));
        else
            out[i] = static_cast<T>(v.cells[static_cast<std::size_t>(i)]);
    }
    return out;
}

template class PatchExpression<scalar>;
template class PatchExpression<Vec3>;

}  // namespace vela::fv
