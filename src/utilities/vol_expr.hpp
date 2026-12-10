// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's volume-field expression language (the
// expressions::volumeExpr parser behind setExprFields): scalar, vector and
// logical cell fields with their patch values, evaluated eagerly.
#pragma once

#include <array>
#include <map>
#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities::expr {

enum class Kind { scalar, vector, logical };

// A volume field: cell values and, per patch, the patch values (empty
// patches hold none). `known[p]` is false where OpenFOAM leaves the patch
// values uninitialised (vol(), and anything computed from it).
struct VolValue {
    Kind kind = Kind::scalar;
    std::vector<double> cells;
    std::vector<std::vector<double>> patches;
    std::vector<char> known;
    // Dimension exponents: OpenFOAM checks them in pow() (always) and keeps
    // them through the operations that act on the field itself.
    std::array<double, 7> dims{};
    // pos() and what OpenFOAM computes in its storage: the patch values are
    // slices of the mesh face centres (VolContext::faceCentres), shared
    // and modified in place.
    bool sliced = false;
    int nc() const { return kind == Kind::vector ? 3 : 1; }
};

struct VolContext {
    const PolyMesh* mesh = nullptr;
    const MeshGeometry* geom = nullptr;
    double time = 0;
    int precision = 6;  // IOstream precision (writePrecision)
    // The mesh's boundary face centres per patch (empty patches: none). In
    // v1912 the patch values of pos() alias them, so operations done in
    // pos()'s storage (pos() - c, -pos(), ...) change them for the rest of
    // the run; the caller keeps this across expressions and times.
    std::vector<std::vector<double>>* faceCentres = nullptr;
    const char* tool = "setExprFields";
    // >= 0: patch expressions (setExprBoundaryFields) on this patch: values
    // are per face, pos() is the face centres, area() magSf, face() Sf,
    // weightAverage/weightSum are area-weighted; no dimensions are tracked.
    int patch = -1;
};

class VolDriver {
public:
    explicit VolDriver(VolContext ctx);
    // The `variables` entry of an expression dictionary: each
    // "name = expression" (';'-separated) evaluated in order.
    void addVariables(const std::vector<std::string>& items);
    VolValue parse(const std::string& text);

private:
    VolContext ctx_;
    std::map<std::string, VolValue> variables_;
    friend class Parser;
};

// exprString expansion: comments stripped, $[name] / $[(vector) name]
// replaced from `dict` (scoped, then `parent`), then $name / ${name}.
std::string expandExpression(std::string s, const io::Dictionary& dict, const io::Dictionary* parent, int precision,
                             const char* tool);

// exprTools::getList: a string or a list of strings, each expanded.
std::vector<std::string> variableStrings(const io::Dictionary& dict, const io::Dictionary* parent, int precision,
                                         const char* tool);

}  // namespace vela::utilities::expr
