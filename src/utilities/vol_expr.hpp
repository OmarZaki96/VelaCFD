// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's volume-field expression language (the
// expressions::volumeExpr parser behind setExprFields): scalar, vector and
// logical cell fields with their patch values, evaluated eagerly.
#pragma once

#include <array>
#include <functional>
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
    // Values per patch point (point-patch expressions: pts(), point(),
    // point fields) instead of per face; the two never combine.
    bool point = false;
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
    // The first face of each patch in geom's face numbering when it is not
    // the PolyMesh's (FvMesh geometry: the faces of coupled patches come
    // first, after the internal faces); null: the PolyMesh patch starts.
    const std::vector<label>* geomPatchStarts = nullptr;
    const char* tool = "setExprFields";
    // >= 0: patch expressions (setExprBoundaryFields) on this patch: values
    // are per face, pos() is the face centres, area() magSf, face() Sf,
    // weightAverage/weightSum are area-weighted; no dimensions are tracked.
    int patch = -1;
    // Fields known by name (expression boundary conditions: the run's
    // fields): fills `out` with the values of field `name` for patch `patch`
    // (its patch values) or, with patch < 0, its cell and patch values;
    // false when there is no such field. Without it, field names are
    // unknown (the utilities do not read fields).
    std::function<bool(const std::string& name, int patch, VolValue& out)> field = {};
    // Remote variables "name{patch} = expression" (OpenFOAM's
    // fvExprDriver::evaluateVariableRemote: the expression on that patch, or
    // on the cells for {internalField}/{volume}, reduced to its plain
    // average); refused when false.
    bool remoteVariables = false;
    // OpenFOAM v2412's `functions<scalar>` of an expression dictionary:
    // fn:name(x) is the Function1 `name` of each value of x.
    std::map<std::string, std::function<double(double)>> functions = {};
    // cellZone(name) selections (OpenFOAM v2412's function objects): fills
    // `cells` with the zone's cells, false when there is no such zone.
    // Without it they are refused (v1912).
    std::function<bool(const std::string& name, std::vector<label>& cells)> cellZone = {};
    // Patch expressions of a run (OpenFOAM's patchExpr driver): the values
    // of field `name` in the cells next to the patch (internalField(name))
    // or its patch snGrad (snGrad(name)); false when there is no such
    // field. Without it both are refused.
    std::function<bool(const std::string& name, bool snGrad, VolValue& out)> patchField = {};
    // deltaT() and arg() (the PatchFunction1's argument, its time) of a
    // run's patch expressions; refused unless hasTimeStep.
    bool hasTimeStep = false;
    double deltaT = 0;
    double arg = 0;
    // Point-patch expressions (exprValue on point fields): the current
    // positions of the patch's points (in OpenFOAM's localPoints order),
    // pts() and point(value) give point values. The result must be point
    // values. geom may then be null (face geometry is refused).
    const std::vector<Vec3>* patchPoints = nullptr;
};

class VolDriver {
public:
    explicit VolDriver(VolContext ctx);
    // The `variables` entry of an expression dictionary: each
    // "name = expression" (';'-separated) evaluated in order.
    void addVariables(const std::vector<std::string>& items);
    VolValue parse(const std::string& text);

private:
    VolValue remoteValue(std::string remote, const std::string& expr);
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
