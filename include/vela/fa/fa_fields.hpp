// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Finite-area fields (OpenFOAM v1912's areaScalarField/areaVectorField and
// edge fields) and their boundary conditions: fixedValue, zeroGradient,
// mixed, inletOutlet, symmetry, slip and calculated. Area fields hold one
// value per face and one per boundary edge; edge fields one value per edge
// (internal edges, then the patches' edges). The patch coefficient
// functions (valueInternalCoeffs, gradientBoundaryCoeffs, ...) follow the
// v1912 faPatchField classes operation for operation, quirks included: a
// scalar symmetry patch has valueInternalCoeffs 0 (it acts as a fixed
// value at its last evaluated value in convection terms). Processor patches
// (decomposed runs) hold the neighbouring processor's face values, refreshed
// by evaluate() (v1912 processorFaPatchField; collective).
#pragma once

#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/fa/fa_mesh.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/values.hpp"

namespace vela::fa {

// ClampedPlate: v2412 clampedPlate (a fixed value of zero that also zeroes
// the face values beside the patch when evaluated).
enum class BcKind {
    Calculated,
    FixedValue,
    ZeroGradient,
    Mixed,
    InletOutlet,
    Symmetry,
    Empty,
    Processor,
    ClampedPlate
};

template <class T>
struct PatchField {
    BcKind kind = BcKind::Calculated;
    std::string type;
    std::vector<T> value;  // patch values
    std::vector<T> refValue, refGrad;
    std::vector<double> valueFraction;
    std::string phiName = "phi";
    io::Dictionary writeDict;  // entries written between type and value
    bool updated = false;
    // v2412 inletOutlet: valueFraction = neg(phi) (zero flux takes the
    // patch-internal value; v1912: 1 - pos(phi) takes inletValue).
    bool negFlux = false;
};

// Looks up an edge scalar field (nEdges values) by name, e.g. the flux of
// an inletOutlet patch.
using EdgeLookup = std::function<const std::vector<double>*(const std::string&)>;

template <class T>
class AreaField {
public:
    AreaField() = default;
    AreaField(const FaMesh& m, std::string n, io::DimensionSet d, const T& v, BcKind kind = BcKind::Calculated)
        : mesh(&m), name(std::move(n)), dims(d), internal(static_cast<std::size_t>(m.nFaces()), v) {
        for (const FaPatch& p : m.patches) {
            PatchField<T> pf;
            pf.kind = p.type == "empty"       ? BcKind::Empty
                      : p.type == "symmetry"  ? BcKind::Symmetry
                      : p.type == "processor" ? BcKind::Processor
                                              : kind;
            pf.type = pf.kind == BcKind::Symmetry       ? "symmetry"
                      : pf.kind == BcKind::Empty        ? "empty"
                      : pf.kind == BcKind::Processor    ? "processor"
                      : pf.kind == BcKind::ZeroGradient ? "zeroGradient"
                                                        : "calculated";
            pf.value.assign(static_cast<std::size_t>(p.size()), v);
            bf.push_back(std::move(pf));
        }
    }

    const FaMesh* mesh = nullptr;
    std::string name;
    io::DimensionSet dims;
    std::vector<T> internal;
    std::vector<PatchField<T>> bf;
    std::vector<T> oldInternal;  // old-time internal values
    EdgeLookup lookup;

    std::size_t edgeFace(std::size_t p, std::size_t i) const {
        return static_cast<std::size_t>(mesh->owner[static_cast<std::size_t>(mesh->patches[p].start) + i]);
    }
    std::size_t edgeOf(std::size_t p, std::size_t i) const {
        return static_cast<std::size_t>(mesh->patches[p].start) + i;
    }
    T pif(std::size_t p, std::size_t i) const { return internal[edgeFace(p, i)]; }
    P3 nHat(std::size_t p, std::size_t i) const {
        const std::size_t e = edgeOf(p, i);
        return mesh->Le[e] / mesh->magLe[e];
    }
    double dc(std::size_t p, std::size_t i) const { return mesh->deltaCoeffs[edgeOf(p, i)]; }

    void updateCoeffs(std::size_t p) {
        PatchField<T>& pf = bf[p];
        if (pf.updated) return;
        if (pf.kind == BcKind::InletOutlet) {
            const std::vector<double>* phi = lookup ? lookup(pf.phiName) : nullptr;
            if (!phi) throw std::runtime_error("field " + name + ": inletOutlet flux " + pf.phiName + " not found");
            for (std::size_t i = 0; i < pf.value.size(); ++i) {
                const double f = (*phi)[edgeOf(p, i)];
                pf.valueFraction[i] = pf.negFlux ? (f < 0 ? 1.0 : 0.0) : 1.0 - pos(f);
            }
        }
        pf.updated = true;
    }
    void updateCoeffs() {
        for (std::size_t p = 0; p < bf.size(); ++p) updateCoeffs(p);
    }

    // correctBoundaryConditions(): each patch's evaluate() (processor
    // patches receive the neighbours' face values; collective).
    void evaluate() {
        exchangeProcessor();
        for (std::size_t p = 0; p < bf.size(); ++p) evaluatePatch(p);
    }
    void exchangeProcessor() {
        if (!mesh->hasProcessorPatches()) return;
        const std::vector<T> nbr = mesh->neighbourValues(internal);
        for (std::size_t p = 0; p < bf.size(); ++p) {
            if (bf[p].kind != BcKind::Processor) continue;
            for (std::size_t i = 0; i < bf[p].value.size(); ++i) bf[p].value[i] = nbr[edgeOf(p, i)];
        }
    }
    bool coupled(std::size_t p) const { return bf[p].kind == BcKind::Processor; }
    double w(std::size_t p, std::size_t i) const { return mesh->weights[edgeOf(p, i)]; }
    void evaluatePatch(std::size_t p) {
        {
            if (!bf[p].updated) updateCoeffs(p);
            PatchField<T>& pf = bf[p];
            const std::size_t n = pf.value.size();
            switch (pf.kind) {
                case BcKind::ZeroGradient:
                    for (std::size_t i = 0; i < n; ++i) pf.value[i] = pif(p, i);
                    break;
                case BcKind::Mixed:
                case BcKind::InletOutlet:
                    for (std::size_t i = 0; i < n; ++i) {
                        const double f = pf.valueFraction[i];
                        pf.value[i] = f * pf.refValue[i] + (1.0 - f) * (pif(p, i) + pf.refGrad[i] / dc(p, i));
                    }
                    break;
                case BcKind::Symmetry:
                    for (std::size_t i = 0; i < n; ++i) pf.value[i] = symmetryValue(p, i);
                    break;
                case BcKind::ClampedPlate:
                    // clampedPlateFaPatchField<scalar>::evaluate.
                    for (std::size_t i = 0; i < n; ++i) pf.value[i] = zeroValue<T>();
                    for (std::size_t i = 0; i < n; ++i) internal[edgeFace(p, i)] = zeroValue<T>();
                    break;
                default:
                    break;
            }
            pf.updated = false;
        }
    }

    // Patch coefficient functions (v1912 faPatchField family).
    std::vector<T> valueInternalCoeffs(std::size_t p) const {
        const PatchField<T>& pf = bf[p];
        std::vector<T> r(pf.value.size());
        for (std::size_t i = 0; i < r.size(); ++i) {
            switch (pf.kind) {
                case BcKind::FixedValue:
                case BcKind::ClampedPlate:
                    r[i] = zeroValue<T>();
                    break;
                case BcKind::ZeroGradient:
                    r[i] = one();
                    break;
                case BcKind::Mixed:
                case BcKind::InletOutlet:
                    r[i] = one() * (1.0 - pf.valueFraction[i]);
                    break;
                case BcKind::Symmetry:
                    r[i] = minus(one(), transformDiag(p, i));
                    break;
                case BcKind::Processor:
                    r[i] = one() * w(p, i);
                    break;
                default:
                    notCoeffs(p);
            }
        }
        return r;
    }
    std::vector<T> valueBoundaryCoeffs(std::size_t p) const {
        const PatchField<T>& pf = bf[p];
        std::vector<T> r(pf.value.size());
        for (std::size_t i = 0; i < r.size(); ++i) {
            switch (pf.kind) {
                case BcKind::FixedValue:
                case BcKind::ClampedPlate:
                    r[i] = pf.value[i];
                    break;
                case BcKind::ZeroGradient:
                    r[i] = zeroValue<T>();
                    break;
                case BcKind::Mixed:
                case BcKind::InletOutlet: {
                    const double f = pf.valueFraction[i];
                    r[i] = f * pf.refValue[i] + (1.0 - f) * pf.refGrad[i] / dc(p, i);
                    break;
                }
                case BcKind::Symmetry:
                    r[i] = minus(pf.value[i], cmptMultiply(minus(one(), transformDiag(p, i)), pif(p, i)));
                    break;
                case BcKind::Processor:
                    r[i] = one() * (1.0 - w(p, i));
                    break;
                default:
                    notCoeffs(p);
            }
        }
        return r;
    }
    std::vector<T> gradientInternalCoeffs(std::size_t p) const {
        const PatchField<T>& pf = bf[p];
        std::vector<T> r(pf.value.size());
        for (std::size_t i = 0; i < r.size(); ++i) {
            switch (pf.kind) {
                case BcKind::FixedValue:
                case BcKind::ClampedPlate:
                    r[i] = -one() * dc(p, i);
                    break;
                case BcKind::ZeroGradient:
                    r[i] = zeroValue<T>();
                    break;
                case BcKind::Mixed:
                case BcKind::InletOutlet:
                    r[i] = -one() * pf.valueFraction[i] * dc(p, i);
                    break;
                case BcKind::Symmetry:
                    r[i] = symmetryGradInternal(p, i);
                    break;
                case BcKind::Processor:
                    r[i] = -one() * dc(p, i);
                    break;
                default:
                    notCoeffs(p);
            }
        }
        return r;
    }
    std::vector<T> gradientBoundaryCoeffs(std::size_t p) const {
        const PatchField<T>& pf = bf[p];
        std::vector<T> r(pf.value.size());
        for (std::size_t i = 0; i < r.size(); ++i) {
            switch (pf.kind) {
                case BcKind::FixedValue:
                case BcKind::ClampedPlate:
                    r[i] = dc(p, i) * pf.value[i];
                    break;
                case BcKind::ZeroGradient:
                    r[i] = zeroValue<T>();
                    break;
                case BcKind::Mixed:
                case BcKind::InletOutlet: {
                    const double f = pf.valueFraction[i];
                    r[i] = f * dc(p, i) * pf.refValue[i] + (1.0 - f) * pf.refGrad[i];
                    break;
                }
                case BcKind::Symmetry:
                    r[i] = minus(snGrad(p, i), cmptMultiply(symmetryGradInternal(p, i), pif(p, i)));
                    break;
                case BcKind::Processor:
                    r[i] = -(-one() * dc(p, i));
                    break;
                default:
                    notCoeffs(p);
            }
        }
        return r;
    }
    T snGrad(std::size_t p, std::size_t i) const {
        const PatchField<T>& pf = bf[p];
        switch (pf.kind) {
            case BcKind::ZeroGradient:
                return zeroValue<T>();
            case BcKind::Mixed:
            case BcKind::InletOutlet: {
                const double f = pf.valueFraction[i];
                return f * (pf.refValue[i] - pif(p, i)) * dc(p, i) + (1.0 - f) * pf.refGrad[i];
            }
            case BcKind::Symmetry:
                return symmetrySnGrad(p, i);
            default:
                return (pf.value[i] - pif(p, i)) * dc(p, i);  // faPatchField::snGrad
        }
    }

    // Values on all edges (internal entries unset) - the boundary part.
    T boundaryValue(std::size_t e) const {
        for (std::size_t p = 0; p < bf.size(); ++p) {
            const std::size_t s = static_cast<std::size_t>(mesh->patches[p].start);
            if (e >= s && e < s + bf[p].value.size()) return bf[p].value[e - s];
        }
        return zeroValue<T>();
    }

private:
    static T one();
    static double minus(double a, double b) { return a - b; }
    static P3 minus(const P3& a, const P3& b) { return a - b; }
    [[noreturn]] void notCoeffs(std::size_t p) const {
        throw std::runtime_error("field " + name + ": patch " + mesh->patches[p].name + " of type " + bf[p].type +
                                 " cannot be used in an implicit term");
    }
    // basicSymmetry snGradTransformDiag: 1 for scalars, (|nx|, |ny|, |nz|) for vectors.
    T transformDiag(std::size_t p, std::size_t i) const;
    T symmetryValue(std::size_t p, std::size_t i) const;
    T symmetrySnGrad(std::size_t p, std::size_t i) const;
    T symmetryGradInternal(std::size_t p, std::size_t i) const;
};

template <>
inline double AreaField<double>::one() {
    return 1.0;
}
template <>
inline P3 AreaField<P3>::one() {
    return {1.0, 1.0, 1.0};
}
template <>
inline double AreaField<double>::transformDiag(std::size_t, std::size_t) const {
    return 1.0;
}
template <>
inline P3 AreaField<P3>::transformDiag(std::size_t p, std::size_t i) const {
    const P3 n = nHat(p, i);
    return {mag(n[0]), mag(n[1]), mag(n[2])};
}
// I - 2 n n
inline T33 reflection(const P3& n) {
    T33 t{};
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            t[static_cast<std::size_t>(3 * a + b)] =
                (a == b ? 1.0 : 0.0) - 2.0 * (n[static_cast<std::size_t>(a)] * n[static_cast<std::size_t>(b)]);
    return t;
}
template <>
inline double AreaField<double>::symmetryValue(std::size_t p, std::size_t i) const {
    return pif(p, i);
}
template <>
inline P3 AreaField<P3>::symmetryValue(std::size_t p, std::size_t i) const {
    const P3 v = pif(p, i);
    return (v + transform(reflection(nHat(p, i)), v)) / 2.0;
}
template <>
inline double AreaField<double>::symmetrySnGrad(std::size_t, std::size_t) const {
    return 0.0;
}
template <>
inline P3 AreaField<P3>::symmetrySnGrad(std::size_t p, std::size_t i) const {
    const P3 v = pif(p, i);
    return (transform(reflection(nHat(p, i)), v) - v) * (dc(p, i) / 2.0);
}
template <>
inline double AreaField<double>::symmetryGradInternal(std::size_t, std::size_t) const {
    return 0.0;
}
template <>
inline P3 AreaField<P3>::symmetryGradInternal(std::size_t p, std::size_t i) const {
    return -dc(p, i) * transformDiag(p, i);
}

// An edge field: one value per edge.
template <class T>
using EdgeField = std::vector<T>;

}  // namespace vela::fa
