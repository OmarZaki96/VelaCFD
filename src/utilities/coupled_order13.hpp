// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's coupled patches, shared by the utilities that write them:
// the ordering of a cyclic pair (coupledPolyPatch::initOrder/order) and
// the cyclic transform computed from the patch geometry
// (cyclicTransform), with OpenFOAM 13's face centres and areas.
#pragma once

#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/hex_refinement.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

using FaceVerts = std::vector<std::vector<label>>;

// face::areaAndCentre (OpenFOAM 13).
Vec3 faceCentre13(const std::vector<Vec3>& pts, const std::vector<label>& f);
Vec3 faceArea13(const std::vector<Vec3>& pts, const std::vector<label>& f);

// cyclicTransform (OpenFOAM 13): its type, rotation or separation, and
// whether it is complete (all values known).
struct CyclicTransform13 {
    enum class Type { unspecified, none, rotational, translational };
    Type type = Type::unspecified;
    Vec3 axis{}, centre{}, separation{};
    double angle = 0;  // radians
    bool complete = false;

    // From a patch dictionary (transformType/transform, rotationAxis,
    // rotationCentre, rotationAngle in degrees, separation).
    static CyclicTransform13 fromDict(const io::Dictionary& d, bool defaultIsNone);
    CyclicTransform13 inverse() const;
    Vec3 transformPosition(const Vec3& p) const;
    // transformer::scaling(s I) & this: axis (normalised), centre and
    // separation scaled.
    CyclicTransform13 scaled(double s) const;
    // The written entries (transformType, ...), at 16 digits.
    void write(io::Dictionary& d) const;
};

// The transform of a patch whose own transform is `self` and whose
// neighbour's is `nbr`, from both patches' face centres and areas
// (cyclicTransform's geometric constructor). Throws when the patches are
// not similar within `matchTolerance` or the transforms disagree.
CyclicTransform13 calcTransform13(const std::string& name, const std::vector<Vec3>& ctrs,
                                  const std::vector<Vec3>& areas, const CyclicTransform13& self,
                                  const std::string& nbrName, const std::vector<Vec3>& nbrCtrs,
                                  const std::vector<Vec3>& nbrAreas, const CyclicTransform13& nbr,
                                  double matchTolerance);

// The order of a cyclic pair: faceMap (old -> new position) and the first
// point of each face, for the owner patch `own` and its neighbour `nbr`.
// `nbrTransform` maps the owner's seed faces onto the neighbour side.
void order13(const std::vector<Vec3>& pts, const FaceVerts& own, const FaceVerts& nbr, std::vector<label>& ownMap,
             std::vector<label>& ownPt, std::vector<label>& nbrMap, std::vector<label>& nbrPt,
             const CyclicTransform13* nbrTransform = nullptr);

// polyTopoChange's ordering of cyclic pairs in OpenFOAM 13
// (coupledPolyPatch::order: a walk over each owner half and its
// neighbour), applied to the boundary faces of `m` (faces rotated to
// start where the walk entered them). Returns the old face of each new
// face, or nothing when `m` has no cyclic pair.
std::vector<label> orderCyclics13(PolyMesh& m, const io::MeshExtras& extras);

// hexRef8's sync of the new mid points of coupled (cyclic) edges and faces
// in OpenFOAM 13 (syncTools with a componentwise max: a face side takes the
// max of its own and its partner's moved over; an edge's second side then
// takes the first side's value, moved back), for the engine's current
// mesh. Nothing when the mesh has no cyclic pair.
void setCyclicPositionSync13(HexRefinement& hex, const io::MeshExtras& extras);

}  // namespace vela::utilities
