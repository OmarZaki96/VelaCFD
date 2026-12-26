// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Molecular dynamics cloud of OpenFOAM v1912 (mdFoam, mdEquilibrationFoam
// and mdInitialise), written from its documented algorithm:
//   - rigid molecules made of sites (constant/moleculeProperties), with
//     their principal axes and moments of inertia,
//   - site-site pair potentials tabulated at rMin + k dr and interpolated
//     linearly (system/potentialDict: lennardJones, dampedCoulomb, coulomb,
//     maitlandSmith, azizChen, exponentialRepulsion, noInteraction; energy
//     scaling noScaling, shifted, shiftedForce, sigmoid, doubleSigmoid),
//     electrostatics between charged sites, tether potentials,
//   - velocity Verlet with the symplectic splitting of the rotation
//     (Dullweber, Leimkuhler and McLachlan) in four parts per step,
//   - interacting cells within rCutMax of each other (cell bounding boxes),
//   - specular walls; molecules leave through other patches.
//   - decomposed runs: molecules cross processor patches, and those of the
//     cells of other processors within rCutMax are referred (as
//     InteractionLists' referred particles).
// The cloud runs on the host, one molecule at a time, in OpenFOAM's order.

#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::lagrangian {

struct MdVec {
    double x = 0, y = 0, z = 0;
};
struct MdTensor {
    double xx = 0, xy = 0, xz = 0, yx = 0, yy = 0, yz = 0, zx = 0, zy = 0, zz = 0;
};

// One site-site potential (OpenFOAM pairPotential with its energy scaling
// function).
class MdPairPotential {
public:
    MdPairPotential(const std::string& name, const io::Dictionary& dict);
    double force(double r) const;
    double energy(double r) const;
    double unscaledEnergy(double r) const;
    double scaledEnergy(double r) const;
    double energyDerivative(double r, bool scaled) const;
    // "r energy force" lines, as OpenFOAM writes them (writeTables yes).
    void writeTables(const std::string& path, int precision) const;

    std::string name, type;
    double rCut = 0, rCutSqr = 0, rMin = 0, dr = 0;
    bool writeTablesFlag = false;

private:
    void scaleEnergy(double& e, double r) const;
    // Potential coefficients (meaning depends on type).
    double c_[10] = {};
    std::string esf_;
    double esfCoeffs_[4] = {};
    double eAtRCut_ = 0, deDrAtRCut_ = 0;
    std::vector<double> forceLookup_, energyLookup_;
};

struct MdTether {
    std::string type;
    double springConstant = 0, rR = 0, mu = 0, alpha = 0, rOrbit = 0;
    MdVec force(const MdVec& r) const;
    double energy(const MdVec& r) const;
};

// OpenFOAM's potential: ids, site ids and the potentials between them.
class MdPotential {
public:
    // mdFoam/mdEquilibrationFoam: constant/idList, constant/moleculeProperties
    // and system/potentialDict.
    MdPotential(const io::Case& c, std::ostream& log);
    // mdInitialise: the molecule ids of system/mdInitialiseDict (no
    // potentials are read).
    MdPotential(const io::Case& c, const io::Dictionary& mdInitialiseDict);
    // constant/idList (mdInitialise).
    void writeIdList(const std::string& caseDir) const;

    label pairIndex(label a, label b) const;
    const MdPairPotential& pair(label a, label b) const { return pairs_[static_cast<std::size_t>(pairIndex(a, b))]; }
    const MdPairPotential& electrostatic() const { return *electrostatic_; }
    bool hasPairPotentials() const { return electrostatic_ != nullptr; }
    const MdTether& tether(label id) const;

    std::vector<std::string> idList, siteIdList, tetherSiteIdList;
    label nPairPotIds = 0;
    std::vector<label> removalOrder;
    double potentialEnergyLimit = 0;
    double rCutMax = 0, rCutMaxSqr = 0;
    MdVec gravity;

private:
    void setSiteIdList(const io::Dictionary& moleculeProperties);
    std::vector<MdPairPotential> pairs_;
    std::unique_ptr<MdPairPotential> electrostatic_;
    std::vector<MdTether> tethers_;
    std::vector<label> tetherIdMap_;
};

struct MdConstProps {
    std::vector<MdVec> siteReferencePositions;
    std::vector<double> siteMasses, siteCharges;
    std::vector<label> siteIds;
    std::vector<bool> pairPotentialSites, electrostaticSites;
    MdVec momentOfInertia;  // diagonal
    double mass = 0;
    bool linearMolecule() const { return momentOfInertia.x < 0 && momentOfInertia.y > 0; }
    bool pointMolecule() const { return momentOfInertia.z < 0; }
    int degreesOfFreedom() const { return linearMolecule() ? 5 : pointMolecule() ? 3 : 6; }
    std::size_t nSites() const { return siteIds.size(); }
};

struct Molecule {
    TrackState s;
    MdTensor Q;
    MdVec v, a, pi, tau, specialPosition;
    double potentialEnergy = 0;
    MdTensor rf;
    label special = 0, id = 0, origProc = 0, origId = 0;
    std::vector<MdVec> sitePositions, siteForces;
    // A copy referred from another processor: its position (the tracking
    // state belongs to the other processor's mesh).
    bool referred = false;
    MdVec referredPosition;
};

class MdCloud {
public:
    // initialise: mdInitialise's cloud (no molecules read, no interaction
    // lists); otherwise mdFoam's: the molecules of startTime are read, the
    // high-energy overlaps removed and the forces calculated.
    MdCloud(const io::Case& c, const TrackMesh& mesh, const MdPotential& pot, const std::vector<io::Zone>& cellZones,
            const std::string& startTime, std::ostream& log, bool initialise,
            std::vector<parallel::ProcessorPatch> procPatches = {});

    // mdInitialise: fills each cell zone named in mdInitialiseDict.
    void initialiseMolecules(const io::Dictionary& mdInitialiseDict);
    // One time step (moleculeCloud::evolve).
    void evolve(double deltaT);
    // moleculeCloud::applyConstraintsAndThermostats.
    void applyConstraintsAndThermostats(double targetTemperature, double measuredTemperature);
    void write(const std::string& timeDir, int precision) const;

    const std::vector<Molecule>& molecules() const { return mols_; }
    const MdConstProps& constProps(label id) const { return constProps_[static_cast<std::size_t>(id)]; }

private:
    void buildConstProps();
    void readMolecules(const std::string& timeDir);
    void cellBoundBoxes(std::vector<MdVec>& lo, std::vector<MdVec>& hi) const;
    void buildInteractionLists();
    void buildCellOccupancy();
    void removeHighEnergyOverlaps();
    void calculateForce();
    // tJ: J is an image of a molecule shifted by -tJ (its site positions
    // already shifted); I alone keeps the result then.
    void evaluatePair(Molecule& I, Molecule& J, const MdVec& tJ = MdVec{});
    void buildReferredLists(const std::vector<MdVec>& lo, const std::vector<MdVec>& hi);
    void buildProcessorReferredLists(const std::vector<MdVec>& lo, const std::vector<MdVec>& hi);
    // The molecules of the cells other processors refer, in the order of
    // remoteRil_ (sendReferredData/receiveReferredData).
    std::vector<std::vector<Molecule>> exchangeReferred() const;
    void transferMolecules(std::vector<Molecule>& onProcessorFaces, double trackTime);
    void track(Molecule& m, double trackTime, bool& keep, bool& transfer);
    Molecule referredImage(const Molecule& J, const MdVec& t) const;
    bool evaluatePotentialLimit(const Molecule& I, const Molecule& J) const;
    void setSitePositions(Molecule& m) const;
    MdVec position(const Molecule& m) const;
    void move(int part, double trackTime);
    void createMolecule(const MdVec& position, label cell, label id, bool tethered, double temperature,
                        const MdVec& bulkVelocity);
    double gaussNormal();

    const io::Case& case_;
    const TrackMesh& mesh_;
    TrackMeshView view_;
    const MdPotential& pot_;
    const std::vector<io::Zone>& cellZones_;
    std::ostream& log_;
    std::vector<MdConstProps> constProps_;
    std::vector<Molecule> mols_;
    std::vector<std::vector<std::size_t>> cellOccupancy_;
    std::vector<std::vector<label>> dil_;
    // Periodic (translational cyclic) images: per referred cell its source
    // cell, the translation t (the image sits at position - t) and the real
    // cells it interacts with (InteractionLists' ril).
    struct Referred {
        label source = 0;
        MdVec t;
        std::vector<label> real;
    };
    std::vector<MdVec> transforms_;
    std::vector<Referred> ril_;
    std::vector<label> cyclicNbr_;
    // Decomposed runs: the processor patches; per other processor the
    // cells this one sends; the referred cells of other processors (their
    // rank, and the real cells here they reach).
    std::vector<parallel::ProcessorPatch> procPatches_;
    std::vector<std::vector<label>> sendCells_;
    struct RemoteReferred {
        int proc = 0;
        std::vector<label> real;
    };
    std::vector<RemoteReferred> remoteRil_;
    label nextOrigId_ = 0;
    CloudRandom rnd_;
    bool hasGauss_ = false;
    double gauss_ = 0;
};

}  // namespace vela::lagrangian
