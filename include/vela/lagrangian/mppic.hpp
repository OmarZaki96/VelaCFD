// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Multi-phase particle-in-cell (MPPIC) models of a kinematic cloud: OpenFOAM
// v1912's MPPICCloud motion corrections, written from their documented
// equations.
//   averagingMethod  basic (cell values) or dual (cell and point values,
//                    weighted by the parcel's barycentric coordinates)
//   packingModel     none, explicit (particle-stress gradient where the
//                    parcels move towards denser regions, limited by a
//                    correctionLimitingMethod) or implicit (a diffusion
//                    equation for the volume fraction, solved by the
//                    carrier solver, whose flux moves the parcels)
//   dampingModel     none or relaxation (towards the mean velocity)
//   isotropyModel    none or stochastic (velocities redrawn about the mean
//                    with the cloud's random stream, then rescaled so the
//                    mean and variance are kept)
// Parcel sums run in parcel order (one thread per cell or point), so they
// round as OpenFOAM's sequential loops do; the random draws run on the
// host in parcel order with OpenFOAM's generator (random.hpp).

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/lagrangian/mppic_kernels.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/lagrangian/random13.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::parallel {
class SharedPoints;
}

namespace vela::lagrangian {

struct ParcelArrays;

// The carrier-side part of the implicit packing model
// (PackingModels::Implicit::cacheFields), which the solver does with its
// finite-volume operators: solve
//   ddt(alpha) - fvc::ddt(alpha) - laplacian(interpolate(deltaT tauPrime/rho), alpha)
//     [+ div(phiGByA, alpha)] = 0,  phiGByA = deltaT (g & Sf) interpolate(1 - rhoc/rho),
// then phiCorrect = flux/interpolate(alpha) (limited against the mean
// parcel flux if applyLimiting) and uCorrect = reconstruct(phiCorrect).
struct ImplicitPackingData {
    std::string alphaName;  // <cloud>:alpha (its fvSolution entry and scheme names)
    scalar deltaT = 0;
    Vec3 g;
    bool applyGravity = false, applyLimiting = true;
    Array<scalar> alpha;                      // in: max(theta, alphaMin); out: the solution
    const Array<scalar>* alphaOld = nullptr;  // the last step's solution
    Array<scalar> rho, tauPrime;              // max(rhoAverage, rhoMin), dTaudTheta (cells)
    Array<Vec3> uAverage;                     // cells
    Array<scalar> phiCorrect;                 // out: every PolyMesh face
    Array<Vec3> uCorrect;                     // out: cells
};
using ImplicitPackingSolver = std::function<void(ImplicitPackingData&)>;

// An AveragingMethod field: cell values and, for the dual method, point
// values.
template <class T>
struct AvgField {
    Array<T> cell, dual;
};

class MPPIC {
public:
    // cloudDict: the cloud's properties; rel: its path for messages; rnd:
    // the cloud's random numbers.
    MPPIC(const io::Dictionary& cloudDict, const TrackMesh& mesh, const std::string& rel, const std::string& cloudName,
          const Vec3& g, CloudRandom& rnd);
    ~MPPIC();

    // Decomposed runs: the processor patches whose shared points the dual
    // averages sum over (Dual's syncPointData). Collective.
    void setProcessorPatches(const std::vector<parallel::ProcessorPatch>& patches);

    bool implicitPacking() const { return packing_ == 2; }
    void setImplicitPackingSolver(ImplicitPackingSolver s) { implicitSolver_ = std::move(s); }

    // OpenFOAM 13 clouds: the isotropy model draws from the cloud's
    // randomGenerator (the one the injectors use).
    void setRandom13(Random13* r) { rnd13_ = r; }
    // OpenFOAM 13: the implicit packing model's alpha is the cloud's own
    // (owner().alpha(), the parcels before the predictor move), not the
    // predicted parcels'. Stores it from P; the next implicit correction
    // uses it once.
    void storeOwnerAlpha(const ParcelArrays& P);
    bool dampingActive() const { return damping_ != 0; }
    bool packingActive() const { return packing_ != 0; }
    bool isotropyActive() const { return isotropy_ != 0; }

    // trackingData::updateAverages for the parcels' current positions.
    void updateAverages(const ParcelArrays& P);
    // The damping and packing velocity corrections (P.UCorrect), from the
    // last averages (tpDampingNoTrack, tpPackingNoTrack).
    void dampingCorrection(ParcelArrays& P, scalar deltaT);
    void packingCorrection(ParcelArrays& P, scalar deltaT);
    // IsotropyModel::calculate (after updateAverages).
    void isotropy(ParcelArrays& P, scalar deltaT);

    // Public for nvcc device lambdas.
    void buildLists(const ParcelArrays& P);
    template <class T>
    void add(AvgField<T>& f, const Array<T>& value, const ParcelArrays& P) const;
    // AveragingMethod::average: the dual sums of shared points summed over
    // their processors, then divided by the weight (if any).
    template <class T>
    void average(AvgField<T>& f, const AvgField<scalar>* weight) const;
    template <class T>
    void syncDual(AvgField<T>& f) const;
    template <class T>
    void fill(AvgField<T>& f, T v) const;
    template <class T>
    void copy(AvgField<T>& to, const AvgField<T>& from) const;
    // oneByTau of a time scale model (kind 0 isotropic, 1 nonEquilibrium,
    // 2 equilibrium) into `out`, times `factor` and exponentiated if `expo`.
    void oneByTau(int kind, scalar alphaPacked, scalar a, AvgField<scalar>& out, scalar factor, bool expo) const;
    // The implicit packing model's velocity corrections (public: device
    // lambdas, nvcc).
    void implicitCorrection(ParcelArrays& P, scalar deltaT);
    // OpenFOAM v2412 (the MPPIC models inside the kinematic cloud): at the
    // start of the step, before the injection, the averages and the damping
    // and packing models' fields (KinematicCloud::preEvolve); the parcels
    // then take mppicCorrection (mppic_kernels.hpp) inside each tracking
    // step.
    void prepareV2412(const ParcelArrays& P, scalar deltaT);
    MppicCorrView view2412() const;
    // The implicit model's volume-fraction solve (cacheFields).
    void implicitCacheFields(const ParcelArrays& P, scalar deltaT);

private:
    template <class T>
    void allocate(AvgField<T>& f) const;

    const TrackMesh& mesh_;
    int dual_ = 1;  // averagingMethod: 0 basic, 1 dual
    Array<scalar> V_, Vdual_;
    Array<scalar> ownerAlpha_;
    bool haveOwnerAlpha_ = false;
    std::unique_ptr<parallel::SharedPoints> shared_;
    // Points matched across cyclic patches (globalMeshData::syncPointData's
    // coupled point groups): per group its points from cycStart_, the
    // lowest label first; per point the rotation into the first point's
    // frame (identity on translational cyclics).
    std::vector<label> cycStart_, cycPoints_;
    std::vector<Tensor> cycR_;
    template <class T>
    void syncCyclic(std::vector<T>& v) const;
    void buildCyclicGroups();

    // Parcels by cell and by point (dual), in parcel order.
    Array<label> tri_, cellOff_, cellList_, ptOff_, ptList_, bucketFill_, bucketTot_;

    AvgField<scalar> volume_, radius_, rhoAvg_, uSqr_, frequency_, mass_, weight_, work_, work2_;
    AvgField<Vec3> u_, uTilde_;
    // v2412: the damping 1/tau and the explicit packing stress of the step.
    AvgField<scalar> dampTau_, stress_;

    // packingModel: 0 none, 1 explicit, 2 implicit
    int packing_ = 0;
    // implicit: its coefficients, the last solution, the face area vectors
    // (face::areaNormal) and the solver's part.
    scalar alphaMin_ = 0, rhoMin_ = 0;
    bool applyLimiting_ = true, applyGravity_ = false;
    Vec3 g_;
    Array<scalar> alphaOld_;
    Array<Vec3> faceArea_;
    ImplicitPackingData ipd_;
    ImplicitPackingSolver implicitSolver_;
    // particleStressModel HarrisCrighton
    scalar stressAlphaPacked_ = 0, pSolid_ = 0, beta_ = 0, eps_ = 0;
    int limiting_ = 0;  // 0 noCorrectionLimiting, 1 absolute, 2 relative
    scalar limitE_ = 0;
    // dampingModel: 0 none, 1 relaxation; isotropyModel: 0 none, 1 stochastic.
    int damping_ = 0, isotropy_ = 0;
    int dampingTs_ = 0, isotropyTs_ = 0;  // time scale model kinds
    scalar dampingAlphaPacked_ = 0, isotropyAlphaPacked_ = 0;
    scalar dampingA_ = 0, isotropyA_ = 0;  // the models' constant a
    scalar small_ = scalar(1e-15);         // OpenFOAM's SMALL for the case's dialect

    CloudRandom& rnd_;
    Random13* rnd13_ = nullptr;  // OpenFOAM 13: the cloud's randomGenerator
    double sample01() { return rnd13_ ? rnd13_->scalar01() : rnd_.sample01(); }
    // Stochastic::sampleGauss keeps one sample between calls (a function
    // static in OpenFOAM, starting as "cached" with the value 0).
    bool gaussCached_ = true;
    double gaussX_ = 0;
    double sampleGauss();
    Array<scalar> pv_;
    Array<Vec3> pvv_;
};

}  // namespace vela::lagrangian
