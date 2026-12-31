// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// In situ adaptive tabulation (ISAT) of the chemistry mapping, after
// S.B. Pope, "Computationally efficient implementation of combustion
// chemistry using in situ adaptive tabulation", Combust. Theory Modelling
// 1 (1997) 41-63, with the reduced-mechanism extension of F. Contino et
// al., "Coupling of in situ adaptive tabulation and dynamic adaptive
// chemistry", Combust. Theory Modelling 15 (2011) 563-583.
//
// A composition phi (mass fractions, T, p and, with variable time steps,
// the time step) is mapped by the chemistry over one step to R(phi). The
// table stores records (leaves of a binary tree) holding phi0, R(phi0),
// the mapping gradient A = dR/dphi at phi0 and an ellipsoid of accuracy
// (EOA) {phi : |L^T (phi - phi0)| <= 1} inside which the linear
// approximation R(phi0) + A (phi - phi0) is taken to be within the
// tolerance. A query descends the tree by its cutting planes to one leaf
// (retrieve when inside its EOA); otherwise the caller integrates and
// either grows that leaf's EOA (when the linear approximation turned out
// accurate) or adds a new leaf next to it.
#pragma once

#include <cstddef>
#include <vector>

namespace vela::thermo::isat {

// The table follows the 1997 paper to the letter: the initial EOA from the
// singular values of the unscaled A raised to at least 1/2, and cutting
// planes that bisect the old and new records where the old record's EOA is
// the unit sphere. What the paper leaves open follows OpenFOAM as measured
// by running v1912, v2412, 13 and 14, which all keep the same table
// (docs/combustion.md): a retrieve reaches 1 + tolerance EOA radii; a record
// goes at the end of the step in which it has grown maxGrowth times or
// outlives maxLifeTime (counted from its addition); a full table drops such
// records first, or else all; and the tree is checked every step, whatever
// checkEntireTreeInterval says.
struct Settings {
    double tolerance = 1e-4;
    // Per dimension: the composition variables' scale (the error is measured
    // in phi_i / (scale_i * tolerance)).
    std::vector<double> scale;
    // The mass fractions, the first dimensions: the error of the linear
    // approximation is taken over them, and they are not retrieved negative.
    int errorDims = 0;
    // A dimension a retrieve takes from the record as stored, without the
    // linear correction (-1: none).
    int heldDim = -1;
    long maxLeafs = 5000;
    long maxLifeTime = 100;  // time steps a record may live
    int maxGrowth = 10;
    double maxDepthFactor = 2;  // rebalance when depth > f log2(leafs)
    long minBalanceThreshold = 1;
    bool growPoints = true;
    int maxNumNewDim = 0;  // species a growth may add to the record's
};

class Table {
public:
    Table(int nDims, Settings s);

    // Leaf found for phi; true (and R filled) when phi is inside its EOA.
    bool retrieve(const double* phi, double* R);
    // After a direct integration of the query of the last failed
    // retrieve: grows the leaf found then (returns 1) when the linear
    // approximation at phi is within the tolerance, else adds a leaf for
    // (phi, R, A) (returns 0). A is row-major nDims x nDims; active marks
    // the dimensions the reduced mechanism kept at phi (nullptr: all).
    int add(const double* phi, const double* R, const double* A, const char* active);
    // Once per chemistry solve: drops the expired leaves and rebalances the
    // tree.
    void update();

    long nLeafs() const { return static_cast<long>(liveLeafs_); }
    void holdDim(int i) { s_.heldDim = i; }
    int depth() const;

private:
    struct Leaf {
        std::vector<double> phi0, R0, A, L;  // L: lower triangular, row-major
        std::vector<char> active;
        int nGrowth = 0;
        long created = 0;  // the step it was added
        int node = -1;     // tree node holding the leaf
        bool alive = false;
    };
    struct Node {
        int parent = -1;
        int child[2] = {-1, -1};  // node indices
        int leaf = -1;            // >= 0: a leaf node
        std::vector<double> v;    // cutting plane: left when v.phi <= a
        double a = 0;
    };

    int n_;
    Settings s_;
    std::vector<double> invScale_;  // 1/(scale tolerance)
    std::vector<Leaf> leaves_;
    std::vector<Node> nodes_;
    std::vector<int> freeLeaves_, freeNodes_;
    std::size_t liveLeafs_ = 0;
    int root_ = -1;
    long step_ = 0;
    int lastLeaf_ = -1;  // leaf reached by the last failed retrieve

    int search(const double* phi) const;
    bool inside(const Leaf& l, const double* phi) const;
    void initialEoa(Leaf& l) const;
    void grow(Leaf& l, const double* phi);
    int newLeaf();
    int newNode();
    void removeLeaf(int li);
    bool removeExpired();
    void clear();
    void cuttingPlane(Node& s, const Leaf& old, const double* phi) const;
    void insert(int li, int other);
    void balance();
    int depthOf(int node) const;
};

// Dense helpers (row-major).
// Singular value decomposition A = U diag(w) V^T by one-sided Jacobi
// rotations: a is overwritten with U, w holds the singular values
// (unsorted) and V the right singular vectors (columns). Small singular
// values keep their relative accuracy.
void svd(int n, std::vector<double>& a, std::vector<double>& w, std::vector<double>& V);
// Lower triangular L with L L^T = B^T B, from the QR factorisation of B
// (overwritten); the products B^T B are never formed.
void gramFactor(int n, std::vector<double>& B, std::vector<double>& L);
// Inverse by an LU factorisation that picks its pivots relative to the size
// of each row; false when singular. The rows of a chemistry jacobian differ
// by many orders of magnitude; this keeps the entries that should vanish at
// zero, where other pivots leave round-off that later counts as a species
// that has moved.
bool invert(int n, std::vector<double>& a);

}  // namespace vela::thermo::isat
