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

struct Settings {
    double tolerance = 1e-4;
    // Per dimension: the composition variables' scale (the error and the
    // EOA are measured in phi_i / (scale_i * tolerance)).
    std::vector<double> scale;
    long maxLeafs = 5000;
    long maxLifeTime = 100;  // time steps a leaf may stay unused
    int maxGrowth = 10;
    long checkInterval = 1;      // time steps between tree checks
    double maxDepthFactor = 2;   // rebalance when depth > f log2(leafs)
    long minBalanceThreshold = 1;
    bool growPoints = true;
    int maxNumNewDim = 0;  // dimensions inactive at phi0 a growth may add
    int maxSecondary = 10;  // leaves the secondary retrieve may test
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
    // Once per chemistry solve: ages the leaves, drops the stale ones and
    // rebalances the tree.
    void update();

    long nLeafs() const { return static_cast<long>(liveLeafs_); }
    int depth() const;

private:
    struct Leaf {
        std::vector<double> phi0, R0, A, L;  // L: lower triangular, row-major
        std::vector<char> active;
        int nGrowth = 0;
        long lastUsed = 0;
        int node = -1;  // tree node holding the leaf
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
    int secondarySearch(const double* phi) const;
    bool inside(const Leaf& l, const double* phi) const;
    void initialEoa(Leaf& l) const;
    bool grow(Leaf& l, const double* phi);
    int newLeaf();
    int newNode();
    void removeLeaf(int li);
    void rebuild();
    int build(std::vector<int>& ids, std::size_t b, std::size_t e, int parent);
    int depthOf(int node) const;
};

// Dense helpers (row-major).
// Symmetric eigen-decomposition by cyclic Jacobi rotations: a is
// overwritten, w the eigenvalues, V the eigenvectors (columns).
void symmetricEigen(int n, std::vector<double>& a, std::vector<double>& w, std::vector<double>& V);
// Cholesky factor (lower) of a symmetric positive definite matrix; false
// when it is not positive definite.
bool cholesky(int n, const std::vector<double>& M, std::vector<double>& L);
// Inverse by Gauss-Jordan elimination with partial pivoting; false when
// singular.
bool invert(int n, std::vector<double>& a);

}  // namespace vela::thermo::isat
