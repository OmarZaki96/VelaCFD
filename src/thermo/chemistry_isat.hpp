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

#include "vela/core/config.hpp"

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
    int heldDim() const { return s_.heldDim; }
    // Records that can be added before the table is full.
    long room() const { return s_.maxLeafs - static_cast<long>(liveLeafs_); }
    // rollBack() undoes the additions and growths since mark(), as long as
    // the table has not been full since.
    void mark();
    void rollBack();

    // The table as flat arrays, for looking up many cells at once (View).
    // Record slots in use or free; slots keep their index for the life of a
    // record.
    int slots() const { return static_cast<int>(leaves_.size()); }
    // Doubles per record: phi0, R0, L (lower triangle by rows), A.
    static std::size_t recordSize(int n) { return static_cast<std::size_t>(2 * n + n * (n + 1) / 2 + n * n); }
    // Appends the records added or grown since the last call (or all of
    // them) to data and their slots to ids.
    void packRecords(bool all, std::vector<int>& ids, std::vector<double>& data);
    int nodeSlots() const { return static_cast<int>(nodes_.size()); }
    // The same for the tree nodes changed: per node links (left child, right
    // child, record or -1) and plane (v, a).
    void packNodes(bool all, std::vector<int>& ids, std::vector<int>& links, std::vector<double>& planes);
    int root() const { return root_; }
    // Counts the times records were dropped or the tree rebuilt: what other
    // queries found before then no longer holds. Adding or growing a record
    // changes the answer only for queries that reach the same record.
    long rebuilds() const { return rebuilds_; }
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
    long rebuilds_ = 0;
    struct Undo {
        int leaf;
        bool added;
        Leaf old;  // of a grown record
    };
    std::vector<Undo> undo_;
    bool marked_ = false;
    std::vector<int> changed_;       // records added or grown since packRecords
    std::vector<int> changedNodes_;  // tree nodes changed since packNodes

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

// Looks a query up in the packed table, with the arithmetic and the order of
// Table::retrieve (the same bits on a CPU).
struct View {
    int n = 0;
    int errorDims = 0;
    int heldDim = -1;
    int root = -1;
    double limit = 0;  // (1 + tolerance)^2
    std::size_t recordSize = 0;
    const int* links = nullptr;
    const double* planes = nullptr;
    const double* records = nullptr;

    VELA_HD int search(const double* phi) const {
        int k = root;
        while (k >= 0 && links[3 * k + 2] < 0) {
            const double* v = planes + static_cast<std::size_t>(k) * (n + 1);
            double d = 0;
            for (int i = 0; i < n; ++i) d += v[i] * phi[i];
            k = links[3 * k + (d <= v[n] ? 0 : 1)];
        }
        return k < 0 ? -1 : links[3 * k + 2];
    }
    // d = phi - phi0; y: work of n
    VELA_HD bool inside(int record, const double* phi, double* d, double* y) const {
        const double* phi0 = records + static_cast<std::size_t>(record) * recordSize;
        const double* L = phi0 + 2 * n;
        for (int i = 0; i < n; ++i) {
            d[i] = phi[i] - phi0[i];
            y[i] = 0;
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j <= i; ++j) y[j] += *L++ * d[i];
        double s = 0;
        for (int j = 0; j < n; ++j) s += y[j] * y[j];
        return !(s > limit);
    }
    // Component i of the linear approximation at phi0 + d.
    VELA_HD double value(int record, const double* d, int i) const {
        const double* r0 = records + static_cast<std::size_t>(record) * recordSize + n;
        const double* A = r0 + n + n * (n + 1) / 2 + static_cast<std::size_t>(i) * n;
        double r = r0[i];
        if (i == heldDim) return r;
        for (int j = 0; j < n; ++j) r += A[j] * d[j];
        return i < errorDims && r < 0.0 ? 0.0 : r;
    }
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
// of each row; false when a row is zero or NaN. The rows of a chemistry
// jacobian differ by many orders of magnitude; this keeps the entries that should vanish at
// zero, where other pivots leave round-off that later counts as a species
// that has moved.
bool invert(int n, std::vector<double>& a);

}  // namespace vela::thermo::isat
