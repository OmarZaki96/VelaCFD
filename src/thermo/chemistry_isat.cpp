// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// ISAT table (see chemistry_isat.hpp for the method and its references).

#include "chemistry_isat.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace vela::thermo::isat {

// ------------------------------------------------------------- dense helpers

void symmetricEigen(int n, std::vector<double>& a, std::vector<double>& w, std::vector<double>& V) {
    V.assign(static_cast<std::size_t>(n) * n, 0);
    for (int i = 0; i < n; ++i) V[i * n + i] = 1;
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0, diag = 0;
        for (int i = 0; i < n; ++i) {
            diag += a[i * n + i] * a[i * n + i];
            for (int j = i + 1; j < n; ++j) off += a[i * n + j] * a[i * n + j];
        }
        if (off <= 1e-30 * diag || off == 0) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const double apq = a[p * n + q];
                if (apq == 0) continue;
                const double theta = (a[q * n + q] - a[p * n + p]) / (2 * apq);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
                const double c = 1 / std::sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < n; ++k) {  // columns p, q
                    const double akp = a[k * n + p], akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {  // rows p, q
                    const double apk = a[p * n + k], aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for (int k = 0; k < n; ++k) {
                    const double vkp = V[k * n + p], vkq = V[k * n + q];
                    V[k * n + p] = c * vkp - s * vkq;
                    V[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    w.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) w[i] = a[i * n + i];
}

bool cholesky(int n, const std::vector<double>& M, std::vector<double>& L) {
    L.assign(static_cast<std::size_t>(n) * n, 0);
    for (int j = 0; j < n; ++j) {
        double d = M[j * n + j];
        for (int k = 0; k < j; ++k) d -= L[j * n + k] * L[j * n + k];
        if (!(d > 0)) return false;
        const double ljj = std::sqrt(d);
        L[j * n + j] = ljj;
        for (int i = j + 1; i < n; ++i) {
            double s = M[i * n + j];
            for (int k = 0; k < j; ++k) s -= L[i * n + k] * L[j * n + k];
            L[i * n + j] = s / ljj;
        }
    }
    return true;
}

bool invert(int n, std::vector<double>& a) {
    std::vector<double> inv(static_cast<std::size_t>(n) * n, 0);
    for (int i = 0; i < n; ++i) inv[i * n + i] = 1;
    for (int c = 0; c < n; ++c) {
        int piv = c;
        for (int r = c + 1; r < n; ++r)
            if (std::fabs(a[r * n + c]) > std::fabs(a[piv * n + c])) piv = r;
        if (a[piv * n + c] == 0) return false;
        if (piv != c)
            for (int k = 0; k < n; ++k) {
                std::swap(a[c * n + k], a[piv * n + k]);
                std::swap(inv[c * n + k], inv[piv * n + k]);
            }
        const double d = 1 / a[c * n + c];
        for (int k = 0; k < n; ++k) {
            a[c * n + k] *= d;
            inv[c * n + k] *= d;
        }
        for (int r = 0; r < n; ++r) {
            if (r == c) continue;
            const double f = a[r * n + c];
            if (f == 0) continue;
            for (int k = 0; k < n; ++k) {
                a[r * n + k] -= f * a[c * n + k];
                inv[r * n + k] -= f * inv[c * n + k];
            }
        }
    }
    a.swap(inv);
    return true;
}

// ------------------------------------------------------------------- table

Table::Table(int nDims, Settings s) : n_(nDims), s_(std::move(s)) {
    if (static_cast<int>(s_.scale.size()) != n_) throw std::runtime_error("ISAT: one scale factor per dimension");
    invScale_.resize(static_cast<std::size_t>(n_));
    for (int i = 0; i < n_; ++i) invScale_[i] = 1 / (s_.scale[i] * s_.tolerance);
}

int Table::newLeaf() {
    if (!freeLeaves_.empty()) {
        const int i = freeLeaves_.back();
        freeLeaves_.pop_back();
        return i;
    }
    leaves_.emplace_back();
    return static_cast<int>(leaves_.size()) - 1;
}

int Table::newNode() {
    if (!freeNodes_.empty()) {
        const int i = freeNodes_.back();
        freeNodes_.pop_back();
        nodes_[i] = Node{};
        return i;
    }
    nodes_.emplace_back();
    return static_cast<int>(nodes_.size()) - 1;
}

int Table::search(const double* phi) const {
    int k = root_;
    while (k >= 0 && nodes_[k].leaf < 0) {
        const Node& nd = nodes_[k];
        double d = 0;
        for (int i = 0; i < n_; ++i) d += nd.v[i] * phi[i];
        k = nd.child[d <= nd.a ? 0 : 1];
    }
    return k < 0 ? -1 : nodes_[k].leaf;
}

bool Table::inside(const Leaf& l, const double* phi) const {
    // |L^T dphi|^2 <= 1
    double s = 0;
    for (int j = 0; j < n_; ++j) {
        double y = 0;
        for (int i = j; i < n_; ++i) y += l.L[i * n_ + j] * (phi[i] - l.phi0[i]);
        s += y * y;
        if (s > 1) return false;
    }
    return true;
}

// Secondary retrieve (as in the later ISAT papers of Pope and co-workers):
// the leaves near the primary one, i.e. those of the sibling subtrees met
// walking up from it, closest first, up to maxSecondary leaves.
int Table::secondarySearch(const double* phi) const {
    int budget = s_.maxSecondary;
    int node = leaves_[lastLeaf_].node;
    std::vector<int> stack;
    while (budget > 0 && nodes_[node].parent >= 0) {
        const int parent = nodes_[node].parent;
        const Node& p = nodes_[parent];
        stack.assign(1, p.child[p.child[0] == node ? 1 : 0]);
        while (!stack.empty() && budget > 0) {
            const int k = stack.back();
            stack.pop_back();
            const Node& nd = nodes_[k];
            if (nd.leaf >= 0) {
                --budget;
                if (inside(leaves_[nd.leaf], phi)) return nd.leaf;
                continue;
            }
            // the child on the query's side last, so that it is popped first
            double d = 0;
            for (int i = 0; i < n_; ++i) d += nd.v[i] * phi[i];
            const int nearSide = d <= nd.a ? 0 : 1;
            stack.push_back(nd.child[1 - nearSide]);
            stack.push_back(nd.child[nearSide]);
        }
        node = parent;
    }
    return -1;
}

bool Table::retrieve(const double* phi, double* R) {
    lastLeaf_ = search(phi);
    if (lastLeaf_ < 0) return false;
    int hit = inside(leaves_[lastLeaf_], phi) ? lastLeaf_ : secondarySearch(phi);
    if (hit < 0) return false;
    Leaf& l = leaves_[hit];
    for (int i = 0; i < n_; ++i) {
        double r = l.R0[i];
        for (int j = 0; j < n_; ++j) r += l.A[i * n_ + j] * (phi[j] - l.phi0[j]);
        R[i] = r;
    }
    l.lastUsed = step_;
    return true;
}

// The initial EOA: in the scaled variables x = S dphi (S = diag of
// 1/(scale tolerance)) the region where the linear error estimate
// |S A S^-1 x| stays below 1, i.e. x^T B^T B x <= 1 with B = S A S^-1,
// with the eigenvalues of B^T B raised to at least 1/4 so that the EOA
// reaches at most twice the tolerance along any direction where the
// mapping contracts.
void Table::initialEoa(Leaf& l) const {
    const int n = n_;
    std::vector<double> B(static_cast<std::size_t>(n) * n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) B[i * n + j] = invScale_[i] * l.A[i * n + j] / invScale_[j];
    std::vector<double> BtB(static_cast<std::size_t>(n) * n, 0);
    for (int i = 0; i < n; ++i)
        for (int j = i; j < n; ++j) {
            double s = 0;
            for (int k = 0; k < n; ++k) s += B[k * n + i] * B[k * n + j];
            BtB[i * n + j] = BtB[j * n + i] = s;
        }
    std::vector<double> w, V;
    symmetricEigen(n, BtB, w, V);
    for (double& x : w) x = std::max(x, 0.25);
    // M = S V diag(w) V^T S
    std::vector<double> M(static_cast<std::size_t>(n) * n, 0);
    for (int i = 0; i < n; ++i)
        for (int j = i; j < n; ++j) {
            double s = 0;
            for (int k = 0; k < n; ++k) s += V[i * n + k] * w[k] * V[j * n + k];
            M[i * n + j] = M[j * n + i] = s * invScale_[i] * invScale_[j];
        }
    if (!cholesky(n, M, l.L)) {
        // (round-off): a sphere of the tolerance in the scaled variables
        l.L.assign(static_cast<std::size_t>(n) * n, 0);
        for (int i = 0; i < n; ++i) l.L[i * n + i] = invScale_[i];
    }
}

// Pope's growth: the smallest ellipsoid centred at phi0 holding the EOA
// and phi. With y = L^T dphi (|y| = r > 1) and u = y/r the new matrix is
// L (I - (1 - 1/r^2) u u^T) L^T, whose factor follows from a rank-one
// downdate.
bool Table::grow(Leaf& l, const double* phi) {
    const int n = n_;
    std::vector<double> y(static_cast<std::size_t>(n), 0);
    double r2 = 0;
    for (int j = 0; j < n; ++j) {
        double s = 0;
        for (int i = j; i < n; ++i) s += l.L[i * n + j] * (phi[i] - l.phi0[i]);
        y[j] = s;
        r2 += s * s;
    }
    if (r2 <= 1) return true;
    const double gamma = 1 - (1 - 1e-8) / r2;  // phi just inside, not on the surface
    // M' = L L^T - gamma (L u)(L u)^T, L u = L y / r
    std::vector<double> M(static_cast<std::size_t>(n) * n, 0), Lu(static_cast<std::size_t>(n), 0);
    for (int i = 0; i < n; ++i) {
        double s = 0;
        for (int k = 0; k <= i; ++k) s += l.L[i * n + k] * y[k];
        Lu[i] = s / std::sqrt(r2);
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j) {
            double s = 0;
            for (int k = 0; k <= j; ++k) s += l.L[i * n + k] * l.L[j * n + k];
            M[i * n + j] = M[j * n + i] = s - gamma * Lu[i] * Lu[j];
        }
    std::vector<double> L;
    if (!cholesky(n, M, L)) return false;
    l.L.swap(L);
    ++l.nGrowth;
    return true;
}

int Table::add(const double* phi, const double* R, const double* A, const char* active) {
    // Grow the leaf the query reached when the linear approximation there
    // is within the tolerance.
    if (s_.growPoints && lastLeaf_ >= 0 && leaves_[lastLeaf_].alive) {
        Leaf& l = leaves_[lastLeaf_];
        double e2 = 0;
        int newDims = 0;
        for (int i = 0; i < n_; ++i) {
            double r = l.R0[i];
            for (int j = 0; j < n_; ++j) r += l.A[i * n_ + j] * (phi[j] - l.phi0[j]);
            const double e = (R[i] - r) * invScale_[i];
            e2 += e * e;
            // (Contino et al.: a specie the query's reduction keeps that
            // the record's did not)
            if (active && !l.active.empty() && active[i] && !l.active[i]) ++newDims;
        }
        if (e2 <= 1 && l.nGrowth < s_.maxGrowth && newDims <= s_.maxNumNewDim && grow(l, phi)) {
            l.lastUsed = step_;
            lastLeaf_ = -1;
            return 1;
        }
    }
    if (static_cast<long>(liveLeafs_) >= s_.maxLeafs) {
        lastLeaf_ = -1;
        return 0;
    }
    const int li = newLeaf();
    Leaf& l = leaves_[li];
    l.phi0.assign(phi, phi + n_);
    l.R0.assign(R, R + n_);
    l.A.assign(A, A + static_cast<std::size_t>(n_) * n_);
    if (active)
        l.active.assign(active, active + n_);
    else
        l.active.clear();
    l.nGrowth = 0;
    l.lastUsed = step_;
    l.alive = true;
    initialEoa(l);
    ++liveLeafs_;
    const int nd = newNode();
    nodes_[nd].leaf = li;
    l.node = nd;
    if (root_ < 0) {
        root_ = nd;
    } else {
        // Split the leaf the search reached: the perpendicular bisector of
        // the two records in the scaled variables.
        const int other = lastLeaf_ >= 0 && leaves_[lastLeaf_].alive ? lastLeaf_ : search(phi);
        const int on = leaves_[other].node;
        const int split = newNode();
        Node& s = nodes_[split];
        s.parent = nodes_[on].parent;
        s.v.resize(static_cast<std::size_t>(n_));
        double a = 0;
        for (int i = 0; i < n_; ++i) {
            const double w = invScale_[i] * invScale_[i];
            s.v[i] = w * (phi[i] - leaves_[other].phi0[i]);
            a += s.v[i] * 0.5 * (phi[i] + leaves_[other].phi0[i]);
        }
        s.a = a;
        s.child[0] = on;
        s.child[1] = nd;
        if (s.parent >= 0) {
            Node& p = nodes_[s.parent];
            p.child[p.child[0] == on ? 0 : 1] = split;
        } else {
            root_ = split;
        }
        nodes_[on].parent = split;
        nodes_[nd].parent = split;
    }
    lastLeaf_ = -1;
    return 0;
}

void Table::removeLeaf(int li) {
    Leaf& l = leaves_[li];
    const int nd = l.node;
    const int parent = nodes_[nd].parent;
    if (parent < 0) {
        root_ = -1;
    } else {
        const Node& p = nodes_[parent];
        const int sibling = p.child[p.child[0] == nd ? 1 : 0];
        const int gp = p.parent;
        nodes_[sibling].parent = gp;
        if (gp >= 0) {
            Node& g = nodes_[gp];
            g.child[g.child[0] == parent ? 0 : 1] = sibling;
        } else {
            root_ = sibling;
        }
        freeNodes_.push_back(parent);
    }
    freeNodes_.push_back(nd);
    l = Leaf{};
    freeLeaves_.push_back(li);
    --liveLeafs_;
}

int Table::depthOf(int node) const {
    if (node < 0 || nodes_[node].leaf >= 0) return 0;
    return 1 + std::max(depthOf(nodes_[node].child[0]), depthOf(nodes_[node].child[1]));
}

int Table::depth() const { return depthOf(root_); }

// Rebuilds the tree: each node splits its leaves at the median of the
// scaled coordinate in which they spread most.
int Table::build(std::vector<int>& ids, std::size_t b, std::size_t e, int parent) {
    if (e - b == 1) {
        const int nd = newNode();
        nodes_[nd].leaf = ids[b];
        nodes_[nd].parent = parent;
        leaves_[ids[b]].node = nd;
        return nd;
    }
    int best = 0;
    double bestVar = -1;
    for (int d = 0; d < n_; ++d) {
        double m = 0, m2 = 0;
        for (std::size_t k = b; k < e; ++k) {
            const double x = leaves_[ids[k]].phi0[d] * invScale_[d];
            m += x;
            m2 += x * x;
        }
        const double cnt = static_cast<double>(e - b);
        const double var = m2 / cnt - (m / cnt) * (m / cnt);
        if (var > bestVar) {
            bestVar = var;
            best = d;
        }
    }
    std::sort(ids.begin() + static_cast<long>(b), ids.begin() + static_cast<long>(e),
              [&](int x, int y) { return leaves_[x].phi0[best] < leaves_[y].phi0[best]; });
    const std::size_t mid = b + (e - b) / 2;
    const int nd = newNode();
    nodes_[nd].parent = parent;
    nodes_[nd].v.assign(static_cast<std::size_t>(n_), 0);
    nodes_[nd].v[best] = 1;
    nodes_[nd].a = 0.5 * (leaves_[ids[mid - 1]].phi0[best] + leaves_[ids[mid]].phi0[best]);
    const int l = build(ids, b, mid, nd);
    const int r = build(ids, mid, e, nd);
    nodes_[nd].child[0] = l;
    nodes_[nd].child[1] = r;
    return nd;
}

void Table::rebuild() {
    std::vector<int> ids;
    for (int i = 0; i < static_cast<int>(leaves_.size()); ++i)
        if (leaves_[i].alive) ids.push_back(i);
    nodes_.clear();
    freeNodes_.clear();
    root_ = ids.empty() ? -1 : build(ids, 0, ids.size(), -1);
}

void Table::update() {
    ++step_;
    lastLeaf_ = -1;
    if (s_.checkInterval <= 0 || step_ % s_.checkInterval != 0) return;
    for (int i = 0; i < static_cast<int>(leaves_.size()); ++i)
        if (leaves_[i].alive && step_ - leaves_[i].lastUsed > s_.maxLifeTime) removeLeaf(i);
    const double n = static_cast<double>(liveLeafs_);
    if (static_cast<long>(liveLeafs_) > s_.minBalanceThreshold && depth() > s_.maxDepthFactor * std::log2(n))
        rebuild();
}

}  // namespace vela::thermo::isat
