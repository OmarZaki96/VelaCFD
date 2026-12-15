// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Two-dimensional Delaunay triangulation; see delaunay_2d.hpp. The
// predicates first try a floating-point filter and fall back to exact
// floating-point expansion arithmetic (error-free sums and products), so
// the triangulation is valid for any input, including cocircular points.
#include "delaunay_2d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace vela::utilities::delaunay {

namespace {

// ---------------------------------------------------------------------------
// Exact expansion arithmetic. An expansion is a sum of non-overlapping
// doubles stored in increasing magnitude; its sign is that of the last one.
using Exp = std::vector<double>;

inline void twoSum(double a, double b, double& x, double& y) {
    x = a + b;
    const double bv = x - a;
    const double av = x - bv;
    y = (a - av) + (b - bv);
}

inline void twoProd(double a, double b, double& x, double& y) {
    x = a * b;
    y = std::fma(a, b, -x);
}

Exp grow(const Exp& e, double b) {
    Exp out;
    out.reserve(e.size() + 1);
    double q = b;
    for (double ei : e) {
        double s, h;
        twoSum(q, ei, s, h);
        if (h != 0) out.push_back(h);
        q = s;
    }
    if (q != 0 || out.empty()) out.push_back(q);
    return out;
}

Exp add(const Exp& e, const Exp& f) {
    Exp r = e;
    for (double fi : f) r = grow(r, fi);
    return r;
}

Exp scale(const Exp& e, double b) {
    Exp out;
    if (e.empty()) return out;
    double q, h;
    twoProd(e[0], b, q, h);
    if (h != 0) out.push_back(h);
    for (std::size_t i = 1; i < e.size(); ++i) {
        double t1, t0;
        twoProd(e[i], b, t1, t0);
        double q2;
        twoSum(q, t0, q2, h);
        if (h != 0) out.push_back(h);
        twoSum(t1, q2, q, h);
        if (h != 0) out.push_back(h);
    }
    if (q != 0 || out.empty()) out.push_back(q);
    return out;
}

Exp mul(const Exp& e, const Exp& f) {
    Exp r{0.0};
    for (double fi : f) r = add(r, scale(e, fi));
    return r;
}

Exp diff(double a, double b) {
    double x, y;
    twoSum(a, -b, x, y);
    if (y == 0) return Exp{x};
    return Exp{y, x};
}

int signOf(const Exp& e) {
    for (auto it = e.rbegin(); it != e.rend(); ++it)
        if (*it != 0) return *it > 0 ? 1 : -1;
    return 0;
}

int orientExact(const P2& a, const P2& b, const P2& c) {
    const Exp acx = diff(a.x, c.x), acy = diff(a.y, c.y), bcx = diff(b.x, c.x), bcy = diff(b.y, c.y);
    return signOf(add(mul(acx, bcy), scale(mul(acy, bcx), -1.0)));
}

int incircleExact(const P2& a, const P2& b, const P2& c, const P2& d) {
    const Exp adx = diff(a.x, d.x), ady = diff(a.y, d.y);
    const Exp bdx = diff(b.x, d.x), bdy = diff(b.y, d.y);
    const Exp cdx = diff(c.x, d.x), cdy = diff(c.y, d.y);
    const Exp bc = add(mul(bdx, cdy), scale(mul(bdy, cdx), -1.0));
    const Exp ca = add(mul(cdx, ady), scale(mul(cdy, adx), -1.0));
    const Exp ab = add(mul(adx, bdy), scale(mul(ady, bdx), -1.0));
    const Exp alift = add(mul(adx, adx), mul(ady, ady));
    const Exp blift = add(mul(bdx, bdx), mul(bdy, bdy));
    const Exp clift = add(mul(cdx, cdx), mul(cdy, cdy));
    return signOf(add(add(mul(alift, bc), mul(blift, ca)), mul(clift, ab)));
}

// Hilbert-curve index of (x, y) on a 2^16 grid.
std::uint64_t hilbert(std::uint32_t x, std::uint32_t y) {
    const std::uint32_t n = 1u << 16;
    std::uint64_t d = 0;
    for (std::uint32_t s = n / 2; s > 0; s /= 2) {
        const std::uint32_t rx = (x & s) ? 1 : 0, ry = (y & s) ? 1 : 0;
        d += static_cast<std::uint64_t>(s) * s * ((3 * rx) ^ ry);
        if (ry == 0) {
            if (rx == 1) {
                x = n - 1 - x;
                y = n - 1 - y;
            }
            std::swap(x, y);
        }
    }
    return d;
}

}  // namespace

int orient2d(const P2& a, const P2& b, const P2& c) {
    const double l = (a.x - c.x) * (b.y - c.y), r = (a.y - c.y) * (b.x - c.x);
    const double det = l - r;
    const double bound = 3.3306690738754716e-16 * (std::abs(l) + std::abs(r));
    if (det > bound) return 1;
    if (-det > bound) return -1;
    return orientExact(a, b, c);
}

int incircle(const P2& a, const P2& b, const P2& c, const P2& d) {
    const double adx = a.x - d.x, ady = a.y - d.y, bdx = b.x - d.x, bdy = b.y - d.y, cdx = c.x - d.x, cdy = c.y - d.y;
    const double bdxcdy = bdx * cdy, cdxbdy = cdx * bdy, cdxady = cdx * ady, adxcdy = adx * cdy, adxbdy = adx * bdy,
                 bdxady = bdx * ady;
    const double alift = adx * adx + ady * ady, blift = bdx * bdx + bdy * bdy, clift = cdx * cdx + cdy * cdy;
    const double det = alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady);
    const double perm = (std::abs(bdxcdy) + std::abs(cdxbdy)) * alift + (std::abs(cdxady) + std::abs(adxcdy)) * blift +
                        (std::abs(adxbdy) + std::abs(bdxady)) * clift;
    const double bound = 1.1102230246251577e-15 * perm;
    if (det > bound) return 1;
    if (-det > bound) return -1;
    return incircleExact(a, b, c, d);
}

P2 circumcentre(const P2& a, const P2& b, const P2& c) {
    const double bx = b.x - a.x, by = b.y - a.y, cx = c.x - a.x, cy = c.y - a.y;
    const double d = 2.0 * (bx * cy - by * cx);
    const double b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    return P2{a.x + (cy * b2 - by * c2) / d, a.y + (bx * c2 - cx * b2) / d};
}

int Triangulation::newTri(int a, int b, int c) {
    int t;
    if (!free_.empty()) {
        t = free_.back();
        free_.pop_back();
    } else {
        t = static_cast<int>(tris_.size());
        tris_.emplace_back();
        mark_.push_back(0);
    }
    Tri& tr = tris_[static_cast<std::size_t>(t)];
    tr.v = {a, b, c};
    tr.n = {-1, -1, -1};
    tr.alive = true;
    mark_[static_cast<std::size_t>(t)] = 0;
    return t;
}

void Triangulation::build(const std::vector<P2>& in) {
    pts_.clear();
    tris_.clear();
    free_.clear();
    mark_.clear();
    stamp_ = 0;
    double xmin = 1e300, ymin = 1e300, xmax = -1e300, ymax = -1e300;
    for (const P2& p : in) {
        xmin = std::min(xmin, p.x);
        xmax = std::max(xmax, p.x);
        ymin = std::min(ymin, p.y);
        ymax = std::max(ymax, p.y);
    }
    if (in.empty()) xmin = ymin = 0, xmax = ymax = 1;
    const double cx = 0.5 * (xmin + xmax), cy = 0.5 * (ymin + ymax);
    const double span = std::max({xmax - xmin, ymax - ymin, 1e-30});
    const double big = 1e4 * span;
    pts_.push_back(P2{cx - 2 * big, cy - big});
    pts_.push_back(P2{cx + 2 * big, cy - big});
    pts_.push_back(P2{cx, cy + 2 * big});
    pts_.insert(pts_.end(), in.begin(), in.end());
    vTri_.assign(pts_.size(), -1);
    const int t0 = newTri(0, 1, 2);
    vTri_[0] = vTri_[1] = vTri_[2] = t0;
    last_ = t0;

    std::vector<std::pair<std::uint64_t, int> > order(in.size());
    for (std::size_t i = 0; i < in.size(); ++i) {
        const double fx = (in[i].x - xmin) / span, fy = (in[i].y - ymin) / span;
        const auto gx = static_cast<std::uint32_t>(std::clamp(fx, 0.0, 1.0) * 65535.0);
        const auto gy = static_cast<std::uint32_t>(std::clamp(fy, 0.0, 1.0) * 65535.0);
        order[i] = {hilbert(gx, gy), static_cast<int>(i) + 3};
    }
    std::sort(order.begin(), order.end());
    for (const auto& o : order) insert(o.second);
}

int Triangulation::locate(const P2& p, int start) const {
    int t = start;
    std::uint32_t rot = 0;
    for (std::size_t guard = 0; guard < 4 * tris_.size() + 100; ++guard) {
        const Tri& tr = tris_[static_cast<std::size_t>(t)];
        int next = -1;
        for (int k = 0; k < 3; ++k) {
            const int i = static_cast<int>((k + rot) % 3);
            const P2& a = pts_[static_cast<std::size_t>(tr.v[static_cast<std::size_t>((i + 1) % 3)])];
            const P2& b = pts_[static_cast<std::size_t>(tr.v[static_cast<std::size_t>((i + 2) % 3)])];
            if (orient2d(a, b, p) < 0) {
                next = tr.n[static_cast<std::size_t>(i)];
                break;
            }
        }
        if (next < 0) return t;
        t = next;
        rot = rot * 1103515245u + 12345u;
        rot = (rot >> 16) % 3;
    }
    throw std::runtime_error("Delaunay point location failed");
}

void Triangulation::insert(int vi) {
    const P2 p = pts_[static_cast<std::size_t>(vi)];
    const int t = locate(p, last_);
    {
        const Tri& tr = tris_[static_cast<std::size_t>(t)];
        for (int k = 0; k < 3; ++k) {
            const P2& q = pts_[static_cast<std::size_t>(tr.v[static_cast<std::size_t>(k)])];
            if (q.x == p.x && q.y == p.y) return;  // duplicate
        }
    }
    ++stamp_;
    cavity_.clear();
    stack_.clear();
    boundary_.clear();
    mark_[static_cast<std::size_t>(t)] = stamp_;
    stack_.push_back(t);
    // boundary_ holds triples: a, b, outside triangle (edge a->b seen from inside).
    while (!stack_.empty()) {
        const int c = stack_.back();
        stack_.pop_back();
        cavity_.push_back(c);
        const Tri tr = tris_[static_cast<std::size_t>(c)];
        for (int i = 0; i < 3; ++i) {
            const int nb = tr.n[static_cast<std::size_t>(i)];
            const int a = tr.v[static_cast<std::size_t>((i + 1) % 3)], b = tr.v[static_cast<std::size_t>((i + 2) % 3)];
            if (nb >= 0 && mark_[static_cast<std::size_t>(nb)] == stamp_) continue;
            bool inside = false;
            if (nb >= 0) {
                const Tri& o = tris_[static_cast<std::size_t>(nb)];
                inside = incircle(pts_[static_cast<std::size_t>(o.v[0])], pts_[static_cast<std::size_t>(o.v[1])],
                                  pts_[static_cast<std::size_t>(o.v[2])], p) > 0;
            }
            if (inside) {
                mark_[static_cast<std::size_t>(nb)] = stamp_;
                stack_.push_back(nb);
            } else {
                boundary_.push_back(a);
                boundary_.push_back(b);
                boundary_.push_back(nb);
            }
        }
    }
    // A boundary edge may have been recorded before its outside triangle
    // joined the cavity: drop those.
    std::vector<int> created;
    created.reserve(boundary_.size() / 3);
    std::vector<int> startA;
    startA.reserve(boundary_.size() / 3);
    for (int c : cavity_) {
        tris_[static_cast<std::size_t>(c)].alive = false;
        free_.push_back(c);
    }
    std::size_t nb3 = 0;
    for (std::size_t k = 0; k < boundary_.size(); k += 3) {
        const int nb = boundary_[k + 2];
        if (nb >= 0 && mark_[static_cast<std::size_t>(nb)] == stamp_) continue;
        boundary_[nb3] = boundary_[k];
        boundary_[nb3 + 1] = boundary_[k + 1];
        boundary_[nb3 + 2] = nb;
        nb3 += 3;
    }
    boundary_.resize(nb3);
    for (std::size_t k = 0; k < boundary_.size(); k += 3) {
        const int a = boundary_[k], b = boundary_[k + 1], nb = boundary_[k + 2];
        const int nt = newTri(a, b, vi);
        Tri& tr = tris_[static_cast<std::size_t>(nt)];
        tr.n[2] = nb;
        if (nb >= 0) {
            Tri& o = tris_[static_cast<std::size_t>(nb)];
            for (int i = 0; i < 3; ++i) {
                const int oa = o.v[static_cast<std::size_t>((i + 1) % 3)],
                          ob = o.v[static_cast<std::size_t>((i + 2) % 3)];
                if (oa == b && ob == a) o.n[static_cast<std::size_t>(i)] = nt;
            }
        }
        created.push_back(nt);
        startA.push_back(a);
    }
    // Link the fan: (a, b, p) has (b, c, p) across edge b-p (opposite a)
    // and (z, a, p) across edge p-a (opposite b).
    for (std::size_t i = 0; i < created.size(); ++i) {
        Tri& tr = tris_[static_cast<std::size_t>(created[i])];
        const int b = tr.v[1];
        for (std::size_t j = 0; j < created.size(); ++j) {
            if (startA[j] == b) {
                tr.n[0] = created[j];
                tris_[static_cast<std::size_t>(created[j])].n[1] = created[i];
                break;
            }
        }
    }
    for (int nt : created) {
        const Tri& tr = tris_[static_cast<std::size_t>(nt)];
        for (int v : tr.v) vTri_[static_cast<std::size_t>(v)] = nt;
    }
    last_ = created.empty() ? t : created.front();
    if (created.empty()) throw std::runtime_error("Delaunay insertion produced no triangles");
}

void Triangulation::ring(int v, std::vector<int>& out) const {
    out.clear();
    const int start = vTri_[static_cast<std::size_t>(v)];
    if (start < 0) return;
    int t = start;
    for (std::size_t guard = 0; guard < tris_.size() + 1; ++guard) {
        out.push_back(t);
        const Tri& tr = tris_[static_cast<std::size_t>(t)];
        int i = 0;
        while (tr.v[static_cast<std::size_t>(i)] != v) ++i;
        const int next = tr.n[static_cast<std::size_t>((i + 1) % 3)];
        if (next < 0 || next == start) return;
        t = next;
    }
    throw std::runtime_error("Delaunay vertex ring is not closed");
}

}  // namespace vela::utilities::delaunay
