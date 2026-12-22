// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Entries grouped by bucket (cell) on the device, each bucket's entries in
// entry order: the same CSR lists as a host counting sort over the entries
// in order, without copying the keys to the host.
#pragma once

#include "vela/core/exec.hpp"

namespace vela::lagrangian::detail {

VELA_HD inline label atomicAddLabel(label* p, label v) {
#if defined(__CUDA_ARCH__)
    return atomicAdd(p, v);
#else
    return __atomic_fetch_add(p, v, __ATOMIC_RELAXED);
#endif
}

// The exclusive scan of the bucket counts pf[0..nb) into po, then pf =
// po (fill cursors). pt: scratch of BlockContext::maxThreads + 1.
inline void bucketScan(label nb, label* po, label* pf, label* pt) {
    // Chunk per thread, fixed order.
    single_block(VELA_LAMBDA(const BlockContext& ctx) {
        const label T = ctx.nThreads(), t = ctx.thread();
        const label chunk = (nb + T - 1) / T;
        const label lo = t * chunk < nb ? t * chunk : nb, hi = lo + chunk < nb ? lo + chunk : nb;
        label s = 0;
        for (label c = lo; c < hi; ++c) s += pf[c];
        pt[t + 1] = s;
        ctx.sync();
        if (t == 0) {
            pt[0] = 0;
            for (label i = 0; i < T; ++i) pt[i + 1] += pt[i];
        }
        ctx.sync();
        s = pt[t];
        for (label c = lo; c < hi; ++c) {
            po[c] = s;
            s += pf[c];
        }
        if (t == T - 1) po[nb] = pt[T];
        ctx.sync();
        for (label c = lo; c < hi; ++c) pf[c] = po[c];
    });
}

// Entry order within each bucket. Entries are distinct, so any sort gives
// the same lists: insertion sort for the usual few entries, heap sort
// (O(k log k)) for crowded buckets, where insertion sort's O(k^2) moves
// made dense packings (MPPIC column) spend ms per call in one thread.
VELA_HD inline void siftDown(label* a, label root, label n) {
    const label v = a[root];
    for (;;) {
        label child = 2 * root + 1;
        if (child >= n) break;
        if (child + 1 < n && a[child + 1] > a[child]) ++child;
        if (a[child] <= v) break;
        a[root] = a[child];
        root = child;
    }
    a[root] = v;
}

inline void bucketSort(label nb, const label* po, label* pl) {
    parallel_for(
        nb, VELA_LAMBDA(label c) {
            const label lo = po[c], k = po[c + 1] - lo;
            label* a = pl + lo;
            if (k <= 32) {
                for (label i = 1; i < k; ++i) {
                    const label v = a[i];
                    label j = i - 1;
                    while (j >= 0 && a[j] > v) {
                        a[j + 1] = a[j];
                        --j;
                    }
                    a[j + 1] = v;
                }
                return;
            }
            for (label r = k / 2 - 1; r >= 0; --r) siftDown(a, r, k);
            for (label e = k - 1; e > 0; --e) {
                const label t = a[0];
                a[0] = a[e];
                a[e] = t;
                siftDown(a, 0, e);
            }
        });
}

inline void bucketPrepare(label nEntries, label nb, Array<label>& off, Array<label>& list, Array<label>& fill,
                          Array<label>& tot) {
    if (off.size() != nb + 1) off.resize(nb + 1);
    if (fill.size() != nb + 1) fill.resize(nb + 1);
    if (tot.size() != BlockContext::maxThreads + 1) tot.resize(BlockContext::maxThreads + 1);
    // Sized for every entry, so the host need not wait for the total.
    if (list.size() < nEntries || list.size() == 0) list.resize(nEntries > 0 ? nEntries : 1);
    label* pf = fill.data();
    parallel_for(nb + 1, VELA_LAMBDA(label c) { pf[c] = 0; });
}

// off[0..nb] and list: the entries e in [0, nEntries) with key(e) in
// [0, nb), grouped by key, ascending e within a group (key(e) < 0: left
// out). tot: scratch.
template <class Key>
void deviceBuckets(label nEntries, label nb, Key key, Array<label>& off, Array<label>& list, Array<label>& fill,
                   Array<label>& tot) {
    bucketPrepare(nEntries, nb, off, list, fill, tot);
    label* po = off.data();
    label* pf = fill.data();
    label* pt = tot.data();
    parallel_for(
        nEntries, VELA_LAMBDA(label e) {
            const label k = key(e);
            if (k >= 0) atomicAddLabel(pf + k, 1);
        });
    bucketScan(nb, po, pf, pt);
    label* pl = list.data();
    parallel_for(
        nEntries, VELA_LAMBDA(label e) {
            const label k = key(e);
            if (k >= 0) pl[atomicAddLabel(pf + k, 1)] = e;
        });
    bucketSort(nb, po, pl);
}

// The same lists for entries in slots: item i owns entries i*S + k for
// k < used(i) (the other slots are left out); one thread per item.
template <class Used, class Key>
void deviceSlotBuckets(label nItems, label S, Used used, label nb, Key key, Array<label>& off, Array<label>& list,
                       Array<label>& fill, Array<label>& tot) {
    bucketPrepare(nItems * S, nb, off, list, fill, tot);
    label* po = off.data();
    label* pf = fill.data();
    label* pt = tot.data();
    parallel_for(
        nItems, VELA_LAMBDA(label i) {
            const label u = used(i);
            for (label k = 0; k < u; ++k) {
                const label b = key(i * S + k);
                if (b >= 0) atomicAddLabel(pf + b, 1);
            }
        });
    bucketScan(nb, po, pf, pt);
    label* pl = list.data();
    parallel_for(
        nItems, VELA_LAMBDA(label i) {
            const label u = used(i);
            for (label k = 0; k < u; ++k) {
                const label e = i * S + k;
                const label b = key(e);
                if (b >= 0) pl[atomicAddLabel(pf + b, 1)] = e;
            }
        });
    bucketSort(nb, po, pl);
}

}  // namespace vela::lagrangian::detail
