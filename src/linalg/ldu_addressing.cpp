// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/ldu_addressing.hpp"

#include <cstdint>
#include <algorithm>
#include <atomic>
#include <deque>
#include <memory>
#include <mutex>
#include <stdexcept>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::linalg {

std::uint64_t LduAddressing::nextId() {
    static std::atomic<std::uint64_t> n{0};
    return ++n;
}

LduAddressing::LduAddressing(label nCells, const std::vector<label>& lowerAddr, const std::vector<label>& upperAddr)
    : nCells_(nCells), nFaces_(static_cast<label>(lowerAddr.size())), hLower_(lowerAddr), hUpper_(upperAddr) {
    build();
}

LduAddressing::LduAddressing(label nCells, const std::vector<label>& lowerAddr, const std::vector<label>& upperAddr,
                             InterfaceAddressing interfaces)
    : nCells_(nCells),
      nFaces_(static_cast<label>(lowerAddr.size())),
      interfaces_(std::move(interfaces)),
      hLower_(lowerAddr),
      hUpper_(upperAddr) {
    build();
}

LduAddressing LduAddressing::withInterfaces(const LduAddressing& base, InterfaceAddressing interfaces) {
    if (base.hasInterfaces() || base.nHalo_ > 0)
        throw std::invalid_argument("LduAddressing::withInterfaces: the base has interface entries");
    LduAddressing a;
    a.nCells_ = base.nCells_;
    a.nFaces_ = base.nFaces_;
    a.interfaces_ = std::move(interfaces);
    a.hLower_ = base.hLower_;
    a.hUpper_ = base.hUpper_;
    a.hRowOffsets_ = base.hRowOffsets_;
    a.hRowCols_ = base.hRowCols_;
    a.hRowEntries_ = base.hRowEntries_;
    a.checkInterfaces();
    if (!a.interfaces_.row.empty()) a.mergeInterfaceEntries();
    a.upload();
    return a;
}

void LduAddressing::checkInterfaces() const {
    const InterfaceAddressing& ifc = interfaces_;
    const std::size_t nIfc = ifc.row.size();
    if (ifc.col.size() != nIfc || ifc.coeff.size() != nIfc || (!ifc.weight.empty() && ifc.weight.size() != nIfc)) {
        throw std::invalid_argument("LduAddressing: inconsistent interface entries");
    }
    for (std::size_t i = 0; i < nIfc; ++i) {
        if (ifc.row[i] < 0 || ifc.row[i] >= nCells_ || ifc.col[i] < 0 || ifc.coeff[i] < 0 ||
            ifc.coeff[i] >= ifc.nCoeffs) {
            throw std::invalid_argument("LduAddressing: invalid interface entry");
        }
    }
}

void LduAddressing::upload() {
    lower_.assign(hLower_);
    upper_.assign(hUpper_);
    rowOffsets_.assign(hRowOffsets_);
    rowCols_.assign(hRowCols_);
    rowEntries_.assign(hRowEntries_);
    if (!hRowWeights_.empty()) rowWeights_.assign(hRowWeights_);
    if (!hRowDiagShares_.empty()) rowDiagShares_.assign(hRowDiagShares_);
}

void LduAddressing::build() {
    const mem::MemOwner memOwner_("addressing");
    if (hLower_.size() != hUpper_.size()) {
        throw std::invalid_argument("LduAddressing: lower/upper size mismatch");
    }
    checkInterfaces();
    const InterfaceAddressing& ifc = interfaces_;
    const std::size_t nIfc = ifc.row.size();

    // Row gather structure: each face contributes one entry to the owner
    // row (column neighbour, upper coefficient) and one to the neighbour
    // row (column owner, lower coefficient). Rows are sorted by column so
    // the layout doubles as CSR.
    std::vector<label> count(nCells_, 0);
    for (label f = 0; f < nFaces_; ++f) {
        const label l = hLower_[f], u = hUpper_[f];
        if (l < 0 || l >= nCells_ || u < 0 || u >= nCells_ || l == u) {
            throw std::invalid_argument("LduAddressing: invalid face addressing");
        }
        ++count[l];
        ++count[u];
    }
    hRowOffsets_.assign(nCells_ + 1, 0);
    for (label c = 0; c < nCells_; ++c) hRowOffsets_[c + 1] = hRowOffsets_[c] + count[c];

    // Rows ordered by column without sorting: first group the entries by
    // row in face order, then walk the cells in increasing order and append
    // each cell j to the rows of its neighbours r. The pattern is
    // symmetric, so row j lists exactly those r, and every row receives its
    // columns in increasing order. The entry seen from row r is the
    // opposite coefficient (~e) of the one seen from row j.
    const label nnz = hRowOffsets_[nCells_];
    std::vector<label> byRow(nnz);
    {
        std::vector<label> fill(hRowOffsets_.begin(), hRowOffsets_.end() - 1);
        for (label f = 0; f < nFaces_; ++f) {
            byRow[fill[hLower_[f]]++] = f;   // row owner: upper coefficient
            byRow[fill[hUpper_[f]]++] = ~f;  // row neighbour: lower coefficient
        }
    }
    hRowCols_.assign(nnz, 0);
    hRowEntries_.assign(nnz, 0);
    std::vector<label> fill(hRowOffsets_.begin(), hRowOffsets_.end() - 1);
    for (label j = 0; j < nCells_; ++j) {
        for (label k = hRowOffsets_[j]; k < hRowOffsets_[j + 1]; ++k) {
            const label e = byRow[k];
            const label r = e >= 0 ? hUpper_[e] : hLower_[~e];
            hRowCols_[fill[r]] = j;
            hRowEntries_[fill[r]++] = ~e;
        }
    }

    if (nIfc > 0) mergeInterfaceEntries();
    upload();
}

void LduAddressing::mergeInterfaceEntries() {
    // Adds the interface entries to their rows, keeping each row ordered by
    // column (stable: an interface entry follows a face entry of the same
    // column, entries of one column keep their input order).
    const InterfaceAddressing& ifc = interfaces_;
    const label nIfc = static_cast<label>(ifc.row.size());
    std::vector<label> cnt(nCells_ + 1, 0);
    for (label i = 0; i < nIfc; ++i) ++cnt[ifc.row[i] + 1];
    for (label c = 0; c < nCells_; ++c) cnt[c + 1] += cnt[c];
    std::vector<label> byRow(nIfc);
    {
        std::vector<label> fill(cnt.begin(), cnt.end() - 1);
        for (label i = 0; i < nIfc; ++i) byRow[fill[ifc.row[i]]++] = i;
    }
    bool weighted = false;
    for (scalar w : ifc.weight) weighted = weighted || w != scalar(1);

    std::vector<label> offs(nCells_ + 1, 0), cols, ents;
    std::vector<scalar> wts, shares;
    const bool shared = !ifc.diagShare.empty();
    const label nnz = hRowOffsets_[nCells_] + nIfc;
    cols.reserve(nnz);
    ents.reserve(nnz);
    if (weighted) wts.reserve(nnz);
    for (label c = 0; c < nCells_; ++c) {
        label* extra = byRow.data() + cnt[c];
        const std::size_t nExtra = static_cast<std::size_t>(cnt[c + 1] - cnt[c]);
        if (nExtra > 1)
            std::stable_sort(extra, extra + nExtra, [&](label a, label b) { return ifc.col[a] < ifc.col[b]; });
        label k = hRowOffsets_[c];
        std::size_t q = 0;
        while (k < hRowOffsets_[c + 1] || q < nExtra) {
            const bool takeFace = q == nExtra || (k < hRowOffsets_[c + 1] && hRowCols_[k] <= ifc.col[extra[q]]);
            if (takeFace) {
                cols.push_back(hRowCols_[k]);
                ents.push_back(hRowEntries_[k]);
                if (weighted) wts.push_back(1);
                if (shared) shares.push_back(1);
                ++k;
            } else {
                const label i = extra[q++];
                cols.push_back(ifc.col[i]);
                ents.push_back(nFaces_ + ifc.coeff[i]);
                if (weighted) wts.push_back(ifc.weight[i]);
                if (shared) shares.push_back(ifc.diagShare[i]);
            }
        }
        offs[c + 1] = static_cast<label>(cols.size());
    }
    hRowOffsets_ = std::move(offs);
    hRowCols_ = std::move(cols);
    hRowEntries_ = std::move(ents);
    hRowWeights_ = std::move(wts);
    hRowDiagShares_ = std::move(shares);

    for (label j : ifc.col) nHalo_ = std::max(nHalo_, j - nCells_ + 1);
    if (nHalo_ > 0) {
        halo_.assign(std::vector<scalar>(maxHaloComponents * nHalo_, scalar(0)));
        std::vector<label> in, out;
        for (label c = 0; c < nCells_; ++c) {
            bool h = false;
            for (label k = hRowOffsets_[c]; k < hRowOffsets_[c + 1]; ++k) h = h || hRowCols_[k] >= nCells_;
            (h ? out : in).push_back(c);
        }
        if (!in.empty()) interiorRows_.assign(in);
        if (!out.empty()) haloRows_.assign(out);
    }
}

void LduAddressing::updateHalo(const scalar* x, int component) const {
    if (nHalo_ == 0) return;
    if (!haloExchange_) {
        throw std::logic_error("LduAddressing: matrix has halo columns but no halo exchange was set");
    }
    if (component < 0 || component >= maxHaloComponents) {
        throw std::out_of_range("LduAddressing::updateHalo: component out of range");
    }
    haloExchange_->update(x, halo_.data() + component * nHalo_);
}

void LduAddressing::startHalo(const scalar* x) const {
    if (nHalo_ == 0) return;
    if (!haloExchange_) {
        throw std::logic_error("LduAddressing: matrix has halo columns but no halo exchange was set");
    }
    haloExchange_->start(x, halo_.data());
}

void LduAddressing::finishHalo() const {
    if (nHalo_ > 0 && haloExchange_) haloExchange_->finish();
}

LduAddressing LduAddressing::fromMesh(const PolyMesh& mesh) {
    std::vector<label> l(mesh.owner.begin(), mesh.owner.begin() + mesh.nInternalFaces());
    return LduAddressing(mesh.nCells, l, mesh.neighbour);
}

LduAddressingView LduAddressing::view() const {
    LduAddressingView v;
    v.nCells = nCells_;
    v.nFaces = nFaces_;
    v.nCoeffs = nCoeffs();
    v.rowWeights = rowWeights_.empty() ? nullptr : rowWeights_.data();
    v.rowDiagShares = rowDiagShares_.empty() ? nullptr : rowDiagShares_.data();
    v.lowerAddr = lower_.data();
    v.upperAddr = upper_.data();
    v.rowOffsets = rowOffsets_.data();
    v.rowCols = rowCols_.data();
    v.rowEntries = rowEntries_.data();
    v.halo = nHalo_ > 0 ? halo_.data() : nullptr;
    v.nHalo = nHalo_;
    return v;
}

namespace {
// Colourings of recently coloured row structures (this thread's): a moving
// mesh builds its addressing (and every GAMG level's) again each move, and
// the rows usually come out the same. The colouring is a function of the
// rows alone, so an equal structure takes the same one. Bounded by entries
// and by cells, so that it holds about one GAMG hierarchy of the largest
// system.
// A colouring depends on the row structure (offsets, columns) and, for its
// DILU split, on which entries are interface entries. The cache keys on two
// independent 64-bit hashes of exactly that instead of copies of the
// addressing (which cost as much memory as the addressing itself).
struct ColoringKey {
    label nCells = 0, nFaces = 0, nEntries = 0;
    std::uint64_t h1 = 0, h2 = 0;
    bool operator==(const ColoringKey& o) const {
        return nCells == o.nCells && nFaces == o.nFaces && nEntries == o.nEntries && h1 == o.h1 && h2 == o.h2;
    }
};
inline std::uint64_t mixWord(std::uint64_t h, std::uint64_t v, std::uint64_t k) {
    h ^= (v + k) * 0x9E3779B97F4A7C15ull;
    h = (h ^ (h >> 31)) * 0xBF58476D1CE4E5B9ull;
    return h ^ (h >> 29);
}
ColoringKey coloringKey(label nCells, label nFaces, const std::vector<label>& offsets, const std::vector<label>& cols,
                        const std::vector<label>& entries) {
    ColoringKey key;
    key.nCells = nCells;
    key.nFaces = nFaces;
    key.nEntries = static_cast<label>(cols.size());
    std::uint64_t h1 = 0x243F6A8885A308D3ull, h2 = 0x13198A2E03707344ull;
    for (const label v : offsets) {
        h1 = mixWord(h1, static_cast<std::uint32_t>(v), 0x1ull);
        h2 = mixWord(h2, static_cast<std::uint32_t>(v), 0xA4093822299F31D0ull);
    }
    for (std::size_t q = 0; q < cols.size(); ++q) {
        const std::uint64_t v = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(cols[q])) << 1) |
                                (entries[q] >= nFaces ? 1u : 0u);
        h1 = mixWord(h1, v, 0x2ull);
        h2 = mixWord(h2, v, 0x082EFA98EC4E6C89ull);
    }
    key.h1 = h1;
    key.h2 = h2;
    return key;
}
struct ColoringCacheEntry {
    ColoringKey key;
    std::shared_ptr<const Coloring> coloring;
};
std::deque<ColoringCacheEntry>& coloringCache() {
    thread_local std::deque<ColoringCacheEntry> cache;
    return cache;
}
constexpr std::size_t coloringCacheEntries = 24;
}  // namespace

const Coloring& LduAddressing::coloring() const {
    const mem::MemOwner memOwner_("colourings");
    if (coloring_) return *coloring_;
    auto& cache = coloringCache();
    const ColoringKey key = coloringKey(nCells_, nFaces_, hRowOffsets_, hRowCols_, hRowEntries_);
    for (auto it = cache.begin(); it != cache.end(); ++it) {
        if (it->key == key) {
            coloring_ = it->coloring;
            if (it != cache.begin()) {
                ColoringCacheEntry e = std::move(*it);
                cache.erase(it);
                cache.push_front(std::move(e));
            }
            return *coloring_;
        }
    }
    {
        auto col = std::make_shared<Coloring>();
        std::vector<label> color(nCells_, -1);
        std::vector<char> used;
        label nColors = 0;
        for (label c = 0; c < nCells_; ++c) {
            used.assign(nColors + 1, 0);
            for (label k = hRowOffsets_[c]; k < hRowOffsets_[c + 1]; ++k) {
                if (hRowCols_[k] >= nCells_) continue;  // halo column
                const label cc = color[hRowCols_[k]];
                if (cc >= 0) used[cc] = 1;
            }
            label pick = 0;
            while (used[pick]) ++pick;
            color[c] = pick;
            nColors = std::max(nColors, pick + 1);
        }
        col->nColors = nColors;
        col->hostOffsets.assign(nColors + 1, 0);
        for (label c = 0; c < nCells_; ++c) ++col->hostOffsets[color[c] + 1];
        for (label k = 0; k < nColors; ++k) col->hostOffsets[k + 1] += col->hostOffsets[k];
        std::vector<label> cells(nCells_);
        std::vector<label> fill(col->hostOffsets.begin(), col->hostOffsets.end() - 1);
        for (label c = 0; c < nCells_; ++c) cells[fill[color[c]]++] = c;
        col->offsets.assign(col->hostOffsets);
        col->color.assign(color);
        col->cells.assign(cells);
        // Sliced ELLPACK copy of the row entries in colour order.
        constexpr label S = Coloring::ellSlice;
        std::vector<label> start(nCells_), len(nCells_);
        label nEll = 0;
        for (label k = 0; k < nColors; ++k) {
            for (label p0 = col->hostOffsets[k]; p0 < col->hostOffsets[k + 1]; p0 += S) {
                const label p1 = std::min(p0 + S, col->hostOffsets[k + 1]);
                label width = 0;
                for (label p = p0; p < p1; ++p) {
                    const label c = cells[p];
                    len[p] = hRowOffsets_[c + 1] - hRowOffsets_[c];
                    start[p] = nEll + (p - p0);
                    width = std::max(width, len[p]);
                }
                nEll += width * S;
            }
        }
        std::vector<label> ellCols(nEll, 0);
        for (label p = 0; p < nCells_; ++p) {
            const label c = cells[p];
            for (label e = 0; e < len[p]; ++e) {
                const label q = start[p] + e * S;
                ellCols[q] = hRowCols_[hRowOffsets_[c] + e];
            }
        }
        col->nEll = nEll;
        col->ellStart.assign(start);
        col->ellLen.assign(len);
        col->ellCols.assign(ellCols);
        coloring_ = std::move(col);
    }
    ColoringCacheEntry e;
    e.key = key;
    e.coloring = coloring_;
    cache.push_front(std::move(e));
    // At most coloringCacheEntries, and about three times the cells of the
    // largest system (a hierarchy holds about twice its finest level).
    label maxCells = 0;
    for (const auto& c : cache) maxCells = std::max(maxCells, c.key.nCells);
    std::size_t total = 0;
    std::size_t keep = 0;
    for (const auto& c : cache) {
        if (keep >= coloringCacheEntries || total + static_cast<std::size_t>(c.key.nCells) > 3 * static_cast<std::size_t>(maxCells))
            break;
        total += static_cast<std::size_t>(c.key.nCells);
        ++keep;
    }
    cache.resize(std::max<std::size_t>(keep, 1));
    return *coloring_;
}

const std::vector<label>& LduAddressing::cuthillMcKeeOrder() const {
    if (static_cast<label>(cmOrder_.size()) == nCells_) return cmOrder_;
    const label n = nCells_;
    std::vector<label> off(n + 1, 0);
    for (label f = 0; f < nFaces_; ++f) {
        ++off[hLower_[f] + 1];
        ++off[hUpper_[f] + 1];
    }
    for (label c = 0; c < n; ++c) off[c + 1] += off[c];
    std::vector<label> nbr(off[n]);
    {
        std::vector<label> fill(off.begin(), off.end() - 1);
        for (label f = 0; f < nFaces_; ++f) {
            nbr[fill[hLower_[f]]++] = hUpper_[f];
            nbr[fill[hUpper_[f]]++] = hLower_[f];
        }
    }
    auto deg = [&](label c) { return off[c + 1] - off[c]; };
    auto before = [&](label a, label b) { return deg(a) != deg(b) ? deg(a) < deg(b) : a < b; };
    std::vector<label> starts(n);
    for (label c = 0; c < n; ++c) starts[c] = c;
    std::sort(starts.begin(), starts.end(), before);
    std::vector<char> seen(n, 0);
    std::vector<label> order, front(n, 0), width;
    order.reserve(n);
    for (label s : starts) {
        if (seen[s]) continue;
        seen[s] = 1;
        std::size_t head = order.size();
        order.push_back(s);
        while (head < order.size()) {
            const label c = order[head++];
            const std::size_t first = order.size();
            for (label k = off[c]; k < off[c + 1]; ++k) {
                if (!seen[nbr[k]]) {
                    seen[nbr[k]] = 1;
                    front[nbr[k]] = front[c] + 1;
                    order.push_back(nbr[k]);
                }
            }
            std::sort(order.begin() + static_cast<std::ptrdiff_t>(first), order.end(), before);
        }
    }
    // Widest front (cells at the same distance from a start), over all
    // components together.
    for (label c = 0; c < n; ++c) {
        if (front[c] >= static_cast<label>(width.size())) width.resize(front[c] + 1, 0);
        ++width[front[c]];
    }
    cmMaxFront_ = width.empty() ? 0 : *std::max_element(width.begin(), width.end());
    cmOrder_ = std::move(order);
    return cmOrder_;
}

label LduAddressing::cuthillMcKeeMaxFront() const {
    cuthillMcKeeOrder();
    return cmMaxFront_;
}

bool LduAddressing::numberingScattered() const {
    if (scattered_ < 0) {
        const std::vector<label>& cm = cuthillMcKeeOrder();
        std::vector<label> rank(nCells_);
        for (label q = 0; q < nCells_; ++q) rank[cm[q]] = q;
        constexpr label run = 1024;
        label byNumber = 0, byOrder = 0;
        for (label f = 0; f < nFaces_; ++f) {
            byNumber += hLower_[f] / run != hUpper_[f] / run;
            byOrder += rank[hLower_[f]] / run != rank[hUpper_[f]] / run;
        }
        // 1.4x: on 3-D meshes a Cuthill-McKee front is itself wider than a
        // run, so even a good order crosses many runs. Measured (fine
        // level): well-numbered 3-D meshes reach 1.27 (DTCHull after
        // renumberMesh), refineMesh's OpenFOAM 14 wave3D 1.58, refined 2-D
        // meshes 6 to 9.
        scattered_ = 2 * byNumber > nFaces_ && 5 * byNumber > 7 * byOrder ? 1 : 0;
    }
    return scattered_ == 1;
}

const Coloring& LduAddressing::positionColoring() const {
    const mem::MemOwner memOwner_("colourings");
    const Coloring& col = coloring();
    static std::mutex m;
    std::lock_guard<std::mutex> lock(m);
    if (col.positionBuilt) return col;
    constexpr label S = Coloring::ellSlice;
    const std::vector<label> cells = col.cells.toHost();
    const std::vector<label> start = col.ellStart.toHost();
    const std::vector<label> len = col.ellLen.toHost();
    std::vector<label> ellCols = col.ellCols.toHost();
    std::vector<label> position(nCells_);
    for (label p = 0; p < nCells_; ++p) position[cells[p]] = p;
    // The filled elements (not padding): entry e < len[p] of position p.
    for (label p = 0; p < nCells_; ++p) {
        for (label e = 0; e < len[p]; ++e) {
            const label q = start[p] + e * S;
            if (ellCols[q] < nCells_) ellCols[q] = position[ellCols[q]];
        }
    }
    col.position.assign(position);
    col.ellPosCols.assign(ellCols);
    col.positionBuilt = true;
    return col;
}

const Coloring& LduAddressing::diluColoring() const {
    const mem::MemOwner memOwner_("colourings");
    const Coloring& col = coloring();
    static std::mutex m;
    std::lock_guard<std::mutex> lock(m);
    if (col.diluBuilt) return col;
    // DILU split of the colour slices (interface entries left out).
    constexpr label S = Coloring::ellSlice;
    const label nColors = col.nColors;
    const std::vector<label> cells = col.cells.toHost();
    const std::vector<label> color = col.color.toHost();
    std::vector<label> dStart(nCells_), dLower(nCells_, 0), dUpper(nCells_, 0);
    label nDilu = 0;
    for (label k = 0; k < nColors; ++k) {
        for (label p0 = col.hostOffsets[k]; p0 < col.hostOffsets[k + 1]; p0 += S) {
            const label p1 = std::min(p0 + S, col.hostOffsets[k + 1]);
            label width = 0;
            for (label p = p0; p < p1; ++p) {
                const label c = cells[p];
                for (label q = hRowOffsets_[c]; q < hRowOffsets_[c + 1]; ++q) {
                    if (hRowEntries_[q] >= nFaces_) continue;  // interface entry
                    if (color[hRowCols_[q]] < k)
                        ++dLower[p];
                    else if (color[hRowCols_[q]] > k)
                        ++dUpper[p];
                }
                dStart[p] = nDilu + (p - p0);
                width = std::max(width, dLower[p] + dUpper[p]);
            }
            nDilu += width * S;
        }
    }
    std::vector<label> dCols(nDilu, 0);
    for (label p = 0; p < nCells_; ++p) {
        const label c = cells[p], k = color[c];
        label lo = 0, up = dLower[p];
        for (label q = hRowOffsets_[c]; q < hRowOffsets_[c + 1]; ++q) {
            if (hRowEntries_[q] >= nFaces_) continue;
            const label j = hRowCols_[q];
            label e;
            if (color[j] < k)
                e = lo++;
            else if (color[j] > k)
                e = up++;
            else
                continue;
            dCols[dStart[p] + e * S] = j;
        }
    }
    col.nDilu = nDilu;
    col.diluStart.assign(dStart);
    col.diluLower.assign(dLower);
    col.diluUpper.assign(dUpper);
    col.diluCols.assign(dCols);
    col.diluBuilt = true;
    return col;
}

const BlockColoring& LduAddressing::blockColoring(label blockSize, BlockMode mode) const {
    if (mode == BlockMode::ranges) {
        const label nb = std::max<label>(1, std::min<label>(blockSize, std::max<label>(nCells_, 1)));
        if (blockRanges_ && blockRanges_->blockSize == nb) return *blockRanges_;
        auto bc = std::make_unique<BlockColoring>();
        bc->mode = BlockMode::ranges;
        bc->blockSize = nb;
        bc->nBlocks = nb;
        bc->nColors = 1;
        bc->hostColorStart = {0, nb};
        std::vector<label> start(static_cast<std::size_t>(nb) + 1), ident(static_cast<std::size_t>(nCells_));
        for (label b = 0; b <= nb; ++b) start[b] = static_cast<label>(std::int64_t(nCells_) * b / nb);
        for (label c = 0; c < nCells_; ++c) ident[c] = c;
        // A face belongs to the range of its lower cell if its upper cell
        // is in that range too.
        auto& fs = bc->hostBlockFaceStart;
        auto& ff = bc->hostBlockFaces;
        fs.assign(static_cast<std::size_t>(nb) + 1, 0);
        std::vector<label> count(static_cast<std::size_t>(nb), 0);
        auto rangeOf = [&](label c) {
            label b = static_cast<label>(std::int64_t(c) * nb / std::max<label>(nCells_, 1));
            while (c < start[b]) --b;
            while (c >= start[b + 1]) ++b;
            return b;
        };
        for (label f = 0; f < nFaces_; ++f) {
            const label b = rangeOf(hLower_[f]);
            if (hUpper_[f] >= start[b] && hUpper_[f] < start[b + 1]) ++count[b];
        }
        for (label b = 0; b < nb; ++b) fs[b + 1] = fs[b] + count[b];
        ff.resize(static_cast<std::size_t>(fs[nb]));
        std::vector<label> fill(fs.begin(), fs.end() - 1);
        for (label f = 0; f < nFaces_; ++f) {
            const label b = rangeOf(hLower_[f]);
            if (hUpper_[f] >= start[b] && hUpper_[f] < start[b + 1]) ff[fill[b]++] = f;
        }
        bc->blockStart.assign(start);
        bc->cells.assign(ident);
        bc->rank.assign(ident);
        blockRanges_ = std::move(bc);
        return *blockRanges_;
    }
    if (blockColoring_ && blockColoring_->blockSize == blockSize) return *blockColoring_;
    auto bc = std::make_unique<BlockColoring>();
    const label B = std::max<label>(blockSize, 1);
    bc->blockSize = B;
    const auto n = static_cast<std::size_t>(nCells_);
    auto twoSided = [&](label k) {
        return hRowCols_[k] < nCells_ && hRowEntries_[k] < nFaces_ && hRowEntries_[k] >= -nFaces_;
    };
    // Blocks grown breadth-first (neighbours in row order).
    std::vector<label> block(n, -1), members;
    std::vector<label> memberStart{0};
    label nb = 0;
    for (label c0 = 0; c0 < nCells_; ++c0) {
        if (block[c0] >= 0) continue;
        const std::size_t first = members.size();
        block[c0] = nb;
        members.push_back(c0);
        for (std::size_t h = first; h < members.size() && static_cast<label>(members.size() - first) < B; ++h) {
            const label c = members[h];
            for (label k = hRowOffsets_[c]; k < hRowOffsets_[c + 1]; ++k) {
                if (static_cast<label>(members.size() - first) >= B) break;
                if (!twoSided(k)) continue;
                const label j = hRowCols_[k];
                if (block[j] >= 0) continue;
                block[j] = nb;
                members.push_back(j);
            }
        }
        std::sort(members.begin() + static_cast<std::ptrdiff_t>(first), members.end());
        memberStart.push_back(static_cast<label>(members.size()));
        ++nb;
    }
    // First-fit colouring of the block graph.
    std::vector<label> color(static_cast<std::size_t>(nb), -1);
    std::vector<char> used;
    label nColors = 0;
    for (label b = 0; b < nb; ++b) {
        used.assign(static_cast<std::size_t>(nColors) + 1, 0);
        for (label p = memberStart[b]; p < memberStart[b + 1]; ++p) {
            const label c = members[p];
            for (label k = hRowOffsets_[c]; k < hRowOffsets_[c + 1]; ++k) {
                if (!twoSided(k)) continue;
                const label ob = block[hRowCols_[k]];
                if (ob != b && color[ob] >= 0) used[color[ob]] = 1;
            }
        }
        label pick = 0;
        while (used[pick]) ++pick;
        color[b] = pick;
        nColors = std::max(nColors, pick + 1);
    }
    bc->nBlocks = nb;
    bc->nColors = nColors;
    bc->hostColorStart.assign(static_cast<std::size_t>(nColors) + 1, 0);
    for (label b = 0; b < nb; ++b) ++bc->hostColorStart[color[b] + 1];
    for (label k = 0; k < nColors; ++k) bc->hostColorStart[k + 1] += bc->hostColorStart[k];
    std::vector<label> order(static_cast<std::size_t>(nb));
    {
        std::vector<label> fill(bc->hostColorStart.begin(), bc->hostColorStart.end() - 1);
        for (label b = 0; b < nb; ++b) order[fill[color[b]]++] = b;
    }
    std::vector<label> start(static_cast<std::size_t>(nb) + 1, 0), cells, rank(n);
    cells.reserve(n);
    for (label i = 0; i < nb; ++i) {
        const label b = order[i];
        for (label p = memberStart[b]; p < memberStart[b + 1]; ++p) {
            rank[members[p]] = static_cast<label>(cells.size());
            cells.push_back(members[p]);
        }
        start[i + 1] = static_cast<label>(cells.size());
    }
    std::vector<label> es(n + 1, 0), us(n), ec, er;
    for (std::size_t p = 0; p < n; ++p) {
        const label c = cells[p];
        for (int upper = 0; upper < 2; ++upper) {
            if (upper) us[p] = static_cast<label>(ec.size());
            for (label k = hRowOffsets_[c]; k < hRowOffsets_[c + 1]; ++k) {
                if (!twoSided(k)) continue;
                const label j = hRowCols_[k];
                if ((rank[j] > static_cast<label>(p)) == (upper != 0)) {
                    ec.push_back(j);
                    er.push_back(k);
                }
            }
        }
        es[p + 1] = static_cast<label>(ec.size());
    }
    bc->blockStart.assign(start);
    bc->cells.assign(cells);
    bc->rank.assign(rank);
    bc->entStart.assign(es);
    bc->upperStart.assign(us);
    bc->entCol.assign(ec);
    bc->entRow.assign(er);
    blockColoring_ = std::move(bc);
    return *blockColoring_;
}

const BlockSchedule& LduAddressing::blockSchedule(label blockSize, bool localOrder) const {
    if (blockSchedule_ && blockSchedule_->blockSize == blockSize && blockSchedule_->localOrder == localOrder)
        return *blockSchedule_;
    auto bs = std::make_unique<BlockSchedule>();
    const label B = std::max<label>(blockSize, 1);
    bs->blockSize = B;
    bs->localOrder = localOrder;
    bs->nBlocks = (nCells_ + B - 1) / B;
    // The cells in block order (cell numbers, or the Cuthill-McKee order)
    // and each cell's place in it: block j holds places [j*B, (j+1)*B).
    std::vector<label> ord;
    if (localOrder) ord = cuthillMcKeeOrder();
    auto at = [&](label q) { return localOrder ? ord[q] : q; };
    std::vector<label> rank;
    if (localOrder) {
        rank.resize(nCells_);
        for (label q = 0; q < nCells_; ++q) rank[ord[q]] = q;
    }
    auto rk = [&](label c) { return localOrder ? rank[c] : c; };
    // Wavefront of each cell: one past the latest of its in-block lower
    // neighbours over two-sided faces (interface entries are not part of
    // the factorisation, as in OpenFOAM).
    std::vector<label> wave(nCells_, 0);
    std::vector<label> cells(nCells_), waveStart, blockWaves(bs->nBlocks + 1, 0);
    std::vector<label> count;
    label pos = 0;
    for (label j = 0; j < bs->nBlocks; ++j) {
        const label lo = j * B, hi = std::min(lo + B, nCells_);
        label nW = 0;
        for (label q = lo; q < hi; ++q) {
            const label c = at(q);
            label w = 0;
            for (label k = hRowOffsets_[c]; k < hRowOffsets_[c + 1]; ++k) {
                const label col = hRowCols_[k];
                if (col >= nCells_ || hRowEntries_[k] >= nFaces_) continue;
                const label rc = rk(col);
                if (rc >= lo && rc < q) w = std::max(w, wave[col] + 1);
            }
            wave[c] = w;
            nW = std::max(nW, w + 1);
        }
        count.assign(nW + 1, 0);
        for (label q = lo; q < hi; ++q) ++count[wave[at(q)] + 1];
        for (label w = 0; w < nW; ++w) count[w + 1] += count[w];
        for (label w = 0; w < nW; ++w) waveStart.push_back(pos + count[w]);
        for (label q = lo; q < hi; ++q) cells[pos + count[wave[at(q)]]++] = at(q);
        pos += hi - lo;
        blockWaves[j + 1] = blockWaves[j] + nW;
        bs->maxWaves = std::max(bs->maxWaves, nW);
    }
    waveStart.push_back(pos);
    std::vector<label> posOf(nCells_);
    for (label p = 0; p < nCells_; ++p) posOf[cells[p]] = p;
    std::vector<label> entStart(nCells_ + 1, 0), upperStart(nCells_), entPos, entRow;
    for (label p = 0; p < nCells_; ++p) {
        const label c = cells[p];
        const label rc = rk(c);
        const label lo = (rc / B) * B, hi = std::min(lo + B, nCells_);
        entStart[p] = static_cast<label>(entPos.size());
        for (int upper = 0; upper < 2; ++upper) {
            if (upper) upperStart[p] = static_cast<label>(entPos.size());
            for (label k = hRowOffsets_[c]; k < hRowOffsets_[c + 1]; ++k) {
                const label col = hRowCols_[k];
                if (col >= nCells_ || col == c || hRowEntries_[k] >= nFaces_) continue;
                const label rcol = rk(col);
                if (rcol < lo || rcol >= hi) continue;
                if ((rcol > rc) != (upper == 1)) continue;
                entPos.push_back(posOf[col] - lo);
                entRow.push_back(k);
            }
        }
        if (p + 1 == hi || p + 1 == nCells_) {
            const label first = entStart[lo];
            bs->maxEntries = std::max(bs->maxEntries, static_cast<label>(entPos.size()) - first);
        }
    }
    entStart[nCells_] = static_cast<label>(entPos.size());
    bs->entStart.assign(entStart);
    bs->upperStart.assign(upperStart);
    bs->entPos.assign(entPos);
    bs->entRow.assign(entRow);
    bs->cells.assign(cells);
    bs->waveStart.assign(waveStart);
    bs->blockWaves.assign(blockWaves);
    blockSchedule_ = std::move(bs);
    return *blockSchedule_;
}

}  // namespace vela::linalg
