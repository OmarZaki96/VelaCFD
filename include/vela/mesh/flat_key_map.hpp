// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// Compact open-addressing hash map for small fixed-size integer keys.
//
// A node-based std::unordered_map spends a heap node (plus allocator
// overhead and a bucket pointer) per entry; for the face and edge lookups
// of hex refinement, with millions of entries, that is most of the memory.
// This map keeps the entries in one array with linear probing. It supports
// lookup, insertion and iteration (in slot order: callers must not depend
// on the iteration order), not erasure. Unlike std::unordered_map,
// inserting may move every entry: iterators and references into the map
// are invalidated by any insertion.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <stdexcept>
#include <utility>
#include <vector>

namespace vela {

template <class K, class V, class Hash>
class FlatKeyMap {
public:
    using key_type = K;
    using mapped_type = V;
    using value_type = std::pair<K, V>;

    template <bool Const>
    class Iter {
    public:
        using Map = std::conditional_t<Const, const FlatKeyMap, FlatKeyMap>;
        using iterator_category = std::forward_iterator_tag;
        using value_type = FlatKeyMap::value_type;
        using difference_type = std::ptrdiff_t;
        using reference = std::conditional_t<Const, const value_type&, value_type&>;
        using pointer = std::conditional_t<Const, const value_type*, value_type*>;

        Iter() = default;
        Iter(Map* m, std::size_t i) : m_(m), i_(i) { skip(); }
        template <bool C = Const, class = std::enable_if_t<C>>
        Iter(const Iter<false>& o) : m_(o.m_), i_(o.i_) {}  // NOLINT(google-explicit-constructor)

        reference operator*() const { return m_->slots_[i_]; }
        pointer operator->() const { return &m_->slots_[i_]; }
        Iter& operator++() {
            ++i_;
            skip();
            return *this;
        }
        Iter operator++(int) {
            Iter t = *this;
            ++*this;
            return t;
        }
        bool operator==(const Iter& o) const { return i_ == o.i_; }
        bool operator!=(const Iter& o) const { return i_ != o.i_; }

    private:
        friend class FlatKeyMap;
        void skip() {
            while (i_ < m_->used_.size() && !m_->used_[i_]) ++i_;
        }
        Map* m_ = nullptr;
        std::size_t i_ = 0;
    };
    using iterator = Iter<false>;
    using const_iterator = Iter<true>;

    FlatKeyMap() = default;
    FlatKeyMap(const FlatKeyMap&) = default;
    FlatKeyMap& operator=(const FlatKeyMap&) = default;
    FlatKeyMap(FlatKeyMap&& o) noexcept
        : slots_(std::move(o.slots_)), used_(std::move(o.used_)), size_(std::exchange(o.size_, 0)) {
        o.slots_.clear();
        o.used_.clear();
    }
    FlatKeyMap& operator=(FlatKeyMap&& o) noexcept {
        if (this != &o) {
            slots_ = std::move(o.slots_);
            used_ = std::move(o.used_);
            size_ = std::exchange(o.size_, 0);
            o.slots_.clear();
            o.used_.clear();
        }
        return *this;
    }

    std::size_t size() const { return size_; }
    bool empty() const { return size_ == 0; }
    void clear() {
        std::vector<value_type>().swap(slots_);
        std::vector<std::uint8_t>().swap(used_);
        size_ = 0;
    }
    // Room for n entries without rehashing (the table is sized to n, not
    // rounded up to a power of two).
    void reserve(std::size_t n) {
        const std::size_t cap = std::max<std::size_t>(8, n + n / 7 + 1);
        if (cap > slots_.size()) rehash(cap);
    }

    iterator begin() { return iterator(this, 0); }
    iterator end() { return iterator(this, slots_.size()); }
    const_iterator begin() const { return const_iterator(this, 0); }
    const_iterator end() const { return const_iterator(this, slots_.size()); }

    iterator find(const K& k) {
        const std::size_t i = locate(k);
        return i == npos ? end() : iterator(this, i);
    }
    const_iterator find(const K& k) const {
        const std::size_t i = locate(k);
        return i == npos ? end() : const_iterator(this, i);
    }
    std::size_t count(const K& k) const { return locate(k) == npos ? 0 : 1; }
    V& at(const K& k) {
        const std::size_t i = locate(k);
        if (i == npos) throw std::out_of_range("FlatKeyMap::at");
        return slots_[i].second;
    }
    const V& at(const K& k) const {
        const std::size_t i = locate(k);
        if (i == npos) throw std::out_of_range("FlatKeyMap::at");
        return slots_[i].second;
    }
    V& operator[](const K& k) { return slots_[insertSlot(k, nullptr)].second; }
    std::pair<iterator, bool> emplace(const K& k, const V& v) {
        bool added = false;
        const std::size_t i = insertSlot(k, &added);
        if (added) slots_[i].second = v;
        return {iterator(this, i), added};
    }

private:
    static constexpr std::size_t npos = static_cast<std::size_t>(-1);

    // Home slot of a hash: its high bits scaled to the table size, so any
    // size works (the hash must mix into its high bits).
    std::size_t home(const K& k) const {
        const std::uint64_t h = static_cast<std::uint64_t>(Hash{}(k)) >> 32;
        return static_cast<std::size_t>((h * static_cast<std::uint64_t>(slots_.size())) >> 32);
    }
    std::size_t next(std::size_t i) const { return i + 1 == slots_.size() ? 0 : i + 1; }
    std::size_t locate(const K& k) const {
        if (slots_.empty()) return npos;
        for (std::size_t i = home(k);; i = next(i)) {
            if (!used_[i]) return npos;
            if (slots_[i].first == k) return i;
        }
    }
    // Slot of k, inserted with a value-initialised value if missing.
    std::size_t insertSlot(const K& k, bool* added) {
        if ((size_ + 1) * 8 > slots_.size() * 7) rehash(slots_.empty() ? 8 : slots_.size() * 2);
        std::size_t i = home(k);
        for (; used_[i]; i = next(i)) {
            if (slots_[i].first == k) {
                if (added) *added = false;
                return i;
            }
        }
        used_[i] = 1;
        slots_[i] = value_type(k, V{});
        ++size_;
        if (added) *added = true;
        return i;
    }
    void rehash(std::size_t cap) {
        if (cap > (std::size_t{1} << 32)) throw std::length_error("FlatKeyMap: table too large");
        std::vector<value_type> old(cap);
        std::vector<std::uint8_t> oldUsed(cap, 0);
        old.swap(slots_);
        oldUsed.swap(used_);
        for (std::size_t j = 0; j < old.size(); ++j) {
            if (!oldUsed[j]) continue;
            std::size_t i = home(old[j].first);
            while (used_[i]) i = next(i);
            used_[i] = 1;
            slots_[i] = std::move(old[j]);
        }
    }

    std::vector<value_type> slots_;
    std::vector<std::uint8_t> used_;
    std::size_t size_ = 0;
};

}  // namespace vela
