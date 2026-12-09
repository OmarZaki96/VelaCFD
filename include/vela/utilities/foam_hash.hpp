// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM's HashTable iteration order, for tools whose output lists the
// entries of one: keys are hashed with Bob Jenkins' public-domain lookup3
// hashlittle (seed 0, little-endian); a new key goes to the head of its
// bucket; the table doubles once more than 0.8 full, re-chaining every
// bucket in order (each key again at the head of its new bucket).
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace vela::utilities {

inline std::uint32_t foamStringHash(const std::string& s, std::uint32_t seed = 0) {
    auto rotl = [](std::uint32_t x, int k) { return (x << k) | (x >> (32 - k)); };
    std::size_t length = s.size();
    const auto* k = reinterpret_cast<const unsigned char*>(s.data());
    std::uint32_t a, b, c;
    a = b = c = 0xdeadbeefu + static_cast<std::uint32_t>(length) + seed;
    auto mix = [&] {
        a -= c, a ^= rotl(c, 4), c += b;
        b -= a, b ^= rotl(a, 6), a += c;
        c -= b, c ^= rotl(b, 8), b += a;
        a -= c, a ^= rotl(c, 16), c += b;
        b -= a, b ^= rotl(a, 19), a += c;
        c -= b, c ^= rotl(b, 4), b += a;
    };
    auto word = [&](std::size_t o, std::size_t n) {
        std::uint32_t w = 0;
        for (std::size_t i = 0; i < n; ++i) w += static_cast<std::uint32_t>(k[o + i]) << (8 * i);
        return w;
    };
    while (length > 12) {
        a += word(0, 4), b += word(4, 4), c += word(8, 4);
        mix();
        length -= 12;
        k += 12;
    }
    if (length == 0) return c;
    a += word(0, std::min<std::size_t>(length, 4));
    if (length > 4) b += word(4, std::min<std::size_t>(length - 4, 4));
    if (length > 8) c += word(8, length - 8);
    c ^= b, c -= rotl(b, 14);
    a ^= c, a -= rotl(c, 11);
    b ^= a, b -= rotl(a, 25);
    c ^= b, c -= rotl(b, 16);
    a ^= c, a -= rotl(c, 4);
    b ^= a, b -= rotl(a, 14);
    c ^= b, c -= rotl(b, 24);
    return c;
}

// The key order of an OpenFOAM HashTable<word> built by insert/erase.
class FoamHashOrder {
public:
    explicit FoamHashOrder(std::size_t capacity = 128) {
        std::size_t c = 1;
        while (c < capacity) c *= 2;
        table_.resize(c);
    }
    bool contains(const std::string& key) const {
        const auto& ch = table_[bucket(key)];
        return std::find(ch.begin(), ch.end(), key) != ch.end();
    }
    // Returns false (and changes nothing) when the key is already there.
    bool insert(const std::string& key) {
        if (contains(key)) return false;
        auto& ch = table_[bucket(key)];
        ch.insert(ch.begin(), key);
        if (static_cast<double>(++size_) / static_cast<double>(table_.size()) > 0.8) {
            std::vector<std::vector<std::string>> old(table_.size() * 2);
            old.swap(table_);
            for (const auto& o : old)
                for (const std::string& k : o) {
                    auto& to = table_[bucket(k)];
                    to.insert(to.begin(), k);
                }
        }
        return true;
    }
    bool erase(const std::string& key) {
        auto& ch = table_[bucket(key)];
        auto it = std::find(ch.begin(), ch.end(), key);
        if (it == ch.end()) return false;
        ch.erase(it);
        --size_;
        return true;
    }
    std::vector<std::string> keys() const {
        std::vector<std::string> out;
        for (const auto& ch : table_) out.insert(out.end(), ch.begin(), ch.end());
        return out;
    }

private:
    std::size_t bucket(const std::string& key) const { return foamStringHash(key) & (table_.size() - 1); }
    std::vector<std::vector<std::string>> table_;
    std::size_t size_ = 0;
};

}  // namespace vela::utilities
