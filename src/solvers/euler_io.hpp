// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// Reading helpers shared by the Euler-Euler solvers' phaseProperties code:
// numeric entries (with optional dimensions) and phase-pair tables.
#pragma once

#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/io/parser.hpp"

namespace vela::solvers::euler {

inline scalar entryValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

// One entry of a phase-pair table: "(a in b) { ... }" or "(a and b) {...}"
// (or a value instead of the dictionary, as sigma).
struct PairEntry {
    std::string first, kind, second;
    io::Dictionary dict;
    double value = 0;
};

inline std::vector<PairEntry> pairTable(const io::Dictionary& d, const std::string& key, bool values) {
    std::vector<PairEntry> out;
    const io::Entry* e = d.findEntry(key);
    if (!e) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    if (!e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " must be a list of phase pairs");
    const io::TokenList& t = e->stream();
    std::size_t i = 0;
    const auto bad = [&] { throw std::runtime_error(d.sourceName() + ": cannot read the phase-pair list " + key); };
    if (i >= t.size() || !t[i].isPunct('(')) bad();
    ++i;
    while (i < t.size() && !t[i].isPunct(')')) {
        PairEntry p;
        if (i + 4 >= t.size() || !t[i].isPunct('(') || !t[i + 1].isWord() || !t[i + 2].isWord() || !t[i + 3].isWord() ||
            !t[i + 4].isPunct(')'))
            bad();
        p.first = t[i + 1].text;
        p.kind = t[i + 2].text;
        p.second = t[i + 3].text;
        // "disp": an OpenFOAM 13 displaced interface (its dict names the
        // displacing phase); only the drag table has them.
        if (p.kind != "in" && p.kind != "and" && p.kind != "disp") bad();
        i += 5;
        if (values) {
            if (i >= t.size() || !t[i].isNumber()) bad();
            p.value = t[i].number();
            ++i;
        } else {
            if (i >= t.size() || !t[i].isPunct('{')) bad();
            std::size_t depth = 0, j = i;
            std::string text;
            for (; j < t.size(); ++j) {
                if (t[j].isPunct('{')) ++depth;
                if (t[j].isPunct('}') && --depth == 0) break;
                if (j > i) text += t[j].toString() + (t[j].isPunct(';') ? "\n" : " ");
            }
            if (j >= t.size()) bad();
            p.dict = io::parseDictionary(
                text, d.sourceName() + ": " + key + " (" + p.first + " " + p.kind + " " + p.second + ")");
            i = j + 1;
        }
        out.push_back(std::move(p));
    }
    if (i >= t.size()) bad();
    e->markUsed();
    return out;
}

// ------------------------------------------------- v1912 pair orientation
//
// reactingEulerFoam keeps one unordered phase pair per two phases; its
// "phase1" is the first phase named by the first table entry that creates
// it, and every blended model (lift, wall lubrication, ...) has its own
// phase1, the first phase of the first entry of that model's table. Both
// follow the iteration order of OpenFOAM's hash tables of pair keys (128
// buckets, new entries at the head of a bucket), which these functions
// reproduce: a 32-bit lookup3 string hash (Bob Jenkins, public domain),
// ordered keys hashed as hash(first, seed = hash(second)), unordered keys
// as hash(first) + hash(second).

inline std::uint32_t lookup3Hash(const std::string& s, std::uint32_t seed = 0) {
    const auto rot = [](std::uint32_t x, int k) { return (x << k) | (x >> (32 - k)); };
    const unsigned char* k = reinterpret_cast<const unsigned char*>(s.data());
    std::size_t n = s.size();
    std::uint32_t a, b, c;
    a = b = c = 0xdeadbeefu + static_cast<std::uint32_t>(n) + seed;
    const auto word = [&](std::size_t o, std::size_t avail) {
        std::uint32_t w = 0;
        for (std::size_t j = 0; j < 4 && o + j < avail; ++j) w |= static_cast<std::uint32_t>(k[o + j]) << (8 * j);
        return w;
    };
    while (n > 12) {
        a += word(0, 12);
        b += word(4, 12);
        c += word(8, 12);
        a -= c;
        a ^= rot(c, 4);
        c += b;
        b -= a;
        b ^= rot(a, 6);
        a += c;
        c -= b;
        c ^= rot(b, 8);
        b += a;
        a -= c;
        a ^= rot(c, 16);
        c += b;
        b -= a;
        b ^= rot(a, 19);
        a += c;
        c -= b;
        c ^= rot(b, 4);
        b += a;
        n -= 12;
        k += 12;
    }
    if (n == 0) return c;
    a += word(0, n);
    b += word(4, n);
    c += word(8, n);
    c ^= b;
    c -= rot(b, 14);
    a ^= c;
    a -= rot(c, 11);
    b ^= a;
    b -= rot(a, 25);
    c ^= b;
    c -= rot(b, 16);
    a ^= c;
    a -= rot(c, 4);
    b ^= a;
    b -= rot(a, 14);
    c ^= b;
    c -= rot(b, 24);
    return c;
}

inline std::uint32_t pairKeyHash(const PairEntry& e) {
    if (e.kind == "in") return lookup3Hash(e.first, lookup3Hash(e.second));
    return lookup3Hash(e.first) + lookup3Hash(e.second);
}

inline bool samePairKey(const PairEntry& x, const PairEntry& y) {
    if ((x.kind == "in") != (y.kind == "in")) return false;
    if (x.kind == "in") return x.first == y.first && x.second == y.second;
    return (x.first == y.first && x.second == y.second) || (x.first == y.second && x.second == y.first);
}

// The iteration order of a 128-bucket table filled with the given indices
// of entries in the given order (duplicate keys keep the first).
inline std::vector<std::size_t> hashTableOrder(const std::vector<PairEntry>& entries,
                                               const std::vector<std::size_t>& insertOrder) {
    std::vector<std::vector<std::size_t>> buckets(128);
    for (std::size_t i : insertOrder) {
        auto& bk = buckets[pairKeyHash(entries[i]) & 127u];
        bool dup = false;
        for (std::size_t j : bk) dup = dup || samePairKey(entries[j], entries[i]);
        if (!dup) bk.insert(bk.begin(), i);
    }
    std::vector<std::size_t> out;
    for (const auto& bk : buckets) out.insert(out.end(), bk.begin(), bk.end());
    return out;
}

// v1912's pair orientation for the given tables, in construction order;
// blended marks the tables of blended models (the pair entries of a table
// are read into a table, then copied into a second one in that table's
// order, which is the order the blended models are created in).
struct PairOrientation {
    // Unordered pair "a|b" (names sorted) -> phase1 of the stored pair.
    std::map<std::string, std::string> stored;
    // table -> unordered pair -> phase1 of the blended model.
    std::map<std::string, std::map<std::string, std::string>> blended;
    static std::string key(const std::string& x, const std::string& y) { return x < y ? x + "|" + y : y + "|" + x; }
};

inline PairOrientation pairOrientation(const std::vector<std::pair<std::string, std::vector<PairEntry>>>& tables,
                                       const std::vector<bool>& blendedTable) {
    PairOrientation o;
    for (std::size_t t = 0; t < tables.size(); ++t) {
        const std::vector<PairEntry>& es = tables[t].second;
        std::vector<std::size_t> fileOrder(es.size());
        for (std::size_t i = 0; i < es.size(); ++i) fileOrder[i] = i;
        const std::vector<std::size_t> first = hashTableOrder(es, fileOrder);
        // generatePairs: unordered keys create the stored pair.
        for (std::size_t i : first) {
            const PairEntry& e = es[i];
            if (e.kind == "in") continue;
            o.stored.emplace(PairOrientation::key(e.first, e.second), e.first);
        }
        if (!blendedTable[t]) continue;
        auto& bl = o.blended[tables[t].first];
        for (std::size_t i : hashTableOrder(es, first)) {
            const PairEntry& e = es[i];
            const std::string k = PairOrientation::key(e.first, e.second);
            bl.emplace(k, e.first);
            o.stored.emplace(k, e.first);
        }
    }
    return o;
}

// The model tables of a reactingEulerFoam phase system, in the order its
// constructors read them (absent tables are empty).
// Two-resistance heat transfer (thermalPhaseChange systems) reads one table
// per phase, heatTransfer.<phase>, in the order of `phases`.
inline PairOrientation reactingPairOrientation(const io::Dictionary& pp,
                                               const std::vector<std::string>& perPhaseHeatTransfer = {},
                                               bool interfaceComposition = false) {
    std::vector<std::pair<std::string, bool>> order = {
        {"surfaceTension", false},     {"aspectRatio", false}, {"drag", true},
        {"virtualMass", true},         {"lift", true},         {"wallLubrication", true},
        {"turbulentDispersion", true}, {"heatTransfer", true}};
    for (const std::string& ph : perPhaseHeatTransfer) order.emplace_back("heatTransfer." + ph, true);
    order.emplace_back("phaseTransfer", true);
    // InterfaceCompositionPhaseChangePhaseSystem: its tables come last.
    if (interfaceComposition) {
        order.emplace_back("interfaceComposition", true);
        for (const std::string& ph : perPhaseHeatTransfer) order.emplace_back("massTransfer." + ph, true);
    }
    std::vector<std::pair<std::string, std::vector<PairEntry>>> tables;
    std::vector<bool> blended;
    for (const auto& [name, b] : order) {
        tables.emplace_back(name, pp.findEntry(name) ? pairTable(pp, name, false) : std::vector<PairEntry>{});
        blended.push_back(b);
    }
    return pairOrientation(tables, blended);
}

}  // namespace vela::solvers::euler
