// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// Reading helpers shared by the Euler-Euler solvers' phaseProperties code:
// numeric entries (with optional dimensions) and phase-pair tables.
#pragma once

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
        if (p.kind != "in" && p.kind != "and") bad();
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

// A list of named dictionaries: "( name { ... } name { ... } )".
}  // namespace vela::solvers::euler
