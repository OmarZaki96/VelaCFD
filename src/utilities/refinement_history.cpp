// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "refinement_history.hpp"

#include <cctype>
#include <cstdint>
#include <cstring>
#include <regex>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

// Reads a refinementHistory file, ASCII (lists as OpenFOAM writes them:
// "N(...)", "N{v}" or multi-line) or binary (numbers as text, label
// lists as "\nN\n(bytes)", empty ones "\n0\n").
RefinementHistory readRefinementHistoryFile(const std::string& path) {
    std::string s = io::readFileContents(path);
    bool binary = false;
    std::size_t labelBytes = 4;
    std::size_t i = 0;
    if (const std::size_t header = s.find("FoamFile"); header != std::string::npos) {
        const std::size_t close = s.find('}', header);
        const std::string head = s.substr(header, close - header);
        binary = std::regex_search(head, std::regex(R"(format\s+binary)"));
        if (head.find("label=64") != std::string::npos) labelBytes = 8;
        i = close + 1;
    }
    const auto bad = [&]() -> void { throw std::runtime_error(path + ": unexpected refinementHistory format"); };
    const auto skip = [&] {
        while (i < s.size()) {
            if (std::isspace(static_cast<unsigned char>(s[i]))) {
                ++i;
            } else if (s.compare(i, 2, "//") == 0) {
                i = s.find('\n', i);
                if (i == std::string::npos) i = s.size();
            } else if (s.compare(i, 2, "/*") == 0) {
                i = s.find("*/", i);
                i = i == std::string::npos ? s.size() : i + 2;
            } else {
                break;
            }
        }
    };
    const auto number = [&]() -> label {
        skip();
        std::size_t used = 0;
        label v = 0;
        try {
            v = static_cast<label>(std::stoll(s.substr(i, 24), &used));
        } catch (const std::exception&) {
            bad();
        }
        i += used;
        return v;
    };
    const auto peek = [&]() -> char {
        skip();
        return i < s.size() ? s[i] : '\0';
    };
    const auto expect = [&](char c) {
        if (peek() != c) bad();
        ++i;
    };
    const auto labels = [&]() {
        const label n = number();
        std::vector<label> v;
        if (n < 0) bad();
        if (n == 0 && peek() != '(') return v;  // binary empty list
        if (peek() == '{') {
            ++i;
            v.assign(static_cast<std::size_t>(n), number());
            expect('}');
            return v;
        }
        expect('(');
        if (binary) {
            const std::size_t bytes = static_cast<std::size_t>(n) * labelBytes;
            if (i + bytes > s.size()) bad();
            for (label k = 0; k < n; ++k) {
                const char* at = s.data() + i + static_cast<std::size_t>(k) * labelBytes;
                if (labelBytes == 8) {
                    std::int64_t x = 0;
                    std::memcpy(&x, at, 8);
                    v.push_back(static_cast<label>(x));
                } else {
                    std::int32_t x = 0;
                    std::memcpy(&x, at, 4);
                    v.push_back(static_cast<label>(x));
                }
            }
            i += bytes;
            if (i >= s.size() || s[i] != ')') bad();
            ++i;
            return v;
        }
        for (label k = 0; k < n; ++k) v.push_back(number());
        expect(')');
        return v;
    };
    RefinementHistory h;
    const label n = number();
    if (n < 0) bad();
    if (!(n == 0 && peek() != '(')) {
        expect('(');
        for (label k = 0; k < n; ++k) {
            h.parent.push_back(number());
            h.added.push_back(labels());
            if (!h.added.back().empty() && h.added.back().size() != 8) bad();
        }
        expect(')');
    }
    h.visible = labels();
    for (label v : h.visible)
        if (v >= static_cast<label>(h.parent.size())) bad();
    return h;
}

// refinementHistory::clone(io, cellMap) as decomposePar uses it, followed by
// the compaction its write does.
RefinementHistory cloneRefinementHistory(const RefinementHistory& h, const std::vector<label>& cellMap,
                                         const std::string& tool) {
    RefinementHistory out;
    if (h.visible.empty()) return out;  // not active: empty history
    const std::size_t nSplit = h.parent.size();
    std::vector<int> decomposition(h.visible.size(), 0);
    for (label c : cellMap) {
        if (c < 0 || static_cast<std::size_t>(c) >= decomposition.size())
            throw std::runtime_error("refinementHistory: fewer visible cells than the mesh");
        decomposition[static_cast<std::size_t>(c)] = 1;
    }
    std::vector<int> proc(nSplit, -1);
    std::vector<label> num(nSplit, 0);
    for (std::size_t c = 0; c < h.visible.size(); ++c) {
        const label index = h.visible[c];
        if (index < 0) continue;
        label at = h.parent[static_cast<std::size_t>(index)];
        const int p = decomposition[c];
        // (OpenFOAM indexes the parent unchecked: a visible entry without
        // one is not a history it writes.)
        if (at < 0) io::refuse(tool, "a refinementHistory visible cell entry without a parent");
        while (true) {
            const std::size_t k = static_cast<std::size_t>(at);
            if (proc[k] != p) {
                proc[k] = p;
                num[k] = 1;
                break;
            }
            if (++num[k] != 8) break;
            at = h.parent[k];
            if (at < 0) break;
        }
    }
    std::vector<label> oldToNew(nSplit, -1);
    RefinementHistory cl;
    for (std::size_t k = 0; k < nSplit; ++k)
        if (proc[k] == 1 && num[k] == 8) {
            oldToNew[k] = static_cast<label>(cl.parent.size());
            cl.parent.push_back(h.parent[k]);
            cl.added.push_back(h.added[k]);
        }
    for (std::size_t c = 0; c < h.visible.size(); ++c) {
        const label index = h.visible[c];
        if (index >= 0 && decomposition[c] == 1) {
            oldToNew[static_cast<std::size_t>(index)] = static_cast<label>(cl.parent.size());
            cl.parent.push_back(h.parent[static_cast<std::size_t>(index)]);
            cl.added.emplace_back();
        }
    }
    for (std::size_t k = 0; k < cl.parent.size(); ++k) {
        if (cl.parent[k] >= 0) cl.parent[k] = oldToNew[static_cast<std::size_t>(cl.parent[k])];
        for (label& a : cl.added[k])
            if (a >= 0) a = oldToNew[static_cast<std::size_t>(a)];
    }
    for (std::size_t c = 0; c < h.visible.size(); ++c)
        if (decomposition[c] == 1) {
            const label index = h.visible[c];
            cl.visible.push_back(index >= 0 ? oldToNew[static_cast<std::size_t>(index)] : index);
        }
    // compact(): entries reachable from the visible cells, then every used
    // entry, each marked depth first (parent before added cells).
    const std::size_t nCl = cl.parent.size();
    std::vector<label> compact(nCl, -1);
    std::vector<std::size_t> order;
    const auto mark = [&](label start) {
        std::vector<label> stack{start};
        while (!stack.empty()) {
            const label idx = stack.back();
            stack.pop_back();
            const std::size_t k = static_cast<std::size_t>(idx);
            if (compact[k] != -1) continue;
            compact[k] = static_cast<label>(order.size());
            order.push_back(k);
            // Recursion order: parent first, then added cells in order.
            const auto& add = cl.added[k];
            for (auto it = add.rbegin(); it != add.rend(); ++it)
                if (*it >= 0) stack.push_back(*it);
            if (cl.parent[k] >= 0) stack.push_back(cl.parent[k]);
        }
    };
    for (label index : cl.visible)
        if (index >= 0 &&
            (cl.parent[static_cast<std::size_t>(index)] != -1 || !cl.added[static_cast<std::size_t>(index)].empty()))
            mark(index);
    for (std::size_t k = 0; k < nCl; ++k)
        if (cl.parent[k] != -2 && !(cl.parent[k] == -1 && cl.added[k].empty())) mark(static_cast<label>(k));
    for (std::size_t k : order) {
        label par = cl.parent[k];
        if (par >= 0) par = compact[static_cast<std::size_t>(par)];
        std::vector<label> add = cl.added[k];
        for (label& a : add)
            if (a >= 0) a = compact[static_cast<std::size_t>(a)];
        out.parent.push_back(par);
        out.added.push_back(std::move(add));
    }
    for (label index : cl.visible) out.visible.push_back(index >= 0 ? compact[static_cast<std::size_t>(index)] : index);
    return out;
}

// A labelList as OpenFOAM's UList::writeList(os, 10) writes it (binary:
// "\nN\n(bytes)", empty "\n0\n").
void appendFoamLabelList(std::string& s, const std::vector<label>& v, bool binary) {
    const std::size_t n = v.size();
    if (binary) {
        s += "\n" + std::to_string(n) + "\n";
        if (n == 0) return;
        s += "(";
        for (label x : v) {
            const std::int32_t y = static_cast<std::int32_t>(x);
            s.append(reinterpret_cast<const char*>(&y), sizeof y);
        }
        s += ")";
        return;
    }
    bool uniform = n > 1;
    for (std::size_t k = 1; uniform && k < n; ++k) uniform = v[k] == v[0];
    if (uniform) {
        s += std::to_string(n) + "{" + std::to_string(v[0]) + "}";
    } else if (n <= 10) {
        s += std::to_string(n) + "(";
        for (std::size_t k = 0; k < n; ++k) s += (k ? " " : "") + std::to_string(v[k]);
        s += ")";
    } else {
        s += "\n" + std::to_string(n) + "\n(\n";
        for (label x : v) s += std::to_string(x) + "\n";
        s += ")\n";  // (a multi-line list ends with a newline)
    }
}

// The refinementHistory file contents (writeData) after the header. Its
// split entries are not contiguous: written as text even in binary, with
// their added-cell lists in the stream format.
std::string refinementHistoryText(const RefinementHistory& h, bool binary) {
    std::string s = "// splitCells\n";
    const std::size_t n = h.parent.size();
    const auto entry = [&](std::size_t k) {
        s += std::to_string(h.parent[k]) + " ";
        appendFoamLabelList(s, h.added[k], binary);
    };
    if (n <= 1) {
        s += std::to_string(n) + "(";
        if (n) entry(0);
        s += ")";
    } else {
        s += "\n" + std::to_string(n) + "\n(";
        for (std::size_t k = 0; k < n; ++k) {
            s += "\n";
            entry(k);
        }
        s += "\n)\n";
    }
    s += "\n// visibleCells\n";
    appendFoamLabelList(s, h.visible, binary);
    return s;
}

}  // namespace vela::utilities
