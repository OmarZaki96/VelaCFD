// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM's hexRef8 refinement history (refinementHistory files): reading,
// the per-processor clone decomposePar makes, the compaction its write
// does, and the written form.
#pragma once

#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::utilities {

// Per split entry its parent and its 8 (or 0) added cells, per cell its
// entry or -1.
struct RefinementHistory {
    std::vector<label> parent;
    std::vector<std::vector<label>> added;
    std::vector<label> visible;
};

// Reads a refinementHistory file, ASCII (lists as OpenFOAM writes them:
// "N(...)", "N{v}" or multi-line) or binary (numbers as text, label
// lists as "\nN\n(bytes)", empty ones "\n0\n").
RefinementHistory readRefinementHistoryFile(const std::string& path);

// refinementHistory::clone(io, cellMap) as decomposePar uses it, followed by
// the compaction its write does (an identity cellMap: the compaction only).
// `tool` names the utility in a refusal.
RefinementHistory cloneRefinementHistory(const RefinementHistory& h, const std::vector<label>& cellMap,
                                         const std::string& tool = "decomposePar");

// A labelList as OpenFOAM's UList::writeList(os, 10) writes it (binary:
// "\nN\n(bytes)", empty "\n0\n").
void appendFoamLabelList(std::string& s, const std::vector<label>& v, bool binary);

// The refinementHistory file contents (writeData) after the header.
std::string refinementHistoryText(const RefinementHistory& h, bool binary);

}  // namespace vela::utilities
