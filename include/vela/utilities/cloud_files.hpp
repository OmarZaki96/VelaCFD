// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The files of a cloud's time directory (<time>/lagrangian/<cloud>/), read
// and written as OpenFOAM v1912 does, ASCII or binary (label 32, scalar 64
// bits): the particle locations (coordinates: barycentric coordinates, cell,
// tet face and tet point; positions: the point and cell), IOFields of
// labels, scalars, vectors and tensors, and CompactIOFields (a list of
// lists: offsets, then the values). Used by decomposePar and reconstructPar
// to split and join clouds.

#include <string>
#include <vector>

#include "vela/io/writer.hpp"

namespace vela::utilities::cloud {

struct ListFile {
    enum class Kind { plain, compact, coordinates, positions };
    Kind kind = Kind::plain;
    std::string cls;     // header class (written back as read)
    std::string object;  // file name
    int nScalar = 0;     // scalars of an element (coordinates 4, positions 3)
    int nLabel = 0;      // labels of an element (coordinates 3, positions 1)
    std::vector<double> s;          // element-major
    std::vector<long long> l;       // element-major
    std::vector<long long> offsets; // compact: n + 1 offsets into the elements
    // Written ASCII as N{value} when all of more than one element are equal
    // (OpenFOAM 13's reconstructPar).
    bool uniformForm = false;
    std::size_t size() const;       // elements (compact: lists)
};

// True when a file of this class can be read by readList.
bool supported(const std::string& cls, const std::string& object);
ListFile readList(const std::string& path);
// readList of a file's text (`where` names it in errors).
ListFile readListText(const std::string& text, const std::string& where);
// The class in a file's FoamFile header.
std::string fileClass(const std::string& path);
// Writes the file in OpenFOAM's layout for o.binary (compact fields: offsets
// and values in binary, a list of lists in ASCII, the class to match).
void writeList(const std::string& path, const ListFile& f, const std::string& location, const io::WriteOptions& o);
std::string listText(const ListFile& f, const std::string& location, const io::WriteOptions& o);

// An empty list of the same type.
ListFile emptyLike(const ListFile& f);
// Appends element (or, compact, list) i of `from` to `to`.
void appendElement(ListFile& to, const ListFile& from, std::size_t i);

}  // namespace vela::utilities::cloud
