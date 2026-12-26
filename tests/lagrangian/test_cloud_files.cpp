// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cloud list files: an empty binary compact field written as its empty list
// alone ("0()"), the block OpenFOAM v2412 writes in a collated file for a
// processor without particles, reads as an empty field; the full form
// (offsets then values) still reads.
#include <cstdint>
#include <cstring>
#include <string>

#include "../test_util.hpp"
#include "vela/utilities/cloud_files.hpp"

namespace {
std::string header(const char* cls) {
    return std::string(
               "FoamFile\n{\n    version     2.0;\n    format      binary;\n"
               "    arch        \"LSB;label=32;scalar=64\";\n    class       ") +
           cls + ";\n    location    \"0.0002/lagrangian/kinematicCloud\";\n    object      a;\n}\n";
}
}  // namespace

void run() {
    using namespace vela::utilities::cloud;
    const ListFile e = readListText(header("labelFieldCompactField") + "0()", "empty");
    CHECK(e.kind == ListFile::Kind::compact);
    CHECK(e.size() == 0);
    CHECK(e.l.empty());

    // offsets (0 1 3), values (7 8 9)
    std::string body = "3\n(";
    for (std::int32_t v : {0, 1, 3}) body.append(reinterpret_cast<const char*>(&v), 4);
    body += ")\n3\n(";
    for (std::int32_t v : {7, 8, 9}) body.append(reinterpret_cast<const char*>(&v), 4);
    body += ")\n";
    const ListFile f = readListText(header("labelFieldCompactField") + body, "full");
    CHECK(f.size() == 2);
    CHECK(f.l.size() == 3 && f.l[2] == 9);
}

VELA_TEST_MAIN(run)
