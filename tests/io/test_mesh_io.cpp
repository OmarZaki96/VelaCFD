// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// polyMesh reading and writing.

#include <filesystem>

#include "io_test_util.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/box_mesh.hpp"

using namespace vela;
using namespace vela::io;
using vela::test::TempDir;
using vela::test::throwsParseError;
using vela::test::writeText;

static bool sameTopology(const PolyMesh& a, const PolyMesh& b) {
    if (a.nCells != b.nCells || a.faceOffsets != b.faceOffsets || a.faceVertices != b.faceVertices ||
        a.owner != b.owner || a.neighbour != b.neighbour || a.patches.size() != b.patches.size())
        return false;
    for (std::size_t i = 0; i < a.patches.size(); ++i) {
        const Patch &p = a.patches[i], &q = b.patches[i];
        if (p.name != q.name || p.type != q.type || p.start != q.start || p.size != q.size) return false;
    }
    return true;
}

static double maxPointDiff(const PolyMesh& a, const PolyMesh& b) {
    double d = 0;
    for (std::size_t i = 0; i < a.points.size(); ++i)
        d = std::max(d, static_cast<double>(mag(a.points[i] - b.points[i])));
    return d;
}

static void testRoundTrip() {
    PolyMesh m = makeBoxMesh(5, 4, 3, {0.1, 0.07, 0.013}, {-0.05, 0.3, 1.0 / 3.0});
    m.patches[0].type = "wall";
    m.patches[4].type = "empty";
    m.patches[5].type = "empty";

    TempDir tmp("mesh_io");
    struct Variant {
        const char* name;
        WriteOptions opts;
    };
    WriteOptions ascii, binary, gz, lowPrecision;
    binary.binary = true;
    gz.binary = true;
    gz.compress = true;
    lowPrecision.precision = 6;
    const Variant variants[] = {{"ascii", ascii}, {"binary", binary}, {"gz", gz}, {"p6", lowPrecision}};
    for (const auto& v : variants) {
        if (v.opts.compress && !compressionSupported()) {
            std::printf("  %s: built without zlib, skipped\n", v.name);
            continue;
        }
        const std::string dir = tmp / (std::string(v.name) + "/constant/polyMesh");
        writePolyMesh(m, dir, v.opts);
        if (v.opts.compress) {
            CHECK(std::filesystem::exists(dir + "/points.gz"));
            CHECK(!std::filesystem::exists(dir + "/points"));
        }
        MeshExtras ex;
        const PolyMesh r = readPolyMesh(dir, &ex);
        CHECK(sameTopology(m, r));
        CHECK(ex.binary == v.opts.binary);
        // Shortest round-trip formatting is exact; precision 6 is not.
        if (v.opts.precision == 0)
            CHECK(maxPointDiff(m, r) == 0.0);
        else
            CHECK(maxPointDiff(m, r) < 1e-6);
        CHECK(ex.patches.size() == 6);
        CHECK(ex.patches[0].groups == std::vector<std::string>{"wall"});
        CHECK(ex.patches[4].groups == std::vector<std::string>{"empty"});
        CHECK(ex.patches[1].groups.empty());
    }

    // Extras (patch entries, zones) survive a write/read cycle.
    MeshExtras ex;
    readPolyMesh(tmp / "ascii/constant/polyMesh", &ex);
    ex.patches[1].dict.setText("inGroups", "List<word> 1(outlets)");
    ex.patches[1].dict.setText("myEntry", "(1 2 3)");
    Zone cz;
    cz.name = "porous";
    cz.type = "cellZone";
    cz.labels = {0, 5, 7};
    ex.cellZones.push_back(cz);
    Zone fz;
    fz.name = "baffle";
    fz.type = "faceZone";
    fz.labels = {1, 2};
    fz.flipMap = {true, false};
    ex.faceZones.push_back(fz);
    for (bool bin : {false, true}) {
        WriteOptions o;
        o.binary = bin;
        const std::string dir = tmp / (bin ? "extrasB/constant/polyMesh" : "extrasA/constant/polyMesh");
        writePolyMesh(m, dir, o, &ex);
        MeshExtras back;
        readPolyMesh(dir, &back);
        CHECK(back.patches[1].groups == std::vector<std::string>{"outlets"});
        CHECK(toString(back.patches[1].dict.lookupStream("myEntry")) == "(1 2 3)");
        CHECK(back.cellZones.size() == 1 && back.cellZones[0].name == "porous" &&
              back.cellZones[0].labels == cz.labels);
        CHECK(back.faceZones.size() == 1 && back.faceZones[0].flipMap == fz.flipMap &&
              back.faceZones[0].labels == fz.labels);
        // OpenFOAM writes an empty list in binary format as its bare size
        // (splitMeshRegions: the other regions' zones in each region).
        writeText(dir + "/cellZones", std::string(test::kHeader("regIOobject", "cellZones")) +
                                          "2 ( empty { type cellZone; cellLabels 0; } "
                                          "porous { type cellZone; cellLabels List<label> 3(0 5 7); } )");
        writeText(dir + "/faceZones", std::string(test::kHeader("regIOobject", "faceZones")) +
                                          "1 ( baffle { type faceZone; faceLabels 0; "
                                          "flipMap 0; } )");
        MeshExtras empty;
        readPolyMesh(dir, &empty);
        CHECK(empty.cellZones.size() == 2 && empty.cellZones[0].labels.empty() &&
              empty.cellZones[1].labels == cz.labels);
        CHECK(empty.faceZones.size() == 1 && empty.faceZones[0].labels.empty() && empty.faceZones[0].flipMap.empty());
        // OpenFOAM 14 writes the flipMap as words.
        writeText(dir + "/faceZones", std::string(test::kHeader("faceZoneList", "faceZones")) +
                                          "2 ( a { faceLabels 2 ( 0 1 ); flipMap 2 ( true false ); } "
                                          "b { faceLabels List<label> 2(0 1); flipMap List<bool> 2(false true); } )");
        MeshExtras words;
        readPolyMesh(dir, &words);
        const std::vector<bool> tf = {true, false}, ft = {false, true};
        CHECK(words.faceZones.size() == 2 && words.faceZones[0].flipMap == tf && words.faceZones[1].flipMap == ft &&
              words.faceZones[0].oriented);
    }
}

// Hand-written mesh of two hexahedra in the legacy faceList format, with
// whitespace/comment variations, an old-style neighbour list padded with -1
// and patch entries like OpenFOAM writes.
static void testLegacyFormat() {
    TempDir tmp("mesh_legacy");
    const std::string dir = tmp / "constant/polyMesh";
    writeText(dir + "/points", std::string(test::kHeader("vectorField", "points")) + R"X(
12
(
(0 0 0) (1 0 0) (2 0 0)
(0 1 0) (1 1 0) (2 1 0)
(0 0 1) (1 0 1) (2 0 1)
(0 1 1) (1 1 1) (2 1 1)
)
)X");
    // Internal face between cells 0 and 1, then 10 boundary faces.
    writeText(dir + "/faces", std::string(test::kHeader("faceList", "faces")) + R"X(
11
(
4(1 4 10 7)   // internal x=1
4(0 6 9 3)    // left (x=0), cell 0
4(2 5 11 8)   // right (x=2), cell 1
4(0 1 7 6) 4(1 2 8 7)        // y=0
4(3 9 10 4) 4(4 10 11 5)     // y=1
4(0 3 4 1) 4(1 4 5 2)        // z=0
4(6 7 10 9) 4(7 8 11 10)     // z=1
)
)X");
    writeText(dir + "/owner", std::string(test::kHeader("labelList", "owner")) + "11(0 0 1 0 1 0 1 0 1 0 1)\n");
    writeText(dir + "/neighbour",
              std::string(test::kHeader("labelList", "neighbour")) + "11(1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1)\n");
    writeText(dir + "/boundary", std::string(test::kHeader("polyBoundaryMesh", "boundary")) + R"X(
3
(
    left  { type patch; nFaces 1; startFace 1; }
    right { type patch; physicalType outlet; nFaces 1; startFace 2; }
    walls
    {
        type            wall;
        inGroups        List<word> 1(wall);
        nFaces          8;
        startFace       3;
    }
)
)X");
    MeshExtras ex;
    const PolyMesh m = readPolyMesh(dir, &ex);
    CHECK(m.nCells == 2);
    CHECK(m.nPoints() == 12);
    CHECK(m.nFaces() == 11);
    CHECK(m.nInternalFaces() == 1);
    CHECK(m.patches.size() == 3 && m.patches[2].name == "walls" && m.patches[2].size == 8);
    CHECK(ex.patches[1].dict.get<std::string>("physicalType") == "outlet");
    CHECK(m.faceSize(0) == 4 && m.face(0)[2] == 10);

    // Round trip through the writer (faceList in ASCII) gives the same mesh.
    writePolyMesh(m, tmp / "out/constant/polyMesh", {}, &ex);
    const PolyMesh r = readPolyMesh(tmp / "out/constant/polyMesh");
    CHECK(sameTopology(m, r));

    // Broken meshes are reported.
    writeText(dir + "/owner", std::string(test::kHeader("labelList", "owner")) + "10(0 0 1 0 1 0 1 0 1 0)\n");
    CHECK(throwsParseError([&] { readPolyMesh(dir); }, "sizes differ"));
    std::filesystem::remove(dir + "/owner");
    CHECK(throwsParseError([&] { readPolyMesh(dir); }, "owner"));
}

static void run() {
    testRoundTrip();
    testLegacyFormat();
}

VELA_TEST_MAIN(run)
