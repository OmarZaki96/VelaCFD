// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela postChannel`: OpenFOAM v1912's postChannel. The cells are split
// into layers: faces are blocked by walking from the seed patches of
// constant/postChannelDict to the opposite face of each hex cell (across
// cyclic patches too), and the regions between blocked faces are the
// layers, ordered by the component of their mean cell centre. For each
// selected time with UMean, UPrime2Mean and pPrime2Mean the layer averages
// (folded about the middle when `symmetric`) are written as graphs
// graphs/<time>/{Uf,u,v,w,uv,k,pPrime2Mean}.<ext> in the controlDict's
// graphFormat (raw, gnuplot, xmgr or jplot) at writePrecision.

#include "vela/utilities/post_channel.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "postChannel";

struct Graph {
    std::string format, ext;
    int precision;
};

void writeGraph(const fs::path& dir, const std::string& name, const std::vector<double>& x,
                const std::vector<double>& y, const Graph& g) {
    std::ostringstream os;
    os.precision(g.precision);
    auto xy = [&]() {
        for (std::size_t i = 0; i < x.size(); ++i) os << std::setw(10) << x[i] << ' ' << std::setw(10) << y[i] << "\n";
    };
    // Titles and names are strings: OpenFOAM writes them quoted.
    const std::string q = "\"" + name + "\"";
    if (g.format == "raw") {
        xy();
    } else if (g.format == "jplot") {
        os << "# JPlot file\n# column 1: \"x\"\n# column 2: " << q << "\n";
        xy();
    } else if (g.format == "gnuplot") {
        os << "#set term postscript color\nset output \"" << name << ".ps\"\nset title " << q
           << " 0,0\nshow title\nset xlabel \"x\" 0,0\nshow xlabel\nset ylabel " << q
           << " 0,0\nshow ylabel\nplot'-' title " << q << " with lines; pause -1\n\n";
        xy();
    } else {
        os << "@title " << q << "\n@xaxis label \"x\"\n@yaxis label " << q << "\n@s0 legend " << q
           << "\n@target G0.S0\n@type xy\n";
        xy();
        os << "\n";
    }
    std::ofstream f(dir / (name + "." + g.ext));
    if (!f) throw std::runtime_error("cannot write " + (dir / (name + "." + g.ext)).string());
    f << os.str();
}

}  // namespace

int runPostChannel(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    TimeOptions topt;
    bool withConstant = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-constant") {
                withConstant = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela postChannel [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]\n"
                             "                        [-constant]\n"
                             "Average channel-flow statistics (UMean, UPrime2Mean, pPrime2Mean) over the\n"
                             "layers of constant/postChannelDict into graphs/<time>, as OpenFOAM's postChannel.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela postChannel -help)");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        Graph g;
        g.precision = control.writePrecision;
        g.format = control.dict.getOrDefault<std::string>("graphFormat", "raw");
        if (g.format == "raw")
            g.ext = "xy";
        else if (g.format == "gnuplot")
            g.ext = "gplt";
        else if (g.format == "xmgr")
            g.ext = "agr";
        else if (g.format == "jplot")
            g.ext = "dat";
        else
            io::refuse(kTool, "graphFormat " + g.format);
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        std::ostringstream tlog;
        std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &tlog);
        if (withConstant) times.insert(times.begin(), {0.0, "constant"});
        if (!tlog.str().empty()) io::refuse(kTool, "a -time range OpenFOAM cannot parse");
        if (times.empty()) io::refuse(kTool, "no time selected (OpenFOAM then falls back to constant)");

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        io::ParseOptions po;
        po.caseDir = caseDir;
        std::string log = "Create time\n\nCreate mesh for time = " + times[0].name + "\n\n";
        log += "\nReading transportProperties\n";
        if (!io::fileExists((root / "constant" / "transportProperties").string()))
            throw std::runtime_error("cannot find file " + (root / "constant" / "transportProperties").string());
        (void)io::readDictionary((root / "constant" / "transportProperties").string(), po);
        const io::Dictionary dict = io::readDictionary((root / "constant" / "postChannelDict").string(), po);
        const bool symmetric = dict.get<bool>("symmetric");
        const std::string comp = dict.get<std::string>("component");
        int dir = comp == "x" ? 0 : comp == "y" ? 1 : comp == "z" ? 2 : -1;
        if (dir < 0) throw std::runtime_error("postChannelDict: component " + comp + " is not x, y or z");
        std::vector<std::string> patchNames;
        {
            const io::TokenList& t = dict.lookupStream("patches");
            for (const io::Token& tk : t)
                if (tk.isWord() || tk.isString()) patchNames.push_back(tk.text);
        }

        const label nF = mesh.nFaces(), nI = mesh.nInternalFaces(), nC = mesh.nCells;
        // Coupled boundary faces: their partner face (cyclic only).
        std::vector<label> partner(static_cast<std::size_t>(nF - nI), -1);
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& mp = mesh.patches[p];
            if (mp.type == "cyclic") {
                const std::string& nb = mp.coupling.neighbourPatch;
                const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                             [&](const Patch& q) { return q.name == nb; });
                if (it == mesh.patches.end() || it->size != mp.size)
                    throw std::runtime_error("cyclic patch " + mp.name + ": bad neighbourPatch");
                for (label i = 0; i < mp.size; ++i)
                    partner[static_cast<std::size_t>(mp.start + i - nI)] = it->start + i;
            } else if (mp.type == "processor" || mp.type == "processorCyclic" || mp.type == "cyclicAMI" ||
                       mp.type == "cyclicACMI" || mp.type == "cyclicSlip" || mp.type == "cyclicPeriodicAMI" ||
                       mp.type == "nonConformalCyclic") {
                io::refuse(kTool, "coupled patch " + mp.name + " (" + mp.type + ")");
            }
        }
        std::vector<label> startFaces;
        for (const std::string& n : patchNames) {
            const auto it =
                std::find_if(mesh.patches.begin(), mesh.patches.end(), [&](const Patch& q) { return q.name == n; });
            if (it == mesh.patches.end()) throw std::runtime_error("Illegal patch " + n);
            for (label i = 0; i < it->size; ++i) startFaces.push_back(it->start + i);
        }
        // Cell faces as primitiveMesh::cells (owner faces, then neighbour faces).
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nC));
        for (label f = 0; f < nF; ++f)
            cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < nI; ++f)
            cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        auto opposite = [&](label c, label mf) {
            const label* m = mesh.face(mf);
            const label mn = mesh.faceSize(mf);
            label found = -1;
            for (label f : cellFaces[static_cast<std::size_t>(c)]) {
                if (f == mf || mesh.faceSize(f) != mn) continue;
                const label* cf = mesh.face(f);
                bool shared = false;
                for (label k = 0; k < mn && !shared; ++k)
                    for (label j = 0; j < mn; ++j)
                        if (m[j] == cf[k]) {
                            shared = true;
                            break;
                        }
                if (!shared) {
                    if (found != -1) io::refuse(kTool, "cell " + std::to_string(c) + " is not a hex");
                    found = f;
                }
            }
            if (found == -1) io::refuse(kTool, "cell " + std::to_string(c) + " is not a hex");
            return found;
        };
        // walkOppositeFaces.
        std::vector<char> blocked(static_cast<std::size_t>(nF), 0);
        std::vector<label> front = startFaces;
        for (label f : front) blocked[static_cast<std::size_t>(f)] = 1;
        while (!front.empty()) {
            std::vector<char> isFront(static_cast<std::size_t>(nF - nI), 0);
            for (label f : front)
                if (f >= nI) isFront[static_cast<std::size_t>(f - nI)] = 1;
            // swapBoundaryFaceList: a coupled face takes its partner's flag.
            std::vector<char> swapped(isFront.size(), 0);
            for (std::size_t b = 0; b < isFront.size(); ++b)
                if (partner[b] >= 0)
                    swapped[b] = isFront[static_cast<std::size_t>(partner[b] - nI)];
                else
                    swapped[b] = isFront[b];
            for (std::size_t b = 0; b < swapped.size(); ++b) {
                const label f = nI + static_cast<label>(b);
                if (swapped[b] && !blocked[static_cast<std::size_t>(f)]) {
                    blocked[static_cast<std::size_t>(f)] = 1;
                    front.push_back(f);
                }
            }
            std::vector<label> next;
            for (label f : front) {
                const label o = opposite(mesh.owner[static_cast<std::size_t>(f)], f);
                if (!blocked[static_cast<std::size_t>(o)]) {
                    blocked[static_cast<std::size_t>(o)] = 1;
                    next.push_back(o);
                }
                if (f < nI) {
                    const label n = opposite(mesh.neighbour[static_cast<std::size_t>(f)], f);
                    if (!blocked[static_cast<std::size_t>(n)]) {
                        blocked[static_cast<std::size_t>(n)] = 1;
                        next.push_back(n);
                    }
                }
            }
            front = std::move(next);
        }
        // regionSplit: cells connected by unblocked internal and cyclic faces.
        std::vector<label> parent(static_cast<std::size_t>(nC));
        std::iota(parent.begin(), parent.end(), 0);
        auto findRoot = [&](label c) {
            while (parent[static_cast<std::size_t>(c)] != c) {
                parent[static_cast<std::size_t>(c)] =
                    parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(c)])];
                c = parent[static_cast<std::size_t>(c)];
            }
            return c;
        };
        auto unite = [&](label a, label b) {
            a = findRoot(a);
            b = findRoot(b);
            if (a != b) parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
        };
        for (label f = 0; f < nI; ++f)
            if (!blocked[static_cast<std::size_t>(f)])
                unite(mesh.owner[static_cast<std::size_t>(f)], mesh.neighbour[static_cast<std::size_t>(f)]);
        for (std::size_t b = 0; b < partner.size(); ++b) {
            const label f = nI + static_cast<label>(b);
            if (partner[b] >= 0 && !blocked[static_cast<std::size_t>(f)] &&
                !blocked[static_cast<std::size_t>(partner[b])])
                unite(mesh.owner[static_cast<std::size_t>(f)], mesh.owner[static_cast<std::size_t>(partner[b])]);
        }
        std::vector<label> region(static_cast<std::size_t>(nC), -1), rootRegion(static_cast<std::size_t>(nC), -1);
        label nRegions = 0;
        for (label c = 0; c < nC; ++c) {
            const label r = findRoot(c);
            if (rootRegion[static_cast<std::size_t>(r)] < 0) rootRegion[static_cast<std::size_t>(r)] = nRegions++;
            region[static_cast<std::size_t>(c)] = rootRegion[static_cast<std::size_t>(r)];
        }
        log += "Detected " + std::to_string(nRegions) + " layers.\n\n";
        const std::size_t nR = static_cast<std::size_t>(nRegions);
        std::vector<double> count(nR, 0.0);
        for (label c = 0; c < nC; ++c) count[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])] += 1.0;
        const MeshGeometry geo = computeGeometry(mesh);
        std::vector<double> cc(nR, 0.0);
        {
            std::vector<Vec3> sum(nR, Vec3{0, 0, 0});
            for (label c = 0; c < nC; ++c) {
                Vec3& s = sum[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])];
                const Vec3& p = geo.cellCentres[static_cast<std::size_t>(c)];
                s.x += p.x;
                s.y += p.y;
                s.z += p.z;
            }
            for (std::size_t r = 0; r < nR; ++r) {
                const double v[3] = {sum[r].x, sum[r].y, sum[r].z};
                cc[r] = v[dir] / count[r];
            }
        }
        std::vector<label> sortMap(nR);
        std::iota(sortMap.begin(), sortMap.end(), 0);
        std::stable_sort(sortMap.begin(), sortMap.end(), [&](label a, label b) {
            return cc[static_cast<std::size_t>(a)] < cc[static_cast<std::size_t>(b)];
        });
        std::vector<double> y;
        for (label r : sortMap) y.push_back(cc[static_cast<std::size_t>(r)]);
        const std::size_t half = nR / 2;
        if (symmetric) y.resize(half);
        auto collapse = [&](const std::vector<double>& cells, int nc, int k, bool asymmetric) {
            std::vector<double> sum(nR, 0.0);
            for (label c = 0; c < nC; ++c)
                sum[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])] +=
                    cells[static_cast<std::size_t>(c * nc + k)];
            std::vector<double> rf(nR);
            for (std::size_t i = 0; i < nR; ++i) {
                const auto r = static_cast<std::size_t>(sortMap[i]);
                rf[i] = sum[r] / count[r];
            }
            if (symmetric) {
                for (std::size_t j = 0; j < half; ++j)
                    rf[j] = asymmetric ? 0.5 * (rf[j] - rf[nR - j - 1]) : 0.5 * (rf[j] + rf[nR - j - 1]);
                rf.resize(half);
            }
            return rf;
        };

        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        struct Out {
            std::string time;
            std::vector<std::pair<std::string, std::vector<double>>> graphs;
        };
        std::vector<Out> outs;
        for (const io::TimeDir& t : times) {
            log += "Collapsing fields for time " + t.name + "\n";
            const fs::path tdir = root / t.name;
            auto read = [&](const char* name, const char* cls) {
                const std::string path = (tdir / name).string();
                if (fieldClass(path) != cls) throw std::runtime_error("cannot read " + std::string(cls) + " " + path);
                io::FieldData f;
                try {
                    f = io::readField(path, &extras.patches, &sizes, -1, po);
                } catch (const io::UnsupportedError&) {
                    throw;
                } catch (const std::exception& e) {
                    io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                }
                return f.internalValues(static_cast<std::size_t>(nC));
            };
            if (fieldClass((tdir / "UMean").string()) != "volVectorField") {
                log += "    No UMean field\n";
                continue;
            }
            const std::vector<double> UMean = read("UMean", "volVectorField");
            const std::vector<double> R = read("UPrime2Mean", "volSymmTensorField");
            const std::vector<double> pp = read("pPrime2Mean", "volScalarField");
            Out o;
            o.time = t.name;
            const auto Uf = collapse(UMean, 3, 0, false);
            const auto Rxx = collapse(R, 6, 0, false), Ryy = collapse(R, 6, 3, false), Rzz = collapse(R, 6, 5, false),
                       Rxy = collapse(R, 6, 1, true), P = collapse(pp, 1, 0, false);
            std::vector<double> u(Rxx.size()), v(u.size()), w(u.size()), k(u.size());
            for (std::size_t i = 0; i < u.size(); ++i) {
                u[i] = std::sqrt(std::fabs(Rxx[i]));
                v[i] = std::sqrt(std::fabs(Ryy[i]));
                w[i] = std::sqrt(std::fabs(Rzz[i]));
                k[i] = 0.5 * ((u[i] * u[i] + v[i] * v[i]) + w[i] * w[i]);
            }
            o.graphs = {{"Uf", Uf}, {"u", u}, {"v", v}, {"w", w}, {"uv", Rxy}, {"k", k}, {"pPrime2Mean", P}};
            outs.push_back(std::move(o));
        }
        for (const Out& o : outs) {
            const fs::path gdir = root / "graphs" / o.time;
            fs::create_directories(gdir, ec);
            for (const auto& [name, vals] : o.graphs) writeGraph(gdir, name, y, vals, g);
        }
        std::cout << log << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
