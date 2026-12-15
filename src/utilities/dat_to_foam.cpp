// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela datToFoam`: OpenFOAM v1912's datToFoam. Reads a 2-D structured
// Tecplot-style grid ("zone ... i= <ni> j= <nj>", then all x values, then
// all y values, i fastest), drops the first row and column, zeroes y below
// 1e-7, turns the plane by 0.1 degree about x into a wedge side and writes
// the two sides (z = -sin(a) y and +sin(a) y) as a bare point list to
// constant/points.tmp, in the precision of controlDict's writePrecision.
// The biconic25-55Run35 tutorial cats it behind a header into
// polyMesh/points.
#include "vela/utilities/dat_to_foam.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

std::string vec(const double* v, int precision) {
    std::string s = "(";
    for (int k = 0; k < 3; ++k) {
        if (k) s += ' ';
        io::appendScalar(s, v[k], precision);
    }
    return s + ")";
}

}  // namespace

int runDatToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", datFile;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "--help") {
                std::cout << "Usage: vela datToFoam [-case dir] <file.dat>\n"
                             "Write the wedge points of a 2-D structured grid to constant/points.tmp, as OpenFOAM's "
                             "datToFoam does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse("datToFoam", "option " + s);
            } else if (datFile.empty()) {
                datFile = s;
            } else {
                throw std::runtime_error("datToFoam: more than one file given");
            }
        }
        if (datFile.empty()) throw std::runtime_error("datToFoam: no .dat file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        std::ifstream in(datFile);
        if (!in) throw std::runtime_error("datToFoam: cannot open " + datFile);
        std::string line;
        std::getline(in, line);
        std::getline(in, line);
        std::smatch mi, mj;
        if (!std::regex_search(line, mi, std::regex(R"(\bi=\s*(\d+))")) ||
            !std::regex_search(line, mj, std::regex(R"(\bj=\s*(\d+))")))
            throw std::runtime_error("datToFoam: no \"i= <n> j= <n>\" on the second line");
        const long ni = std::stol(mi[1]), nj = std::stol(mj[1]);
        std::cout << "Number of vertices in i direction = " << ni << "\n"
                  << "Number of vertices in j direction = " << nj << "\n";
        if (ni < 2 || nj < 2) throw std::runtime_error("datToFoam: fewer than 2 vertices in i or j");
        const std::size_t n = static_cast<std::size_t>((ni - 1) * (nj - 1));
        std::vector<double> p(3 * n, 0.0);
        for (int comp = 0; comp < 2; ++comp) {
            std::size_t k = 0;
            for (long j = 0; j < nj; ++j)
                for (long i = 0; i < ni; ++i) {
                    double c;
                    if (!(in >> c)) throw std::runtime_error("datToFoam: the file ends before all coordinates");
                    if (i > 0 && j > 0) p[3 * k++ + static_cast<std::size_t>(comp)] = c;
                }
        }
        for (std::size_t k = 0; k < n; ++k)
            if (p[3 * k + 1] < 1e-07) p[3 * k + 1] = 0.0;
        const double a = 0.1 * M_PI / 180.0;
        const double s = -std::sin(a), c = std::cos(a);
        std::vector<double> w(6 * n);
        for (std::size_t k = 0; k < n; ++k) {
            const double x = p[3 * k], y = p[3 * k + 1], z = p[3 * k + 2];
            // tensor & vector: rows (1 0 0), (0 1 0), (0 -sin cos)
            double* a0 = &w[3 * k];
            a0[0] = 1.0 * x + 0.0 * y + 0.0 * z;
            a0[1] = 0.0 * x + 1.0 * y + 0.0 * z;
            a0[2] = 0.0 * x + s * y + c * z;
            double* a1 = &w[3 * (k + n)];
            a1[0] = 1.0 * a0[0];
            a1[1] = 1.0 * a0[1];
            a1[2] = -1.0 * a0[2];
        }
        // UList::writeList: uniform "N{v}", up to 10 on one line, else one
        // per line.
        const std::size_t len = 2 * n;
        const int prec = control.writeOptions().precision > 0 ? control.writeOptions().precision : 6;
        bool uniform = len > 1;
        for (std::size_t k = 1; k < len && uniform; ++k)
            for (int d = 0; d < 3; ++d)
                if (w[3 * k + static_cast<std::size_t>(d)] != w[static_cast<std::size_t>(d)]) uniform = false;
        std::string out;
        if (uniform) {
            out = std::to_string(len) + "{" + vec(w.data(), prec) + "}";
        } else if (len <= 10) {
            out = std::to_string(len) + "(";
            for (std::size_t k = 0; k < len; ++k) out += (k ? " " : "") + vec(&w[3 * k], prec);
            out += ")";
        } else {
            out = "\n" + std::to_string(len) + "\n(\n";
            for (std::size_t k = 0; k < len; ++k) out += vec(&w[3 * k], prec) + "\n";
            out += ")\n";
        }
        const fs::path file = fs::path(caseDir) / "constant" / "points.tmp";
        std::cout << "Writing points to: \n    \"" << file.string() << "\"\n";
        std::ofstream os(file, std::ios::binary);
        if (!os) throw std::runtime_error("datToFoam: cannot write " + file.string());
        os << out;
        std::cout << "End\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela datToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
