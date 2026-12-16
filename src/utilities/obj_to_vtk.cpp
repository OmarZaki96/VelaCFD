// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela objToVTK <obj-file> <vtk-file>`: OpenFOAM v1912's objToVTK, matched
// black-box: an OBJ line file ("v", "vn", "l", "f"; lines starting with '#'
// skipped) becomes a legacy VTK POLYDATA file with every point a vertex,
// coordinates and normals written as float at 6 significant digits, and a
// pointID field whose line breaks follow OpenFOAM's (i % 10 == 1) rule. The
// first other command is reported once in OpenFOAM's warning.
#include <array>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/io/notices.hpp"
#include "vela/utilities/surface_convert.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "objToVTK";

// One number token as OpenFOAM's ISstream reads it, starting at `pos`
// (whitespace skipped): the characters a number may hold, read as a label
// when all digits (after an optional leading '-'), else with strtold.
double readNumberToken(const std::string& s, std::size_t& pos, const std::string& line) {
    while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    if (pos >= s.size()) io::refuse(kTool, "cannot read a number in line '" + line + "'");
    const char c0 = s[pos];
    if (!(c0 == '-' || c0 == '.' || std::isdigit(static_cast<unsigned char>(c0))))
        io::refuse(kTool, "cannot read a number in line '" + line + "'");
    std::size_t e = pos + 1;
    while (e < s.size() && (std::isdigit(static_cast<unsigned char>(s[e])) || s[e] == '+' || s[e] == '-' ||
                            s[e] == '.' || s[e] == 'E' || s[e] == 'e'))
        ++e;
    const std::string buf = s.substr(pos, e - pos);
    pos = e;
    if (buf == "-") io::refuse(kTool, "cannot read a number in line '" + line + "'");
    char* end = nullptr;
    const long double v = std::strtold(buf.c_str(), &end);
    if (end == buf.c_str() || *end != '\0')
        io::refuse(kTool, "cannot read number '" + buf + "' in line '" + line + "'");
    return static_cast<double>(v);
}

long readLabelToken(const std::string& spec, const std::string& line) {
    std::size_t pos = 0;
    while (pos < spec.size() && std::isspace(static_cast<unsigned char>(spec[pos]))) ++pos;
    std::size_t e = pos;
    if (e < spec.size() && spec[e] == '-') ++e;
    const std::size_t digits = e;
    while (e < spec.size() && std::isdigit(static_cast<unsigned char>(spec[e]))) ++e;
    const bool endOk = e == spec.size() || std::isspace(static_cast<unsigned char>(spec[e]));
    if (e == digits || !endOk) io::refuse(kTool, "cannot read vertex '" + spec + "' in line '" + line + "'");
    return std::strtol(spec.substr(pos, e - pos).c_str(), nullptr, 10);
}

// parseVertices: space-separated specs after the command letter, each the
// label before an optional '/', minus one.
std::vector<long> parseVertices(const std::string& line) {
    std::vector<long> verts;
    std::string::size_type endNum = 1;
    for (;;) {
        const auto startNum = line.find_first_not_of(' ', endNum);
        if (startNum == std::string::npos) break;
        endNum = line.find(' ', startNum);
        const std::string spec =
            endNum != std::string::npos ? line.substr(startNum, endNum - startNum) : line.substr(startNum);
        const auto slash = spec.find('/');
        verts.push_back(readLabelToken(slash != std::string::npos ? spec.substr(0, slash) : spec, line) - 1);
        if (endNum == std::string::npos) break;
    }
    return verts;
}

bool wordChar(char c) {
    return !std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' && c != ';' && c != '{' &&
           c != '}';
}

}  // namespace

int runObjToVTK(const std::vector<std::string>& argv) {
    try {
        std::vector<std::string> args;
        for (const std::string& a : argv) {
            if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela objToVTK <obj-file> <vtk-file>\n"
                             "Read an OBJ line (not surface) file and convert it into a legacy VTK file, as\n"
                             "OpenFOAM's objToVTK does.\n";
                return 0;
            }
            if (a.size() > 1 && a[0] == '-') io::refuse(kTool, a + " is not supported yet");
            args.push_back(a);
        }
        if (args.size() != 2) throw std::runtime_error("expected <obj-file> <vtk-file> (vela objToVTK -help)");
        const std::string objName = args[0], outName = args[1];
        std::cout << "Processing file \"" << objName << "\"\n";
        std::ifstream obj(objName);
        if (!obj.good()) throw std::runtime_error("Cannot read file \"" + objName + "\"");

        std::vector<std::array<double, 3>> points, normals;
        std::vector<std::vector<long>> polyLines, polygons;
        bool hasWarned = false;
        long lineNo = 0;
        while (obj.good()) {
            std::string line;
            do {
                if (!std::getline(obj, line) && !line.empty() && line[0] == '#')
                    // OpenFOAM loops forever here (getline leaves the line).
                    io::refuse(kTool, "a comment as the last line without a newline (OpenFOAM's objToVTK hangs)");
            } while (!line.empty() && line[0] == '#');
            ++lineNo;
            if (line.empty()) continue;
            std::size_t pos = 0;
            while (pos < line.size() && std::isspace(static_cast<unsigned char>(line[pos]))) ++pos;
            if (pos >= line.size() || !(std::isalpha(static_cast<unsigned char>(line[pos])) || line[pos] == '_'))
                io::refuse(kTool, "line " + std::to_string(lineNo) + " does not start with a command word");
            std::size_t e = pos;
            while (e < line.size() && wordChar(line[e])) ++e;
            const std::string cmd = line.substr(pos, e - pos);
            if (cmd.find('(') != std::string::npos || cmd.find(')') != std::string::npos)
                io::refuse(kTool, "command word with parentheses in line " + std::to_string(lineNo));
            if (cmd == "v" || cmd == "vn") {
                std::array<double, 3> p{};
                for (double& x : p) x = readNumberToken(line, e, line);
                (cmd == "v" ? points : normals).push_back(p);
            } else if (cmd == "l") {
                polyLines.push_back(parseVertices(line));
            } else if (cmd == "f") {
                polygons.push_back(parseVertices(line));
            } else if (!hasWarned) {
                hasWarned = true;
                std::cout << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file objToVTK.C at "
                             "line 189\n    Unrecognized OBJ command "
                          << cmd << "\nIn line \"" << line << "\" at linenumber " << lineNo
                          << "\nOnly recognized commands are 'v' and 'l'.\n"
                             "If this is a surface command use surfaceConvert instead to convert to a file "
                             "format that can be read by VTK\n";
            }
        }

        std::ostringstream os;
        os.precision(6);
        os << "# vtk DataFile Version 2.0\n\"" << objName << "\"\nASCII\nDATASET POLYDATA\nPOINTS " << points.size()
           << " double\n";
        for (const auto& p : points)
            os << static_cast<float>(p[0]) << ' ' << static_cast<float>(p[1]) << ' ' << static_cast<float>(p[2])
               << '\n';
        os << "VERTICES " << points.size() << ' ' << 2 * points.size() << '\n';
        for (std::size_t i = 0; i < points.size(); ++i) os << "1 " << i << '\n';
        auto writeCells = [&](const char* kind, const std::vector<std::vector<long>>& cells) {
            std::size_t nItems = 0;
            for (const auto& c : cells) nItems += c.size() + 1;
            os << kind << ' ' << cells.size() << ' ' << nItems << '\n';
            for (const auto& c : cells) {
                os << c.size();
                for (long v : c) os << ' ' << v;
                os << '\n';
            }
        };
        writeCells("LINES", polyLines);
        writeCells("POLYGONS", polygons);
        os << "POINT_DATA " << points.size() << "\nSCALARS pointID double 1\nLOOKUP_TABLE default\n";
        for (std::size_t i = 0; i < points.size(); ++i) os << i << ((i % 10) == 1 ? '\n' : ' ');
        if (!normals.empty()) {
            os << "\nNORMALS pointNormals double\n";
            for (const auto& n : normals)
                os << static_cast<float>(n[0]) << ' ' << static_cast<float>(n[1]) << ' ' << static_cast<float>(n[2])
                   << '\n';
        }
        std::ofstream out(outName, std::ios::binary);
        if (!out) throw std::runtime_error("Cannot open file for writing " + outName);
        out << os.str();
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela objToVTK):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
