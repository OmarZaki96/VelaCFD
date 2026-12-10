// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/table_file.hpp"

#include <cctype>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace vela::fv {

std::string expandCasePath(std::string p, const std::string& caseDir) {
    for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
        const std::size_t i = p.find(var);
        if (i != std::string::npos) p.replace(i, std::strlen(var), caseDir);
    }
    for (const char* var : {"<constant>", "<system>"}) {
        const std::size_t i = p.find(var);
        if (i != std::string::npos)
            p.replace(i, std::strlen(var), caseDir + "/" + std::string(var + 1, std::strlen(var) - 2));
    }
    if (!p.empty() && p[0] != '/') p = caseDir + "/" + p;
    return p;
}

std::vector<double> readTableNumbers(const std::string& path, const std::string& where) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(where + ": cannot open " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    std::string text = ss.str();
    if (const std::size_t h = text.find("FoamFile"); h != std::string::npos) {
        const std::size_t close = text.find('}', h);
        if (close != std::string::npos) text.erase(0, close + 1);
    }
    std::vector<double> nums;
    int depth = 0;
    bool countSeen = false;
    std::size_t i = 0;
    while (i < text.size()) {
        if (text.compare(i, 2, "//") == 0) {
            i = text.find('\n', i);
            if (i == std::string::npos) break;
            continue;
        }
        if (text.compare(i, 2, "/*") == 0) {
            i = text.find("*/", i);
            if (i == std::string::npos) break;
            i += 2;
            continue;
        }
        const char c = text[i];
        if (std::isdigit(static_cast<unsigned char>(c)) || c == '-' || c == '+' || c == '.') {
            char* end = nullptr;
            const double x = std::strtod(text.c_str() + i, &end);
            if (end == text.c_str() + i) throw std::runtime_error(where + ": bad number in " + path);
            if (depth == 0 && nums.empty() && !countSeen)
                countSeen = true;  // the list size before the outer bracket
            else
                nums.push_back(x);
            i = static_cast<std::size_t>(end - text.c_str());
            continue;
        }
        if (c == '(') ++depth;
        if (c == ')') --depth;
        if (!std::isspace(static_cast<unsigned char>(c)) && c != '(' && c != ')')
            throw std::runtime_error(where + ": unexpected '" + std::string(1, c) + "' in " + path);
        ++i;
    }
    return nums;
}

}  // namespace vela::fv
