// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela wallFunctionTable`: OpenFOAM v1912's wallFunctionTable. Reads
// constant/wallFunctionDict and writes constant/<invertedTableName>, the
// table of u+ against Re (or log10(Re)) at x0 + i dx that tabulated wall
// functions interpolate:
//   SpaldingsLaw  inverts Re = u+ y+(u+), y+ = u+ + (exp(k) - k^3/6 - k^2/2
//                 - k - 1)/E with k = min(kappa u+, 50), by Newton
//                 iterations (relative tolerance 1e-4, at most 1000) started
//                 from the previous entry;
//   general       interpolates an (y+, u+) input table linearly (either
//                 column optionally given as log10).
// The table has int(xMax - x0)/dx + 1 entries, as v1912 counts them (the
// span is truncated to an integer first). The file is always ASCII; scalars
// use writePrecision, switches keep their spelling.
#include "vela/utilities/wall_function_table.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "wallFunctionTable";

// An OpenFOAM Switch entry: its value and the spelling it writes back.
struct SwitchValue {
    bool value = false;
    std::string name = "false";
};

SwitchValue readSwitch(const io::Dictionary& d, const std::string& key) {
    const io::TokenList& t = d.lookupStream(key);
    if (t.size() != 1) throw std::runtime_error(d.path() + "/" + key + ": expected a switch");
    const io::Token& tok = t[0];
    SwitchValue s;
    if (tok.isNumber()) {
        s.value = tok.number() != 0;
        s.name = s.value ? "true" : "false";
        return s;
    }
    if (!tok.isWord()) throw std::runtime_error(d.path() + "/" + key + ": expected a switch");
    static const char* const names[8] = {"false", "true", "no", "yes", "off", "on", "none", "any"};
    std::string w = tok.text;
    if (w == "f")
        w = "false";
    else if (w == "t")
        w = "true";
    else if (w == "n")
        w = "no";
    else if (w == "y")
        w = "yes";
    for (int i = 0; i < 8; ++i)
        if (w == names[i]) {
            s.value = (i & 1) != 0;
            s.name = names[i];
            return s;
        }
    throw std::runtime_error(d.path() + "/" + key + ": bad switch value " + tok.text);
}

double scalarEntry(const io::Dictionary& d, const std::string& key) {
    if (!d.found(key)) throw std::runtime_error(d.path() + ": Entry '" + key + "' not found");
    return d.get<double>(key);
}

// v1912's general::interpolate (linear).
double interpolate(double xi, const std::vector<double>& x, const std::vector<double>& fx) {
    if (xi <= x.front()) return fx.front();
    if (xi >= x.back()) return fx.back();
    std::size_t i2 = 0;
    while (x[i2] < xi) ++i2;
    const std::size_t i1 = i2 - 1;
    return (xi - x[i1]) / (x[i2] - x[i1]) * (fx[i2] - fx[i1]) + fx[i1];
}

}  // namespace

int runWallFunctionTable(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region") {
                io::refuse(kTool, "-region");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela wallFunctionTable [-case <dir>]\n";
                return 0;
            } else {
                throw std::runtime_error("wallFunctionTable: unknown argument " + s);
            }
        }
        io::Case c(caseDir);
        std::cout << "Create time\n\n";
        const io::Dictionary dict = io::readDictionary(caseDir + "/constant/wallFunctionDict", c.parseOptions());

        const std::string type = dict.get<std::string>("tabulatedWallFunction");
        std::cout << "Selecting tabulatedWallFunction " << type << "\n";
        if (type != "SpaldingsLaw" && type != "general")
            throw std::runtime_error("wallFunctionTable: Unknown tabulatedWallFunction type " + type +
                                     "\n\nValid tabulatedWallFunction types :\n\n2\n(\nSpaldingsLaw\ngeneral\n)\n");
        const io::Dictionary* cd = dict.findDict(type + "Coeffs");
        const io::Dictionary& coeffs = cd ? *cd : dict;
        const std::string tableName = dict.get<std::string>("invertedTableName");

        const double x0 = scalarEntry(dict, "x0");
        const double dx = scalarEntry(dict, "dx");
        SwitchValue log10Sw, boundSw;
        if (dict.found("log10")) log10Sw = readSwitch(dict, "log10");
        if (dict.found("bound")) boundSw = readSwitch(dict, "bound");
        const double xMax = scalarEntry(dict, "xMax");
        const long long n = static_cast<long long>(static_cast<double>(static_cast<int>(xMax - x0)) / dx + 1);
        if (n < 2) throw std::runtime_error("wallFunctionTable: Table " + tableName + ": must have at least 2 values.");
        std::vector<double> table(static_cast<std::size_t>(n), 0.0);
        const bool log10 = log10Sw.value;

        if (type == "SpaldingsLaw") {
            const double kappa = coeffs.get<double>("kappa");
            const double E = coeffs.get<double>("E");
            double uPlus = 1;
            for (std::size_t i = 0; i < table.size(); ++i) {
                const double xi = static_cast<double>(i) * dx + x0;
                const double Re = log10 ? std::pow(10.0, xi) : xi;
                if (i > 0) uPlus = table[i - 1];
                int iter = 0;
                double error = 1e15;
                do {
                    const double k = std::min(kappa * uPlus, 50.0);
                    const double A =
                        E * (uPlus * uPlus) + uPlus * (std::exp(k) - (k * k * k) / 6 - 0.5 * (k * k) - k - 1);
                    const double f = -Re + A / E;
                    const double df =
                        (2 * E * uPlus + std::exp(k) * (k + 1) - 2.0 / 3.0 * (k * k * k) - 1.5 * (k * k) - 2 * k - 1) /
                        E;
                    const double uPlusNew = uPlus - f / (df + 1e-150);
                    // OpenFOAM stops on the division by zero (SIGFPE), e.g. at Re = 0.
                    if (uPlusNew == 0)
                        throw std::runtime_error(
                            "wallFunctionTable: SpaldingsLaw Newton step reached u+ = 0 at entry " + std::to_string(i) +
                            " (Re = 0?); OpenFOAM aborts here");
                    error = std::fabs((uPlus - uPlusNew) / uPlusNew);
                    uPlus = uPlusNew;
                } while (error > 1e-4 && ++iter < 1000);
                if (iter == 1000)
                    std::cout << "--> FOAM Warning : Newton iterations not converged:\n    iters = " << iter
                              << ", error = " << error << "\n";
                table[i] = std::max(0.0, uPlus);
            }
        } else {
            if (coeffs.get<std::string>("interpType") != "linear")
                throw std::runtime_error("wallFunctionTable: interpType must be linear");
            const bool logY = readSwitch(coeffs, "log10YPlus").value;
            const bool logU = readSwitch(coeffs, "log10UPlus").value;
            io::TokenStream ts(coeffs.lookupStream("inputTable"), coeffs.path() + "/inputTable");
            std::vector<double> yPlus, uPlus;
            // List<Tuple2<scalar, scalar>>: [N] ( (a b) ... )
            if (ts.peek().isNumber()) ts.next();
            ts.expectPunct('(');
            while (!ts.peek().isPunct(')')) {
                ts.expectPunct('(');
                double a = 0, b = 0;
                io::readValue(ts, a);
                io::readValue(ts, b);
                ts.expectPunct(')');
                yPlus.push_back(logY ? std::pow(10.0, a) : a);
                uPlus.push_back(logU ? std::pow(10.0, b) : b);
            }
            ts.next();
            ts.expectEnd();
            if (yPlus.size() < 2)
                throw std::runtime_error("wallFunctionTable: Input table must have at least 2 values");
            std::vector<double> rey(yPlus.size());
            for (std::size_t i = 0; i < yPlus.size(); ++i) {
                rey[i] = yPlus[i] * uPlus[i];
                if (log10) rey[i] = std::log10(std::max(1e-150, rey[i]));
            }
            for (std::size_t i = 0; i < table.size(); ++i) {
                const double Re = static_cast<double>(i) * dx + x0;
                table[i] = std::max(0.0, interpolate(Re, rey, uPlus));
            }
        }

        io::WriteOptions wo = c.control().writeOptions();
        wo.binary = false;  // always ASCII
        const int prec = wo.precision > 0 ? wo.precision : 6;
        const std::string note =
            std::string("U+ as a function of ") + (log10 ? "log10(Re)" : "Re") + " computed using " + type;
        std::string out = io::fileHeader("dictionary", "constant", tableName, wo, note);
        auto key = [&](const std::string& k) {
            out += k;
            out += std::string(k.size() < 16 ? 16 - k.size() : 1, ' ');
        };
        key("data");
        out += std::to_string(table.size()) + " (";
        for (double v : table) {
            out += ' ';
            io::appendScalar(out, v, prec);
        }
        out += " );\n\n";
        key("x0");
        io::appendScalar(out, x0, prec);
        out += ";\n\n";
        key("dx");
        io::appendScalar(out, dx, prec);
        out += ";\n";
        if (log10Sw.value) {
            out += "\n";
            key("log10");
            out += log10Sw.name + ";\n";
        }
        if (boundSw.value) {
            out += "\n";
            key("bound");
            out += boundSw.name + ";\n";
        }
        out += io::fileFooter();
        const std::string path = caseDir + "/constant/" + tableName;
        std::cout << "Writing inverted table to\n    \"" << fs::absolute(path).lexically_normal().string() << "\"\n";
        io::writeFileContents(path, out, wo.compress);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela wallFunctionTable):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
