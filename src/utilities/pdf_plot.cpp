// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela pdfPlot`: OpenFOAM v1912's pdfPlot. Draws nSamples values from the
// distribution model of constant/pdfDict (OpenFOAM's Random with its default
// seed 123456, drawn as its distributionModels do), counts them in
// nIntervals bins over [minValue, maxValue] and writes the counts as the
// graph pdf/<type>.<ext> (x_i = min + i (max - min)/(nIntervals - 1)), and
// with writeData the samples to pdf/<type>.data, at writePrecision.
//
// Models: RosinRammler, normal, uniform, exponential, general. Others
// (massRosinRammler, multiNormal, binned, fixedValue: a zero-width range)
// and samples that would fall outside the bins (OpenFOAM writes past its
// array) are refused.

#include "vela/utilities/pdf_plot.hpp"

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/random.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "pdfPlot";
constexpr double kPi = 3.14159265358979323846;

struct Model {
    std::string type;
    double minValue = 0, maxValue = 0;
    // RosinRammler: d, n; normal: expectation, variance; exponential: lambda
    double a = 0, b = 0;
    // general
    std::vector<std::array<double, 2>> xy;
    std::vector<double> integral;
    lagrangian::CloudRandom* rnd = nullptr;

    double sample() {
        if (type == "RosinRammler") {
            const double K = 1.0 - std::exp(-std::pow((maxValue - minValue) / a, b));
            const double y = rnd->sample01();
            return minValue + a * std::pow(-std::log(1.0 - y * K), 1.0 / b);
        }
        if (type == "uniform") return minValue + rnd->sample01() * (maxValue - minValue);
        if (type == "exponential") {
            const double y = rnd->sample01();
            const double K = std::exp(-a * maxValue) - std::exp(-a * minValue);
            return -(1.0 / a) * std::log(std::exp(-a * minValue) + y * K);
        }
        if (type == "normal") {
            const double ea = std::erf((minValue - a) / b);
            const double eb = std::erf((maxValue - a) / b);
            const double y = rnd->sample01() * (eb - ea) + ea;
            constexpr double ka = 0.147;
            const double k = 2.0 / (kPi * ka) + 0.5 * std::log(1.0 - y * y);
            const double h = std::log(1.0 - y * y) / ka;
            double x = std::sqrt(-k + std::sqrt(k * k - h));
            if (y < 0.0) x *= -1.0;
            x = x * b + a;
            return std::min(std::max(x, minValue), maxValue);
        }
        // general
        const double y = rnd->sample01();
        std::size_t n = 1;
        while (integral[n] <= y) {
            ++n;
            if (n >= integral.size()) io::refuse(kTool, "a general distribution sample past its last point");
        }
        const double k = (xy[n][1] - xy[n - 1][1]) / (xy[n][0] - xy[n - 1][0]);
        const double d = xy[n - 1][1] - k * xy[n - 1][0];
        const double alpha = y + xy[n - 1][0] * (0.5 * k * xy[n - 1][0] + d) - integral[n - 1];
        if (std::abs(k) > 1e-15) {
            const double p = 2.0 * d / k;
            const double q = -2.0 * alpha / k;
            const double sqrtEr = std::sqrt(0.25 * p * p - q);
            const double x1 = -0.5 * p + sqrtEr;
            const double x2 = -0.5 * p - sqrtEr;
            return (x1 >= xy[n - 1][0] && x1 <= xy[n][0]) ? x1 : x2;
        }
        return alpha / d;
    }
};

std::string fmt(double v, int precision) {
    std::ostringstream os;
    os.precision(precision);
    os << v;
    return os.str();
}

}  // namespace

int runPdfPlot(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela pdfPlot [-case <dir>]\n"
                             "Generate a graph of a probability distribution function (constant/pdfDict), as "
                             "OpenFOAM's pdfPlot.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela pdfPlot -help)");
            }
        }
        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        const io::ControlDict control = io::readControlDict(caseDir);
        const int precision = control.writePrecision;
        const GraphFormat g =
            graphFormat(control.dict.getOrDefault<std::string>("graphFormat", "raw"), precision, kTool);
        std::cout << "Create time\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const std::string dictPath = (fs::path(caseDir) / "constant" / "pdfDict").string();
        if (!io::fileExists(dictPath)) throw std::runtime_error("cannot find file " + dictPath);
        const io::Dictionary dict = io::readDictionary(dictPath, po);
        const long nIntervals = dict.get<std::int64_t>("nIntervals");
        const long nSamples = dict.get<std::int64_t>("nSamples");
        const bool writeData = dict.get<bool>("writeData");
        const fs::path pdfPath = root / "pdf";
        fs::create_directories(pdfPath);

        lagrangian::CloudRandom rnd(123456);
        Model m;
        m.rnd = &rnd;
        m.type = dict.get<std::string>("type");
        std::cout << "Selecting distribution model " << m.type << "\n";
        const std::string sub = m.type + "Distribution";
        static const io::Dictionary empty;
        const io::Dictionary& md = dict.isDict(sub) ? dict.subDict(sub) : empty;
        bool check = true;
        if (m.type == "RosinRammler") {
            m.minValue = md.get<double>("minValue");
            m.maxValue = md.get<double>("maxValue");
            m.a = md.get<double>("d");
            m.b = md.get<double>("n");
        } else if (m.type == "uniform") {
            m.minValue = md.get<double>("minValue");
            m.maxValue = md.get<double>("maxValue");
        } else if (m.type == "exponential") {
            m.minValue = md.get<double>("minValue");
            m.maxValue = md.get<double>("maxValue");
            m.a = md.get<double>("lambda");
        } else if (m.type == "normal") {
            m.minValue = md.get<double>("minValue");
            m.maxValue = md.get<double>("maxValue");
            m.a = md.get<double>("expectation");
            m.b = md.get<double>("variance");
            check = false;  // normal's own checks, with other messages
            if (m.minValue < 0)
                throw std::runtime_error("Minimum value must be greater than zero. Supplied minValue = " +
                                         fmt(m.minValue, 6));
            if (m.maxValue < m.minValue)
                throw std::runtime_error("Maximum value is smaller than the minimum value:    maxValue = " +
                                         fmt(m.maxValue, 6) + ", minValue = " + fmt(m.minValue, 6));
        } else if (m.type == "general") {
            m.xy = md.get<std::vector<std::array<double, 2>>>("distribution");
            if (m.xy.size() < 2) io::refuse(kTool, "a general distribution with fewer than two points");
            m.minValue = m.xy.front()[0];
            m.maxValue = m.xy.back()[0];
        } else {
            io::refuse(kTool, "distribution model " + m.type);
        }
        if (check) {
            if (m.minValue < 0)
                throw std::runtime_error(
                    m.type + "distribution: Minimum value must be greater than zero.\nSupplied minValue = " +
                    fmt(m.minValue, 6));
            if (m.maxValue < m.minValue)
                throw std::runtime_error(
                    m.type + "distribution: Maximum value is smaller than the minimum value:\n    maxValue = " +
                    fmt(m.maxValue, 6) + ", minValue = " + fmt(m.minValue, 6));
        }
        if (m.type == "general") {
            // general::initialise
            constexpr double eps = 1.0e-150;  // ROOTVSMALL
            const std::size_t ne = m.xy.size();
            m.integral.assign(ne, 0.0);
            for (std::size_t i = 1; i < ne; ++i) {
                const double k = (m.xy[i][1] - m.xy[i - 1][1]) / (m.xy[i][0] - m.xy[i - 1][0] + eps);
                const double d = m.xy[i - 1][1] - k * m.xy[i - 1][0];
                const double y1 = m.xy[i][0] * (0.5 * k * m.xy[i][0] + d);
                const double y0 = m.xy[i - 1][0] * (0.5 * k * m.xy[i - 1][0] + d);
                m.integral[i] = (y1 - y0) + m.integral[i - 1];
            }
            const double sumArea = m.integral.back();
            for (std::size_t i = 0; i < ne; ++i) {
                m.xy[i][1] /= sumArea + eps;
                m.integral[i] /= sumArea + eps;
            }
        }
        if (nIntervals < 2) io::refuse(kTool, "nIntervals below 2");
        if (!(m.maxValue > m.minValue)) io::refuse(kTool, "a distribution with no range (minValue = maxValue)");
        const double xMin = m.minValue, xMax = m.maxValue;

        std::ostringstream data;
        data.precision(precision);
        const fs::path dataPath = pdfPath / (m.type + ".data");
        if (writeData)
            std::cout << "Writing " << m.type << " data samples to file:\n\"" << dataPath.string() << "\"\n\n";
        std::vector<double> samples(static_cast<std::size_t>(nIntervals), 0.0);
        long iCheck = 100;
        for (long i = 1; i <= nSamples; ++i) {
            const double ps = m.sample();
            const double nd = (ps - xMin) * static_cast<double>(nIntervals) / (xMax - xMin);
            if (!(nd >= 0) || nd >= static_cast<double>(nIntervals))
                io::refuse(kTool,
                           "a sample (" + fmt(ps, 17) + ") at or past the last bin (OpenFOAM writes past its array)");
            samples[static_cast<std::size_t>(static_cast<long>(nd))] += 1;
            if (writeData) data << ps << "\n";
            if (i % iCheck == 0) {
                std::cout << "    processed " << i << " samples\n";
                if (i == 10 * iCheck) iCheck *= 10;
            }
        }
        if (writeData) {
            std::ofstream f(dataPath);
            if (!f) throw std::runtime_error("cannot write " + dataPath.string());
            f << data.str();
        }
        std::vector<double> x(static_cast<std::size_t>(nIntervals));
        for (long i = 0; i < nIntervals; ++i)
            x[static_cast<std::size_t>(i)] =
                xMin + static_cast<double>(i) * (xMax - xMin) / static_cast<double>(nIntervals - 1);
        writeGraph(pdfPath, m.type, x, samples, g);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela pdfPlot):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
