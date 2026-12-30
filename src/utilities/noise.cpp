// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela noise`: OpenFOAM v1912's noise utility with its pointNoise model:
// spectra of pressure histories (probe files or any CSV of time and
// pressure). system/noiseDict (or -dict <file>) holds
//   noiseModel pointNoise;
//   pointNoiseCoeffs
//   {
//       file "postProcessing/probes/0/p";   // or files ( ... );
//       nHeaderLine 6; refColumn 0; componentColumns (1);
//       separator " "; mergeSeparators yes;  // the CSV layout
//       N 4096;                    // samples per window (default 65536)
//       rhoRef 1.205;              // pressure scale (default 1)
//       startTime 0;               // samples before it are dropped
//       fl 25; fu 10000;           // frequency range of the graphs (if given)
//       minPressure ...; maxPressure ...;
//       outputPrefix ...; graphFormat raw;
//       writeOptions { writePrmsf yes; writeSPL yes; writePSD yes;
//                      writePSDf yes; writeOctaves yes; }
//       windowModel Hanning;       // or uniform
//       HanningCoeffs { overlapPercent 50; symmetric yes; extended yes;
//                       alpha 0.5; nWindow 5; }
//   }
// For each file the mean is removed, the data cut into nWindow windows of N
// samples overlapping by floor(overlapPercent/100 N), each multiplied by the
// window and Fourier transformed; the graphs (raw .xy files) in
// postProcessing/noise/<outputPrefix>/pointNoise/input<i>/<file name> are
// the RMS pressure Prms(f) (with v1912's sqrt(2) on the Nyquist entry of an
// even N), the one-sided PSD(f) [Pa^2/Hz], PSD in dB/Hz,
// SPL(f) = 10 log10(PSD df / p0^2) and the 1/3-octave SPL13 (band data
// integrated with v1912's integer frequency steps), p0 = 2e-5 Pa.
//
// v1912 transforms with FFTW, whose sums differ from these in the last
// bits, so values agree with OpenFOAM to round-off rather than bit for
// bit. Refused: surfaceNoise, graph formats other than raw.
//
// v2412 cases (controlDict banner) get v2412's log and checks, surfaceNoise
// up to the window check on the EnSight case's times, and -parallel; past
// those checks v2412's output (.dat graphs, surface FFTs) is refused.
#include "vela/utilities/noise.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/utilities/per_processor.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "noise";
constexpr double p0 = 2e-5;

int gPrecision = 6;
// v2412 (ESI) forms of the log and messages; -parallel run (errors prefixed
// with the master's "[0] ").
bool gV2412 = false;
bool gParallel = false;
int gRank = 0;

std::string num(double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", gPrecision, v);
    return buf;
}

std::string padded(double v) {
    std::string s = num(v);
    if (s.size() < 10) s.insert(0, 10 - s.size(), ' ');
    return s;
}

struct Graph {
    std::string title;
    std::vector<double> x, y;

    // graph::setXRange.
    void setXRange(double x0, double x1) {
        std::size_t i0 = 0, i1 = 0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            if (x[i] < x0) i0 = i + 1;
            if (x[i] < x1) i1 = i;
        }
        const long n = static_cast<long>(i1) - static_cast<long>(i0) + 1;
        if (n <= 0) {
            x.clear();
            y.clear();
            return;
        }
        x = std::vector<double>(x.begin() + static_cast<long>(i0), x.begin() + static_cast<long>(i0) + n);
        y = std::vector<double>(y.begin() + static_cast<long>(i0), y.begin() + static_cast<long>(i0) + n);
    }

    // graph::wordify(title).
    std::string fileName() const {
        std::string w;
        for (char c : title) {
            if (c == ' ' || c == '(')
                w += '_';
            else if (c != ')')
                w += c;
        }
        return w;
    }

    void writeRaw(const fs::path& dir) const {
        fs::create_directories(dir);
        std::ofstream os(dir / (fileName() + ".xy"));
        for (std::size_t i = 0; i < x.size(); ++i) os << padded(x[i]) << ' ' << padded(y[i]) << '\n';
        if (!os) throw std::runtime_error("noise: cannot write " + (dir / (fileName() + ".xy")).string());
    }
};

// |X_k|, k = 0..n/2, of the discrete Fourier transform of real data.
class Transform {
public:
    explicit Transform(std::size_t n) : n_(n) {
        pow2_ = n > 0 && (n & (n - 1)) == 0;
        tw_.resize(n);
        for (std::size_t k = 0; k < n; ++k) {
            const double a = -2.0 * M_PI * static_cast<double>(k) / static_cast<double>(n);
            tw_[k] = {std::cos(a), std::sin(a)};
        }
    }
    std::vector<double> magnitudes(const std::vector<double>& in) const {
        std::vector<std::complex<double>> X(n_);
        if (pow2_) {
            std::size_t bits = 0;
            while ((std::size_t(1) << bits) < n_) ++bits;
            for (std::size_t i = 0; i < n_; ++i) {
                std::size_t r = 0;
                for (std::size_t b = 0; b < bits; ++b)
                    if (i & (std::size_t(1) << b)) r |= std::size_t(1) << (bits - 1 - b);
                X[r] = in[i];
            }
            for (std::size_t len = 2; len <= n_; len <<= 1) {
                const std::size_t step = n_ / len;
                for (std::size_t s = 0; s < n_; s += len)
                    for (std::size_t j = 0; j < len / 2; ++j) {
                        const std::complex<double> t = tw_[j * step] * X[s + j + len / 2];
                        X[s + j + len / 2] = X[s + j] - t;
                        X[s + j] += t;
                    }
            }
        } else {
            for (std::size_t k = 0; k <= n_ / 2; ++k) {
                std::complex<double> s = 0;
                for (std::size_t j = 0; j < n_; ++j) s += in[j] * tw_[(j * k) % n_];
                X[k] = s;
            }
        }
        std::vector<double> out(n_ / 2 + 1);
        out[0] = X[0].real();
        for (std::size_t i = 1; i <= n_ / 2; ++i) {
            // FFTW's half-complex output holds X_i's real part at i and its
            // imaginary part at n - i, so for even n the Nyquist entry is
            // paired with itself: v1912 takes sqrt(2) |X_n/2|.
            const double re = X[i].real();
            const double im = 2 * i == n_ ? re : X[i].imag();
            out[i] = std::sqrt(re * re + im * im);
        }
        return out;
    }

private:
    std::size_t n_;
    bool pow2_ = false;
    std::vector<std::complex<double>> tw_;
};

struct Window {
    std::vector<double> wf;
    long nOverlap = 0;
    long nWindow = -1;

    long nSamples() const { return static_cast<long>(wf.size()); }
    long nWindowsTotal(long nTotal) const { return (nTotal - nSamples()) / (nSamples() - nOverlap) + 1; }
    std::vector<double> apply(const std::vector<double>& data, long windowI) const {
        const long off = windowI * (nSamples() - nOverlap);
        std::vector<double> r(wf.size());
        for (std::size_t i = 0; i < wf.size(); ++i) r[i] = wf[i] * data[static_cast<std::size_t>(off) + i];
        return r;
    }
};

// FatalError in `function` (empty: none named), file and line as v1912 prints them.
void fatal(const std::string& msg, const std::string& function = "", const std::string& file = "", int line = 0) {
    std::cout.flush();
    std::ostringstream os;
    os << "\n\n--> FOAM FATAL ERROR: \n" << msg << "\n\n";
    if (!function.empty())
        os << (gV2412 ? "    From " : "    From function ") << function << "\n    in file " << file << " at line "
           << line << ".\n";
    os << "\n";
    if (gParallel) {
        // Every line carries the processor number; the exit line does not.
        std::istringstream is(os.str());
        // One write, so processors' messages do not mix within a line.
        const std::string tag = "[" + std::to_string(gRank) + "] ";
        std::string text;
        for (std::string l; std::getline(is, l);) text += tag + l + "\n";
        text += "FOAM parallel run exiting\n" + tag + "\n";
        std::cerr << text << std::flush;
    } else {
        std::cerr << os.str() << "FOAM exiting\n\n";
    }
    throw std::runtime_error("");
}
const char* const kNoiseModelC = "noise/noiseModels/noiseModel/noiseModel.C";
const char* const kWindowModelC = "windowModels/windowModel/windowModel.C";

double scalarEntry(const io::Dictionary& d, const std::string& key, double deflt) {
    return d.findEntry(key) ? d.get<double>(key) : deflt;
}

bool switchEntry(const io::Dictionary& d, const std::string& key, bool deflt) {
    return d.findEntry(key) ? d.get<bool>(key) : deflt;
}

std::vector<std::string> splitCsv(const std::string& line, char sep, bool merge, int nEntries) {
    std::vector<std::string> out;
    std::size_t pos = 0;
    int n = 0;
    while (pos != std::string::npos && n <= nEntries) {
        if (merge)
            while (true) {
                const std::size_t nPos = line.find(sep, pos);
                if (nPos != std::string::npos && nPos == pos)
                    pos = nPos + 1;
                else
                    break;
            }
        const std::size_t nPos = line.find(sep, pos);
        if (nPos == std::string::npos) {
            out.push_back(line.substr(pos));
            pos = nPos;
        } else {
            out.push_back(line.substr(pos, nPos - pos));
            pos = nPos + 1;
        }
        ++n;
    }
    return out;
}

double readScalarText(const std::string& s, const std::string& file) {
    const char* b = s.c_str();
    char* e = nullptr;
    const double v = std::strtod(b, &e);
    while (*e == ' ' || *e == '\t' || *e == '\r') ++e;
    if (e == b || *e != 0) fatal("Cannot read '" + s + "' as a scalar in CSV file " + file);
    return v;
}

// windowModel::validate: the window must fit the data (v1912 and v2412
// differ only in the source lines).
void validateWindow(Window& win, long N, long nTotal) {
    if (nTotal < N)
        fatal("Block size N = " + std::to_string(N) +
                  " is larger than total number of data points = " + std::to_string(nTotal),
              "Foam::label Foam::windowModel::validate(Foam::label)", kWindowModelC, gV2412 ? 90 : 82);
    const long nAvail = win.nWindowsTotal(nTotal);
    if (win.nWindow == -1) win.nWindow = nAvail;
    if (win.nWindow > nAvail)
        fatal("Number of data points calculated with " + std::to_string(win.nWindow) +
                  " windows greater than the total number of data points\n    Block size, N = " + std::to_string(N) +
                  "\n    Total number of data points = " + std::to_string(nTotal) +
                  "\n    Maximum number of windows = " + std::to_string(nAvail) +
                  "\n    Requested number of windows = " + std::to_string(win.nWindow),
              "Foam::label Foam::windowModel::validate(Foam::label)", kWindowModelC, gV2412 ? 105 : 97);
    std::cout << "Windowing:\n    Total samples              : " << nTotal << "\n    Samples per window         : " << N
              << "\n    Number of windows          : " << win.nWindow
              << "\n    Overlap size               : " << win.nOverlap
              << "\n    Required number of samples : " << win.nWindow * N - (win.nWindow - 1) * win.nOverlap << "\n";
}

// Time::relativePath: a path inside the case is shown relative to it.
std::string caseRelative(const fs::path& p, const fs::path& root) {
    const std::string ps = p.string();
    std::string rs = root.string();
    while (rs.size() > 1 && rs.back() == '/') rs.pop_back();
    if (ps.size() > rs.size() && ps.compare(0, rs.size(), rs) == 0 && ps[rs.size()] == '/')
        return ps.substr(rs.size() + 1);
    return ps;
}

// Input file names: $FOAM_CASE/ and <case>/ expanded, relative ones taken
// from the case.
fs::path inputPath(std::string fName, const fs::path& root) {
    if (fName.rfind("$FOAM_CASE/", 0) == 0) fName = (root / fName.substr(11)).string();
    if (fName.rfind("<case>/", 0) == 0) fName = (root / fName.substr(7)).string();
    fs::path fp(fName);
    if (fp.is_relative()) fp = root / fp;
    return fp.lexically_normal();
}

std::vector<std::string> inputFiles(const io::Dictionary& cd) {
    std::vector<std::string> files;
    if (const io::Entry* e = cd.findEntry("files")) {
        for (const io::Token& t : e->stream())
            if (t.type == io::Token::Type::String || t.type == io::Token::Type::Word) files.push_back(t.text);
    } else {
        files.push_back(cd.get<std::string>("file"));
    }
    return files;
}

std::vector<std::string> splitSpace(const std::string& s, std::size_t from) {
    std::vector<std::string> out;
    std::istringstream is(from < s.size() ? s.substr(from) : std::string());
    for (std::string w; is >> w;) out.push_back(w);
    return out;
}

double timeValue(const std::string& w, const fs::path& file) {
    char* end = nullptr;
    const double v = std::strtod(w.c_str(), &end);
    if (end == w.c_str() || *end != 0) io::refuse(kTool, "EnSight time value '" + w + "' in " + file.string());
    return v;
}

// v2412 surfaceNoise: the EnSight case of each file is read on the master
// (variable names, time values) and the window checked against the times
// from startTime on. Processing the surfaces is not ported.
int surfaceNoise(const io::Dictionary& cd, const fs::path& root, double startTime, Window& win, long N) {
    const std::vector<std::string> files = inputFiles(cd);
    const std::string pName = cd.getOrDefault<std::string>("p", "p");
    const long fftWriteInterval = static_cast<long>(scalarEntry(cd, "fftWriteInterval", 1));
    std::cout << "surfaceNoise\n    Pressure field name: " << pName << "\n    FFT write interval: " << fftWriteInterval
              << "\n";
    std::cout << "    Averaging: " << (switchEntry(cd, "areaAverage", false) ? "area weighted" : "ensemble") << "\n";
    if (gParallel) {
        const bool broadcast = switchEntry(cd, "broadcast", false);
        const std::string comms = cd.getOrDefault<std::string>("commsType", "scheduled");
        if (comms != "buffered" && comms != "scheduled" && comms != "nonBlocking")
            throw std::runtime_error("noise: unknown commsType " + comms);
        std::cout << "    Distribute fields: " << comms << (broadcast ? " (broadcast all)" : "") << "\n";
    }
    const std::string reader = cd.get<std::string>("reader");
    const std::string writer = cd.get<std::string>("writer");
    if (reader != "ensight") io::refuse(kTool, "surfaceNoise reader " + reader + " (ensight only)");
    if (writer != "ensight") io::refuse(kTool, "surfaceNoise writer " + writer + " (ensight only)");
    std::cout << "\n";
    for (const std::string& f : files) {
        const fs::path fp = inputPath(f, root);
        std::cout << "Reading data file: \"" << caseRelative(fp, root) << "\"\n";
        std::ifstream is(fp);
        // The master alone reads the case; the others stop with it.
        if (!is && gRank != 0) throw std::runtime_error("");
        if (!is)
            fatal("Cannot read file \"" + fp.string() + "\"",
                  "void Foam::ensightSurfaceReader::readCase(Foam::ISstream&)",
                  "readers/ensight/ensightSurfaceReader.C", 236);
        // ensightSurfaceReader::readCase, for the layout OpenFOAM's writer
        // produces: one time set, its values listed in the case file.
        std::vector<std::string> fieldNames;
        std::vector<double> times;
        long nTimes = -1;
        std::string line, section;
        bool inValues = false;
        while (std::getline(is, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            const std::size_t colon = line.find(':');
            if (line.rfind("FORMAT", 0) == 0 || line.rfind("GEOMETRY", 0) == 0 || line.rfind("VARIABLE", 0) == 0 ||
                line.rfind("TIME", 0) == 0 || line.rfind("FILE", 0) == 0) {
                section = line.substr(0, line.find_first_of(" \t"));
                inValues = false;
                continue;
            }
            if (section == "VARIABLE") {
                const std::size_t key = line.find("element");
                if (colon == std::string::npos || key == std::string::npos || colon < key) continue;
                const std::vector<std::string> w = splitSpace(line, colon + 1);
                if (w.size() < 2) io::refuse(kTool, "EnSight variable line '" + line + "'");
                if (w.size() > 3) io::refuse(kTool, "EnSight variables with file sets");
                fieldNames.push_back(w[w.size() - 2]);
            } else if (section == "TIME") {
                if (inValues) {
                    // As many values as steps, over as many lines as it takes.
                    for (const std::string& w : splitSpace(line, 0))
                        if (static_cast<long>(times.size()) < nTimes) times.push_back(timeValue(w, fp));
                    inValues = static_cast<long>(times.size()) < nTimes;
                } else if (line.rfind("time set", 0) == 0) {
                    if (!times.empty() || nTimes >= 0) io::refuse(kTool, "EnSight case with several time sets");
                } else if (line.rfind("number of steps", 0) == 0) {
                    nTimes = std::stol(line.substr(colon + 1));
                } else if (line.rfind("time values file", 0) == 0) {
                    io::refuse(kTool, "EnSight 'time values file'");
                } else if (line.rfind("time values", 0) == 0) {
                    for (const std::string& w : splitSpace(line, colon + 1))
                        if (static_cast<long>(times.size()) < nTimes) times.push_back(timeValue(w, fp));
                    inValues = static_cast<long>(times.size()) < nTimes;
                }
            } else if (section == "FILE" && colon != std::string::npos) {
                io::refuse(kTool, "EnSight case with file sets");
            }
        }
        if (nTimes < 0 || static_cast<long>(times.size()) < nTimes)
            io::refuse(kTool, "EnSight case " + fp.string() + " without its time values");
        times.resize(static_cast<std::size_t>(nTimes));
        if (std::find(fieldNames.begin(), fieldNames.end(), pName) == fieldNames.end()) {
            if (gRank != 0) throw std::runtime_error("");
            std::string list = std::to_string(fieldNames.size()) + "(";
            for (std::size_t i = 0; i < fieldNames.size(); ++i) list += (i ? " " : "") + fieldNames[i];
            if (fieldNames.size() > 10) io::refuse(kTool, "surfaceNoise without the pressure field among >10 fields");
            fatal("Unable to find pressure field name " + pName + " in list of available fields: " + list + ")",
                  "void Foam::noiseModels::surfaceNoise::initialise(const Foam::fileName&)",
                  "noise/noiseModels/surfaceNoise/surfaceNoise.C", 68);
        }
        // instant::findStart.
        std::size_t start = 0;
        for (std::size_t i = 0; i < times.size(); ++i)
            if (startTime <= times[i]) {
                start = i;
                break;
            }
        validateWindow(win, N, static_cast<long>(times.size() - start));
        if (gRank != 0) throw std::runtime_error("");
        io::refuse(kTool, "v2412 surfaceNoise processing (reading the surfaces and their FFTs is not ported)");
    }
    std::cout << "\nEnd\n\n";
    return 0;
}

}  // namespace

int runNoise(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        std::string dictFile;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-case" && more) {
                caseDir = argv[++i];
            } else if (s == "-dict" && more) {
                dictFile = argv[++i];
            } else if (s == "-parallel") {
                gParallel = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela noise [-case <dir>] [-dict <file>] [-parallel]\n"
                             "Perform noise analysis of pressure data (pointNoise), as OpenFOAM's noise does.\n";
                return 0;
            } else {
                throw std::runtime_error("noise: unknown argument " + s);
            }
        }
        const fs::path root = fs::absolute(caseDir).lexically_normal();
        // In a decomposed run only the master logs; pointNoise reads and
        // writes only there, surfaceNoise reads its surfaces there but every
        // processor checks the window (and reports the error).
        std::ostringstream silent;
        std::streambuf* const coutBuf = std::cout.rdbuf();
        struct Restore {
            std::streambuf* buf;
            ~Restore() { std::cout.rdbuf(buf); }
        } restore{coutBuf};
        if (gParallel) gRank = launcherRank();
        if (gRank != 0) std::cout.rdbuf(silent.rdbuf());
        io::Case c(caseDir);
        gV2412 = !io::foundationDialect() && io::esiVersion() >= 2412;
        if (gParallel && !gV2412) io::refuse(kTool, "-parallel outside the OpenFOAM v2412 dialect");
        gPrecision = c.control().writeOptions().precision > 0 ? c.control().writeOptions().precision : 6;
        std::cout << "Create time\n\n";
        fs::path dictPath = dictFile.empty() ? fs::path("system/noiseDict") : fs::path(dictFile);
        if (!dictFile.empty() && fs::is_directory(root / dictPath)) dictPath /= "noiseDict";
        if (dictPath.is_relative()) dictPath = root / dictPath;
        // v2412 names the dictionary file as given.
        std::cout << "Reading " << (gV2412 ? dictPath.filename().string() : std::string("noiseDict")) << "\n\n";
        const io::Dictionary dict = io::readDictionary(dictPath.string(), c.parseOptions());
        const std::string modelType = dict.get<std::string>("noiseModel");
        std::cout << "Selecting noiseModel " << modelType << "\n";
        const bool surface = gV2412 && modelType == "surfaceNoise";
        if (modelType != "pointNoise" && !surface)
            io::refuse(kTool, "noiseModel " + modelType +
                                  (gV2412 ? " (pointNoise and surfaceNoise are supported)"
                                          : " (only pointNoise is supported)"));
        const io::Dictionary& cd = dict.subDict(modelType + "Coeffs");

        const double rhoRef = scalarEntry(cd, "rhoRef", 1);
        const long N = static_cast<long>(scalarEntry(cd, "N", 65536));
        bool customBounds = false;
        double fLower = 25, fUpper = 10000;
        if (cd.findEntry("fl")) fLower = cd.get<double>("fl"), customBounds = true;
        if (cd.findEntry("fu")) fUpper = cd.get<double>("fu"), customBounds = true;
        double sampleFreq = 0;
        if (gV2412) {
            // v2412: minFreq/maxFreq (fl/fu still read), sampleFreq.
            if (cd.findEntry("minFreq")) fLower = cd.get<double>("minFreq");
            if (cd.findEntry("maxFreq")) fUpper = cd.get<double>("maxFreq");
            sampleFreq = scalarEntry(cd, "sampleFreq", 0);
        }
        const double startTime = scalarEntry(cd, "startTime", 0);
        const std::string graphFormat = cd.getOrDefault<std::string>("graphFormat", "raw");
        const double minPressure = scalarEntry(cd, "minPressure", -0.5e300);
        const double maxPressure = scalarEntry(cd, "maxPressure", 0.5e300);
        const std::string outputPrefix = cd.getOrDefault<std::string>("outputPrefix", "");
        if (fLower < 0) fatal("fl: lower frequency bound must be greater than zero");
        if (fUpper < 0) fatal("fu: upper frequency bound must be greater than zero");
        if (fUpper < fLower) fatal("fu: upper frequency bound must be greater than lower frequency bound (fl)");
        if (graphFormat != "raw") io::refuse(kTool, "graphFormat " + graphFormat + " (only raw is supported)");
        if (gV2412) {
            std::cout << "    Frequency bounds:\n        lower: " << num(fLower) << "\n        upper: " << num(fUpper)
                      << "\n       sample: " << (sampleFreq > 0 ? num(sampleFreq) : std::string("auto")) << "\n";
            const std::string weighting = cd.getOrDefault<std::string>("SPLweighting", "dB");
            if (weighting != "dB" && weighting != "dBA" && weighting != "dBB" && weighting != "dBC" &&
                weighting != "dBD")
                io::refuse(kTool, "SPLweighting " + weighting);
            std::cout << "    Weighting: " << weighting << "\n";
            if (cd.findEntry("dBRef"))
                std::cout << "    Reference for dB calculation: " << num(cd.get<double>("dBRef")) << "\n";
        }

        std::cout << "    Write options:\n";
        const io::Dictionary* opt = cd.findDict("writeOptions");
        const io::Dictionary empty;
        const io::Dictionary& od = opt ? *opt : empty;
        const auto option = [&](const char* key) {
            const bool v = switchEntry(od, key, true);
            std::cout << "        " << key << ": " << (v ? "yes" : "no") << "\n";
            return v;
        };
        const bool writePrmsf = option("writePrmsf");
        const bool writeSPL = option("writeSPL");
        const bool writePSD = option("writePSD");
        const bool writePSDf = option("writePSDf");
        const bool writeOctaves = option("writeOctaves");

        const std::string windowType = cd.get<std::string>("windowModel");
        std::cout << "Selecting windowModel " << windowType << "\n";
        Window win;
        {
            const io::Dictionary& wd = cd.subDict(windowType + "Coeffs");
            win.wf.assign(static_cast<std::size_t>(N), 0.0);
            win.nWindow = static_cast<long>(scalarEntry(wd, "nWindow", -1));
            win.nOverlap =
                static_cast<long>(std::floor(wd.get<double>("overlapPercent") / 100.0 * static_cast<double>(N)));
            if (windowType == "Hanning") {
                const bool symmetric = wd.get<bool>("symmetric");
                const bool extended = wd.get<bool>("extended");
                const double alpha = scalarEntry(wd, "alpha", 0.5);
                const long offset = extended ? 1 : 0;
                const double m = static_cast<double>(N - 1 + 2 * offset);
                for (long i = 0; i < N; ++i)
                    win.wf[static_cast<std::size_t>(i)] =
                        alpha - (1 - alpha) * std::cos(2.0 * M_PI * static_cast<double>(i + offset) / m);
                if (symmetric) {
                    const long mid = N % 2 == 0 ? N / 2 : (N + 1) / 2;
                    for (long i = 0; i < mid; ++i)
                        win.wf[static_cast<std::size_t>(N - i - 1)] = win.wf[static_cast<std::size_t>(i)];
                }
                double sumSqr = 0;
                for (double w : win.wf) sumSqr += w * w;
                const double scale = std::sqrt(static_cast<double>(N) / sumSqr);
                for (double& w : win.wf) w *= scale;
            } else if (windowType == "uniform") {
                const double value = wd.get<double>("value");
                std::fill(win.wf.begin(), win.wf.end(), value);
            } else {
                io::refuse(kTool, "windowModel " + windowType + " (Hanning and uniform are supported)");
            }
        }
        std::cout << (gV2412 ? "\n" : "\n\n");

        if (surface) return surfaceNoise(cd, root, startTime, win, N);
        if (gRank != 0) return 0;

        const std::vector<std::string> files = inputFiles(cd);
        const int nHeader = cd.get<int>("nHeaderLine");
        const int refCol = cd.get<int>("refColumn");
        int compCol = -1;
        {
            const io::TokenList& t = cd.lookupStream("componentColumns");
            std::vector<long> cols;
            for (const io::Token& k : t)
                if (k.type == io::Token::Type::Label) cols.push_back(static_cast<long>(k.labelValue));
            // "N(a b)" lists carry their size first.
            if (cols.size() == 2 && !t.empty() && t[0].type == io::Token::Type::Label) cols.erase(cols.begin());
            if (cols.size() != 1) fatal("componentColumns does not have the expected length of 1");
            compCol = static_cast<int>(cols[0]);
        }
        const std::string sepText = cd.getOrDefault<std::string>("separator", ",");
        const char sep = sepText.empty() ? ',' : sepText[0];
        const bool merge = cd.get<bool>("mergeSeparators");

        for (std::size_t filei = 0; filei < files.size(); ++filei) {
            const fs::path fp = inputPath(files[filei], root);
            const std::string shown = fp.string();
            std::ifstream is(shown);
            if (!is) fatal("Cannot open CSV file for reading.\n\nfile: " + shown);
            std::string line;
            for (int i = 0; i < nHeader; ++i) std::getline(is, line);
            std::vector<double> t0, p0v;
            while (std::getline(is, line)) {
                const std::vector<std::string> f = splitCsv(line, sep, merge, compCol);
                if (f.size() <= 1) break;
                if (refCol >= static_cast<int>(f.size()) || compCol >= static_cast<int>(f.size()))
                    fatal("CSV file " + shown + " has too few columns");
                t0.push_back(readScalarText(f[static_cast<std::size_t>(refCol)], shown));
                p0v.push_back(readScalarText(f[static_cast<std::size_t>(compCol)], shown));
            }
            if (t0.empty()) fatal("Table for entry pressure is invalid (empty)");
            for (std::size_t i = 1; i < t0.size(); ++i)
                if (t0[i] <= t0[i - 1]) fatal("Table for entry pressure is invalid: values not in increasing order");

            if (gV2412)
                std::cout << "Reading data file: \"" << caseRelative(fp, root) << "\"\n";
            else
                std::cout << "Reading data file \"" << shown << "\"\n";
            std::string base = fp.filename().string();
            if (const std::size_t dot = base.rfind('.'); dot != std::string::npos && dot != 0) base.erase(dot);
            std::vector<double> t, p;
            for (std::size_t i = 0; i < t0.size(); ++i)
                if (t0[i] >= startTime) t.push_back(t0[i]), p.push_back(p0v[i]);
            for (double& v : p) v *= rhoRef;
            std::cout << "    read " << t.size() << " values\n\n";
            if (gV2412) {
                // v2412 pointNoise::processData: bounds, FFT, time step,
                // then the window check.
                for (double v : p)
                    if (v < minPressure || v > maxPressure)
                        io::refuse(kTool, "v2412 pressure data outside minPressure/maxPressure");
                std::cout << "Creating noise FFT\n";
                if (sampleFreq <= 0) {
                    if (t.size() <= 1)
                        fatal("Unable to create FFT with 0 or 1 values",
                              "Foam::scalar Foam::noiseModel::checkUniformTimeStep(const Foam::scalarList&) const",
                              kNoiseModelC, 214);
                    const double dT0 = (t.back() - t.front()) / static_cast<double>(t.size() - 1);
                    for (std::size_t i = 1; i < t.size(); ++i)
                        if (std::abs((t[i] - t[i - 1]) / dT0 - 1) > 1e-8)
                            io::refuse(kTool, "v2412 pressure data with a non-uniform time step");
                }
                validateWindow(win, N, static_cast<long>(t.size()));
                io::refuse(kTool, "v2412 pointNoise output (its .dat graphs are not ported; v1912 cases are)");
            }
            std::cout << "Creating noise FFT\n";
            double deltaT = -1;
            if (t.size() > 1) {
                for (std::size_t i = 1; i < t.size(); ++i) {
                    const double dT = t[i] - t[i - 1];
                    if (deltaT < 0) deltaT = dT;
                    if (std::abs(dT / deltaT - 1) > 1e-8)
                        fatal("Unable to process data with a variable time step",
                              "Foam::scalar Foam::noiseModel::checkUniformTimeStep(const Foam::scalarList&) const",
                              kNoiseModelC, 85);
                }
            } else {
                fatal("Unable to create FFT with a single value",
                      "Foam::scalar Foam::noiseModel::checkUniformTimeStep(const Foam::scalarList&) const",
                      kNoiseModelC, 93);
            }
            bool inBounds = true;
            for (std::size_t i = 0; i < p.size() && inBounds; ++i) {
                if (p[i] < minPressure || p[i] > maxPressure) {
                    std::cout.precision(gPrecision);
                    std::cout << "--> FOAM Warning : \n    From function bool Foam::noiseModel::validateBounds(const "
                                 "Foam::scalarList&) const\n    in file noise/noiseModels/noiseModel/noiseModel.C at "
                                 "line 108\n"
                                 "    Pressure data at position "
                              << i << " is outside of permitted bounds:\n    pressure: " << num(p[i])
                              << "\n    minimum pressure: " << num(minPressure)
                              << "\n    maximum pressure: " << num(maxPressure) << "\n\n";
                    inBounds = false;
                }
            }
            if (!inBounds) {
                std::cout << "No noise data generated\n";
                continue;
            }
            // windowModel::validate.
            const long nTotal = static_cast<long>(t.size());
            validateWindow(win, N, nTotal);
            const double deltaf = 1.0 / (deltaT * static_cast<double>(N));
            fs::path outDir = root / "postProcessing" / "noise";
            if (!outputPrefix.empty()) outDir /= outputPrefix;
            outDir = outDir / "pointNoise" / ("input" + std::to_string(filei)) / base;

            // noiseFFT::setData: remove the mean.
            double sum = 0;
            for (double v : p) sum += v;
            const double avg = sum / static_cast<double>(p.size());
            for (double& v : p) v -= avg;

            const Transform fft(static_cast<std::size_t>(N));
            const std::size_t nf = static_cast<std::size_t>(N / 2 + 1);
            std::vector<double> sq(nf, 0.0);
            for (long w = 0; w < win.nWindow; ++w) {
                const std::vector<double> pf = fft.magnitudes(win.apply(p, w));
                for (std::size_t i = 0; i < nf; ++i) sq[i] += pf[i] * pf[i];
            }
            std::vector<double> freq(nf);
            for (std::size_t i = 0; i < nf; ++i)
                freq[i] = static_cast<double>(i) * (1.0 / (static_cast<double>(N) * deltaT));

            Graph Prmsf{"Prms(f)", freq, std::vector<double>(nf)};
            for (std::size_t i = 0; i < nf; ++i)
                Prmsf.y[i] = std::sqrt(sq[i] / static_cast<double>(win.nWindow)) / static_cast<double>(N);
            if (customBounds) Prmsf.setXRange(fLower, fUpper);
            if (writePrmsf) {
                std::cout << "    Creating graph for \"" << Prmsf.title << "\"\n";
                Prmsf.writeRaw(outDir);
            }
            Graph PSDf{"PSD(f)", freq, std::vector<double>(nf)};
            {
                const double fs = 1.0 / deltaT;
                const double d = static_cast<double>(win.nWindow) * fs * static_cast<double>(N);
                for (std::size_t i = 0; i < nf; ++i) PSDf.y[i] = sq[i] / d * 2;
                PSDf.y.front() /= 2;
                PSDf.y.back() /= 2;
            }
            if (customBounds) PSDf.setXRange(fLower, fUpper);
            if (writePSDf) {
                std::cout << "    Creating graph for \"" << PSDf.title << "\"\n";
                PSDf.writeRaw(outDir);
            }
            const double p0sqr = p0 * p0;
            Graph PSDg{"PSD_dB_Hz(f)", Prmsf.x, {}};
            for (double v : PSDf.y) PSDg.y.push_back(10 * std::log10(v / p0sqr));
            if (writePSD) {
                std::cout << "    Creating graph for \"" << PSDg.title << "\"\n";
                PSDg.writeRaw(outDir);
            }
            Graph SPLg{"SPL_dB(f)", Prmsf.x, {}};
            for (double v : PSDf.y) SPLg.y.push_back(10 * std::log10((v * deltaf) / p0sqr));
            if (writeSPL) {
                std::cout << "    Creating graph for \"" << SPLg.title << "\"\n";
                SPLg.writeRaw(outDir);
            }
            if (writeOctaves) {
                // noiseFFT::octaveBandInfo with 3 bands per octave.
                const std::vector<double>& f = Prmsf.x;
                double fTest = 15.625;
                const double fRatio = std::pow(2.0, 1.0 / 3.0);
                const double fRatioL2C = std::pow(2.0, 0.5 / 3.0);
                std::vector<long> bandIDs;
                std::vector<double> fc;
                fTest /= fRatioL2C;
                for (std::size_t i = 0; i < f.size(); ++i) {
                    if (f[i] >= fTest) {
                        while (f[i] > fTest) fTest *= fRatio;
                        fTest /= fRatio;
                        if (std::find(bandIDs.begin(), bandIDs.end(), static_cast<long>(i)) == bandIDs.end()) {
                            bandIDs.push_back(static_cast<long>(i));
                            fc.push_back(fTest * fRatioL2C);
                        }
                        fTest *= fRatio;
                        if (fTest > fUpper) break;
                    }
                }
                std::sort(bandIDs.begin(), bandIDs.end());  // labelHashSet::toc (identity hash)
                if (!fc.empty()) fc.pop_back();
                std::vector<double> octData;
                if (bandIDs.size() < 2) {
                    std::cout << "--> FOAM Warning : \n    From function Foam::graph Foam::noiseFFT::octaves(const "
                                 "Foam::graph&, const Foam::labelUList&) const\n    in file noise/noiseFFT/noiseFFT.C "
                                 "at line "
                                 "452\n    Octave frequency bands are not defined - skipping octaves calculation\n";
                } else {
                    octData.assign(bandIDs.size() - 1, 0.0);
                    const std::vector<double>& fx = PSDf.x;
                    const std::vector<double>& data = PSDf.y;
                    for (std::size_t b = 0; b + 1 < bandIDs.size(); ++b) {
                        const long fb0 = bandIDs[b], fb1 = bandIDs[b + 1];
                        for (long fi = fb0; fi < fb1; ++fi) {
                            const long f0 = static_cast<long>(static_cast<int>(fx[static_cast<std::size_t>(fi)]));
                            const long f1 = static_cast<long>(static_cast<int>(fx[static_cast<std::size_t>(fi + 1)]));
                            const double ave =
                                0.5 * (data[static_cast<std::size_t>(fi)] + data[static_cast<std::size_t>(fi + 1)]);
                            octData[b] += ave * static_cast<double>(f1 - f0);
                        }
                    }
                }
                Graph SPL13{"SPL13_dB(fm)", fc, {}};
                for (double v : octData) SPL13.y.push_back(10 * std::log10(v / p0sqr));
                SPL13.x.resize(std::min(SPL13.x.size(), SPL13.y.size()));
                std::cout << "    Creating graph for \"" << SPL13.title << "\"\n";
                SPL13.writeRaw(outDir);
            }
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        // The master reports refusals and other errors and gives the exit
        // status: another processor stopping first would make the launcher
        // end the run before the master has written its message.
        if (gRank != 0) return 0;
        if (e.what()[0] == 0) return 1;
        std::cerr << "--> VelaCFD FATAL ERROR (vela noise):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
