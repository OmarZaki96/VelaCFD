// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// graphFunctionObject (OpenFOAM v2412 utilityFunctionObjects): plots the
// results of other function objects (solverInfo residuals, forceCoeffs
// coefficients, ...) against time into an SVG file at every write.
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <ostream>
#include <sstream>
#include <stdexcept>

#include "types.hpp"
#include "vela/io/case.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

constexpr double kSmall = 1e-15;  // OpenFOAM SMALL (double precision)
constexpr double kGreat = 1e15;   // GREAT = 1/SMALL
constexpr double kRootVSmall = 1e-150;
const char* const kDefaultColours[] = {"#CC6677", "#332288", "#DDCC77", "#117733", "#88CCEE",
                                       "#882255", "#44AA99", "#999933", "#AA4499"};

// A number as std::ostream writes it by default (OpenFOAM's Foam::name).
std::string general(double x, int precision = 6) {
    std::ostringstream os;
    os.precision(precision);
    os << x;
    return os.str();
}
std::string integer(long long x) { return std::to_string(x); }

// OpenFOAM's Ostream << string: in double quotes, with " and \ escaped.
std::string quoted(const std::string& s) {
    std::string out = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') out += '\\';
        out += c;
    }
    return out + '"';
}

using Pairs = std::vector<std::pair<std::string, std::string>>;

// An SVG start tag in the form v2412's SVGTools writes: attributes as
// key="value", then the style entries as key:value; (unquoted).
std::string tag(const std::string& key, const Pairs& attrs, const Pairs& styles) {
    std::string s = "<" + key;
    for (const auto& [k, v] : attrs) s += " " + k + "=" + quoted(v);
    s += " style=\"";
    for (const auto& [k, v] : styles) s += k + ":" + v + ";";
    return s + "\">";
}

// SVG::text: x and y truncated to labels.
std::string text(const std::string& body, double left, double top, const Pairs& styles, const std::string& anchor,
                 const Pairs& extra = {}) {
    Pairs attrs = {{"x", integer(static_cast<long long>(left))},
                   {"y", integer(static_cast<long long>(top))},
                   {"text-anchor", anchor},
                   {"font-family", "Arial, Helvetica, sans-serif"}};
    attrs.insert(attrs.end(), extra.begin(), extra.end());
    return tag("text", attrs, styles) + body + "</text>";
}

// SVG::line: coordinates truncated to labels, the extra attributes first.
std::string line(double x1, double y1, double x2, double y2, const Pairs& styles, const Pairs& first = {}) {
    Pairs attrs = first;
    attrs.push_back({"x1", integer(static_cast<long long>(x1))});
    attrs.push_back({"y1", integer(static_cast<long long>(y1))});
    attrs.push_back({"x2", integer(static_cast<long long>(x2))});
    attrs.push_back({"y2", integer(static_cast<long long>(y2))});
    return tag("line", attrs, styles) + "</line>";
}

std::string header(long long w, long long h) {
    return "<svg viewBox=\"0 0 " + integer(w) + ' ' + integer(h) +
           "\" xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\""
           " xmlns:bx=\"https://www.boxy-svg.com/bx\">";
}

}  // namespace

GraphFunctionObject::GraphFunctionObject(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    xMin_ = dict.getOrDefault<double>("xMin", kGreat);
    xMax_ = dict.getOrDefault<double>("xMax", kGreat);
    yMin_ = dict.getOrDefault<double>("yMin", kGreat);
    yMax_ = dict.getOrDefault<double>("yMax", kGreat);
    xlabel_ = dict.getOrDefault<std::string>("xlabel", "Iteration/Time");
    ylabel_ = dict.getOrDefault<std::string>("ylabel", "Property");
    width_ = dict.getOrDefault<label>("width", 800);
    height_ = dict.getOrDefault<label>("height", 600);
    strokeWidth_ = dict.getOrDefault<label>("strokeWidth", 2);
    logScaleX_ = dict.getOrDefault<bool>("logScaleX", false);
    logScaleY_ = dict.getOrDefault<bool>("logScaleY", false);
    drawGrid_ = dict.getOrDefault<bool>("drawGrid", true);
    precision_ = dict.getOrDefault<label>("writePrecision", host.caseRef().control().writePrecision);
    dict.getOrDefault<bool>("useUserTime", true);
    std::size_t colour = 0;
    const io::Dictionary& fd = dict.subDict("functions");
    for (const io::Entry* e : fd.entries()) {
        if (!e->isDict()) throw std::runtime_error(fd.path() + ": functions must be provided in dictionary format");
        e->markUsed();
        const io::Dictionary& d = e->dict();
        Curve c;
        c.object = d.get<std::string>("object");
        c.entry = d.get<std::string>("entry");
        c.title = d.getOrDefault<std::string>("title", e->keyword());
        if (d.found("colour")) {
            auto rgb = d.get<std::vector<label>>("colour");
            if (rgb.size() != 3) throw std::runtime_error(d.path() + "/colour: three components (r g b) expected");
            for (auto& v : rgb) v = std::min<label>(255, std::max<label>(0, v));
            c.colour = "rgb(" + integer(rgb[0]) + "," + integer(rgb[1]) + "," + integer(rgb[2]) + ")";
        } else {
            c.colour = kDefaultColours[colour++];
            if (colour == std::size(kDefaultColours)) colour = 0;
        }
        if (d.found("dashes")) {
            c.dashes.clear();
            for (label v : d.get<std::vector<label>>("dashes")) c.dashes += (c.dashes.empty() ? "" : " ") + integer(v);
        } else {
            c.dashes = "0";
        }
        curves_.push_back(std::move(c));
    }
}

void GraphFunctionObject::execute() {
    if (!parallel::master()) return;
    double t = host_.timeToUserTime(host_.time());
    if (logScaleX_) t = std::log10(std::max(t, kSmall));
    times_.push_back(t);
    for (auto& c : curves_) {
        const auto it = host_.functionObjectsByName.find(c.object);
        const std::vector<double>* r = nullptr;
        if (it != host_.functionObjectsByName.end()) {
            const auto& named = it->second->namedResults();
            if (auto n = named.find(c.entry); n != named.end()) r = &n->second;
        }
        if (!r) {
            if (log_)
                host_.log() << type() << " " << name_ << " execute: Unable to get value for object:" << c.object
                            << " entry:" << c.entry << "\n";
            continue;
        }
        if (c.columns.empty())
            for (std::size_t k = 0; k < r->size(); ++k) {
                c.columns.push_back(values_.size());
                values_.emplace_back();
            }
        for (std::size_t k = 0; k < c.columns.size() && k < r->size(); ++k) {
            double v = (*r)[k];
            if (logScaleY_) v = v < kSmall ? 1 : std::log10(v);
            values_[c.columns[k]].push_back(v);
        }
    }
}

// Nice axis limits and tick spacing (v2412 setAxisProps); returns the
// number of intervals.
long long GraphFunctionObject::axis(bool logScale, double& lo, double& hi, double& tick) {
    const double range = hi - lo;
    // log10 of a range that is not positive: OpenFOAM v2412 stops with a
    // floating-point exception (e.g. logScaleX with times below 1 and no
    // xMin, or one constant value).
    if (!(range > 0))
        throw std::runtime_error("graphFunctionObject: the axis range " + general(lo) + " to " + general(hi) +
                                 " is empty or reversed (OpenFOAM v2412 stops with a floating-point exception)");
    const double eps = 0.01 * range;
    lo = std::abs(lo) < kSmall ? 0 : (lo > 0 ? std::max(0.0, lo - eps) : lo - eps);
    hi = std::abs(hi) < kSmall ? (std::abs(lo) < kSmall ? 1 : 0) : (hi < 0 ? std::min(0.0, hi + eps) : hi + eps);
    const double power = std::log10(range);
    const double factor = std::pow(10.0, power - std::floor(power));
    const double step = factor < 2.5 ? 0.2 : factor < 5.0 ? 0.5 : factor < 10.0 ? 2.0 : 10.0;
    tick = step * std::pow(10.0, std::floor(power));
    lo = tick * std::floor(lo / tick);
    hi = tick * (std::floor(hi / tick) + 1);
    if (logScale) {
        lo = std::floor(lo);
        hi = std::ceil(hi);
        tick = 1;
    }
    return std::llround((hi - lo) / tick);
}

void GraphFunctionObject::write() {
    if (!parallel::master() || !toFile_) return;
    const fs::path dir = fs::path(host_.postProcessingDir()) / name_ / host_.timeName();
    std::error_code ec;
    fs::create_directories(dir, ec);
    if (ec) throw std::runtime_error("cannot create " + dir.string() + ": " + ec.message());
    fs::path path = dir / (name_ + ".svg");
    if (fs::exists(path)) path = dir / (name_ + "_" + host_.timeName() + ".svg");
    std::ofstream os(path);
    if (!os) throw std::runtime_error("cannot open " + path.string() + " for writing");
    // writeFile's stream: scientific numbers, and the column width set for
    // the first item written (the header's first characters).
    os.setf(std::ios_base::scientific, std::ios_base::floatfield);
    os.precision(precision_);
    const std::string head = header(width_, height_);
    const std::size_t first = std::string("<svg viewBox=\"0 0 ").size();
    os << std::setw(precision_ + 8) << head.substr(0, first) << head.substr(first);

    double ymin = kGreat, ymax = -kGreat;
    bool valid = false;
    for (const auto& data : values_)
        for (double v : data) {
            ymin = std::min(ymin, v);
            ymax = std::max(ymax, v);
            valid = true;
        }
    if (!valid) {
        if (log_) host_.log() << type() << " " << name_ << " write:\n    No data to plot - skipping\n";
        os << "\n</svg>\n";
        return;
    }
    auto limit = [](double val, double lim, bool lg) {
        return lim < 0.99 * kGreat ? (lg ? std::log10(lim) : lim) : val;
    };
    ymin = limit(ymin, yMin_, logScaleY_);
    ymax = limit(ymax, yMax_, logScaleY_);
    double ytick = 0;
    const long long ny = axis(logScaleY_, ymin, ymax, ytick);
    const double border = 0.1;
    const double w = width_ * (1.0 - 2 * border);
    const double h = height_ * (1.0 - 2 * border);
    double xmin = limit(0, xMin_, logScaleX_);
    double xmax = limit(*std::max_element(times_.begin(), times_.end()), xMax_, logScaleX_);
    double xtick = 0;
    const long long nx = axis(logScaleX_, xmin, xmax, xtick);
    auto top = [&](double y) {
        return std::round(height_ - (y - ymin) / (ymax - ymin + kRootVSmall) * h - border * height_);
    };
    auto left = [&](double x) { return std::round(x / (xmax - xmin + kRootVSmall) * w + border * width_); };
    const double fontpx = std::min(20.0, h / (2 * static_cast<double>(values_.size())));
    const double fontdy = 1.5 * fontpx;
    const long long legendLineRight = static_cast<long long>(border * width_ + w - fontpx);
    const long long legendLineLeft = static_cast<long long>(legendLineRight - 0.5 * border * width_);
    const long long legendLabelRight = static_cast<long long>(legendLineLeft - 0.5 * fontpx);
    const std::string grey = "rgb(105,105,105)";
    const Pairs fontSize = {{"font-size", general(fontpx)}};
    const Pairs bigFont = {{"font-size", general(1.2 * fontpx)}};
    // Attribute values given as numbers go through an OStringStream with the
    // default precision (the controlDict writePrecision).
    const int attrPrecision = std::max(1, host_.caseRef().control().writePrecision);

    os << "\n"
       << tag("rect",
              {{"x", general(std::round(border * width_), attrPrecision)},
               {"y", general(std::round(border * height_), attrPrecision)},
               {"width", general(std::round(w), attrPrecision)},
               {"height", general(std::round(h), attrPrecision)}},
              {{"fill", "none"}, {"stroke", grey}})
       << "</rect>\n";
    os << text(xlabel_, 0.5 * width_, height_ - 0.5 * (border * height_) + fontpx, bigFont, "middle") << "\n";
    os << text(ylabel_, 0, 0, bigFont, "middle",
               {{"alignment-baseline", "middle"},
                {"transform",
                 "translate(" + general(left(xmin) - 3 * fontpx) + "," + general(0.5 * height_) + ") rotate(270)"}})
       << "\n";
    const long long dTick = static_cast<long long>(0.2 * fontpx);
    if (drawGrid_) {
        const Pairs gridStyle = {{"stroke", "rgb(200,200,200)"}, {"stroke-width", "1"}, {"stroke-dasharray", "4"}};
        for (long long i = 1; i < nx; ++i) {
            const long long x = static_cast<long long>(left(xmin + i * xtick));
            os << line(x, top(ymin), x, top(ymax), gridStyle) << "\n";
        }
        for (long long i = 1; i < ny; ++i) {
            const long long y = static_cast<long long>(top(ymin + i * ytick));
            os << line(left(xmin), y, left(xmax), y, gridStyle) << "\n";
        }
    }
    auto power = [&](double v, double small) {
        return "<tspan>10<tspan style=\"font-size:" + integer(static_cast<long long>(small)) + "px\" dy=\"" +
               general(-0.4 * fontpx) + "\">" + general(v) + "</tspan></tspan>";
    };
    for (long long i = 0; i <= nx; ++i) {
        const double v = xmin + i * xtick;
        const long long x = static_cast<long long>(left(v));
        const long long y1 = static_cast<long long>(top(ymin));
        const long long y2 = y1 + dTick;
        os << line(x, y1, x, y2, {{"stroke", grey}, {"stroke-width", integer(strokeWidth_)}}) << "\n";
        os << text(logScaleX_ ? power(v, 0.75 * fontpx) : general(v), x, y2 + 1.25 * fontpx, fontSize, "middle")
           << "\n";
    }
    for (long long i = 0; i <= ny; ++i) {
        const double v = ymin + i * ytick;
        const long long y = static_cast<long long>(top(v));
        const long long y2 = static_cast<long long>(y + 0.4 * fontpx);
        const long long x1 = static_cast<long long>(left(xmin));
        const long long x2 = x1 - dTick;
        os << line(x1, y, x2, y, {{"stroke", grey}, {"stroke-width", "1"}}) << "\n";
        os << text(logScaleY_ ? power(v, 0.6 * fontpx) : general(v), x2 - 0.5 * fontpx, y2, fontSize, "end") << "\n";
    }
    for (const auto& c : curves_) {
        for (std::size_t col : c.columns) {
            const std::string cmpt = c.columns.size() > 1 ? integer(static_cast<long long>(col)) : "";
            const long long legendTop =
                static_cast<long long>(border * height_ + fontdy * static_cast<double>(col + 1));
            os << text(c.title + cmpt, legendLabelRight, legendTop, fontSize, "end") << "\n";
            os << line(legendLineLeft, legendTop - 0.5 * fontpx, legendLineRight, legendTop - 0.5 * fontpx,
                       {{"stroke", c.colour}, {"stroke-width", "2"}}, {{"stroke-dasharray", c.dashes}})
               << "\n";
            os << "<path d=\"";
            const auto& data = values_[col];
            bool firstPoint = true;
            for (std::size_t i = 0; i < data.size(); ++i) {
                const double v = data[i];
                if (v > ymin && v < ymax) {
                    os << (firstPoint ? " M " : " L ") << left(times_[i]) << ' ' << top(v);
                    firstPoint = false;
                } else {
                    firstPoint = true;
                }
            }
            os << "\" style=\"stroke:" << c.colour << "; fill:none; stroke-width:2;\" stroke-dasharray=\"" << c.dashes
               << "\" />\n";
        }
    }
    os << "</svg>\n";
    if (log_) host_.log() << type() << " " << name_ << " write:\n    Written file " << path.string() << "\n\n";
}

}  // namespace vela::functionObjects
