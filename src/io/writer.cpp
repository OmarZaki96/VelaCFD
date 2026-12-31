// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/writer.hpp"

#include <cctype>
#include <charconv>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>

#include "vela/core/config.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/lexer.hpp"

#if defined(VELA_HAVE_ZLIB)
#include <zlib.h>
#endif

namespace fs = std::filesystem;

namespace vela::io {

std::string fileBanner() {
    std::string h = "/*--------------------------------*- C++ -*----------------------------------*\\\n";
    h += "  VelaCFD ";
    h += versionString;
    if (foundationDialect()) {
        // Seven lines, as OpenFOAM 13/14 files have: tutorial scripts cut
        // files by line number (biconic25-55Run35 keeps the first 17 lines
        // of points).
        h += "\n  GPU-native finite-volume CFD\n";
        h += "  OpenFOAM-compatible case file\n";
        h += "  Website:  https://velacfd.com\n";
        h += "  Format:   OpenFOAM Foundation (openfoam.org) dialect\n";
    } else {
        h += "  (OpenFOAM-compatible case file)\n";
    }
    h += "\\*---------------------------------------------------------------------------*/\n";
    return h;
}

std::string fileHeader(const std::string& className, const std::string& location, const std::string& object,
                       const WriteOptions& opts, const std::string& note) {
    std::string h = fileBanner();
    h += "FoamFile\n{\n";
    // OpenFOAM 13 headers carry no version or arch entries; v1912 writes
    // the class, then arch for binary files only (IOobject::writeHeader);
    // ESI from v2106 (IOobject::writeHeaderContent): arch always, and the
    // note before the class.
    const bool foundation = foundationDialect();
    const bool esi2412 = !foundation && esiSince(2106);
    const std::string arch = "    arch        \"LSB;label=32;scalar=64\";\n";
    const std::string noteLine = note.empty() ? std::string() : "    note        \"" + note + "\";\n";
    if (!foundation) h += "    version     2.0;\n";
    h += opts.binary ? "    format      binary;\n" : "    format      ascii;\n";
    if (esi2412) h += arch + noteLine;
    h += "    class       " + className + ";\n";
    if (!foundation && !esi2412 && opts.binary) h += arch;
    if (!esi2412) h += noteLine;
    if (!location.empty()) h += "    location    \"" + location + "\";\n";
    h += "    object      " + object + ";\n";
    h += "}\n";
    h += "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
    return h;
}

std::string fileFooter() {
    return "\n\n// ************************************************************************* //\n";
}

bool compressionSupported() {
#if defined(VELA_HAVE_ZLIB)
    return true;
#else
    return false;
#endif
}

void writeFileContents(const std::string& path, const std::string& content, bool compress) {
    std::error_code ec;
    const fs::path parent = fs::path(path).parent_path();
    if (!parent.empty()) fs::create_directories(parent, ec);
    if (compress) {
#if defined(VELA_HAVE_ZLIB)
        const std::string gz = path + ".gz";
        // Level 1: ~5x faster than the default level 6 on mesh/field data
        // with nearly the same size.
        gzFile f = gzopen(gz.c_str(), "wb1");
        if (!f) throw ParseError("cannot write file " + gz);
        std::size_t off = 0;
        while (off < content.size()) {
            const unsigned chunk = static_cast<unsigned>(std::min<std::size_t>(content.size() - off, 1u << 30));
            if (gzwrite(f, content.data() + off, chunk) != static_cast<int>(chunk)) {
                gzclose(f);
                throw ParseError("error writing " + gz);
            }
            off += chunk;
        }
        if (gzclose(f) != Z_OK) throw ParseError("error closing " + gz);
        fs::remove(path, ec);
        return;
#else
        throw ParseError("cannot write compressed file " + path + ": VelaCFD was built without zlib");
#endif
    }
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw ParseError("cannot write file " + path);
    out.write(content.data(), static_cast<std::streamsize>(content.size()));
    if (!out) throw ParseError("error writing " + path);
    out.close();
    fs::remove(path + ".gz", ec);
}

void appendScalar(std::string& out, double v, int precision) {
    char buf[64];
    std::to_chars_result r;
    if (precision <= 0)
        r = std::to_chars(buf, buf + sizeof(buf), v);
    else
        r = std::to_chars(buf, buf + sizeof(buf), v, std::chars_format::general, precision);
    out.append(buf, r.ptr);
}

namespace {

void appendLabel(std::string& out, std::int64_t v) {
    char buf[24];
    auto r = std::to_chars(buf, buf + sizeof(buf), v);
    out.append(buf, r.ptr);
}

}  // namespace

void appendLabelList(std::string& out, const std::int32_t* v, std::size_t n, const WriteOptions& opts) {
    if (opts.binary) {
        appendLabel(out, static_cast<std::int64_t>(n));
        out += "\n(";
        out.append(reinterpret_cast<const char*>(v), n * sizeof(std::int32_t));
        out += ")\n";
        return;
    }
    appendLabel(out, static_cast<std::int64_t>(n));
    if (n <= 10) {
        out += '(';
        for (std::size_t i = 0; i < n; ++i) {
            if (i) out += ' ';
            appendLabel(out, v[i]);
        }
        out += ")\n";
        return;
    }
    out += "\n(\n";
    for (std::size_t i = 0; i < n; ++i) {
        appendLabel(out, v[i]);
        out += '\n';
    }
    out += ")\n";
}

void appendScalarList(std::string& out, const double* v, std::size_t n, int nComp, const WriteOptions& opts) {
    const std::size_t nc = static_cast<std::size_t>(nComp);
    if (opts.binary) {
        appendLabel(out, static_cast<std::int64_t>(n));
        out += "\n(";
        out.append(reinterpret_cast<const char*>(v), n * nc * sizeof(double));
        out += ")\n";
        return;
    }
    appendLabel(out, static_cast<std::int64_t>(n));
    // OpenFOAM writes short ASCII lists of a contiguous type (scalars,
    // vectors, tensors) on one line: UList::writeList, every release
    // (v1912 included: "nonuniform List<vector> 3((a b c) ...)").
    const bool inlineList = n <= 10;
    out += inlineList ? "(" : "\n(\n";
    for (std::size_t i = 0; i < n; ++i) {
        if (nComp == 1) {
            if (inlineList && i) out += ' ';
            appendScalar(out, v[i], opts.precision);
        } else {
            if (inlineList && i) out += ' ';
            out += '(';
            for (std::size_t k = 0; k < nc; ++k) {
                if (k) out += ' ';
                appendScalar(out, v[i * nc + k], opts.precision);
            }
            out += ')';
        }
        if (!inlineList) out += '\n';
    }
    out += ")\n";
}

std::string renderTokens(const TokenList& tokens, const WriteOptions& opts) {
    std::string out;
    bool prevOpen = true;
    bool prevLabel = false;
    for (const auto& t : tokens) {
        const bool isClose = t.isPunct(')') || t.isPunct(']');
        const bool sizedOpen = prevLabel && (t.isPunct('(') || t.isPunct('{'));
        if (!prevOpen && !isClose && !sizedOpen) out += ' ';
        if (t.isCompound() && t.compound) {
            const CompoundList& c = *t.compound;
            out += c.typeName;
            out += ' ';
            std::string list;
            if (c.isLabel) {
                if (c.elementType == "bool") {
                    out += std::to_string(c.labels.size());
                    out += opts.binary ? "\n(" : "(";
                    for (std::size_t i = 0; i < c.labels.size(); ++i) {
                        if (opts.binary)
                            out += static_cast<char>(c.labels[i] ? 1 : 0);
                        else {
                            if (i) out += ' ';
                            out += c.labels[i] ? '1' : '0';
                        }
                    }
                    out += ')';
                } else {
                    std::vector<std::int32_t> l(c.labels.begin(), c.labels.end());
                    appendLabelList(list, l.data(), l.size(), opts);
                }
            } else {
                appendScalarList(list, c.data.data(), c.size(), c.nComponents, opts);
            }
            if (!list.empty() && list.back() == '\n') list.pop_back();
            // OpenFOAM 13 starts a long-form list ("N\n(...)") on its own
            // line and ends an ASCII one with a new line (as field values).
            std::size_t d = 0;
            while (d < list.size() && std::isdigit(static_cast<unsigned char>(list[d]))) ++d;
            // (OpenFOAM v2412 too in ASCII; its empty lists are "0()".)
            const bool esiEmpty = !foundationDialect() && esiVersion() >= 2412 && list.compare(0, d, "0") == 0;
            // (Binary: an empty list is its size only; others "\nN\n(...)".)
            if (esiEmpty) {
                out += opts.binary ? "0" : "0()";
            } else if ((foundationDialect() || esiVersion() >= 2412) && d > 0 && d < list.size() && list[d] == '\n') {
                // (An empty binary list has no brackets: "\n0\n".)
                if (opts.binary && list.size() >= 2 && list.compare(list.size() - 2, 2, "()") == 0 &&
                    list.compare(0, d, "0") == 0)
                    list.erase(list.size() - 2);
                if (!out.empty() && out.back() == ' ') out.pop_back();
                out += " \n" + list;
                if (!opts.binary) out += "\n";
            } else {
                out += list;
            }
        } else if (t.isScalar()) {
            appendScalar(out, t.scalarValue, opts.precision);
        } else {
            out += t.toString();
        }
        prevOpen = t.isPunct('(') || t.isPunct('[');
        prevLabel = t.isLabel();
    }
    return out;
}

void writeDictionary(std::string& out, const Dictionary& dict, int indent, const WriteOptions& opts) {
    const std::string pad(static_cast<std::size_t>(indent), ' ');
    for (const Entry* e : dict.entries()) {
        const std::string kw = e->isPattern() ? "\"" + e->keyword() + "\"" : e->keyword();
        if (e->isDict() && !kw.empty() && kw[0] == kOldStyleDictMark) {
            // OpenFOAM v1912's `os.writeKeyword(k) << dict << nl`: the
            // keyword padded, the dictionary, then a blank line.
            const std::string k = kw.substr(1);
            out += pad + k;
            out.append(static_cast<std::size_t>(std::max(1, 16 - static_cast<int>(k.size()))), ' ');
            out += "\n" + pad + "{\n";
            writeDictionary(out, e->dict(), indent + 4, opts);
            out += pad + "}\n\n";
        } else if (e->isDict()) {
            out += pad + kw + "\n" + pad + "{\n";
            writeDictionary(out, e->dict(), indent + 4, opts);
            out += pad + "}\n";
        } else {
            // (Ostream::writeKeyword pads the keyword even with no value.)
            out += pad + kw;
            const int n = std::max(1, 16 - static_cast<int>(kw.size()));
            out.append(static_cast<std::size_t>(n), ' ');
            out += renderTokens(e->stream(), opts);
            out += ";\n";
        }
    }
}

}  // namespace vela::io
