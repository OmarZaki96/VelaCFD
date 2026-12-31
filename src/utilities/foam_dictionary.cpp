// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamDictionary`: OpenFOAM v1912's foamDictionary, matched
// black-box. The file is read with its FoamFile header kept as the first
// entry, #include files and $variables expanded and comments dropped; what
// is printed or written back is that dictionary in OpenFOAM's layout:
//  - an entry is "<indent><keyword>" padded to column 16 (patterns quoted),
//    its tokens separated by single spaces ("( 1 0 0 )", "[ 0 1 -1 ... ]"),
//    then ";"; sub-dictionaries are "keyword", "{", entries indented by 4,
//    "}"; top-level entries are separated by blank lines;
//  - numbers: integers as read, others at 6 significant digits (or
//    -precision); strings quoted with '"' escaped;
//  - List<T> values: "N{x}" when uniform (N > 1), "N(a b c)" up to 10
//    numbers or one element, else "\nN\n(\n" one per line ")\n";
//  - -entry a.b.c (or a/b/c, a:b:c) selects an entry the way OpenFOAM's
//    scoped search does; -set replaces it in place (a dictionary matched
//    first by a pattern is emptied, as OpenFOAM does) or appends it, -add
//    appends a new one, -remove deletes it; the changed file is written
//    back whole, with VelaCFD's banner in place of OpenFOAM's.
#include "vela/utilities/foam_dictionary.hpp"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "foamDictionary";

int gPrecision = 6;
// Lists of numbers written as binary blocks (IOstream::BINARY).
bool gBinary = false;

// A file whose #includeFunc / #includeModel VelaCFD does not expand (it has
// no OpenFOAM etc templates): only entries outside `functions` are shown.
std::string gUnexpanded;
// -expand given: in an OpenFOAM 13 case, function entries and variables are
// expanded only then.
bool gExpand = false;
void refuseUnexpanded() {
    if (!gUnexpanded.empty()) io::refuse(kTool, gUnexpanded + ": #includeFunc / #includeModel are not expanded yet");
}

// #eval results: OpenFOAM's differ in the last digits (the variables are
// substituted at a lower precision), so whole-file output is refused.
bool hasEval(const fs::path& file, int depth) {
    std::string text;
    try {
        text = io::readFileContents(file.string());
    } catch (const std::exception&) {
        return false;
    }
    if (text.find("#eval") != std::string::npos) return true;
    if (depth > 8) return false;
    // Files it includes (relative to it, or $FOAM_CASE = the working directory).
    std::size_t pos = 0;
    while ((pos = text.find("#include", pos)) != std::string::npos) {
        const std::size_t q0 = text.find('"', pos), nl = text.find('\n', pos);
        pos += 8;
        if (q0 == std::string::npos || q0 > nl) continue;
        const std::size_t q1 = text.find('"', q0 + 1);
        if (q1 == std::string::npos) continue;
        std::string name = text.substr(q0 + 1, q1 - q0 - 1);
        const std::string cwd = fs::current_path().string();
        for (const char* v : {"$FOAM_CASE", "${FOAM_CASE}", "<case>"})
            if (name.rfind(v, 0) == 0) name = cwd + name.substr(std::string(v).size());
        if (name.rfind("<system>", 0) == 0) name = cwd + "/system" + name.substr(8);
        if (name.rfind("<constant>", 0) == 0) name = cwd + "/constant" + name.substr(10);
        const fs::path inc = fs::path(name).is_absolute() ? fs::path(name) : file.parent_path() / name;
        if (hasEval(inc, depth + 1)) return true;
    }
    return false;
}

void refuseEval(const std::string& file) {
    refuseUnexpanded();
    if (hasEval(file, 0))
        io::refuse(kTool, file + ": #eval values are not written exactly as OpenFOAM writes them yet");
}

std::string num(double v) {
    std::ostringstream os;
    os << std::setprecision(gPrecision) << v;
    return os.str();
}

std::string quoted(const std::string& s) {
    std::string o = "\"";
    unsigned backslash = 0;
    for (char c : s) {
        if (c == '\\') {
            ++backslash;
            continue;
        } else if (c == '\n' || c == '"') {
            ++backslash;
        }
        while (backslash) {
            o += '\\';
            --backslash;
        }
        o += c;
    }
    o += '"';
    return o;
}

// One element of a List<T> compound (components in parentheses).
std::string element(const io::CompoundList& c, std::size_t i) {
    const std::size_t nc = static_cast<std::size_t>(c.nComponents);
    auto comp = [&](std::size_t k) {
        return c.isLabel ? std::to_string(c.labels[i * nc + k]) : num(c.data[i * nc + k]);
    };
    if (nc == 1) return comp(0);
    std::string o = "(";
    for (std::size_t k = 0; k < nc; ++k) o += (k ? " " : "") + comp(k);
    return o + ")";
}

std::string compound(const io::CompoundList& c) {
    const std::size_t n = c.size();
    std::string o = c.typeName + " ";
    if (gBinary) {
        // UList binary output: "\nN\n" then "(bytes)" when not empty.
        o += "\n" + std::to_string(n) + "\n";
        if (n == 0) return o;
        o += "(";
        if (c.isLabel) {
            for (std::int64_t v : c.labels) {
                const std::int32_t l = static_cast<std::int32_t>(v);
                o.append(reinterpret_cast<const char*>(&l), sizeof l);
            }
        } else {
            o.append(reinterpret_cast<const char*>(c.data.data()), c.data.size() * sizeof(double));
        }
        return o + ")";
    }
    bool uniform = n > 1;
    const std::size_t nc = static_cast<std::size_t>(c.nComponents);
    for (std::size_t i = 1; uniform && i < n; ++i)
        for (std::size_t k = 0; k < nc; ++k)
            if (c.isLabel ? c.labels[i * nc + k] != c.labels[k] : c.data[i * nc + k] != c.data[k]) uniform = false;
    if (uniform) return o + std::to_string(n) + "{" + element(c, 0) + "}";
    if (n <= 10) {
        o += std::to_string(n) + "(";
        for (std::size_t i = 0; i < n; ++i) o += (i ? " " : "") + element(c, i);
        return o + ")";
    }
    o += "\n" + std::to_string(n) + "\n(\n";
    for (std::size_t i = 0; i < n; ++i) o += element(c, i) + "\n";
    return o + ")\n";
}

std::string token(const io::Token& t) {
    using T = io::Token::Type;
    switch (t.type) {
        case T::Punctuation:
            return std::string(1, t.punct);
        case T::Word:
            return t.text;
        case T::String:
            return quoted(t.text);
        case T::Variable:
            return "$" + t.text;
        case T::Verbatim:
            return "#{" + t.text + "#}";
        case T::Label:
            // Integers beyond a 32-bit label are read as scalars.
            if (t.labelValue > 2147483647 || t.labelValue < -2147483648LL)
                return num(static_cast<double>(t.labelValue));
            return std::to_string(t.labelValue);
        case T::Scalar:
            return num(t.scalarValue);
        case T::Compound:
            return compound(*t.compound);
        case T::Directive:
            // Function entries kept as written (no -expand).
            if (t.text == "include" || t.text == "calc" || t.text == "neg") return "#" + t.text;
            [[fallthrough]];
        default:
            io::refuse(kTool, "a value with the token '" + t.toString() + "'");
    }
    return {};
}

// OpenFOAM's tokens are separated by single spaces. Its words differ from
// VelaCFD's: '/' always splits them ("J/kg" is J / kg) and a ']' (or '[')
// directly after a word belongs to it ("[ m s^-1]").
std::string tokens(const io::TokenList& tl) {
    std::string o;
    for (std::size_t i = 0; i < tl.size(); ++i) {
        const io::Token& t = tl[i];
        const bool glue = i > 0 && t.glued && (t.isPunct(']') || t.isPunct('[')) && tl[i - 1].isWord();
        if (i && !glue) o += ' ';
        // A short List<word> (inGroups): OpenFOAM writes up to 10 words
        // on one line, "N(a b)".
        if (t.isWord() && t.text.rfind("List<", 0) == 0 && i + 3 < tl.size() && tl[i + 1].isLabel() &&
            tl[i + 1].labelValue >= 0 && tl[i + 1].labelValue <= 10 && tl[i + 2].isPunct('(')) {
            const auto n = static_cast<std::size_t>(tl[i + 1].labelValue);
            bool words = i + 3 + n < tl.size() && tl[i + 3 + n].isPunct(')');
            for (std::size_t k = 0; words && k < n; ++k) words = tl[i + 3 + k].isWord();
            if (words) {
                o += t.text + " " + std::to_string(n) + "(";
                for (std::size_t k = 0; k < n; ++k) o += (k ? " " : "") + tl[i + 3 + k].text;
                o += ")";
                i += 3 + n;
                continue;
            }
        }
        if (t.isWord() && t.text.find('/') != std::string::npos) {
            for (char c : t.text) {
                if (c == '/')
                    o += " / ";
                else
                    o += c;
            }
        } else {
            o += token(t);
        }
    }
    return o;
}

std::string keyword(const io::Entry& e) { return e.quoted() ? quoted(e.keyword()) : e.keyword(); }

void writeEntry(std::string& out, const io::Entry& e, int level);

void writeEntries(std::string& out, const io::Dictionary& d, int level, bool extraNewLine) {
    const std::vector<const io::Entry*> es = d.entries();
    for (std::size_t i = 0; i < es.size(); ++i) {
        writeEntry(out, *es[i], level);
        if (extraNewLine && i + 1 < es.size()) out += "\n";
    }
}

void writeEntry(std::string& out, const io::Entry& e, int level) {
    const std::string pad(static_cast<std::size_t>(4 * level), ' ');
    const std::string kw = keyword(e);
    if (e.isDict()) {
        out += pad + kw + "\n" + pad + "{\n";
        writeEntries(out, e.dict(), level + 1, false);
        out += pad + "}\n";
    } else {
        out += pad + kw;
        out.append(static_cast<std::size_t>(std::max<int>(1, 16 - static_cast<int>(kw.size()))), ' ');
        out += tokens(e.stream()) + ";\n";
    }
}

// The dictionary printed as `os << dict` (a sub-dictionary block).
std::string dictBlock(const io::Dictionary& d) {
    std::string out = "\n{\n";
    writeEntries(out, d, 1, false);
    return out + "}\n";
}

std::string entryText(const io::Entry& e) {
    std::string s;
    writeEntry(s, e, 0);
    return s;
}

// OpenFOAM's non-recursive search: literal keys first, then patterns
// (last pattern first) when `patterns`.
const io::Entry* find(const io::Dictionary& d, const std::string& key, bool patterns) {
    return d.findEntry(key, false, patterns);
}

const io::Entry* searchDotScoped(const io::Dictionary& d, const std::string& key, bool patterns) {
    std::size_t pos = key.find('.');
    if (pos == std::string::npos) return find(d, key, patterns);
    if (pos == 0) {
        // Leading dots go up: the dictionary has no parent at top level.
        const io::Dictionary* dp = &d;
        ++pos;
        for (std::size_t i = 1; i < key.size() && key[i] == '.'; ++i, ++pos) {
            if (!dp->parent())
                throw std::runtime_error("No parent of current dictionary when searching for " + key.substr(1));
            dp = dp->parent();
        }
        return searchDotScoped(*dp, key.substr(pos), patterns);
    }
    const io::Entry* e = searchDotScoped(d, key.substr(0, pos), patterns);
    if (!e) {
        while (!(e && e->isDict())) {
            pos = key.find('.', pos + 1);
            e = find(d, key.substr(0, pos), patterns);
            if (pos == std::string::npos) return e;
        }
    }
    if (e->isDict()) return searchDotScoped(e->dict(), key.substr(pos), patterns);
    return e;
}

const io::Entry* searchScoped(const io::Dictionary& d, const std::string& key, bool patterns) {
    if (key.find('/') != std::string::npos) {
        const io::Dictionary* dp = &d;
        if (key[0] == '/')
            while (dp->parent()) dp = dp->parent();
        std::vector<std::string> parts;
        std::size_t s = 0;
        while (s <= key.size()) {
            const std::size_t e = key.find('/', s);
            const std::string part = key.substr(s, e == std::string::npos ? std::string::npos : e - s);
            if (!part.empty()) parts.push_back(part);
            if (e == std::string::npos) break;
            s = e + 1;
        }
        for (std::size_t i = 0; i < parts.size(); ++i) {
            const std::string& p = parts[i];
            if (p == ".") continue;
            if (p == "..") {
                if (!dp->parent())
                    throw std::runtime_error("No parent of current dictionary when searching for " + key);
                dp = dp->parent();
                continue;
            }
            // Each '/' component is made a valid word first (quotes and
            // other invalid characters dropped).
            std::string w;
            for (char c : p)
                if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != ';' && c != '{' &&
                    c != '}')
                    w += c;
            const io::Entry* e = find(*dp, w, patterns);
            if (!e) return nullptr;
            if (i + 1 == parts.size()) return e;
            if (!e->isDict()) return nullptr;
            dp = &e->dict();
        }
        return nullptr;
    }
    if (key[0] == ':' || key[0] == '^') {
        const io::Dictionary* dp = &d;
        while (dp->parent()) dp = dp->parent();
        return searchDotScoped(*dp, key.substr(1), patterns);
    }
    return searchDotScoped(d, key, patterns);
}

io::Dictionary& lookupScopedDict(io::Dictionary& d, const std::string& name) {
    if (name.empty()) return d;
    const io::Entry* e = searchScoped(d, name, false);
    if (!e || !e->isDict()) throw std::runtime_error("'" + name + "' not found in dictionary or is not a dictionary");
    return const_cast<io::Entry*>(e)->dict();
}

void removeDict(io::Dictionary& d, const io::Dictionary& ref) {
    for (const io::Entry* r : ref.entries()) {
        io::Entry* e = d.findEntry(r->keyword(), false, false);
        bool purge = false;
        if (e && e->isDict()) {
            if (r->isDict()) {
                removeDict(e->dict(), r->dict());
                purge = e->dict().empty();
            }
        } else if (e && !r->isDict()) {
            purge = entryText(*e) == entryText(*r);
        }
        if (purge) d.remove(r->keyword());
    }
}

// -set / -add of one entry: `key` in the scoped dictionary `dictPart`.
void setEntry(io::Dictionary& dict, const std::string& dictPart, const std::string& key, const std::string& valueText,
              bool overwrite) {
    const std::string text = key + ' ' + valueText + ';';
    if (text.find('$') != std::string::npos || text.find('#') != std::string::npos)
        io::refuse(kTool, "values with $variables or #directives are not supported yet");
    io::Dictionary parsed = io::parseDictionary(text, "<value>");
    const std::vector<const io::Entry*> pe = parsed.entries();
    if (pe.size() != 1) throw std::runtime_error("cannot read the value '" + text + "'");
    io::Dictionary& d = lookupScopedDict(dict, dictPart);
    const io::Entry& ne = *pe[0];
    std::unique_ptr<io::Entry> copy =
        ne.isDict()
            ? std::make_unique<io::Entry>(ne.keyword(), ne.isPattern(), std::make_unique<io::Dictionary>(ne.dict()))
            : std::make_unique<io::Entry>(ne.keyword(), ne.isPattern(), ne.stream());
    copy->setQuoted(ne.quoted());
    if (overwrite) {
        // A dictionary matched (patterns too) is emptied so that
        // the merge replaces it.
        if (io::Entry* m = d.findEntry(ne.keyword(), false, true); m && m->isDict()) m->dict().clear();
        d.add(std::move(copy), io::Dictionary::MergeMode::Merge);
    } else {
        if (d.findEntry(ne.keyword(), false, false))
            std::cerr << "--> FOAM Warning : Attempt to add entry " << ne.keyword()
                      << " which already exists in dictionary\n";
        else
            d.add(std::move(copy), io::Dictionary::MergeMode::Protect);
    }
}

// A file that is a bare list of named dictionaries after its header (a
// polyBoundaryMesh: "N ( name { ... } ... )"): OpenFOAM reads it as one
// entry, entry0, whose entries are the list's dictionaries. Set by
// bareListText for the file being changed.
bool gBareList = false;

// The file's text with a bare list of named dictionaries rewritten as
// "entry0 { ... }"; empty when the file is not such a list.
std::string bareListText(const std::string& file) {
    const std::string text = io::readFileContents(file);
    const std::size_t ff = text.find("FoamFile");
    if (ff == std::string::npos) return {};
    std::size_t open = text.find('{', ff);
    if (open == std::string::npos) return {};
    int depth = 0;
    std::size_t i = open;
    for (; i < text.size(); ++i) {
        if (text[i] == '{') ++depth;
        if (text[i] == '}' && --depth == 0) break;
    }
    if (i >= text.size()) return {};
    // Skip blanks and comments (also between the size and the list, as in
    // "N // entry0", the form foamDictionary writes).
    auto skip = [&text](std::size_t p) -> std::size_t {
        for (;;) {
            while (p < text.size() && std::isspace(static_cast<unsigned char>(text[p]))) ++p;
            if (text.compare(p, 2, "//") == 0) {
                p = text.find('\n', p);
                if (p == std::string::npos) return text.size();
            } else if (text.compare(p, 2, "/*") == 0) {
                p = text.find("*/", p);
                if (p == std::string::npos) return text.size();
                p += 2;
            } else {
                return p;
            }
        }
    };
    const std::size_t p = skip(i + 1);
    std::size_t q = p;
    while (q < text.size() && std::isdigit(static_cast<unsigned char>(text[q]))) ++q;
    q = skip(q);
    if (q >= text.size() || text[q] != '(') return {};
    const std::size_t close = text.rfind(')');
    if (close == std::string::npos || close <= q) return {};
    return text.substr(0, i + 1) + "\nentry0\n{\n" + text.substr(q + 1, close - q - 1) + "\n}\n" +
           text.substr(close + 1);
}

// The file with its FoamFile header as the first entry.
io::Dictionary readWithHeader(const std::string& file) {
    if (const std::string bare = bareListText(file); !bare.empty()) {
        // (Only a list of dictionaries: every item must be "name { ... }".)
        try {
            io::FileHeader h;
            io::Dictionary body = io::parseDictionary(bare, file, {}, &h);
            const io::Entry* e = body.findEntry("entry0", false, false);
            if (e && e->isDict()) {
                gBareList = true;
                io::Dictionary d;
                if (h.present) d.set("FoamFile", h.dict);
                d.merge(body, io::Dictionary::MergeMode::Overwrite);
                return d;
            }
        } catch (const io::ParseError&) {
            // Not a list of dictionaries: read as before (and refused).
        }
    }
    io::FileHeader h;
    io::ParseOptions po;
    po.caseDir = fs::current_path().string();
    // OpenFOAM 13 reads with function entries and variables disabled unless
    // -expand; v1912 and v2412 expand both.
    const bool literal = !gExpand && io::isFoundationCase(fs::current_path().string());
    po.keepFunctionEntries = literal;
    po.keepVariables = literal;
    po.keepVariableEntries = literal;
    std::vector<std::string> warnings;
    po.warnings = &warnings;
    io::Dictionary body;
    try {
        body = io::readDictionary(file, po, &h);
    } catch (const io::ParseError& e) {
        // OpenFOAM passes over some variables it cannot find; VelaCFD stops.
        if (std::string(e.what()).find("undefined variable") != std::string::npos)
            io::refuse(kTool, std::string(e.what()) + " (OpenFOAM may skip it)");
        if (std::string(e.what()).find("where a keyword was expected") != std::string::npos)
            io::refuse(kTool, std::string(e.what()) + " (files that are a bare list are not supported yet)");
        if (std::string(e.what()).rfind("FoamFile/", 0) == 0)
            io::refuse(kTool, std::string(e.what()) + " (a FoamFile header entry VelaCFD cannot read)");
        throw;
    }
    for (const std::string& w : warnings)
        if (w.find("includeFunc") != std::string::npos || w.find("includeModel") != std::string::npos)
            gUnexpanded = file;
    io::Dictionary d;
    if (h.present) d.set("FoamFile", h.dict);
    d.merge(body, io::Dictionary::MergeMode::Overwrite);
    return d;
}

// The comment box of a file it writes. For an ESI case (v2412 and later)
// it keeps the release in a "Version:" line, as OpenFOAM's own banner
// does, so the tools run on the case afterwards still follow that
// release's rules (system/controlDict is where they look).
std::string banner(bool file = true) {
    if (io::foundationDialect()) return io::fileBanner();
    const std::string version =
        file && io::esiVersion() > 0 ? "  Version:  " + std::to_string(io::esiVersion()) + "\n" : std::string();
    return "/*--------------------------------*- C++ -*----------------------------------*\\\n"
           "  VelaCFD (OpenFOAM-compatible case file)\n" +
           version + "\\*---------------------------------------------------------------------------*/\n";
}

std::string divider() { return "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n"; }

}  // namespace

// `os << dict` of a sub-dictionary as OpenFOAM's Info prints it (used by
// snappyHexMesh's "Using mesh parameters" line).
std::string foamDictionaryBlock(const io::Dictionary& d, int precision) {
    const int saved = gPrecision;
    gPrecision = precision;
    std::string s = dictBlock(d);
    gPrecision = saved;
    return s;
}

std::string openfoamDictionaryText(const io::Dictionary& d, int precision) {
    const int saved = gPrecision;
    gPrecision = precision;
    std::string s;
    writeEntries(s, d, 0, true);
    gPrecision = saved;
    return s;
}

std::string openfoamEntryText(const io::Entry& e) { return entryText(e); }

std::string openfoamDictionaryText(const io::Dictionary& d, int precision, bool binary) {
    const int savedP = gPrecision;
    const bool savedB = gBinary;
    gPrecision = precision;
    gBinary = binary;
    std::string s;
    try {
        writeEntries(s, d, 0, true);
    } catch (...) {
        gPrecision = savedP, gBinary = savedB;
        throw;
    }
    gPrecision = savedP, gBinary = savedB;
    return s;
}

std::string openfoamNamedDictText(const std::string& name, const io::Dictionary& d, int precision) {
    const int savedP = gPrecision;
    gPrecision = precision;
    std::string s = "    " + name + "\n    {\n";
    try {
        writeEntries(s, d, 2, false);
    } catch (...) {
        gPrecision = savedP;
        throw;
    }
    gPrecision = savedP;
    return s + "    }\n";
}

int runFoamDictionaryImpl(const std::vector<std::string>& argv);

// OpenFOAM 13's -quiet: no terminal output and no error message, only the
// exit status (scripts test for an entry with it).
int runFoamDictionary(const std::vector<std::string>& argv) {
    std::vector<std::string> args;
    bool quiet = false;
    for (const std::string& a : argv) {
        if (a == "-quiet")
            quiet = true;
        else
            args.push_back(a);
    }
    if (!quiet) return runFoamDictionaryImpl(args);
    std::ostringstream sink;
    std::streambuf* out = std::cout.rdbuf(sink.rdbuf());
    std::streambuf* err = std::cerr.rdbuf(sink.rdbuf());
    int rc = 1;
    try {
        rc = runFoamDictionaryImpl(args);
    } catch (...) {
        rc = 1;
    }
    std::cout.rdbuf(out);
    std::cerr.rdbuf(err);
    return rc;
}

int runFoamDictionaryImpl(const std::vector<std::string>& argv) {
    try {
        std::optional<std::string> entryName, setValue, addValue, diffFile, renameValue, mergeValue, outputFile;
        bool keywords = false, value = false, remove = false, expand = false, dictOption = false, includes = false;
        std::vector<std::string> files;
        gPrecision = 6;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamDictionary [-entry <name>] [-keywords] [-value] [-set <value>]\n"
                             "       [-add <value>] [-remove] [-diff <dict>] [-expand] [-precision|-writePrecision "
                             "<n>] [-quiet] <dict>\n"
                             "Print, query and change a dictionary file, as OpenFOAM's foamDictionary does.\n";
                return 0;
            } else if (s == "-entry" && more) {
                entryName = argv[++i];
            } else if (s == "-set" && more) {
                setValue = argv[++i];
            } else if (s == "-rename" && more) {
                renameValue = argv[++i];
            } else if (s == "-add" && more) {
                addValue = argv[++i];
            } else if (s == "-merge" && more) {
                mergeValue = argv[++i];
            } else if (s == "-dict") {
                dictOption = true;
            } else if (s == "-output" && more) {
                // OpenFOAM 13: a changed dictionary goes to this file
                // (relative to the case), not back to the input.
                outputFile = argv[++i];
            } else if (s == "-diff" && more) {
                diffFile = argv[++i];
            } else if ((s == "-precision" || s == "-writePrecision") &&
                       more) {  // OpenFOAM 13 spells it -writePrecision
                const std::string p = argv[++i];
                std::size_t used = 0;
                int v = 0;
                try {
                    v = std::stoi(p, &used);
                } catch (const std::exception&) {
                    used = 0;
                }
                if (used != p.size() || v < 0) throw std::runtime_error(s + ": cannot read '" + p + "'");
                if (v > 0) gPrecision = v;
            } else if (s == "-keywords") {
                keywords = true;
            } else if (s == "-value") {
                value = true;
            } else if (s == "-remove") {
                remove = true;
            } else if (s == "-expand") {
                expand = true;
            } else if (s == "-includes") {
                includes = true;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                files.push_back(s);
            }
        }
        if (files.size() != 1) throw std::runtime_error("expected one dictionary file (vela foamDictionary -help)");
        const std::string file = files[0];
        if (!io::fileExists(file)) throw std::runtime_error("Cannot open file " + file);
        if (outputFile && expand) io::refuse(kTool, "-output with -expand");
        if (includes) {
            // -includes lists the files the dictionary includes: nothing
            // for a file without #include directives (others not yet).
            const std::string text = io::readFileContents(file);
            if (text.find("#include") != std::string::npos)
                io::refuse(kTool, "-includes of a file with #include directives");
            return 0;
        }
        const std::string outFile = outputFile ? *outputFile : file;
        gUnexpanded.clear();
        gExpand = expand;
        io::Dictionary dict = readWithHeader(file);

        if (expand) {
            refuseEval(file);
            std::cout << banner(false) << "//\n// " << file << "\n//\n";
            std::string s;
            writeEntries(s, dict, 0, true);
            std::cout << s << divider();
            return 0;
        }
        std::optional<io::Dictionary> diffDict;
        if (diffFile) {
            if (!fs::is_regular_file(*diffFile)) throw std::runtime_error("Cannot open file " + *diffFile);
            diffDict = readWithHeader(*diffFile);
        }

        bool changed = false;
        // OpenFOAM 13 -rename: "<entry>=<newName>, ..." or, with -entry,
        // the new name of that entry (dictionary::changeKeyword: in place).
        const auto renameScoped = [&](const std::string& scoped, const std::string& newName) {
            std::string dictPart, key = scoped;
            if (const std::size_t sl = scoped.rfind('/'); sl != std::string::npos) {
                dictPart = scoped.substr(0, sl);
                key = scoped.substr(sl + 1);
            }
            io::Dictionary& d = lookupScopedDict(dict, dictPart);
            if (!d.findEntry(key, false, false)) throw std::runtime_error("Cannot find entry " + scoped);
            if (key == newName) return;
            if (d.findEntry(newName, false, false))
                io::refuse(kTool, "-rename of " + scoped + " to an existing keyword " + newName);
            // The entries again in order, the renamed one under its new name.
            const io::Dictionary old = d;
            d.clear();
            for (const io::Entry* e : old.entries()) {
                const std::string k = e->keyword() == key ? newName : e->keyword();
                const bool pattern = e->keyword() == key ? false : e->isPattern();
                auto copy = e->isDict()
                                ? std::make_unique<io::Entry>(k, pattern, std::make_unique<io::Dictionary>(e->dict()))
                                : std::make_unique<io::Entry>(k, pattern, e->stream());
                copy->setQuoted(e->keyword() == key ? false : e->quoted());
                copy->setIncluded(e->included());
                copy->setLine(e->line());
                d.add(std::move(copy), io::Dictionary::MergeMode::Overwrite);
            }
        };
        if (dictOption && !mergeValue) io::refuse(kTool, "-dict without -merge");
        // OpenFOAM 13 "-entry <dict> -merge '{ ... }'": the braces' entries
        // merged into that sub-dictionary.
        const bool mergeEntry = mergeValue && entryName && !dictOption && !setValue && !addValue && !remove &&
                                !renameValue && !keywords && !value && !diffFile;
        if (mergeValue && !mergeEntry &&
            (!dictOption || entryName || setValue || addValue || remove || renameValue || keywords || value ||
             diffFile))
            io::refuse(kTool, "-merge other than \"-dict -merge <file>\" or \"-entry <dict> -merge '{...}'\"");
        if (mergeValue) {
            // OpenFOAM 13 -dict -merge <file>: the file's entries (its
            // FoamFile header too) merged into the dictionary: a keyword
            // "~name" removes name; sub-dictionaries merge recursively; any
            // other entry replaces the one of its name in place or is
            // appended.
            refuseEval(file);
            io::Dictionary from;
            if (mergeEntry) {
                const std::string& v = *mergeValue;
                const auto open = v.find_first_not_of(" \t\n"), close = v.find_last_not_of(" \t\n");
                if (open == std::string::npos || v[open] != '{' || v[close] != '}')
                    io::refuse(kTool, "-entry -merge of a value that is not a dictionary in braces");
                from = io::parseDictionary(v.substr(open + 1, close - open - 1), "-merge");
            } else {
                if (!fs::is_regular_file(*mergeValue)) throw std::runtime_error("Cannot open file " + *mergeValue);
                from = readWithHeader(*mergeValue);
            }
            const std::function<void(io::Dictionary&, const io::Dictionary&)> mergeInto =
                [&](io::Dictionary& tgt, const io::Dictionary& src) {
                    for (const io::Entry* e : src.entries()) {
                        const std::string& k = e->keyword();
                        if (!k.empty() && k[0] == '~') {
                            tgt.remove(k.substr(1));
                            continue;
                        }
                        const io::Entry* old = tgt.findEntry(k, false, false);
                        if (old && old->isDict() && e->isDict()) {
                            io::Dictionary merged = old->dict();
                            mergeInto(merged, e->dict());
                            auto copy = std::make_unique<io::Entry>(k, old->isPattern(),
                                                                    std::make_unique<io::Dictionary>(merged));
                            copy->setQuoted(old->quoted());
                            copy->setLine(old->line());
                            tgt.add(std::move(copy), io::Dictionary::MergeMode::Overwrite);
                            continue;
                        }
                        auto copy = e->isDict() ? std::make_unique<io::Entry>(
                                                      k, e->isPattern(), std::make_unique<io::Dictionary>(e->dict()))
                                                : std::make_unique<io::Entry>(k, e->isPattern(), e->stream());
                        copy->setQuoted(e->quoted());
                        copy->setLine(e->line());
                        tgt.add(std::move(copy), io::Dictionary::MergeMode::Overwrite);
                    }
                };
            mergeInto(mergeEntry ? lookupScopedDict(dict, *entryName) : dict, from);
            changed = true;
        }
        if (renameValue && (setValue || addValue || remove || keywords || value || diffFile))
            io::refuse(kTool, "-rename with other options");
        if (renameValue) refuseEval(file);
        if (mergeValue) {
            // (Merged above.)
        } else if (renameValue && entryName) {
            renameScoped(*entryName, *renameValue);
            changed = true;
        } else if (renameValue) {
            std::vector<std::string> items;
            std::string cur;
            for (char c : *renameValue) {
                if (c == ',') {
                    items.push_back(cur);
                    cur.clear();
                } else {
                    cur += c;
                }
            }
            items.push_back(cur);
            auto trim = [](std::string t) {
                const auto b = t.find_first_not_of(" \t\n\\");
                const auto e = t.find_last_not_of(" \t\n\\");
                return b == std::string::npos ? std::string() : t.substr(b, e - b + 1);
            };
            for (const std::string& item : items) {
                const std::string it = trim(item);
                if (it.empty()) continue;
                const std::size_t eq = it.find('=');
                if (eq == std::string::npos) throw std::runtime_error("-rename: no '=' in '" + it + "'");
                renameScoped(trim(it.substr(0, eq)), trim(it.substr(eq + 1)));
            }
            changed = true;
        } else if (!entryName && setValue && setValue->find('=') != std::string::npos) {
            // OpenFOAM 13: -set "<entry>=<value>, <entry>=<value>, ..."
            // (commas inside brackets belong to the value).
            refuseEval(file);
            std::vector<std::string> items;
            std::string cur;
            int depth = 0;
            for (char c : *setValue) {
                if (c == '(' || c == '{' || c == '[') ++depth;
                if (c == ')' || c == '}' || c == ']') --depth;
                if (c == ',' && depth == 0) {
                    items.push_back(cur);
                    cur.clear();
                } else {
                    cur += c;
                }
            }
            items.push_back(cur);
            auto trim = [](std::string t) {
                const auto b = t.find_first_not_of(" \t\n\\");
                const auto e = t.find_last_not_of(" \t\n\\");
                return b == std::string::npos ? std::string() : t.substr(b, e - b + 1);
            };
            for (const std::string& item : items) {
                const std::string it = trim(item);
                if (it.empty()) continue;
                const std::size_t eq = it.find('=');
                if (eq == std::string::npos) throw std::runtime_error("-set: no '=' in '" + it + "'");
                const std::string scoped = trim(it.substr(0, eq));
                std::string dictPart, key = scoped;
                if (const std::size_t sl = scoped.rfind('/'); sl != std::string::npos) {
                    dictPart = scoped.substr(0, sl);
                    key = scoped.substr(sl + 1);
                }
                setEntry(dict, dictPart, key, trim(it.substr(eq + 1)), true);
            }
            changed = true;
        } else if (entryName) {
            std::string scoped = *entryName;
            // OpenFOAM reads the name as one word, which stops at a quote.
            if (scoped.find_first_of("\"'") != std::string::npos)
                io::refuse(kTool, "-entry names with quotes (OpenFOAM reads only the part before the quote)");
            if (scoped.find('/') == std::string::npos && scoped.find(':') != std::string::npos) {
                std::string up;
                std::size_t s = 0;
                while (s <= scoped.size()) {
                    const std::size_t e = scoped.find(':', s);
                    const std::string part = scoped.substr(s, e == std::string::npos ? std::string::npos : e - s);
                    if (!part.empty()) up += (up.empty() ? "" : ".") + part;
                    if (e == std::string::npos) break;
                    s = e + 1;
                }
                scoped = up;
            }
            std::string dictPart, key = scoped;
            {
                std::size_t i = scoped.rfind('/');
                if (i == std::string::npos) i = scoped.rfind('.');
                if (i != std::string::npos) {
                    dictPart = scoped.substr(0, i);
                    key = scoped.substr(i + 1);
                }
            }
            if (setValue || addValue || remove) refuseEval(file);
            if (scoped.rfind("functions", 0) == 0 || scoped.rfind("/functions", 0) == 0 ||
                scoped.rfind(":functions", 0) == 0)
                refuseUnexpanded();
            if (setValue || addValue) {
                const bool overwrite = setValue.has_value();
                setEntry(dict, dictPart, key, overwrite ? *setValue : *addValue, overwrite);
                changed = true;
                if (io::foundationDialect()) {
                    // OpenFOAM 13 prints the new entry of a -set ("New
                    // entry " and the entry, then endl), nothing for -add.
                    if (overwrite)
                        if (const io::Entry* e = searchScoped(dict, scoped, true))
                            std::cout << "New entry " << entryText(*e) << "\n";
                } else if (const io::Entry* e = searchScoped(dict, scoped, true)) {
                    std::cout << entryText(*e);
                }
            } else if (remove) {
                io::Dictionary& d = lookupScopedDict(dict, dictPart);
                d.remove(key);
                changed = true;
            } else {
                if (diffDict) {
                    io::Dictionary& d1 = lookupScopedDict(dict, dictPart);
                    io::Dictionary& d2 = lookupScopedDict(*diffDict, dictPart);
                    io::Entry* e1 = d1.findEntry(key, false, true);
                    const io::Entry* e2 = d2.findEntry(key, false, true);
                    if (e1 && e2) {
                        if (entryText(*e1) == entryText(*e2))
                            d1.remove(key);
                        else if (e1->isDict() && e2->isDict())
                            removeDict(e1->dict(), e2->dict());
                    }
                }
                const io::Entry* e = searchScoped(dict, scoped, true);
                if (!e) {
                    std::cerr << "--> VelaCFD FATAL ERROR (vela foamDictionary):\nCannot find entry " << scoped << "\n";
                    return 1;
                }
                if (keywords) {
                    if (e->isDict())
                        for (const io::Entry* k : e->dict().entries()) std::cout << keyword(*k) << "\n";
                } else if (value) {
                    if (e->isDict())
                        std::cout << dictBlock(e->dict());
                    else
                        std::cout << tokens(e->stream()) << "\n";
                } else {
                    std::cout << entryText(*e);
                }
            }
        } else if (keywords) {
            for (const io::Entry* e : dict.entries()) std::cout << keyword(*e) << "\n";
        } else if (diffDict) {
            refuseEval(file);
            removeDict(dict, *diffDict);
            std::string s;
            writeEntries(s, dict, 0, true);
            std::cout << s;
        } else if (!outputFile) {
            refuseEval(file);
            std::string s;
            writeEntries(s, dict, 0, true);
            std::cout << s;
        }

        if (changed && gBareList) {
            // OpenFOAM's layout of a one-entry list file: the header, then
            // "N // entry0", the list's dictionaries indented by 4.
            std::string s = banner();
            if (const io::Entry* h = dict.findEntry("FoamFile", false, false)) writeEntry(s, *h, 0);
            s += divider() + "\n\n";
            const io::Entry* e = dict.findEntry("entry0", false, false);
            s += std::to_string(e->dict().entries().size()) + " // entry0\n(\n";
            writeEntries(s, e->dict(), 1, false);
            s += ")\n";
            s += io::fileFooter();
            io::writeFileContents(outFile, s, false);
        } else if (changed && io::isFoundationCase(fs::current_path().string()) &&
                   dict.findEntry("FoamFile", false, false)) {
            // OpenFOAM 13 writes the header, then the divider (v1912 writes
            // the divider first: FoamFile is one of the dictionary's entries).
            std::string s = banner();
            io::Dictionary body = dict;
            const io::Entry& header = *dict.findEntry("FoamFile", false, false);
            if (outputFile && io::foundationVersion() >= 14 && header.isDict()) {
                // OpenFOAM 14 -output writes a new header: the object is the
                // output file's name, keywords padded to 12.
                s += "FoamFile\n{\n";
                for (const io::Entry* e : header.dict().entries()) {
                    std::string k = e->keyword(), v = e->isDict() ? "" : tokens(e->stream());
                    if (k == "object") v = fs::path(outFile).filename().string();
                    s += "    " + k + std::string(k.size() < 12 ? 12 - k.size() : 1, ' ') + v + ";\n";
                }
                s += "}\n";
            } else {
                writeEntry(s, header, 0);
            }
            s += divider() + "\n";
            body.remove("FoamFile");
            writeEntries(s, body, 0, true);
            s += io::fileFooter();
            io::writeFileContents(outFile, s, false);
        } else if (changed) {
            std::string s = banner() + divider();
            writeEntries(s, dict, 0, true);
            s += io::fileFooter();
            io::writeFileContents(outFile, s, false);
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamDictionary):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

// ---------------------------------------------------------------------------
// foamMergeCase / foamUnMergeCase (OpenFOAM Foundation tutorial scripts)
// ---------------------------------------------------------------------------

namespace {

constexpr const char* kManifest = ".foamMergeCase";

// What a case copy leaves out: scripts, documentation, results.
bool skippedInCopy(const fs::path& rel) {
    const std::string top = rel.begin()->string();
    if (top.rfind("All", 0) == 0 || top.rfind("README", 0) == 0 || top.rfind("log.", 0) == 0) return true;
    if (top.rfind("processor", 0) == 0 || top == "postProcessing" || top == "dynamicCode" || top == "VTK" ||
        top == kManifest)
        return true;
    if (rel.begin() == std::prev(rel.end())) return false;  // a top-level file
    // Time directories other than 0
    char* end = nullptr;
    const double t = std::strtod(top.c_str(), &end);
    return end && *end == '\0' && !top.empty() && t != 0;
}

bool isVariantFile(const fs::path& p) { return p.extension() == ".orig"; }

// Merges the entries of `variant` into `target` as foamMergeCase does: a
// sub-dictionary (the FoamFile header too) is merged into the one of the
// same name, any other entry replaces the target's, and `~name` removes the
// target's entry name.
void mergeVariant(io::Dictionary& target, const io::Dictionary& variant) {
    for (const io::Entry* e : variant.entries()) {
        const std::string& k = e->keyword();
        if (!k.empty() && k[0] == '~') {
            target.remove(k.substr(1));
            continue;
        }
        if (e->isDict()) {
            if (io::Entry* t = target.findEntry(k, false, false); t && t->isDict()) {
                mergeVariant(t->dict(), e->dict());
                continue;
            }
            auto copy = std::make_unique<io::Entry>(k, e->isPattern(), std::make_unique<io::Dictionary>(e->dict()));
            copy->setQuoted(e->quoted());
            target.add(std::move(copy), io::Dictionary::MergeMode::Overwrite);
            continue;
        }
        auto copy = std::make_unique<io::Entry>(k, e->isPattern(), e->stream());
        copy->setQuoted(e->quoted());
        target.add(std::move(copy), io::Dictionary::MergeMode::Overwrite);
    }
}

void writeMerged(const std::string& file, const io::Dictionary& dict) {
    std::string s = banner();
    io::Dictionary body = dict;
    if (const io::Entry* h = dict.findEntry("FoamFile", false, false)) {
        writeEntry(s, *h, 0);
        body.remove("FoamFile");
    }
    s += divider() + "\n";
    writeEntries(s, body, 0, true);
    s += io::fileFooter();
    io::writeFileContents(file, s, false);
}

// Files of a case directory (relative paths) that a merge copies.
std::vector<fs::path> caseFiles(const fs::path& dir) {
    std::vector<fs::path> out;
    for (auto it = fs::recursive_directory_iterator(dir); it != fs::recursive_directory_iterator(); ++it) {
        const fs::path rel = fs::relative(it->path(), dir);
        if (skippedInCopy(rel)) {
            if (it->is_directory()) it.disable_recursion_pending();
            continue;
        }
        if (it->is_regular_file()) out.push_back(rel);
    }
    std::sort(out.begin(), out.end());
    return out;
}

int mergeUsage(const char* tool, bool undo) {
    std::cout << "Usage: vela " << tool << " <source case> [<variant case> ...]\n"
              << (undo ? "Reverses foamMergeCase with the same arguments: removes the files it wrote.\n"
                       : "Copies the source case into this directory and merges the differences of each variant case,\n"
                         "then of this case, into it: a file <name>.orig holds entries that change <name>\n"
                         "(sub-dictionaries are merged, other entries replaced, ~<entry> removes one); other files\n"
                         "of a variant case are copied. The files written are listed in .foamMergeCase.\n");
    return 0;
}

}  // namespace

int runFoamMergeCase(const std::vector<std::string>& args) {
    std::vector<fs::path> dirs;
    for (const std::string& a : args) {
        if (a == "-help" || a == "-h") return mergeUsage("foamMergeCase", false);
        if (!a.empty() && a[0] == '-') {
            std::cerr << "--> VelaCFD FATAL ERROR (vela foamMergeCase):\nunknown option " << a << "\n";
            return 1;
        }
        dirs.emplace_back(a);
    }
    try {
        if (dirs.empty()) throw std::runtime_error("no source case given");
        for (const fs::path& d : dirs)
            if (!fs::is_directory(d)) throw std::runtime_error("no case directory " + d.string());
        const fs::path here = fs::current_path();
        // This case's own files: never overwritten, its .orig files merged last.
        std::vector<fs::path> own = caseFiles(here);
        auto isOwn = [&own](const fs::path& rel) { return std::binary_search(own.begin(), own.end(), rel); };
        std::vector<std::string> written;
        auto record = [&written](const fs::path& rel) {
            if (std::find(written.begin(), written.end(), rel.generic_string()) == written.end())
                written.push_back(rel.generic_string());
        };
        auto copyFile = [&](const fs::path& from, const fs::path& rel) {
            fs::create_directories((here / rel).parent_path());
            fs::copy_file(from, here / rel, fs::copy_options::overwrite_existing);
            record(rel);
        };
        // A variant case: its .orig files merged, its other files copied.
        auto applyVariant = [&](const fs::path& dir, const std::vector<fs::path>& files, bool ownCase) {
            for (const fs::path& rel : files) {
                if (!isVariantFile(rel)) {
                    if (!ownCase && !isOwn(rel)) copyFile(dir / rel, rel);
                    continue;
                }
                fs::path target = rel;
                target.replace_extension();
                if (isOwn(target)) continue;
                if (!fs::exists(here / target)) {
                    // Nothing to change: a file the case's scripts set up
                    // (kept as <name>.orig)
                    if (!ownCase && !isOwn(rel)) copyFile(dir / rel, rel);
                    continue;
                }
                io::Dictionary merged = readWithHeader((here / target).string());
                const io::Dictionary diff = readWithHeader((dir / rel).string());
                mergeVariant(merged, diff);
                writeMerged((here / target).string(), merged);
                record(target);
            }
        };
        // The source case, copied (without this case's own files); its
        // <name>.orig files (fields set up by its scripts) become <name>.
        const std::vector<fs::path> source = caseFiles(dirs[0]);
        for (const fs::path& rel : source) {
            fs::path target = rel;
            if (isVariantFile(rel)) {
                target.replace_extension();
                if (std::binary_search(source.begin(), source.end(), target)) continue;
            }
            if (!isOwn(target)) copyFile(dirs[0] / rel, target);
        }
        for (std::size_t i = 1; i < dirs.size(); ++i) applyVariant(dirs[i], caseFiles(dirs[i]), false);
        applyVariant(here, own, true);
        std::string list;
        for (const std::string& w : written) list += w + "\n";
        io::writeFileContents((here / kManifest).string(), list, false);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamMergeCase):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

int runFoamUnMergeCase(const std::vector<std::string>& args) {
    for (const std::string& a : args)
        if (a == "-help" || a == "-h") return mergeUsage("foamUnMergeCase", true);
    try {
        const fs::path here = fs::current_path();
        if (!fs::exists(here / kManifest)) return 0;  // nothing merged
        std::istringstream in(io::readFileContents((here / kManifest).string()));
        for (std::string rel; std::getline(in, rel);) {
            if (rel.empty()) continue;
            fs::path p = here / rel;
            fs::remove(p);
            // Directories the merge made and left empty
            for (p = p.parent_path(); p != here && fs::is_directory(p) && fs::is_empty(p); p = p.parent_path())
                fs::remove(p);
        }
        fs::remove(here / kManifest);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamUnMergeCase):\n" << e.what() << "\n";
        return 1;
    }
}

}  // namespace vela::utilities
