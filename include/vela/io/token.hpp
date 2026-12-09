// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Tokens produced by the OpenFOAM-format lexer.
//
// The case-file format used by OpenFOAM is a whitespace-separated token
// stream (words, strings, numbers, punctuation) organised into dictionaries.
// Large numeric lists such as `nonuniform List<scalar> N (...)` are read in a
// single pass into a CompoundList token so that million-cell fields never go
// through per-value token objects.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace vela::io {

// Numeric list read in one go (`List<scalar> N (...)`, `List<vector> ...`).
// Values are stored component-interleaved: element i, component c is
// data[i * nComponents + c]. Integer lists are stored in `labels`.
struct CompoundList {
    std::string typeName;     // "List<scalar>", "List<vector>", ...
    std::string elementType;  // "scalar", "vector", "label", ...
    int nComponents = 1;
    bool isLabel = false;
    std::vector<double> data;          // when !isLabel
    std::vector<std::int64_t> labels;  // when isLabel

    std::size_t size() const {
        const std::size_t n = isLabel ? labels.size() : data.size();
        return nComponents > 0 ? n / static_cast<std::size_t>(nComponents) : 0;
    }
};

struct Token {
    enum class Type : std::uint8_t {
        Undefined,
        Punctuation,  // ( ) [ ] { } ; , : = + - * /
        Word,         // identifiers, incl. "div(phi,U)" and "List<scalar>"
        String,       // "quoted"
        Variable,     // $name, ${name}, $:a.b  (stored without the '$')
        Directive,    // #include, #remove ... (stored without the '#')
        Verbatim,     // #{ ... #}
        Label,        // integer
        Scalar,       // floating point
        Compound,     // CompoundList
    };

    Type type = Type::Undefined;
    char punct = 0;
    std::string text;  // Word/String/Variable/Directive/Verbatim text
    std::int64_t labelValue = 0;
    double scalarValue = 0.0;
    std::shared_ptr<const CompoundList> compound;
    int line = 0;
    // No whitespace or comment between this token and the previous one
    // (OpenFOAM reads "s^-2]" as one word; foamDictionary writes it so).
    bool glued = false;

    static Token makePunct(char c, int line = 0) {
        Token t;
        t.type = Type::Punctuation;
        t.punct = c;
        t.line = line;
        return t;
    }
    static Token makeWord(std::string s, int line = 0) {
        Token t;
        t.type = Type::Word;
        t.text = std::move(s);
        t.line = line;
        return t;
    }
    static Token makeString(std::string s, int line = 0) {
        Token t;
        t.type = Type::String;
        t.text = std::move(s);
        t.line = line;
        return t;
    }
    static Token makeLabel(std::int64_t v, int line = 0) {
        Token t;
        t.type = Type::Label;
        t.labelValue = v;
        t.line = line;
        return t;
    }
    static Token makeScalar(double v, int line = 0) {
        Token t;
        t.type = Type::Scalar;
        t.scalarValue = v;
        t.line = line;
        return t;
    }

    bool isPunct() const { return type == Type::Punctuation; }
    bool isPunct(char c) const { return type == Type::Punctuation && punct == c; }
    bool isWord() const { return type == Type::Word; }
    bool isWord(const std::string& w) const { return type == Type::Word && text == w; }
    bool isString() const { return type == Type::String; }
    bool isStringOrWord() const { return type == Type::Word || type == Type::String; }
    bool isLabel() const { return type == Type::Label; }
    bool isScalar() const { return type == Type::Scalar; }
    bool isNumber() const { return type == Type::Label || type == Type::Scalar; }
    bool isVariable() const { return type == Type::Variable; }
    bool isDirective() const { return type == Type::Directive; }
    bool isCompound() const { return type == Type::Compound; }

    double number() const { return type == Type::Label ? static_cast<double>(labelValue) : scalarValue; }

    // Text as it would appear in a case file (used by writers and messages).
    std::string toString() const;
};

using TokenList = std::vector<Token>;

// Render a token list on one line, OpenFOAM style: "uniform (0 0 0)".
std::string toString(const TokenList& tokens);

}  // namespace vela::io
