// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Lexer for OpenFOAM-format case files (ASCII and binary).
#pragma once

#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "vela/io/token.hpp"

namespace vela::io {

// Thrown for any malformed or unsupported input. what() includes file:line.
class ParseError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Stream format from the FoamFile header ("format" and "arch" entries).
struct StreamFormat {
    bool binary = false;
    int labelBytes = 4;   // label=32 / label=64
    int scalarBytes = 8;  // scalar=32 / scalar=64

    // Parse an arch string such as "LSB;label=32;scalar=64".
    // Throws ParseError for big-endian ("MSB") data.
    void applyArch(const std::string& arch);
};

// Scalars read as OpenFOAM 13 reads them (strtod, correctly rounded)
// instead of v1912's strtold rounded again to double. Set with the
// Foundation dialect.
void setStrtodScalars(bool on);
// Directive text the lexer gives an inline ${{ expr }} (the expression
// follows the prefix).
inline constexpr const char* kInlineEvalPrefix = "${{";

class Lexer {
public:
    Lexer(std::string content, std::string sourceName);

    const std::string& sourceName() const { return source_; }
    int line() const { return line_; }

    const StreamFormat& format() const { return format_; }
    void setFormat(const StreamFormat& f) { format_ = f; }

    // When true (the default), `List<T> N (...)` with numeric T is read into a
    // single Compound token.
    void setReadCompounds(bool on) { readCompounds_ = on; }

    // Read the next token. Returns false at end of input.
    bool next(Token& tok);
    // Return a token to the stream (LIFO).
    void putBack(Token tok) { pushback_.push_back(std::move(tok)); }
    // Raw text up to the end of the line (or an unbalanced '}' or ';').
    std::string readRestOfLine();
    // The raw text up to the end of the line (the new line not read).
    std::string readLine();
    // Raw text of a "{ ... }" group (braces balanced, comments kept out),
    // after skipping whitespace; the braces themselves are not returned.
    std::string readRawBraced();
    // Next character after whitespace and comments (0 at the end).
    char peekChar();
    // True if only whitespace/comments remain.
    bool atEnd();

    // ---- Fast list readers used for polyMesh files and List<T> compounds ----
    //
    // Each handles "N (a b c ...)", "N {v}" and "(a b ...)" (ASCII only for the
    // last form), and contiguous binary blocks when format().binary is set.

    // Plain list of labels.
    std::vector<std::int64_t> readLabelList();
    // List of nComponents-tuples of scalars: "N ((x y z) (x y z))" for
    // nComponents > 1, or "N (a b c)" for nComponents == 1.
    std::vector<double> readScalarList(int nComponents);
    // OpenFOAM `faceList` ("N ( 4(a b c d) 3(e f g) ... )") as CSR arrays.
    void readFaceList(std::vector<std::int64_t>& offsets, std::vector<std::int64_t>& vertices);

    [[noreturn]] void error(const std::string& msg) const;

private:
    void skipWhitespaceAndComments();
    bool lexNumberOrWord(Token& tok);
    void lexWord(Token& tok, std::size_t start);
    void lexString(Token& tok);
    void lexVariable(Token& tok);
    void lexDirective(Token& tok);
    bool tryReadCompound(Token& tok);
    bool readBinaryPointConstraints(Token& tok);

    // Low-level helpers for the fast list readers
    std::int64_t readListSize();  // expects a Label token
    char expectOpen();            // returns '(' or '{'
    void expectPunct(char c);
    double readAsciiScalar();
    std::int64_t readAsciiLabel();
    void readBinaryScalars(double* out, std::size_t n);
    void readBinaryLabels(std::int64_t* out, std::size_t n);

    std::string buf_;
    std::string source_;
    std::size_t pos_ = 0;
    int line_ = 1;
    StreamFormat format_;
    bool readCompounds_ = true;
    std::vector<Token> pushback_;
};

// Number of scalar components for an OpenFOAM primitive type name, or 0 if
// the type is not numeric. "label" and "bool" return 1.
int componentCount(std::string_view typeName);

}  // namespace vela::io
