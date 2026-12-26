// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// In-memory representation of an OpenFOAM-format dictionary.
//
// A Dictionary is an ordered list of entries. Each entry has a keyword and is
// either a sub-dictionary or a primitive entry (a token list such as
// `uniform (0 0 0)`). Quoted keywords containing regex characters, e.g.
// `"(U|k|epsilon)Final"` or `".*"`, are patterns: lookups try exact keywords
// first, then patterns from the most recently added backwards, as OpenFOAM
// does.
#pragma once

#include <iosfwd>
#include <memory>
#include <regex>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "vela/io/token.hpp"
#include "vela/io/values.hpp"

namespace vela::io {

class Dictionary;

class Entry {
public:
    Entry(std::string keyword, bool pattern, TokenList tokens);
    Entry(std::string keyword, bool pattern, std::unique_ptr<Dictionary> dict);
    ~Entry();

    const std::string& keyword() const { return keyword_; }
    bool isPattern() const { return pattern_ != nullptr; }
    bool matches(std::string_view key) const;

    bool isDict() const { return dict_ != nullptr; }
    bool isStream() const { return dict_ == nullptr; }

    // Throws ParseError if the entry is not of the requested kind.
    const Dictionary& dict() const;
    Dictionary& dict();
    const TokenList& stream() const;
    TokenList& stream();

    // Line the entry was defined on (0 if unknown).
    int line() const { return line_; }
    void setLine(int l) { line_ = l; }

    // Whether any code looked the entry up (findEntry, get, subDict, a
    // $variable, ...). Copies of a dictionary share these flags with the
    // original, so reading a copy marks the entry in the file it came from.
    // Used to report keywords that nothing read (see vela/io/notices.hpp).
    bool used() const { return *used_ != 0; }
    void markUsed() const { *used_ = 2; }
    // Only merged elsewhere by a "$name;" entry, never looked up itself:
    // its unread children are reported at the level the entry itself
    // would get (the copies carry the real reads back through the flags).
    bool referencedOnly() const { return *used_ == 1; }
    void markReferenced() const {
        if (*used_ == 0) *used_ = 1;
    }
    // Undo a lookup made only to resolve a "$name;" entry.
    void restoreReferenced(bool wasUsed) const {
        if (!wasUsed) *used_ = 1;
    }

    // Whether the keyword was written in quotes (OpenFOAM writes such
    // keywords back quoted, regular expression or not).
    bool quoted() const { return quoted_ || isPattern(); }
    void setQuoted(bool q) { quoted_ = q; }

    // Whether an #include directive of the file brought the entry in
    // (unread such entries are usually variable sets for the file).
    bool included() const { return included_; }
    void setIncluded(bool i) { included_ = i; }

private:
    friend class Dictionary;
    std::string keyword_;
    std::shared_ptr<const std::regex> pattern_;
    TokenList tokens_;
    std::unique_ptr<Dictionary> dict_;
    int line_ = 0;
    bool quoted_ = false;
    bool included_ = false;
    std::shared_ptr<unsigned char> used_ = std::make_shared<unsigned char>(0);
};

class Dictionary {
public:
    Dictionary() = default;
    explicit Dictionary(std::string name) : name_(std::move(name)) {}
    Dictionary(const Dictionary& other);
    Dictionary(Dictionary&& other) noexcept;
    Dictionary& operator=(const Dictionary& other);
    Dictionary& operator=(Dictionary&& other) noexcept;
    ~Dictionary();

    // Keyword of this dictionary within its parent ("" for a top-level one).
    const std::string& name() const { return name_; }
    void setName(std::string n) { name_ = std::move(n); }
    // Scoped path such as "boundaryField/inlet" (for messages).
    std::string path() const;
    // File the dictionary was read from (inherited from the parent if unset).
    const std::string& sourceName() const;
    void setSourceName(std::string s) { source_ = std::move(s); }

    const Dictionary* parent() const { return parent_; }
    const Dictionary& topDict() const;

    std::size_t size() const { return entries_.size(); }
    bool empty() const { return entries_.empty(); }
    std::vector<std::string> keys() const;
    // Entries in definition order.
    std::vector<const Entry*> entries() const;

    // ---- lookup -------------------------------------------------------------
    //
    // `findEntry` searches this dictionary only (exact keyword, then patterns
    // when `patterns` is true). With `recursive`, parent dictionaries are
    // searched too.
    const Entry* findEntry(std::string_view key, bool recursive = false, bool patterns = true, bool mark = true) const;
    Entry* findEntry(std::string_view key, bool recursive = false, bool patterns = true);

    // Scoped lookup used for $variables. Supports both OpenFOAM spellings:
    //   "a"         this dictionary, then parents
    //   "a.b"/"a/b" sub-entry b of a
    //   ":a" "^a" "!a" "/a"   from the top-level dictionary
    //   "..a" "../a"          from the parent dictionary
    // `patterns`: also match regex keywords (OpenFOAM does for "$name;"
    // entries, not for variables inside values).
    // mark = false: a "$name;" merge, which marks the entry referenced only.
    const Entry* findScoped(std::string_view key, bool patterns = true, bool mark = true) const;

    bool found(std::string_view key, bool recursive = false) const { return findEntry(key, recursive) != nullptr; }
    bool isDict(std::string_view key) const;

    const Dictionary* findDict(std::string_view key) const;
    Dictionary* findDict(std::string_view key);
    const Dictionary& subDict(std::string_view key) const;
    Dictionary& subDict(std::string_view key);
    // Returns the sub-dictionary, creating an empty one if absent.
    Dictionary& subDictOrAdd(std::string_view key);

    const TokenList& lookupStream(std::string_view key) const;

    template <class T>
    T get(std::string_view key) const {
        TokenStream ts(lookupStream(key), contextFor(key));
        T value{};
        readValue(ts, value);
        ts.expectEnd();
        return value;
    }

    // Returns `deflt` if the keyword is absent, and records a "defaulted"
    // notice for dictionaries read from a case file.
    template <class T>
    T getOrDefault(std::string_view key, const T& deflt) const {
        const Entry* e = findEntry(key);
        if (!e) {
            noteDefault(key, deflt);
            return deflt;
        }
        return get<T>(key);
    }

    // Like get(), but returns false (leaving `value` untouched) if missing.
    template <class T>
    bool readIfPresent(std::string_view key, T& value) const {
        if (!findEntry(key)) return false;
        value = get<T>(key);
        return true;
    }

    // ---- modification -------------------------------------------------------

    enum class MergeMode { Merge, Overwrite, Protect, Error };

    // Add a primitive entry. Replaces an existing entry with the same keyword
    // (or keeps it, for Protect).
    Entry& set(std::string keyword, TokenList tokens);
    // Convenience: parse `value` as case-file text, e.g. set("nu", "1e-05").
    Entry& setText(std::string keyword, std::string_view value);
    // Add/replace a sub-dictionary. In Merge mode an existing sub-dictionary
    // is merged recursively.
    Entry& set(std::string keyword, Dictionary dict, MergeMode mode = MergeMode::Overwrite);

    // Add an entry with OpenFOAM duplicate-keyword semantics.
    Entry& add(std::unique_ptr<Entry> entry, MergeMode mode);

    bool remove(std::string_view keyword);
    // Recursively merge entries of `other` into this dictionary.
    void merge(const Dictionary& other, MergeMode mode = MergeMode::Merge);
    void clear();

    // ---- output -------------------------------------------------------------

    // Write the entries (not enclosing braces) in OpenFOAM layout.
    void write(std::ostream& os, int indent = 0) const;
    std::string toString() const;

    // Records a "defaulted" notice (vela/io/notices.hpp) for `key` if this
    // dictionary came from a file.
    void noteDefault(std::string_view key, const std::string& value) const;
    template <class T>
    void noteDefault(std::string_view key, const T& value) const {
        if (sourceName().empty()) return;
        std::ostringstream os;
        os << std::boolalpha << value;
        noteDefault(key, os.str());
    }

private:
    std::string contextFor(std::string_view key) const;
    // findEntry without OpenFOAM 14's "<type>Coeffs" -> "<type>" fallback.
    const Entry* findEntryExact(std::string_view key, bool recursive, bool patterns, bool mark) const;
    void reindex();
    void adopt(Entry& e);

    std::string name_;
    std::string source_;
    const Dictionary* parent_ = nullptr;
    std::vector<std::unique_ptr<Entry>> entries_;
    std::unordered_map<std::string, std::size_t> index_;
    std::vector<std::size_t> patternIdx_;
};

// Marks an entry and, for a sub-dictionary, everything in it as read (a
// part of a dictionary that another reader handles).
inline void markAllUsed(const Entry& e) {
    e.markUsed();
    if (e.isDict())
        for (const Entry* c : e.dict().entries()) markAllUsed(*c);
}

// Whether a (quoted) keyword should be treated as a regular expression.
bool looksLikePattern(std::string_view key);
// An OpenFOAM regular expression (wordRe): ECMAScript, with a leading (?i)
// for a case-insensitive match.
std::regex foamRegex(const std::string& pattern);
// OpenFOAM 14: model coefficients may be in a sub-dictionary named by the
// model's type instead of "<type>Coeffs": with this set (OpenFOAM 14
// cases), looking up an absent "<type>Coeffs" finds a "<type>"
// sub-dictionary.
void setTypeDictFallback(bool on);

// Write a single primitive entry "keyword   value;" with OpenFOAM alignment.
void writeEntry(std::ostream& os, int indent, const std::string& keyword, const std::string& value);

}  // namespace vela::io
