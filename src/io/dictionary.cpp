// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/dictionary.hpp"

#include <algorithm>
#include <ostream>
#include <sstream>

#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::io {

bool looksLikePattern(std::string_view key) { return key.find_first_of(".*+?[](){}|^$\\") != std::string_view::npos; }

std::regex foamRegex(const std::string& pattern) {
    if (pattern.rfind("(?i)", 0) == 0) return std::regex(pattern.substr(4), std::regex::ECMAScript | std::regex::icase);
    return std::regex(pattern);
}

// ---- Entry ----------------------------------------------------------------------

namespace {
std::shared_ptr<const std::regex> compilePattern(const std::string& key) {
    try {
        // OpenFOAM's regExp accepts a leading (?i) for a case-insensitive
        // match; std::regex has no inline flags.
        auto flags = std::regex::ECMAScript | std::regex::optimize;
        if (key.rfind("(?i)", 0) == 0)
            return std::make_shared<const std::regex>(key.substr(4), flags | std::regex::icase);
        return std::make_shared<const std::regex>(key, flags);
    } catch (const std::regex_error& e) {
        throw ParseError("invalid regular expression keyword \"" + key + "\": " + e.what());
    }
}
}  // namespace

Entry::Entry(std::string keyword, bool pattern, TokenList tokens)
    : keyword_(std::move(keyword)), tokens_(std::move(tokens)) {
    if (pattern) pattern_ = compilePattern(keyword_);
}

Entry::Entry(std::string keyword, bool pattern, std::unique_ptr<Dictionary> dict)
    : keyword_(std::move(keyword)), dict_(std::move(dict)) {
    if (pattern) pattern_ = compilePattern(keyword_);
    if (dict_) dict_->setName(keyword_);
}

Entry::~Entry() = default;

bool Entry::matches(std::string_view key) const {
    if (!pattern_) return key == keyword_;
    return std::regex_match(key.begin(), key.end(), *pattern_);
}

const Dictionary& Entry::dict() const {
    if (!dict_) throw ParseError("entry '" + keyword_ + "' is not a dictionary");
    return *dict_;
}
Dictionary& Entry::dict() {
    if (!dict_) throw ParseError("entry '" + keyword_ + "' is not a dictionary");
    return *dict_;
}
const TokenList& Entry::stream() const {
    if (dict_) throw ParseError("entry '" + keyword_ + "' is a dictionary, not a value");
    return tokens_;
}
TokenList& Entry::stream() {
    if (dict_) throw ParseError("entry '" + keyword_ + "' is a dictionary, not a value");
    return tokens_;
}

// ---- Dictionary: construction ------------------------------------------------------

Dictionary::~Dictionary() = default;

Dictionary::Dictionary(const Dictionary& other) : name_(other.name_), source_(other.sourceName()), parent_(nullptr) {
    entries_.reserve(other.entries_.size());
    for (const auto& e : other.entries_) {
        std::unique_ptr<Entry> copy;
        if (e->isDict()) {
            copy = std::make_unique<Entry>(e->keyword_, false, std::make_unique<Dictionary>(*e->dict_));
        } else {
            copy = std::make_unique<Entry>(e->keyword_, false, e->tokens_);
        }
        copy->pattern_ = e->pattern_;
        copy->line_ = e->line_;
        copy->quoted_ = e->quoted_;
        copy->included_ = e->included_;
        copy->used_ = e->used_;
        adopt(*copy);
        entries_.push_back(std::move(copy));
    }
    reindex();
}

Dictionary::Dictionary(Dictionary&& other) noexcept
    : name_(std::move(other.name_)),
      source_(std::move(other.source_)),
      parent_(nullptr),
      entries_(std::move(other.entries_)),
      index_(std::move(other.index_)),
      patternIdx_(std::move(other.patternIdx_)) {
    for (auto& e : entries_) adopt(*e);
}

Dictionary& Dictionary::operator=(const Dictionary& other) {
    if (this != &other) {
        const Dictionary* keepParent = parent_;
        Dictionary tmp(other);
        *this = std::move(tmp);
        parent_ = keepParent;
    }
    return *this;
}

Dictionary& Dictionary::operator=(Dictionary&& other) noexcept {
    if (this != &other) {
        name_ = std::move(other.name_);
        source_ = std::move(other.source_);
        entries_ = std::move(other.entries_);
        index_ = std::move(other.index_);
        patternIdx_ = std::move(other.patternIdx_);
        for (auto& e : entries_) adopt(*e);
    }
    return *this;
}

void Dictionary::adopt(Entry& e) {
    if (e.dict_) {
        e.dict_->parent_ = this;
        e.dict_->name_ = e.keyword_;
    }
}

void Dictionary::reindex() {
    index_.clear();
    patternIdx_.clear();
    for (std::size_t i = 0; i < entries_.size(); ++i) {
        if (entries_[i]->isPattern())
            patternIdx_.push_back(i);
        else
            index_[entries_[i]->keyword_] = i;
    }
}

// ---- Dictionary: names ---------------------------------------------------------------

std::string Dictionary::path() const {
    if (!parent_) return name_;
    const std::string p = parent_->path();
    return p.empty() ? name_ : p + "/" + name_;
}

const std::string& Dictionary::sourceName() const {
    if (source_.empty() && parent_) return parent_->sourceName();
    return source_;
}

const Dictionary& Dictionary::topDict() const {
    const Dictionary* d = this;
    while (d->parent_) d = d->parent_;
    return *d;
}

std::vector<std::string> Dictionary::keys() const {
    std::vector<std::string> k;
    k.reserve(entries_.size());
    for (const auto& e : entries_) k.push_back(e->keyword_);
    return k;
}

std::vector<const Entry*> Dictionary::entries() const {
    std::vector<const Entry*> v;
    v.reserve(entries_.size());
    for (const auto& e : entries_) v.push_back(e.get());
    return v;
}

std::string Dictionary::contextFor(std::string_view key) const {
    std::string ctx = sourceName();
    const std::string p = path();
    if (!ctx.empty()) ctx += ": ";
    ctx += p.empty() ? std::string(key) : p + "/" + std::string(key);
    return ctx;
}

void Dictionary::noteDefault(std::string_view key, const std::string& value) const {
    if (sourceName().empty()) return;
    const std::string p = path();
    notices().defaulted(sourceName(), p.empty() ? std::string(key) : p + "/" + std::string(key), value);
}

// ---- Dictionary: lookup ---------------------------------------------------------------

namespace {
bool& typeDictFallbackFlag() {
    static bool on = false;
    return on;
}
constexpr std::string_view kCoeffs = "Coeffs";
}  // namespace

void setTypeDictFallback(bool on) { typeDictFallbackFlag() = on; }

const Entry* Dictionary::findEntry(std::string_view key, bool recursive, bool patterns, bool mark) const {
    if (const Entry* e = findEntryExact(key, recursive, patterns, mark)) return e;
    // OpenFOAM 14's dictionary::typeDict: a model's coefficients are the
    // sub-dictionary named by its type, or by its type with "Coeffs".
    if (typeDictFallbackFlag() && key.size() > kCoeffs.size() && key.substr(key.size() - kCoeffs.size()) == kCoeffs) {
        const Entry* t = findEntryExact(key.substr(0, key.size() - kCoeffs.size()), recursive, true, mark);
        if (t && t->isDict()) return t;
    }
    return nullptr;
}

const Entry* Dictionary::findEntryExact(std::string_view key, bool recursive, bool patterns, bool mark) const {
    for (const Dictionary* d = this; d; d = recursive ? d->parent_ : nullptr) {
        auto it = d->index_.find(std::string(key));
        if (it != d->index_.end()) {
            const Entry* e = d->entries_[it->second].get();
            mark ? e->markUsed() : e->markReferenced();
            return e;
        }
        // OpenFOAM hashes a regex keyword by its text too, so a lookup of
        // exactly that text finds it before any pattern is tried
        // ("snGrad(p)" 0.5; is found by snGrad(p), which the regex itself
        // does not match).
        for (std::size_t i : d->patternIdx_) {
            const Entry* e = d->entries_[i].get();
            if (e->keyword() == key) {
                mark ? e->markUsed() : e->markReferenced();
                return e;
            }
        }
        if (patterns) {
            for (auto r = d->patternIdx_.rbegin(); r != d->patternIdx_.rend(); ++r) {
                const Entry* e = d->entries_[*r].get();
                if (e->matches(key)) {
                    mark ? e->markUsed() : e->markReferenced();
                    return e;
                }
            }
        }
    }
    return nullptr;
}

Entry* Dictionary::findEntry(std::string_view key, bool recursive, bool patterns) {
    return const_cast<Entry*>(static_cast<const Dictionary*>(this)->findEntry(key, recursive, patterns));
}

const Entry* Dictionary::findScoped(std::string_view key, bool patterns, bool mark) const {
    if (key.empty()) return nullptr;

    // Like OpenFOAM, a "$name;" entry matches regex keywords too, so
    // "(U|k)Final" { $U; } picks up a "(U|k)" entry; variables inside values
    // match literal keywords only (patterns = false).
    if (key.find_first_of(":^!/.") == std::string_view::npos) return findEntry(key, true, patterns, mark);
    // Keywords may legitimately contain '.' (e.g. "0.5"): try the whole key.
    if (const Entry* e = findEntry(key, true, false, mark)) return e;

    const Dictionary* d = this;
    std::string_view rest = key;
    bool first = true;

    // Top-level anchors.
    if (rest[0] == ':' || rest[0] == '^' || rest[0] == '!' || rest[0] == '/') {
        d = &topDict();
        rest.remove_prefix(1);
        first = false;
    }
    // Parent anchors. Foundation: "../" per level ("$../../a"). ESI: n dots
    // go up n - 1 levels ("$..a" parent, "$....a" three levels up).
    while (!rest.empty() && rest[0] == '.') {
        std::size_t n = 0;
        while (n < rest.size() && rest[n] == '.') ++n;
        const bool slashed = n == 2 && rest.size() > 2 && rest[2] == '/';
        for (std::size_t k = 0; k + 1 < n; ++k) {
            if (!d->parent_) return nullptr;
            d = d->parent_;
        }
        rest.remove_prefix(slashed ? 3 : n);
        first = false;
        if (!slashed) break;
    }

    while (!rest.empty()) {
        const std::size_t sep = rest.find_first_of("./");
        const std::string_view head = rest.substr(0, sep);
        const bool last = sep == std::string_view::npos;
        const Entry* e = d->findEntry(head, first, patterns, mark || !last);
        first = false;
        if (!e) return nullptr;
        if (last) return e;
        rest.remove_prefix(sep + 1);
        if (!e->isDict()) return nullptr;
        d = &e->dict();
    }
    return nullptr;
}

bool Dictionary::isDict(std::string_view key) const {
    const Entry* e = findEntry(key);
    return e && e->isDict();
}

const Dictionary* Dictionary::findDict(std::string_view key) const {
    const Entry* e = findEntry(key);
    return e && e->isDict() ? &e->dict() : nullptr;
}

Dictionary* Dictionary::findDict(std::string_view key) {
    Entry* e = findEntry(key);
    return e && e->isDict() ? &e->dict() : nullptr;
}

const Dictionary& Dictionary::subDict(std::string_view key) const {
    const Entry* e = findEntry(key);
    if (!e) throw ParseError(contextFor(key) + ": sub-dictionary not found");
    if (!e->isDict()) throw ParseError(contextFor(key) + ": entry is not a dictionary");
    return e->dict();
}

Dictionary& Dictionary::subDict(std::string_view key) {
    return const_cast<Dictionary&>(static_cast<const Dictionary*>(this)->subDict(key));
}

Dictionary& Dictionary::subDictOrAdd(std::string_view key) {
    if (Dictionary* d = findDict(key)) return *d;
    return set(std::string(key), Dictionary()).dict();
}

const TokenList& Dictionary::lookupStream(std::string_view key) const {
    const Entry* e = findEntry(key);
    if (!e) throw ParseError(contextFor(key) + ": keyword not found");
    if (e->isDict()) throw ParseError(contextFor(key) + ": expected a value, found a dictionary");
    return e->stream();
}

// ---- Dictionary: modification ----------------------------------------------------------

Entry& Dictionary::add(std::unique_ptr<Entry> entry, MergeMode mode) {
    const std::string& key = entry->keyword_;
    std::size_t existing = entries_.size();
    if (entry->isPattern()) {
        for (std::size_t i : patternIdx_)
            if (entries_[i]->keyword_ == key) existing = i;
    } else {
        auto it = index_.find(key);
        if (it != index_.end()) existing = it->second;
    }

    if (existing < entries_.size()) {
        Entry& old = *entries_[existing];
        switch (mode) {
            case MergeMode::Protect:
                return old;
            case MergeMode::Error:
                throw ParseError(contextFor(key) + ": duplicate keyword");
            case MergeMode::Merge:
                if (old.isDict() && entry->isDict()) {
                    old.dict_->merge(*entry->dict_, MergeMode::Merge);
                    return old;
                }
                [[fallthrough]];
            case MergeMode::Overwrite:
                // An entry copied in by a $variable (sharing its source's
                // used flag) and then overridden: the source was read.
                if (old.used_.use_count() > 1) old.markUsed();
                adopt(*entry);
                entries_[existing] = std::move(entry);
                return *entries_[existing];
        }
    }
    adopt(*entry);
    entries_.push_back(std::move(entry));
    const std::size_t i = entries_.size() - 1;
    if (entries_[i]->isPattern())
        patternIdx_.push_back(i);
    else
        index_[entries_[i]->keyword_] = i;
    return *entries_[i];
}

Entry& Dictionary::set(std::string keyword, TokenList tokens) {
    const bool pat = false;
    return add(std::make_unique<Entry>(std::move(keyword), pat, std::move(tokens)), MergeMode::Overwrite);
}

Entry& Dictionary::setText(std::string keyword, std::string_view value) {
    return set(std::move(keyword), tokenize(value, "<value>"));
}

Entry& Dictionary::set(std::string keyword, Dictionary dict, MergeMode mode) {
    auto d = std::make_unique<Dictionary>(std::move(dict));
    return add(std::make_unique<Entry>(std::move(keyword), false, std::move(d)), mode);
}

bool Dictionary::remove(std::string_view keyword) {
    auto it = std::find_if(entries_.begin(), entries_.end(),
                           [&](const std::unique_ptr<Entry>& e) { return e->keyword_ == keyword; });
    if (it == entries_.end()) return false;
    entries_.erase(it);
    reindex();
    return true;
}

void Dictionary::merge(const Dictionary& other, MergeMode mode) {
    for (const auto& e : other.entries_) {
        std::unique_ptr<Entry> copy;
        if (e->isDict())
            copy = std::make_unique<Entry>(e->keyword_, false, std::make_unique<Dictionary>(*e->dict_));
        else
            copy = std::make_unique<Entry>(e->keyword_, false, e->tokens_);
        copy->pattern_ = e->pattern_;
        copy->line_ = e->line_;
        copy->quoted_ = e->quoted_;
        copy->included_ = e->included_;
        copy->used_ = e->used_;
        add(std::move(copy), mode);
    }
}

void Dictionary::clear() {
    entries_.clear();
    index_.clear();
    patternIdx_.clear();
}

// ---- output -------------------------------------------------------------------------------

namespace {
std::string formatKeyword(const Entry& e) {
    if (e.isPattern()) return "\"" + e.keyword() + "\"";
    return e.keyword();
}
void indentTo(std::ostream& os, int indent) {
    for (int i = 0; i < indent; ++i) os << ' ';
}
}  // namespace

void writeEntry(std::ostream& os, int indent, const std::string& keyword, const std::string& value) {
    indentTo(os, indent);
    os << keyword;
    if (!value.empty()) {
        const int pad = std::max(1, 16 - static_cast<int>(keyword.size()));
        for (int i = 0; i < pad; ++i) os << ' ';
        os << value;
    }
    os << ";\n";
}

void Dictionary::write(std::ostream& os, int indent) const {
    for (const auto& e : entries_) {
        const std::string kw = formatKeyword(*e);
        if (e->isDict()) {
            indentTo(os, indent);
            os << kw << '\n';
            indentTo(os, indent);
            os << "{\n";
            e->dict_->write(os, indent + 4);
            indentTo(os, indent);
            os << "}\n";
        } else {
            writeEntry(os, indent, kw, io::toString(e->tokens_));
        }
    }
}

std::string Dictionary::toString() const {
    std::ostringstream os;
    write(os, 0);
    return os.str();
}

}  // namespace vela::io
