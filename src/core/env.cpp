// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/env.hpp"

#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <stdexcept>

namespace vela::env {
namespace {
[[noreturn]] void refuse(const char* name, const std::string& v, const std::string& expected) {
    throw std::runtime_error(std::string(name) + "=" + v + ": expected " + expected);
}
std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}
}  // namespace

std::optional<std::string> raw(const char* name) {
    const char* e = std::getenv(name);
    if (!e || !*e) return std::nullopt;
    return std::string(e);
}

std::optional<bool> flag(const char* name) {
    const auto v = raw(name);
    if (!v) return std::nullopt;
    const std::string l = lower(*v);
    if (l == "1" || l == "on" || l == "yes" || l == "true") return true;
    if (l == "0" || l == "off" || l == "no" || l == "false") return false;
    refuse(name, *v, "0 or 1 (or off/on, no/yes, false/true)");
}

bool flag(const char* name, bool fallback) { return flag(name).value_or(fallback); }

std::optional<long long> integer(const char* name, long long min) {
    const auto v = raw(name);
    if (!v) return std::nullopt;
    errno = 0;
    char* end = nullptr;
    const long long x = std::strtoll(v->c_str(), &end, 10);
    if (errno != 0 || end == v->c_str() || *end != '\0') refuse(name, *v, "a whole number");
    if (x < min) refuse(name, *v, "a whole number of at least " + std::to_string(min));
    return x;
}

long long integer(const char* name, long long fallback, long long min) {
    return integer(name, min).value_or(fallback);
}

std::optional<double> real(const char* name, double min) {
    const auto v = raw(name);
    if (!v) return std::nullopt;
    errno = 0;
    char* end = nullptr;
    const double x = std::strtod(v->c_str(), &end);
    if (errno != 0 || end == v->c_str() || *end != '\0') refuse(name, *v, "a number");
    if (x < min) refuse(name, *v, "a number of at least " + std::to_string(min));
    return x;
}

double real(const char* name, double fallback, double min) { return real(name, min).value_or(fallback); }

std::optional<std::string> choice(const char* name, std::initializer_list<const char*> allowed) {
    const auto v = raw(name);
    if (!v) return std::nullopt;
    std::string list;
    for (const char* a : allowed) {
        if (*v == a) return v;
        list += (list.empty() ? "" : ", ") + std::string(a);
    }
    refuse(name, *v, "one of " + list);
}

std::string choice(const char* name, std::initializer_list<const char*> allowed, const std::string& fallback) {
    return choice(name, allowed).value_or(fallback);
}

}  // namespace vela::env
