// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// VELA_* environment variables, read one way everywhere. An unset or empty
// variable takes the default; a value that is not of the expected form is
// refused (std::runtime_error naming the variable), never read as 0 or off.

#include <initializer_list>
#include <optional>
#include <string>

namespace vela::env {

// The value, or nullopt when unset or empty.
std::optional<std::string> raw(const char* name);

// A switch: 0/1, off/on, no/yes, false/true (any case).
std::optional<bool> flag(const char* name);
bool flag(const char* name, bool fallback);

// A whole number (the whole value, e.g. "20000"), at least min.
std::optional<long long> integer(const char* name, long long min = -(1LL << 62));
long long integer(const char* name, long long fallback, long long min);

// A number such as "300" or "2.5", at least min.
std::optional<double> real(const char* name, double min = -1e300);
double real(const char* name, double fallback, double min);

// One of the given words.
std::optional<std::string> choice(const char* name, std::initializer_list<const char*> allowed);
std::string choice(const char* name, std::initializer_list<const char*> allowed, const std::string& fallback);

}  // namespace vela::env
