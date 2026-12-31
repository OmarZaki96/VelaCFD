#pragma once

#include <string>

namespace vela::io {

// Built-in OpenFOAM 13 configuration files (etc/caseDicts), used when no
// OpenFOAM etc directory is found: the text of a #includeFunc,
// #includeModel or #includeConstraint name, or of an #includeEtc path.
// nullptr when VelaCFD carries none.
const char* foundationFunctionConfig(const std::string& name);
const char* foundationModelConfig(const std::string& name);
const char* foundationConstraintConfig(const std::string& name);
const char* foundationEtcConfig(const std::string& path);

}  // namespace vela::io
