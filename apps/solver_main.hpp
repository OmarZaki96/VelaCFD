// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Command line shared by the solver executables:
//   <solver> [-case <dir>]      (OpenFOAM style; default: current directory)

#include <cstring>
#include <exception>
#include <iostream>
#include <string>

#include "vela/core/memory.hpp"

namespace vela::apps {

template <class Solver>
int solverMain(int argc, char** argv, const char* name, const char* description) {
    std::string caseDir = ".";
    for (int i = 1; i < argc; ++i) {
        if ((!std::strcmp(argv[i], "-case") || !std::strcmp(argv[i], "--case")) && i + 1 < argc) {
            caseDir = argv[++i];
        } else if (!std::strcmp(argv[i], "-help") || !std::strcmp(argv[i], "--help") || !std::strcmp(argv[i], "-h")) {
            std::cout << "Usage: " << name << " [-case <dir>]\n\n" << description << "\n";
            return 0;
        } else {
            std::cerr << name << ": unknown option " << argv[i] << " (see -help)\n";
            return 1;
        }
    }
    std::cout << "VelaCFD " << name << " (" << mem::backendName() << " backend)\n"
              << "Case   : " << caseDir << "\n\n";
    try {
        Solver solver(caseDir, std::cout);
        return solver.run();
    } catch (const std::exception& e) {
        std::cout << std::flush;
        std::cerr << "\n--> VelaCFD FATAL ERROR:\n" << e.what() << "\n";
        return 1;
    }
}

}  // namespace vela::apps
