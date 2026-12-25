// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Function objects of the finite-area solvers (surfactantFoam,
// sphereSurfactantFoam, liquidFilmFoam). OpenFOAM v1912 runs one there:
// areaWrite, which writes the area fields of the area mesh as a surface
// (surfaceFormat ensight or vtk) under postProcessing/<name>. Any other
// function object type is refused.
//
//   functions
//   {
//       areaWrite
//       {
//           type            areaWrite;
//           writeControl    writeTime;
//           fields          (".*");
//           surfaceFormat   ensight;
//       }
//   }

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "vela/io/case.hpp"

namespace vela::fa {
class FaMesh;
}

namespace vela::functionObjects {

// The internal values of one area field registered in the solver, as
// OpenFOAM names it ("Cs", "Cs_0", "centres", ...). Vector fields hold
// x y z per face.
struct AreaFieldValues {
    std::string name;
    int nComponents = 1;  // 1 or 3
    std::vector<double> values;
};

class AreaFunctionObjects {
public:
    // Reads the controlDict functions; refuses any type but areaWrite.
    // `app`: the solver name for refusals. `adjustTimeStep`: the solver
    // adjusts deltaT (adjustableRunTime would change its time steps).
    AreaFunctionObjects(const io::Case& c, const char* app, bool adjustTimeStep);
    ~AreaFunctionObjects();
    AreaFunctionObjects(const AreaFunctionObjects&) = delete;
    AreaFunctionObjects& operator=(const AreaFunctionObjects&) = delete;

    bool empty() const { return items_.empty() && courant_.empty(); }

    // The solver's edge flux of that name (v2412 surfaceCourantNumber).
    void setEdgeFlux(const std::string& name, const std::vector<double>* phis) { fluxes_[name] = phis; }

    // After every time step, once the solver has written its fields (where
    // OpenFOAM's Time::run executes the function objects). `fields` makes
    // the registered area fields when one of them writes; `otherNames` are
    // the solver's other registered fields (only for the missing-field
    // notice).
    using FieldSource = std::function<std::vector<AreaFieldValues>()>;
    struct Step {
        double time = 0, deltaT = 0, startTime = 0;
        std::string timeName;
        long long timeIndex = 0;
        bool writeTime = false;
    };
    void afterStep(const fa::FaMesh& mesh, const Step& step, const FieldSource& fields,
                   const std::vector<std::string>& otherNames);
    // At the end of the run (writeControl onEnd).
    void end(const fa::FaMesh& mesh, const Step& step, const FieldSource& fields,
             const std::vector<std::string>& otherNames);

    struct Item;
    struct CourantItem;

private:
    void writeState(const std::string& timeName) const;
    void runCourant(const fa::FaMesh& mesh, const Step& step);

    const io::Case& case_;
    std::vector<std::unique_ptr<Item>> items_;
    std::vector<std::unique_ptr<CourantItem>> courant_;
    std::map<std::string, const std::vector<double>*> fluxes_;
};

}  // namespace vela::functionObjects
