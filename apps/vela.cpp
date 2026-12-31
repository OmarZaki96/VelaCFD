// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela`: runs an OpenFOAM case with the VelaCFD solver that matches the
// `application` entry of system/controlDict (or -solver <application>).
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <regex>
#include <string>
#include <vector>

#include "ensemble.hpp"
#include "solver_main.hpp"
#include "vela/core/platform.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/fv/schemes.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/models/momentum_transport.hpp"
#include "vela/solvers/adjoint_optimisation.hpp"
#include "vela/solvers/basic.hpp"
#include "vela/solvers/boundary.hpp"
#include "vela/solvers/boussinesq.hpp"
#include "vela/solvers/buoyant.hpp"
#include "vela/solvers/cavitating.hpp"
#include "vela/solvers/chem.hpp"
#include "vela/solvers/cht_multi_region.hpp"
#include "vela/solvers/compressible.hpp"
#include "vela/solvers/compressible_inter.hpp"
#include "vela/solvers/compressible_multiphase_inter.hpp"
#include "vela/solvers/dns.hpp"
#include "vela/solvers/dpm.hpp"
#include "vela/solvers/drift_flux.hpp"
#include "vela/solvers/dsmc.hpp"
#include "vela/solvers/electromagnetics.hpp"
#include "vela/solvers/engine.hpp"
#include "vela/solvers/finite_area.hpp"
#include "vela/solvers/fire.hpp"
#include "vela/solvers/ico_reacting_multiphase_inter.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/solvers/inter.hpp"
#include "vela/solvers/inter_condensating_evaporating.hpp"
#include "vela/solvers/inter_iso.hpp"
#include "vela/solvers/inter_mixing.hpp"
#include "vela/solvers/inter_phase_change.hpp"
#include "vela/solvers/isothermal_film.hpp"
#include "vela/solvers/lagrangian.hpp"
#include "vela/solvers/md.hpp"
#include "vela/solvers/mppic_inter.hpp"
#include "vela/solvers/multiphase_euler.hpp"
#include "vela/solvers/multiphase_inter.hpp"
#include "vela/solvers/over_inter_phase_change.hpp"
#include "vela/solvers/pdr.hpp"
#include "vela/solvers/potential_free_surface.hpp"
#include "vela/solvers/reacting.hpp"
#include "vela/solvers/reacting_parcel.hpp"
#include "vela/solvers/rho_central.hpp"
#include "vela/solvers/savage_hutter.hpp"
#include "vela/solvers/shallow_water.hpp"
#include "vela/solvers/solid_displacement.hpp"
#include "vela/solvers/sonic_liquid.hpp"
#include "vela/solvers/two_liquid_mixing.hpp"
#include "vela/solvers/two_phase_euler.hpp"
#include "vela/solvers/xi.hpp"
#include "vela/utilities/adjoint_preprocessing.hpp"
#include "vela/utilities/ansys_to_foam.hpp"
#include "vela/utilities/apply_boundary_layer.hpp"
#include "vela/utilities/attach_mesh.hpp"
#include "vela/utilities/auto_patch.hpp"
#include "vela/utilities/block_mesh.hpp"
#include "vela/utilities/box_turb.hpp"
#include "vela/utilities/cfmesh_tools.hpp"
#include "vela/utilities/change_dictionary.hpp"
#include "vela/utilities/check_mesh.hpp"
#include "vela/utilities/chemkin_to_foam.hpp"
#include "vela/utilities/collapse_edges.hpp"
#include "vela/utilities/combine_patch_faces.hpp"
#include "vela/utilities/create_baffles.hpp"
#include "vela/utilities/create_box_turb.hpp"
#include "vela/utilities/create_external_coupled_patch_geometry.hpp"
#include "vela/utilities/create_non_conformal_couples.hpp"
#include "vela/utilities/create_patch.hpp"
#include "vela/utilities/create_rom_fields.hpp"
#include "vela/utilities/create_zero_directory.hpp"
#include "vela/utilities/create_zones.hpp"
#include "vela/utilities/cumulative_displacement.hpp"
#include "vela/utilities/dat_to_foam.hpp"
#include "vela/utilities/decompose_par.hpp"
#include "vela/utilities/deformed_geom.hpp"
#include "vela/utilities/delaunay_mesh.hpp"
#include "vela/utilities/engine_comp_ratio.hpp"
#include "vela/utilities/engine_swirl.hpp"
#include "vela/utilities/extrude_2d_mesh.hpp"
#include "vela/utilities/extrude_mesh.hpp"
#include "vela/utilities/extrude_to_region_mesh.hpp"
#include "vela/utilities/fa_mesh_tools.hpp"
#include "vela/utilities/face_agglomerate.hpp"
#include "vela/utilities/fluent_3d_mesh_to_foam.hpp"
#include "vela/utilities/fluent_mesh_to_foam.hpp"
#include "vela/utilities/foam_data_to_fluent.hpp"
#include "vela/utilities/foam_dictionary.hpp"
#include "vela/utilities/foam_format_convert.hpp"
#include "vela/utilities/foam_help.hpp"
#include "vela/utilities/foam_list.hpp"
#include "vela/utilities/foam_mesh_to_fluent.hpp"
#include "vela/utilities/foam_restore_fields.hpp"
#include "vela/utilities/foam_setup_cht.hpp"
#include "vela/utilities/foam_to_ensight.hpp"
#include "vela/utilities/foam_to_fire_mesh.hpp"
#include "vela/utilities/foam_to_gmv.hpp"
#include "vela/utilities/foam_to_star_mesh.hpp"
#include "vela/utilities/foam_to_surface.hpp"
#include "vela/utilities/foam_to_tet_dual_mesh.hpp"
#include "vela/utilities/foam_to_vtk.hpp"
#include "vela/utilities/foam_upgrade_cyclics.hpp"
#include "vela/utilities/foamy_hex_mesh.hpp"
#include "vela/utilities/foamy_quad_mesh.hpp"
#include "vela/utilities/gambit_to_foam.hpp"
#include "vela/utilities/gmsh_to_foam.hpp"
#include "vela/utilities/ideas_unv_to_foam.hpp"
#include "vela/utilities/inside_cells.hpp"
#include "vela/utilities/kiva_to_foam.hpp"
#include "vela/utilities/lumped_point_tools.hpp"
#include "vela/utilities/map_fields.hpp"
#include "vela/utilities/map_fields_par.hpp"
#include "vela/utilities/merge_meshes.hpp"
#include "vela/utilities/merge_or_split_baffles.hpp"
#include "vela/utilities/mirror_mesh.hpp"
#include "vela/utilities/modify_mesh.hpp"
#include "vela/utilities/noise.hpp"
#include "vela/utilities/orient_face_zone.hpp"
#include "vela/utilities/particle_tracks.hpp"
#include "vela/utilities/pdf_plot.hpp"
#include "vela/utilities/pdr_block_mesh.hpp"
#include "vela/utilities/pdr_mesh.hpp"
#include "vela/utilities/pdr_set_fields.hpp"
#include "vela/utilities/per_processor.hpp"
#include "vela/utilities/plot3d_to_foam.hpp"
#include "vela/utilities/poly_dual_mesh.hpp"
#include "vela/utilities/poly_hexcore_mesh.hpp"
#include "vela/utilities/post_channel.hpp"
#include "vela/utilities/post_process.hpp"
#include "vela/utilities/profiling_summary.hpp"
#include "vela/utilities/reconstruct_par_mesh.hpp"
#include "vela/utilities/redistribute_par.hpp"
#include "vela/utilities/refine_hex_mesh.hpp"
#include "vela/utilities/refine_mesh.hpp"
#include "vela/utilities/refine_wall_layer.hpp"
#include "vela/utilities/refinement_level.hpp"
#include "vela/utilities/release_area_mapping.hpp"
#include "vela/utilities/remove_faces.hpp"
#include "vela/utilities/renumber_mesh.hpp"
#include "vela/utilities/select_cells.hpp"
#include "vela/utilities/set_alpha_field.hpp"
#include "vela/utilities/set_atm_boundary_layer.hpp"
#include "vela/utilities/set_expr_fields.hpp"
#include "vela/utilities/set_fields.hpp"
#include "vela/utilities/set_set.hpp"
#include "vela/utilities/set_waves.hpp"
#include "vela/utilities/sets_to_zones.hpp"
#include "vela/utilities/single_cell_mesh.hpp"
#include "vela/utilities/slope_mesh.hpp"
#include "vela/utilities/smap_to_foam.hpp"
#include "vela/utilities/snappy_hex_mesh.hpp"
#include "vela/utilities/snappy_hex_mesh_config.hpp"
#include "vela/utilities/snappy_refine_mesh.hpp"
#include "vela/utilities/split_baffles.hpp"
#include "vela/utilities/split_cells.hpp"
#include "vela/utilities/split_mesh.hpp"
#include "vela/utilities/split_mesh_regions.hpp"
#include "vela/utilities/star3_to_foam.hpp"
#include "vela/utilities/star4_to_foam.hpp"
#include "vela/utilities/stitch_mesh.hpp"
#include "vela/utilities/subset_mesh.hpp"
#include "vela/utilities/surface_check.hpp"
#include "vela/utilities/surface_coarsen.hpp"
#include "vela/utilities/surface_convert.hpp"
#include "vela/utilities/surface_feature_extract.hpp"
#include "vela/utilities/surface_hook_up.hpp"
#include "vela/utilities/surface_inertia.hpp"
#include "vela/utilities/surface_inflate.hpp"
#include "vela/utilities/surface_mesh_extract.hpp"
#include "vela/utilities/surface_mesh_import.hpp"
#include "vela/utilities/surface_patch.hpp"
#include "vela/utilities/surface_redistribute_par.hpp"
#include "vela/utilities/surface_refine_red_green.hpp"
#include "vela/utilities/surface_split_non_manifolds.hpp"
#include "vela/utilities/surface_to_patch.hpp"
#include "vela/utilities/surface_transform_points.hpp"
#include "vela/utilities/surface_wrap.hpp"
#include "vela/utilities/temporal_interpolate.hpp"
#include "vela/utilities/tet_mesh_converters.hpp"
#include "vela/utilities/thermo_tools.hpp"
#include "vela/utilities/topo_set.hpp"
#include "vela/utilities/transform_points.hpp"
#include "vela/utilities/view_factors_gen.hpp"
#include "vela/utilities/vtk_unstructured_to_foam.hpp"
#include "vela/utilities/wall_function_table.hpp"
#include "vela/utilities/write_mesh_obj.hpp"
#include "vela/utilities/zero_dimensional_mesh.hpp"
#include "vela/utilities/zip_up_mesh.hpp"

namespace {

using namespace vela;

// OpenFOAM 13: whether constant/dynamicMeshDict selects a mover.
bool foundationMeshMoves(const std::string& caseDir) {
    try {
        const std::string f = caseDir + "/constant/dynamicMeshDict";
        return std::filesystem::exists(f) && io::readDictionary(f).found("mover");
    } catch (const std::exception&) {
        return false;
    }
}

enum class Kind {
    mppicInter,
    engineSpray,
    icoUncoupledKinematicParcelDyM,
    dpmDyM,
    mppicDyM,
    uncoupledKinematicParcel,
    uncoupledKinematicParcelDyM,
    reactingHeterogenousParcel,
    simpleSpray,
    sprayDyM,
    simpleReactingParcel,
    coalChemistry,
    simpleCoalParcel,
    chem,
    surfactant,
    sphereSurfactant,
    liquidFilm,
    savageHutter,
    compressibleInter,
    compressibleInterDyM,
    compressibleInterIso,
    compressibleMultiphaseInter,
    icoReactingMultiphaseInter,
    fire,
    interPhaseChange,
    interCondensatingEvaporating,
    multiphaseInter,
    driftFlux,
    twoLiquidMixing,
    interMixing,
    interIso,
    twoPhaseEuler,
    multiphaseEuler,
    simple,
    porousSimple,
    srfSimple,
    srfPimple,
    adjointShape,
    adjointOptimisation,
    pimple,
    overPimple,
    overBuoyantPimple,
    overInter,
    overInterPhaseChange,
    overCompressibleInter,
    overRhoPimple,
    overRhoSimple,
    rhoCentralDyM,
    sonicDyM,
    overSimple,
    nonNewtonianIco,
    ico,
    dns,
    shallowWater,
    potentialFreeSurface,
    potentialFreeSurfaceDyM,
    cavitating,
    cavitatingDyM,
    rhoSimple,
    rhoPimple,
    reacting,
    rhoReacting,
    rhoReactingBuoyant,
    coldEngine,
    xiEngine,
    pdr,
    xi,
    xiDyM,
    inter,
    rhoCentral,
    sonic,
    sonicLiquid,
    rhoPorousSimple,
    rhoPimpleAdiabatic,
    thermo,
    boussinesqSimple,
    boussinesqPimple,
    buoyantSimple,
    buoyantPimple,
    chtSimple,
    cht,
    chtTwoPhaseEuler,
    solid,
    acoustic,
    isothermalFilm,
    film,
    scalarTransport,
    solidDisplacement,
    solidEquilibriumDisplacement,
    potential,
    boundary,
    laplacian,
    moveDynamicMesh,
    moveMeshApp,
    moveEngineMesh,
    overLaplacian,
    overPotential,
    financial,
    icoUncoupledKinematicParcel,
    kinematicParcel,
    dpm,
    mppic,
    electrostatic,
    dsmc,
    dsmcInitialise,
    reactingParcel,
    spray,
    mhd,
    magnetic,
    md,
    mdEquilibration,
    mdInitialise
};

struct Application {
    const char* name;
    Kind kind;
    const char* note;
};

const std::vector<Application> applications = {
    {"icoUncoupledKinematicParcelDyMFoam", Kind::icoUncoupledKinematicParcelDyM,
     "icoUncoupledKinematicParcelFoam on a moving mesh (dynamicMeshDict; -cloud <name>)"},
    {"uncoupledKinematicParcelDyMFoam", Kind::uncoupledKinematicParcelDyM,
     "uncoupledKinematicParcelFoam on a moving mesh (dynamicMeshDict; -cloud <name>)"},
    {"uncoupledKinematicParcelFoam", Kind::uncoupledKinematicParcel,
     "passive transport of one kinematic particle cloud in a given compressible flow (psiThermo; -cloud <name>)"},
    {"DPMDyMFoam", Kind::dpmDyM, "DPMFoam on a moving mesh (dynamicMeshDict; laminar; -cloud <name>)"},
    {"MPPICDyMFoam", Kind::mppicDyM, "MPPICFoam on a moving mesh (dynamicMeshDict; laminar; -cloud <name>)"},
    {"MPPICInterFoam", Kind::mppicInter,
     "interFoam (VOF, two immiscible incompressible fluids) carrying an MPPIC particle cloud with two-way momentum "
     "coupling and the parcels' volume fraction in the carrier's equations (laminar, kEpsilon, kOmegaSST)"},
    {"reactingHeterogenousParcelFoam", Kind::reactingHeterogenousParcel,
     "reactingParcelFoam with a heterogeneous reacting cloud: solid parcels whose components react with the "
     "carrier's O2 (MUCSheterogeneousRate, e.g. iron oxide reduction; -cloud <name>)"},
    {"simpleReactingParcelFoam", Kind::simpleReactingParcel,
     "steady compressible reacting flow (SIMPLE) with one reacting multiphase parcel cloud tracked in steady mode "
     "(stochastic turbulent dispersion, heat transfer and evaporation, two-way coupled)"},
    {"coalChemistryFoam", Kind::coalChemistry,
     "transient compressible reacting flow (hePsiThermo, PaSR) with a coal cloud (evaporation, devolatilisation, "
     "char oxidation) and a limestone cloud, both radiating with P1"},
    {"simpleCoalParcelFoam", Kind::simpleCoalParcel,
     "steady compressible reacting flow (SIMPLE) with a coal cloud tracked in steady mode (devolatilisation, char "
     "oxidation, radiation with P1)"},
    {"simpleSprayFoam", Kind::simpleSpray,
     "steady compressible reacting flow (SIMPLE) with a spray cloud tracked in steady mode (patch or manual injection, "
     "evaporation, ReitzDiwakar breakup)"},
    {"sprayDyMFoam", Kind::sprayDyM, "sprayFoam on a moving mesh (dynamicMeshDict)"},
    {"engineFoam", Kind::engineSpray, "sprayFoam in an engine on a layered piston mesh (crank-angle time)"},
    {"simpleFoam", Kind::simple, "steady incompressible, SIMPLE/SIMPLEC"},
    {"porousSimpleFoam", Kind::porousSimple, "steady incompressible, SIMPLE, porosity zones (pressure-explicit)"},
    {"SRFSimpleFoam", Kind::srfSimple, "steady incompressible, SIMPLE, single rotating frame (Urel)"},
    {"SRFPimpleFoam", Kind::srfPimple, "transient incompressible, PIMPLE, single rotating frame (Urel)"},
    {"adjointOptimisationFoam", Kind::adjointOptimisation,
     "adjoint optimisation library, singleRun: primal and adjoint flow and surface sensitivities"},
    {"adjointShapeOptimizationFoam", Kind::adjointShape,
     "steady incompressible, SIMPLE, adjoint duct shape optimisation (porosity alpha)"},
    {"adjointShapeOptimisationFoam", Kind::adjointShape, "OpenFOAM 13's legacy name of adjointShapeOptimizationFoam"},
    {"pimpleFoam", Kind::pimple, "transient incompressible, PIMPLE"},
    {"pisoFoam", Kind::pimple, "transient incompressible, PISO (as pimpleFoam with one outer corrector)"},
    {"overPimpleDyMFoam", Kind::overPimple, "transient incompressible on moving overset meshes (inverseDistance)"},
    {"overSimpleFoam", Kind::overSimple, "steady incompressible SIMPLE on overset meshes (inverseDistance)"},
    {"icoFoam", Kind::ico, "transient laminar, PISO, constant nu"},
    {"dnsFoam", Kind::dns, "isotropic turbulence in a periodic box, icoFoam PISO with a random force"},
    {"potentialFreeSurfaceFoam", Kind::potentialFreeSurface,
     "transient incompressible PIMPLE on p_gh with a wave-height free surface (waveSurfacePressure; laminar, RAS, "
     "LES)"},
    {"potentialFreeSurfaceDyMFoam", Kind::potentialFreeSurfaceDyM,
     "potentialFreeSurfaceFoam on a moving mesh (dynamicMotionSolverFvMesh)"},
    {"cavitatingFoam", Kind::cavitating,
     "transient cavitation, homogeneous equilibrium model with barotropic compressibility, PIMPLE"},
    {"cavitatingDyMFoam", Kind::cavitatingDyM, "cavitatingFoam on a moving mesh (dynamicMotionSolverFvMesh)"},
    {"shallowWaterFoam", Kind::shallowWater, "transient inviscid shallow-water equations with rotation, PIMPLE"},
    {"nonNewtonianIcoFoam", Kind::nonNewtonianIco,
     "transient laminar, PISO, with a generalised-Newtonian viscosity (transportModel)"},
    {"scalarTransportFoam", Kind::scalarTransport, "passive scalar transport in a given velocity field"},
    {"solidDisplacementFoam", Kind::solidDisplacement,
     "small-strain linear-elastic solid displacement, with optional thermal stress"},
    {"solidEquilibriumDisplacementFoam", Kind::solidEquilibriumDisplacement,
     "steady linear-elastic solid displacement by accelerated corrections"},
    {"potentialFoam", Kind::potential,
     "potential flow (initial U and phi; -writep, -writephi, -writePhi, -initialiseUBCs, -withFunctionObjects "
     "(-functionObjects), "
     "-pName)"},
    {"boundaryFoam", Kind::boundary, "steady 1D fully developed flow between parallel walls (RAS, mean velocity Ubar)"},
    {"laplacianFoam", Kind::laplacian, "diffusion (Laplace equation) of a scalar T"},
    {"overPotentialFoam", Kind::overPotential,
     "potential flow on an overset mesh (-writep, -writePhi, -initialiseUBCs, -pName)"},
    {"overLaplacianDyMFoam", Kind::overLaplacian, "diffusion of a scalar T on a moving overset mesh (inverseDistance)"},
    {"moveDynamicMesh", Kind::moveDynamicMesh,
     "moves the mesh of constant/dynamicMeshDict over time, no flow (-overwrite: one step, the mesh "
     "written to constant)"},
    {"moveMesh", Kind::moveMeshApp,
     "moves the mesh by the motionSolver of constant/dynamicMeshDict over time, no flow"},
    {"moveEngineMesh", Kind::moveEngineMesh, "moves the engine mesh of constant/engineGeometry over time, no flow"},
    {"electrostaticFoam", Kind::electrostatic, "electrostatics: electric potential and space-charge density"},
    {"magneticFoam", Kind::magnetic, "magnetic field of permanent magnets (one potential solve)"},
    {"mhdFoam", Kind::mhd, "incompressible laminar magnetohydrodynamics (PISO + magnetic induction)"},
    {"financialFoam", Kind::financial, "Black-Scholes equation for the value V of a commodity"},
    {"dsmcFoam", Kind::dsmc, "direct simulation Monte Carlo of rarefied multi-species gas flows (the dsmc cloud)"},
    {"dsmcInitialise", Kind::dsmcInitialise,
     "fills a case with dsmc parcels from system/dsmcInitialiseDict (also `vela dsmcInitialise`)"},
    {"mdFoam", Kind::md, "molecular dynamics of rigid multi-site molecules (the moleculeCloud)"},
    {"mdEquilibrationFoam", Kind::mdEquilibration,
     "mdFoam with the velocities rescaled to system/mdEquilibrationDict's targetTemperature at write times"},
    {"mdInitialise", Kind::mdInitialise,
     "fills the cell zones of a case with molecules from system/mdInitialiseDict (also `vela mdInitialise`)"},
    {"kinematicParcelFoam", Kind::kinematicParcel,
     "transient incompressible with a two-way coupled kinematic cloud, PIMPLE (OpenFOAM v2412)"},
    {"icoUncoupledKinematicParcelFoam", Kind::icoUncoupledKinematicParcel,
     "passive transport of one kinematic particle cloud in a given velocity field (-cloud <name>)"},
    {"DPMFoam", Kind::dpm,
     "one kinematic particle cloud in an incompressible continuous phase, with its volume fraction and two-way "
     "momentum coupling, PIMPLE (laminar; -cloud <name>)"},
    {"MPPICFoam", Kind::mppic,
     "DPMFoam with an MPPIC cloud: packing, damping and isotropy models instead of resolved collisions (laminar; "
     "-cloud <name>)"},
    {"reactingParcelFoam", Kind::reactingParcel,
     "transient compressible reacting flow on p_rgh with one reacting multiphase parcel cloud (heat transfer and "
     "evaporation, one- or two-way coupled; -cloud <name>)"},
    {"sprayFoam", Kind::spray,
     "transient compressible reacting flow (hePsiThermo) with a spray cloud (cone nozzle injection, evaporation, "
     "ReitzDiwakar breakup)"},
    {"rhoSimpleFoam", Kind::rhoSimple, "steady compressible, SIMPLE/SIMPLEC (laminar, RAS, LES)"},
    {"rhoPimpleFoam", Kind::rhoPimple, "transient compressible, PIMPLE (laminar, RAS, LES)"},
    {"reactingFoam", Kind::reacting,
     "transient multi-species compressible, PIMPLE (janaf/sutherland mixtures, laminar finite-rate chemistry)"},
    {"rhoReactingFoam", Kind::rhoReacting, "reactingFoam with heRhoThermo and rhoPimpleFoam's pressure corrector"},
    {"rhoReactingBuoyantFoam", Kind::rhoReactingBuoyant, "rhoReactingFoam with buoyancy (p_rgh pressure equation)"},
    {"coldEngineFoam", Kind::coldEngine, "cold-flow engine: compressible PIMPLE on a layered piston mesh"},
    {"XiEngineFoam", Kind::xiEngine, "XiFoam (premixed combustion) in an engine on a layered piston mesh"},
    {"PDRFoam", Kind::pdr, "premixed combustion with the porosity/distributed resistance obstacle model"},
    {"XiFoam", Kind::xi, "premixed turbulent combustion, b-Xi flame wrinkling model (heheuPsiThermo)"},
    {"XiDyMFoam", Kind::xiDyM, "XiFoam on a moving mesh (dynamicMeshDict)"},
    {"chemFoam", Kind::chem, "single-cell chemistry at constant pressure or volume (initialConditions)"},
    {"surfactantFoam", Kind::surfactant, "finite-area passive scalar transport on a surface (constant/faMesh)"},
    {"sphereSurfactantFoam", Kind::sphereSurfactant, "surfactantFoam on a sphere with a set flow (constant/faMesh)"},
    {"liquidFilmFoam", Kind::liquidFilm, "finite-area thin liquid film driven by gravity and surface tension"},
    {"faSavageHutterFoam", Kind::savageHutter, "finite-area shallow granular flow (avalanche module, Savage-Hutter)"},
    {"fireFoam", Kind::fire,
     "buoyant fires and diffusion flames: single-step combustion (EDM, infinitelyFastChemistry), radiation"},
    {"interFoam", Kind::inter, "two incompressible immiscible fluids, VOF with MULES (laminar, RAS, LES)"},
    {"overInterDyMFoam", Kind::overInter, "interFoam on moving overset meshes (cellVolumeWeight, inverseDistance)"},
    {"overCompressibleInterDyMFoam", Kind::overCompressibleInter,
     "compressibleInterFoam on moving overset meshes (OpenFOAM v2412)"},
    {"overInterPhaseChangeDyMFoam", Kind::overInterPhaseChange,
     "interPhaseChangeFoam (cavitation) on moving overset meshes (OpenFOAM v2412)"},
    {"interPhaseChangeFoam", Kind::interPhaseChange,
     "two incompressible phases with cavitation (Kunz, Merkle, SchnerrSauer), VOF with MULES"},
    {"interPhaseChangeDyMFoam", Kind::interPhaseChange,
     "interPhaseChangeFoam on a moving mesh (dynamicMeshDict motion solvers)"},
    {"interCondensatingEvaporatingFoam", Kind::interCondensatingEvaporating,
     "a liquid and its vapour with temperature-driven condensation and evaporation, VOF with MULES"},
    {"multiphaseInterFoam", Kind::multiphaseInter,
     "N incompressible immiscible fluids, VOF with MULES and pairwise surface tension (laminar, RAS, LES)"},
    {"multiphaseInterDyMFoam", Kind::multiphaseInter,
     "multiphaseInterFoam on a moving mesh (v1912's multiphaseInterFoam moves meshes itself; its tutorial "
     "mixerVesselAMI2D still names this older application)"},
    {"driftFluxFoam", Kind::driftFlux,
     "two incompressible phases as a mixture with drift-flux relative motion (laminar, kEpsilon, buoyantKEpsilon)"},
    {"twoLiquidMixingFoam", Kind::twoLiquidMixing,
     "two miscible incompressible liquids, explicit MULES with diffusion (laminar, RAS, LES)"},
    {"interMixingFoam", Kind::interMixing,
     "three incompressible fluids, two of them miscible, VOF with MULES and phase-2/3 diffusion (laminar, RAS, LES)"},
    {"interIsoFoam", Kind::interIso,
     "two incompressible immiscible fluids, geometric VOF with isoAdvector (laminar, RAS, LES)"},
    {"twoPhaseEulerFoam", Kind::twoPhaseEuler,
     "two compressible phases, Euler-Euler with interfacial drag, virtual mass and heat transfer (laminar)"},
    {"reactingTwoPhaseEulerFoam", Kind::twoPhaseEuler,
     "two compressible phases, reactingEulerFoam's algorithm with blended drag, virtual mass and heat transfer "
     "(basicTwoPhaseSystem, pure phases, laminar)"},
    {"reactingMultiphaseEulerFoam", Kind::twoPhaseEuler,
     "compressible phases, reactingEulerFoam's multiphase algorithm with blended drag, virtual mass and heat "
     "transfer and surface tension (basicMultiphaseSystem of N pure phases, MRF, laminar)"},
    {"multiphaseEulerFoam", Kind::multiphaseEuler,
     "N incompressible phases, Euler-Euler with interfacial drag, virtual mass and surface tension (laminar)"},
    {"compressibleInterFoam", Kind::compressibleInter,
     "two compressible non-isothermal immiscible fluids, VOF with MULES (laminar, RAS, LES)"},
    {"compressibleInterFilmFoam", Kind::compressibleInter,
     "compressibleInterFoam with a surface film region (thermoSingleLayer, VoFPatchTransfer)"},
    {"compressibleInterIsoFoam", Kind::compressibleInterIso,
     "compressibleInterFoam with isoAdvector phase-fraction advection (OpenFOAM v2412)"},
    {"compressibleInterDyMFoam", Kind::compressibleInterDyM,
     "compressibleInterFoam on a moving mesh (dynamicMeshDict), with its own pressure equation"},
    {"compressibleMultiphaseInterFoam", Kind::compressibleMultiphaseInter,
     "N compressible non-isothermal immiscible fluids, VOF with MULES and pairwise surface tension (laminar, RAS)"},
    {"icoReactingMultiphaseInterFoam", Kind::icoReactingMultiphaseInter,
     "N incompressible non-isothermal phases with species, VOF with MULES, Lee and (v2412) kinetic gas evaporation, "
     "melting solids, moving meshes (laminar, RAS)"},
    {"rhoPorousSimpleFoam", Kind::rhoPorousSimple,
     "steady compressible, SIMPLE, with porosity zones (pressure-explicit and implicit; laminar, RAS, LES)"},
    {"rhoPimpleAdiabaticFoam", Kind::rhoPimpleAdiabatic,
     "transient weakly compressible flow for low Mach number aeroacoustics, isentropic, PIMPLE"},
    {"thermoFoam", Kind::thermo,
     "energy transport and thermodynamics on a frozen flow field, SIMPLE or PIMPLE (laminar, RAS, LES; radiation)"},
    {"sonicDyMFoam", Kind::sonicDyM, "sonicFoam on a moving mesh (dynamicMeshDict)"},
    {"sonicFoam", Kind::sonic, "transient trans-sonic/supersonic compressible gas, PIMPLE (laminar, RAS, LES)"},
    {"sonicLiquidFoam", Kind::sonicLiquid,
     "transient trans-sonic/supersonic compressible liquid, constant compressibility, PIMPLE (laminar)"},
    {"rhoCentralFoam", Kind::rhoCentral, "transient compressible, density-based central schemes (laminar, RAS, LES)"},
    {"rhoCentralDyMFoam", Kind::rhoCentralDyM, "rhoCentralFoam on a moving mesh (dynamicMeshDict)"},
    {"buoyantBoussinesqSimpleFoam", Kind::boussinesqSimple,
     "steady buoyant incompressible (Boussinesq), SIMPLE, with temperature (laminar, RAS, LES)"},
    {"buoyantBoussinesqPimpleFoam", Kind::boussinesqPimple,
     "transient buoyant incompressible (Boussinesq), PIMPLE, with temperature (laminar, RAS, LES)"},
    {"buoyantSimpleFoam", Kind::buoyantSimple, "steady buoyant compressible, SIMPLE, p_rgh (laminar, RAS, LES)"},
    {"buoyantPimpleFoam", Kind::buoyantPimple, "transient buoyant compressible, PIMPLE, p_rgh (laminar, RAS, LES)"},
    {"overBuoyantPimpleDyMFoam", Kind::overBuoyantPimple,
     "transient buoyant compressible on moving overset meshes (inverseDistance)"},
    {"overRhoPimpleDyMFoam", Kind::overRhoPimple, "transient compressible on moving overset meshes"},
    {"overRhoSimpleFoam", Kind::overRhoSimple, "steady compressible on overset meshes"},
    {"chtMultiRegionSimpleFoam", Kind::chtSimple, "steady multi-region conjugate heat transfer (solid regions)"},
    {"chtMultiRegionFoam", Kind::cht, "transient multi-region conjugate heat transfer (solid regions)"},
    {"chtMultiRegionTwoPhaseEulerFoam", Kind::chtTwoPhaseEuler,
     "transient multi-region conjugate heat transfer with reacting two-phase Euler fluid regions (wall boiling)"},
    {"acousticFoam", Kind::acoustic,
     "acoustic pressure wave equation, d2dt2(pa) = c0^2 laplacian(pa) (OpenFOAM v2412)"},
    {"isothermalFilm", Kind::isothermalFilm,
     "transient isothermal liquid film on a film mesh one cell thick (OpenFOAM 13 isothermalFilm module)"},
    {"film", Kind::film, "transient liquid film with its energy equation (OpenFOAM 13 film module)"},
    {"solidFoam", Kind::solid, "energy transport in a solid (heSolidThermo), PIMPLE or SIMPLE (OpenFOAM v2412)"},
};

// Applications on the roadmap, so the refusal can say when.
const std::vector<std::pair<const char*, const char*>> planned = {};

void printList(const char* title, const std::vector<std::string>& items) {
    std::cout << title << ":\n";
    for (const auto& s : items) std::cout << "  " << s << "\n";
    std::cout << "\n";
}

void printHelp() {
    std::cout
        << "Usage: vela [options]\n\n"
           "Runs an OpenFOAM case on the GPU with the VelaCFD solver that matches `application` in\n"
           "system/controlDict. Settings VelaCFD does not apply exactly are reported as notices\n"
           "(ignored, approximated, defaulted, unread); anything that would change the answer stops\n"
           "the run with an \"unsupported [...]\" error.\n\nOptions:\n"
        << apps::commonUsage() << "  -solver <name>   run as this OpenFOAM application instead of controlDict's\n\n"
        << "Utilities (vela <utility> -help for their options):\n"
        << "  ensemble         run many cases at once in one process (one GPU), each with its own log\n"
        << "  setFields        set field values in cell and face regions (system/setFieldsDict)\n"
        << "  decomposePar     split a case into processor directories (system/decomposeParDict)\n"
        << "  reconstructPar   join processor directories back into the case\n"
        << "  mapFields        map the fields of another case onto this case's mesh\n"
        << "  mapFieldsPar     map fields conservatively (overlap volumes and areas)\n"
        << "  dsmcInitialise   fill a dsmcFoam case with parcels (system/dsmcInitialiseDict)\n"
        << "  mdInitialise     fill an mdFoam case with molecules (system/mdInitialiseDict)\n"
        << "  checkMesh        check the mesh and report its quality\n"
        << "  foamToVTK        write the mesh and fields as VTK files for ParaView\n"
        << "  lumpedPointZones  lumped point motion: the zones of each point (constant/lumpedPointMovement)\n"
        << "  lumpedPointForces lumped point motion: the forces on each point\n"
        << "  lumpedPointMovement lumped point motion: the response file or slave mode\n"
        << "  topoSet          make cell, face and point sets and zones (system/topoSetDict)\n"
        << "  createPatch      create patches from patches or face sets (system/createPatchDict)\n"
        << "  blockMesh        create a block-structured mesh (system/blockMeshDict)\n"
        << "  subsetMesh       keep the cells of a cellSet and the fields on them\n"
        << "  changeDictionary change entries of case files (system/changeDictionaryDict)\n"
        << "  splitMeshRegions split the mesh into one region per cell zone\n"
        << "  createBaffles    turn internal faces into baffles (system/createBafflesDict)\n"
        << "  surfaceConvert   convert a triangulated surface between OBJ, STL and VTK\n"
        << "  surfaceMeshInfo  points, faces and area of a surface (OBJ or STL)\n"
        << "  surfacePointMerge merge surface points closer than a distance\n"
        << "  surfaceSplitByPatch write each surface region to its own file\n"
        << "  surfaceFind      nearest surface vertex and face centre to a point\n"
        << "  surfaceOrient    orient surface triangles consistently about a point\n"
        << "  autoPatch        split the boundary into patches at feature edges\n"
        << "  postProcess      run function objects (-func/-funcs) on existing time directories\n"
        << "  foamPostProcess  the same for OpenFOAM 13 cases (OpenFOAM 13's log)\n"
        << "  surfaceCheck     geometric and topological quality report of a surface\n"
        << "  surfaceInertia   mass, centre of mass and inertia tensor of a surface (writes axes.obj)\n"
        << "  foamFormatConvert rewrite mesh and field files in the controlDict write format\n"
        << "  temporalInterpolate write fields at times between the saved times\n"
        << "  createROMfields  fields rebuilt from DMD modes at the selected times (OpenFOAM v2412)\n"
        << "  deformedGeom      move the mesh points by a factor times the velocity\n"
        << "  orientFaceZone    orient a faceZone so that a point lies outside it\n"
        << "  foamToEnsight     convert a case to EnSight Gold format\n"
        << "  insideCells       cellSet of the cells inside a closed surface\n"
        << "  surfaceMeshExtract  write patches and faceZones as a surface file\n"
        << "  foamToSurface     write the mesh boundary as a surface file\n"
        << "  cumulativeDisplacement  point displacement of each time from the constant/ mesh\n"
        << "  foamToEnsightParts  EnSight Gold with a part per cellZone and patch\n"
        << "  foamToGMV         write GMV input files\n"
        << "  foamDataToFluent  write fields as Fluent data files\n"
        << "  singleCellMesh    the mesh as one cell (region singleCell) with averaged fields\n"
        << "  surfaceMeshImport  OBJ/STL surface into <time>/surfaces/<name>/surfMesh\n"
        << "  surfaceMeshExport  surfMesh to an OBJ/STL file\n"
        << "  postChannel       channel-flow statistics averaged over the mesh layers\n"
        << "  refineWallLayer   split the cells next to patches at a fraction of their edges\n"
        << "  splitCells        split cells whose faces meet at more than a feature angle\n"
        << "  collapseEdges     collapse small and in-line edges (system/collapseDict)\n"
        << "  combinePatchFaces merge coplanar boundary faces\n"
        << "  PDRMesh           PDRFoam mesh prep: remove blockedCells, add baffles (system/PDRMeshDict)\n"
        << "  pdfPlot           graph of a distribution model (constant/pdfDict) sampled nSamples times\n"
        << "  foamRestoreFields rename <f>Mean or <f>.orig field files back to <f> (-method mean|orig)\n"
        << "  refinementLevel  refinement levels of a refined cartesian mesh from cell volumes\n"
        << "  objToVTK         OBJ line file to legacy VTK\n"
        << "  surfaceMeshConvert  convert a polygon surface (scale, triangulate)\n"
        << "  surfaceFeatureConvert  convert between edgeMesh formats\n"
        << "  zipUpMesh        close cells with hanging vertices\n"
        << "  surfaceSubset    faces of a surface picked by a surfaceSubsetDict\n"
        << "  surfaceAdd       add two surfaces, merging common points\n"
        << "  surfacePatch     split surface regions at feature edges (surfacePatchDict)\n"
        << "  surfaceHookUp    stitch surfaces along close open edges (surfaceHookUpDict)\n"
        << "  modifyMesh       move, split or collapse mesh elements (modifyMeshDict)\n"
        << "  selectCells      cellSets of cells cut by, inside or outside a surface (selectCellsDict)\n"
        << "  snappyRefineMesh refine the cells cut by a surface until its edges are short (snappyRefineMeshDict)\n"
        << "  surfaceInflate   push a surface out along its point normals without self-intersection\n"
        << "  surfaceSplitNonManifolds  split edges with four faces by duplicating points\n"
        << "  surfaceCoarsen   reduce the vertices of a surface (progressive mesh)\n"
        << "  setSet           run batch commands on cell, face and point sets and zones\n"
        << "  surfaceRedistributePar  spread a surface over the processors of a decomposed case\n"
        << "  redistributePar      decompose or reconstruct a case as redistributePar does\n"
        << "  surfaceToPatch   give boundary faces the patch of the nearest surface region\n"
        << "  surfaceClean     collapse short edges and sliver triangles of a surface\n"
        << "  surfaceSplitByTopology  split baffle and multiply connected parts off a surface\n"
        << "  surfaceLambdaMuSmooth  lambda/mu (Taubin) smoothing of a surface\n"
        << "  flattenMesh      flatten the front and back planes of a 2-D mesh\n"
        << "  rotateMesh       rotate the mesh and its vector/tensor fields from one vector onto another\n"
        << "  setsToZones      make zones from the sets of the same name (constant/polyMesh/sets)\n"
        << "  createZones      generate cell, face and point zones (OpenFOAM 13 system/createZonesDict)\n"
        << "  mergeOrSplitBaffles merge baffles (pairs of boundary faces) into internal faces\n"
        << "  createNonConformalCouples  create non-conformal cyclic couples (OpenFOAM 13)\n"
        << "  splitBaffles     duplicate the points shared by the two sides of baffles (OpenFOAM 13)\n"
        << "  zeroDimensionalMesh  one-cell mesh of a zero-dimensional case (OpenFOAM 13)\n"
        << "  foamSetupCHT         multi-region case files from templates (OpenFOAM 13)\n"
        << "  star3ToFoam          pro-STAR v3 mesh to OpenFOAM (OpenFOAM 13)\n"
        << "  setAtmBoundaryLayer  atmospheric boundary layer U, k, epsilon (OpenFOAM 13)\n"
        << "  setWaves         set volume fraction and velocity from constant/waveProperties (OpenFOAM 13)\n"
        << "  transformPoints  translate, rotate and scale the mesh (and rotate fields)\n"
        << "  extrudeMesh      extrude patches of a case into layers of cells (system/extrudeMeshDict)\n"
        << "  extrude2DMesh    extrude a 2-D mesh or surface into a 3-D mesh (system/extrude2DMeshDict)\n"
        << "  foamyHexMesh     3-D conformal Voronoi mesher (system/foamyHexMeshDict), Vela's own algorithm\n"
        << "  foamyQuadMesh    2-D conformal Voronoi mesher (system/foamyQuadMeshDict), Vela's own algorithm\n"
        << "  stitchMesh       couple patch pairs into internal faces (perfect, integral, partial)\n"
        << "  removeFaces      remove the faces of a faceSet by merging the cells on both sides\n"
        << "  attachMesh       re-attach a detached interface from polyMesh/meshModifiers\n"
        << "  splitMesh        detach a faceSet into a master/slave patch pair (attachDetach)\n"
        << "  particleTracks   write the tracks of a cloud's parcels to VTK/particleTracks.vtk\n"
        << "  steadyParticleTracks  write sampled parcel tracks per time to VTK/<time>/particleTracks.vtk\n"
        << "  createExternalCoupledPatchGeometry write the patch geometry of an externalCoupled group\n"
        << "  faceAgglomerate     agglomerate boundary faces for view-factor radiation\n"
        << "  fluentMeshToFoam    convert an ASCII Fluent mesh to polyMesh\n"
        << "  fluent3DMeshToFoam  convert a 3-D ASCII Fluent mesh (any cell shape) to polyMesh\n"
        << "  ideasUnvToFoam      convert an I-DEAS universal (.unv) mesh to polyMesh\n"
        << "  netgenNeutralToFoam convert a Netgen neutral tetrahedral mesh to polyMesh\n"
        << "  tetgenToFoam        convert TetGen .node/.ele/.face files to polyMesh\n"
        << "  mshToFoam           convert an Adventure .msh mesh to polyMesh\n"
        << "  plot3dToFoam        convert an ASCII PLOT3D grid to polyMesh\n"
        << "  gambitToFoam        convert a GAMBIT neutral file to polyMesh\n"
        << "  cfx4ToFoam          convert a CFX-4 geometry file to polyMesh\n"
        << "  star4ToFoam         convert a STAR-CD/PROSTAR v4 mesh to polyMesh\n"
        << "  vtkUnstructuredToFoam convert a legacy ASCII VTK unstructured grid to polyMesh\n"
        << "  fireToFoam          convert an AVL/FIRE polyhedral mesh (.fpma/.fpmb) to polyMesh\n"
        << "  foamToFireMesh      write the mesh as an AVL/FIRE polyhedral mesh (meshExport.fpmb)\n"
        << "  foamToStarMesh      write the mesh as PROSTAR v4 files (meshExport.vrt/.cel/.bnd)\n"
        << "  datToFoam           wedge points of a 2-D structured .dat grid\n"
        << "  boxTurb             divergence-free random turbulence in a box (U, Ek.xy)\n"
        << "  applyBoundaryLayer  1/7th power-law boundary layer in U near walls\n"
        << "  engineSwirl       Bessel-function swirl in U (constant/engineGeometry)\n"
        << "  wallFunctionTable u+ against Re table for tabulated wall functions\n"
        << "  profilingSummary    summarize processors' profiling as (max avg min) values\n"
        << "  foamHelp            list supported boundary conditions, function objects, solvers\n"
        << "  smapToFoam          read a STAR-CD SMAP data file into the start time's fields\n"
        << "  engineCompRatio     geometric compression ratio of an engine case (Vmax/Vmin)\n"
        << "  noise               spectra (Prms, PSD, SPL, 1/3 octaves) of pressure histories\n"
        << "  foamToTetDualMesh   copy vol fields onto a tetDualMesh's points (pointDualAddressing)\n"
        << "  foamUpgradeCyclics  split old-style cyclic patches (mesh and fields)\n"
        << "  setExprFields       set fields from expressions (setExprFieldsDict)\n"
        << "  setExprBoundaryFields  set patch entries from expressions (setExprBoundaryFieldsDict)\n"
        << "  writeMeshObj        write the mesh as OBJ files (points, edges, centres, patches)\n"
        << "  foamMeshToFluent    write the mesh as an ASCII Fluent mesh\n"
        << "  adiabaticFlameT     adiabatic flame temperature over equivalence ratios\n"
        << "  mixtureAdiabaticFlameT adiabatic flame temperature of a mixture\n"
        << "  equilibriumFlameT   equilibrium flame temperature (CO2/H2O dissociation)\n"
        << "  equilibriumCO       equilibrium constants of CO2/O2/H2O dissociation\n"
        << "  ansysToFoam         convert an ANSYS input mesh to polyMesh\n"
        << "  gmshToFoam          convert a Gmsh .msh mesh to polyMesh\n"
        << "  kivaToFoam          convert a KIVA-3V grid (otape17) to polyMesh\n"
        << "  viewFactorsGen      view factors between agglomerated faces (radiation)\n"
        << "  mirrorMesh          mirror the mesh about a plane\n"
        << "  polyDualMesh        convert the mesh to its polyhedral dual\n"
        << "  polyHexcoreMesh     mesh surfaces with an octree hex core (VelaCFD mesher)\n"
        << "  surfaceWrap         wrap messy CAD surfaces into one closed surface (VelaCFD)\n"
        << "  delaunayMesh        tetrahedral mesh inside closed surfaces (VelaCFD)\n"
        << "  surfaceToFMS        convert an STL surface to cfMesh's FMS format (v2412)\n"
        << "  FMSToSurface        convert a cfMesh FMS surface to OBJ, STL or VTK (v2412)\n"
        << "  cartesian2DMesh     2-D mesh from cfMesh's meshDict, built by the poly-hexcore mesher\n"
        << "  refineHexMesh       refine the cells of a cellSet 2x2x2 (hexRef8)\n"
        << "  extrudeToRegionMesh extrude face zones into a new region mesh (film, baffle layers)\n"
        << "  mergeMeshes      append the mesh of one case to another's\n"
        << "  reconstructParMesh join processor meshes by matching their processor faces\n"
        << "  renumberMesh     renumber the cells to reduce the bandwidth\n"
        << "  refineMesh       split cells of a cellSet in chosen directions (system/refineMeshDict)\n"
        << "  setAlphaField    set a volume fraction from a plane, sphere, cylinder or sine wave\n"
        << "  surfaceFeatureExtract  feature edges of surfaces (system/surfaceFeatureExtractDict)\n"
        << "  surfaceFeatures  feature edges of surfaces (OpenFOAM 13 system/surfaceFeaturesDict)\n"
        << "  surfaceRefineRedGreen  split every triangle of a surface into four\n"
        << "  surfaceTransformPoints translate, rotate and scale the points of a surface\n"
        << "  foamDictionary   print, query and change entries of a dictionary file\n"
        << "  foamMergeCase    build this case from a source case and the differences in its .orig files\n"
        << "  foamUnMergeCase  remove the files foamMergeCase wrote\n"
        << "  foamListTimes    list (or remove) the time directories of a case\n"
        << "  foamListRegions  list the regions of constant/regionProperties\n"
        << "  patchSummary     the boundary condition types of the fields on each patch\n"
        << "  createZeroDirectory  0/ fields from system/caseProperties and case set-up templates\n"
        << "  chemkinToFoam    convert CHEMKIN III mechanism/thermo files to OpenFOAM format\n"
        << "  PDRblockMesh     rectilinear polyMesh from system/PDRblockMeshDict\n"
        << "  createBoxTurb    isotropic turbulence box (U, k, div(U)) from constant/createBoxTurbDict\n"
        << "  snappyHexMesh    castellate a hex mesh with refinement regions (first stage)\n"
        << "  snappyHexMeshConfig write the blockMesh/snappyHexMesh dictionaries for constant/geometry (OpenFOAM 13)\n"
        << "  PDRsetFields     PDRFoam blockage/drag fields from obstacle dictionaries\n"
        << "  makeFaMesh       finite-area mesh (constant/faMesh) from system/faMeshDefinition\n"
        << "  checkFaMesh      check the finite-area mesh and report its quality\n"
        << "  writeMorpherCPs  write the control points of volumetric B-spline boxes\n"
        << "  writeActiveDesignVariables  write the active design variables of the boxes\n"
        << "  computeSensitivities  adjoint sensitivities from existing primal and adjoint fields\n\n";
    std::vector<std::string> apps;
    for (const auto& a : applications) apps.push_back(std::string(a.name) + ": " + a.note);
    printList("Applications", apps);
    printList("Momentum transport models", models::availableMomentumTransportModels());
    printList("Boundary conditions", fv::supportedPatchFieldTypes());
    printList("fvOptions sources and constraints", fv::supportedFvOptionTypes());
    printList("Schemes", fv::supportedSchemes());
    printList("Linear solvers",
              {"PCG (PPCG, PPCR as PCG), PBiCGStab (PBiCG as PBiCGStab), smoothSolver, GAMG",
               "preconditioners: none, diagonal, DIC, DILU (FDIC as DIC), GAMG",
               "smoothers: GaussSeidel, symGaussSeidel, DIC, DILU, DICGaussSeidel (multicolour versions)"});
}

// OpenFOAM Foundation (v11+) cases have no `application` (or foamRun) and
// select a solver module with `solver`; the Vela application that solves
// the same equations. Steady modules (ddtSchemes default steadyState) map
// to the SIMPLE applications (incompressibleFluid: unless its PIMPLE loop
// has more than one corrector).
// True for an OpenFOAM 13 legacy application's case (laplacianFoam,
// potentialFoam, ...): its controlDict names no application and no solver,
// and its FoamFile header has no version entry, which v1912 requires.
bool foundationLegacyCase(const std::string& caseDir, const io::ControlDict& c) {
    if (!c.application.empty() || c.dict.findEntry("solver")) return false;
    std::string s;
    try {
        s = io::readFileContents(caseDir + "/system/controlDict");
    } catch (const std::exception&) {
        return false;
    }
    const std::size_t h = s.find("FoamFile");
    if (h == std::string::npos) return false;
    const std::size_t open = s.find('{', h), close = s.find('}', h);
    if (open == std::string::npos || close == std::string::npos || close < open) return false;
    return s.substr(open, close - open).find("version") == std::string::npos;
}

// A foamRun PIMPLE switch turned off that Vela honours, or that changes
// nothing: fluid's `flow off` (thermoFoam), `thermophysics off` in a module
// without thermophysics, `models off` with no fvModels.
bool foamRunSwitchOffSupported(const std::string& caseDir, const std::string& module, const std::string& key) {
    namespace fs = std::filesystem;
    if (key == "flow") return module == "fluid";
    if (key == "thermophysics")
        return module == "incompressibleFluid" || module == "incompressibleVoF" ||
               module == "incompressibleMultiphaseVoF" || module == "incompressibleDriftFlux" ||
               module == "isothermalFluid" || module == "functions";
    return !fs::exists(caseDir + "/constant/fvModels") && !fs::exists(caseDir + "/system/fvModels");
}

// The start time (of the case, or of processor0 in a decomposed one) has the
// field. A restarted case need not keep its 0 directory.
bool startTimeHasField(const std::string& caseDir, const std::string& field) {
    io::ControlDict c;
    try {
        c = io::readControlDict(caseDir);
    } catch (const std::exception&) {
        return std::filesystem::exists(caseDir + "/0/" + field);
    }
    for (const std::string& root : {caseDir, caseDir + "/processor0"}) {
        if (!std::filesystem::exists(root)) continue;
        const auto times = io::listTimes(root);
        if (times.empty()) continue;
        const io::TimeDir* t = &times.front();
        if (c.startFrom == "latestTime") t = &times.back();
        if (c.startFrom == "startTime")
            for (const auto& x : times)
                if (std::abs(x.value - c.startTime) < std::abs(t->value - c.startTime)) t = &x;
        const std::string path = root + "/" + t->name + "/" + field;
        if (std::filesystem::exists(path) || std::filesystem::exists(path + ".gz")) return true;
    }
    return false;
}

std::string foundationModuleApplication(const std::string& caseDir, const std::string& module) {
    bool steady = false;
    try {
        const io::Dictionary s = io::readDictionary(caseDir + "/system/fvSchemes");
        if (const io::Dictionary* d = s.findDict("ddtSchemes")) {
            std::string def;
            d->readIfPresent("default", def);
            steady = def == "steadyState";
        }
    } catch (const std::exception&) {
    }
    namespace fs = std::filesystem;
    // foamRun's PIMPLE switches flow, models and thermophysics (OpenFOAM 13
    // and 14, default on) skip the flow, the fvModels' correct() and the
    // thermophysics in every iteration. Vela runs the fluid module with
    // `flow off` (as thermoFoam); any other switch turned off would be
    // ignored, so it is refused.
    try {
        const io::Dictionary sol = io::readDictionary(caseDir + "/system/fvSolution");
        const char* algorithm = sol.findDict("PIMPLE") ? "PIMPLE" : "SIMPLE";
        if (const io::Dictionary* pd = sol.findDict(algorithm))
            for (const char* key : {"flow", "models", "thermophysics"})
                if (!pd->getOrDefault<bool>(key, true) && !foamRunSwitchOffSupported(caseDir, module, key))
                    io::refuse("foundationDialect", caseDir + "/system/fvSolution: " + algorithm + "/" + key +
                                                        " off in the " + module +
                                                        " module is not supported (Vela would solve it anyway)");
    } catch (const io::UnsupportedError&) {
        throw;
    } catch (const std::exception&) {
    }
    if (module == "functions") {
        // Only the function objects run, on the fields of subSolver (read
        // and kept, the mesh moving).
        std::string sub;
        try {
            io::readControlDict(caseDir).dict.readIfPresent("subSolver", sub);
        } catch (const std::exception&) {
        }
        if (sub != "incompressibleFluid")
            io::refuse("foundationDialect", caseDir + "/system/controlDict: solver functions with subSolver " +
                                                (sub.empty() ? std::string("(none)") : sub) +
                                                " (incompressibleFluid only, for now)");
        // A clouds fvModel function (constant/cloudProperties): the cloud
        // in the frozen flow, as icoUncoupledKinematicParcelFoam.
        if (fs::exists(caseDir + "/constant/cloudProperties"))
            return fs::exists(caseDir + "/constant/dynamicMeshDict") ? "icoUncoupledKinematicParcelDyMFoam"
                                                                     : "icoUncoupledKinematicParcelFoam";
        return "pimpleFoam";
    }
    const bool hasG = fs::exists(caseDir + "/constant/g");
    if (module == "incompressibleFluid") {
        // OpenFOAM 13 runs the PIMPLE loop when steady too (a SIMPLE dict
        // only when there is no PIMPLE one). With one outer and one pressure
        // corrector that is SIMPLE; with more, the PIMPLE application.
        bool pimpleLoop = false;
        try {
            const io::Dictionary sol = io::readDictionary(caseDir + "/system/fvSolution");
            if (const io::Dictionary* pd = sol.findDict("PIMPLE"))
                pimpleLoop =
                    pd->getOrDefault<label>("nOuterCorrectors", 1) > 1 || pd->getOrDefault<label>("nCorrectors", 1) > 1;
        } catch (const std::exception&) {
        }
        return steady && !pimpleLoop ? "simpleFoam" : "pimpleFoam";
    }
    if (module == "fluid" || module == "isothermalFluid") {
        io::setFoundationIsothermal(module == "isothermalFluid");
        // PIMPLE `flow off` (OpenFOAM 13/14): only the thermophysics is
        // solved on the frozen flow, as thermoFoam.
        try {
            const io::Dictionary sol = io::readDictionary(caseDir + "/system/fvSolution");
            const io::Dictionary* pd = sol.findDict("PIMPLE");
            if (!pd) pd = sol.findDict("SIMPLE");
            if (pd && module == "fluid" && !pd->getOrDefault<bool>("flow", true)) return "thermoFoam";
        } catch (const std::exception&) {
        }
        // OpenFOAM 13's steady buoyant fluid runs its pressure correctors.
        if (hasG && steady) io::setFoundationSteadyCorrectors(true);
        if (hasG) return steady ? "buoyantSimpleFoam" : "buoyantPimpleFoam";
        return steady ? "rhoSimpleFoam" : "rhoPimpleFoam";
    }
    if (module == "incompressibleVoF") return "interFoam";
    if (module == "compressibleVoF") {
        // A moving mesh (dynamicMeshDict mover): v1912's DyM variant.
        bool moving = false;
        try {
            if (fs::exists(caseDir + "/constant/dynamicMeshDict"))
                // or a topoChanger (OpenFOAM's mesh.dynamic(): Uf and the
                // moving-mesh forms with the refiner too)
                moving = io::readDictionary(caseDir + "/constant/dynamicMeshDict").found("mover") ||
                         io::readDictionary(caseDir + "/constant/dynamicMeshDict").found("topoChanger");
        } catch (const std::exception&) {
        }
        return moving ? "compressibleInterDyMFoam" : "compressibleInterFoam";
    }
    if (module == "incompressibleMultiphaseVoF") return "multiphaseInterFoam";
    if (module == "compressibleMultiphaseVoF") return "compressibleMultiphaseInterFoam";
    if (module == "incompressibleDriftFlux") return "driftFluxFoam";
    if (module == "multicomponentFluid") {
        // v1912 splits the module by thermo and gravity: reactingFoam
        // (hePsiThermo), rhoReactingFoam (heRhoThermo) and
        // rhoReactingBuoyantFoam (heRhoThermo with constant/g, p_rgh).
        std::string type;
        try {
            const io::Dictionary pp = io::readDictionary(caseDir + "/constant/physicalProperties");
            if (const io::Dictionary* tt = pp.findDict("thermoType")) tt->readIfPresent("type", type);
        } catch (const std::exception&) {
        }
        // The clouds fvModel: reactingParcelFoam (without p_rgh in the
        // Foundation form: ReactingParcelSolver's foundation mode).
        try {
            const io::Dictionary fm = io::readDictionary(caseDir + "/constant/fvModels");
            for (const io::Entry* e : fm.entries())
                if (e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "clouds" &&
                    type == "heRhoThermo" && !startTimeHasField(caseDir, "p_rgh"))
                    return steady ? "simpleReactingParcelFoam" : "reactingParcelFoam";
        } catch (const std::exception&) {
        }
        // The single-step combustion models (infinitelyFastChemistry, ...)
        // with buoyancy (p_rgh at the start time, OpenFOAM 13's buoyancy::New rule) and
        // hePsiThermo: fireFoam's solver (FireSolver, in its Foundation form).
        if (type == "hePsiThermo" && !steady && startTimeHasField(caseDir, "p_rgh")) {
            try {
                const std::string f = io::combustionPropertiesFile(caseDir + "/constant");
                const io::Dictionary cp =
                    io::readDictionary(f.empty() ? caseDir + "/constant/combustionProperties" : f);
                const std::string m = io::combustionModelName(cp, "none");
                if (m == "infinitelyFastChemistry" || m == "EDM" || m == "FSD" || m == "diffusion") return "fireFoam";
            } catch (const std::exception&) {
            }
        }
        // Any other combustion with p_rgh and hePsiThermo: OpenFOAM 13 runs
        // the same buoyant equations whatever the thermo.
        const bool pRgh = type == "hePsiThermo" && hasG && startTimeHasField(caseDir, "p_rgh");
        if (steady || (type != "heRhoThermo" && !pRgh)) return "reactingFoam";
        return hasG ? "rhoReactingBuoyantFoam" : "rhoReactingFoam";
    }
    if (module == "XiFluid") {
        // A moving mesh (dynamicMeshDict mover): XiDyMFoam's solver.
        bool moving = false;
        try {
            io::ParseOptions po;
            po.caseDir = caseDir;
            if (fs::exists(caseDir + "/constant/dynamicMeshDict"))
                moving = io::readDictionary(caseDir + "/constant/dynamicMeshDict", po).found("mover");
        } catch (const std::exception&) {
        }
        return moving ? "XiDyMFoam" : "XiFoam";
    }
    if (module == "isothermalFilm") return "isothermalFilm";
    if (module == "film") return "film";
    if (module == "shockFluid") {
        // A moving mesh (dynamicMeshDict mover): v1912's DyM variant.
        bool moving = false;
        try {
            if (fs::exists(caseDir + "/constant/dynamicMeshDict"))
                moving = io::readDictionary(caseDir + "/constant/dynamicMeshDict").found("mover");
        } catch (const std::exception&) {
        }
        return moving ? "rhoCentralDyMFoam" : "rhoCentralFoam";
    }
    if (module == "multiphaseEuler") return "reactingMultiphaseEulerFoam";
    if (module == "incompressibleDenseParticleFluid") return "DPMFoam";
    if (module == "solidDisplacement") return "solidDisplacementFoam";
    if (module == "movingMesh") return "moveDynamicMesh";
    io::refuse("foundationDialect", caseDir + "/system/controlDict: OpenFOAM Foundation solver module " + module +
                                        " has no Vela equivalent yet; pass -solver <application>");
}

std::string foundationApplication(const std::string& caseDir, const std::string& module) {
    const std::string app = foundationModuleApplication(caseDir, module);
    // The clouds fvModel changes the carrier: refuse it where the solver has
    // no cloud rather than run without it.
    if (app == "reactingParcelFoam" || app == "simpleReactingParcelFoam" || app == "fireFoam" ||
        app == "rhoReactingBuoyantFoam")
        return app;
    const std::string f = caseDir + "/constant/fvModels";
    if (!io::fileExists(f)) return app;
    bool clouds = false;
    try {
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary fm = io::readDictionary(f, po);
        for (const io::Entry* e : fm.entries())
            if (e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "clouds") clouds = true;
    } catch (const std::exception&) {
    }
    if (clouds)
        io::refuse("clouds", f + ": the clouds model with solver " + module + " (" + app +
                                 ") is not supported yet (multicomponentFluid with heRhoThermo or with p_rgh)");
    return app;
}

std::string applicationOf(const std::string& caseDir) {
    // OpenFOAM sets FOAM_EXECUTABLE (unless already set) to the running
    // application, which controlDicts use ("${_${FOAM_EXECUTABLE}};"). The
    // application is not known yet here: read with a name no entry uses.
    const bool unset = std::getenv("FOAM_EXECUTABLE") == nullptr;
    if (unset) platform::setEnv("FOAM_EXECUTABLE", "vela", true);
    io::ControlDict c;
    try {
        c = io::readControlDict(caseDir);
    } catch (...) {
        if (unset) platform::unsetEnv("FOAM_EXECUTABLE");
        throw;
    }
    if (unset) platform::unsetEnv("FOAM_EXECUTABLE");
    std::string module;
    c.dict.readIfPresent("solver", module);
    // OpenFOAM Foundation foamMultiRun: regionSolvers { <region> <module>; }.
    if (const io::Dictionary* rs = c.dict.findDict("regionSolvers");
        rs && (c.application.empty() || c.application == "foamMultiRun") && module.empty()) {
        bool anyEuler = false, anyOther = false;
        for (const io::Entry* e : rs->entries()) {
            const std::string m = e->isStream() ? rs->get<std::string>(e->keyword()) : "";
            if (m != "fluid" && m != "solid" && m != "film" && m != "multicomponentFluid" && m != "compressibleVoF" &&
                m != "multiphaseEuler" && m != "solidDisplacement")
                io::refuse("foundationDialect", caseDir + "/system/controlDict: regionSolvers: region " + e->keyword() +
                                                    " uses module " + m +
                                                    " (fluid, multicomponentFluid, compressibleVoF, multiphaseEuler, "
                                                    "solid, solidDisplacement and film regions are supported)");
            anyEuler = anyEuler || m == "multiphaseEuler";
            anyOther = anyOther || (m != "solid" && m != "multiphaseEuler");
        }
        if (anyEuler) {
            // multiphaseEuler fluid regions beside solids: the multi-region
            // solver with Euler fluid regions.
            if (anyOther)
                io::refuse("foundationDialect", caseDir +
                                                    "/system/controlDict: regionSolvers: multiphaseEuler regions "
                                                    "together with other fluid or film regions (multiphaseEuler and "
                                                    "solid regions are supported)");
            io::setFoundationDialect(true);
            std::cout << "OpenFOAM Foundation foamMultiRun (regionSolvers): running as "
                         "chtMultiRegionTwoPhaseEulerFoam\n";
            return "chtMultiRegionTwoPhaseEulerFoam";
        }
        bool steady = false;
        // No fluid region: steady when every region's ddt is steadyState
        // (the solids' PIMPLE loop runs in SIMPLE mode).
        bool anyFluidModule = false;
        for (const io::Entry* e : rs->entries())
            if (const std::string m = rs->get<std::string>(e->keyword());
                m == "fluid" || m == "multicomponentFluid" || m == "compressibleVoF" || m == "film")
                anyFluidModule = true;
        if (!anyFluidModule) {
            bool allSteady = !rs->entries().empty();
            for (const io::Entry* e : rs->entries()) {
                bool st = false;
                try {
                    const io::Dictionary sch = io::readDictionary(caseDir + "/system/" + e->keyword() + "/fvSchemes");
                    if (const io::Dictionary* d = sch.findDict("ddtSchemes"); d && d->findEntry("default")) {
                        const io::TokenList& t = d->lookupStream("default");
                        st = !t.empty() && t[0].isWord("steadyState");
                    }
                } catch (const std::exception&) {
                }
                allSteady = allSteady && st;
            }
            steady = allSteady;
        }
        for (const io::Entry* e : rs->entries()) {
            if (const std::string m = rs->get<std::string>(e->keyword()); m != "fluid" && m != "multicomponentFluid")
                continue;
            try {
                const io::Dictionary s = io::readDictionary(caseDir + "/system/" + e->keyword() + "/fvSchemes");
                if (const io::Dictionary* d = s.findDict("ddtSchemes"); d && d->findEntry("default")) {
                    const io::TokenList& t = d->lookupStream("default");
                    steady = !t.empty() && t[0].isWord("steadyState");
                }
            } catch (const std::exception&) {
            }
        }
        const std::string app = steady ? "chtMultiRegionSimpleFoam" : "chtMultiRegionFoam";
        if (steady) io::setFoundationSteadyCorrectors(true);
        io::setFoundationDialect(true);
        std::cout << "OpenFOAM Foundation foamMultiRun (regionSolvers): running as " << app << "\n";
        return app;
    }
    if (c.application.empty() && module.empty())
        throw std::runtime_error(caseDir + "/system/controlDict: no `application` entry; pass -solver <name>");
    if (c.application.empty() || c.application == "foamRun") {
        if (module.empty()) throw std::runtime_error(caseDir + "/system/controlDict: foamRun needs a `solver` entry");
        // OpenFOAM 14 rewrote XiFluid (unburnt and burnt gas thermos with
        // MULES): the XiFluid solver takes its OpenFOAM 14 form for these
        // cases and refuses the models it does not have yet.
        // Before foundationApplication, which reads case files (0/U, ...)
        // that may use the Foundation's syntax (values with units).
        io::setFoundationDialect(true);
        const std::string app = foundationApplication(caseDir, module);
        std::cout << "OpenFOAM Foundation solver module " << module << ": running as " << app << "\n";
        return app;
    }
    if (c.application == "foamMultiRun")
        io::refuse("foundationDialect",
                   "controlDict selects foamMultiRun (Foundation multi-region); "
                   "not supported yet, pass -solver chtMultiRegionFoam for an ESI-style case");
    return c.application;
}

// An OpenFOAM Foundation legacy-solver case (OpenFOAM 13 tutorials/legacy,
// run by the solver's own executable): no `application`, `solver` or
// `regionSolvers` entry in the controlDict, and a turbulence model in
// constant/momentumTransport (not turbulenceProperties). Those solvers use
// OpenFOAM 13's own models.
bool legacyFoundationCase(const std::string& caseDir) {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (!fs::exists(fs::path(caseDir) / "constant" / "momentumTransport", ec) ||
        fs::exists(fs::path(caseDir) / "constant" / "turbulenceProperties", ec))
        return false;
    try {
        const io::Dictionary d = io::readDictionary(caseDir + "/system/controlDict");
        return !d.findEntry("application") && !d.findEntry("solver") && !d.findDict("regionSolvers");
    } catch (const std::exception&) {
        return false;
    }
}

// The ESI release whose forms a solver run follows where releases differ
// (io::v2412Dialect()): the case's controlDict banner (v2412 or later:
// v2412's forms; any other or none: v1912's), or VELA_OPENFOAM_DIALECT
// (v1912|v2412). Set before the mesh and fields are built. Foundation
// cases keep their own dialect.
void selectEsiVersion(const std::string& caseDir, std::ostream& out) {
    if (io::foundationDialect()) {
        // Files read from now on (fields, ...) are read as OpenFOAM reads
        // them once its Time exists: #calc results at writePrecision.
        io::setStreamPrecision(io::readControlDict(caseDir).writePrecision);
        // OpenFOAM 14 cases are read with OpenFOAM 13's solver forms, since
        // Vela has none of 14's own yet; the log says so.
        io::setFoundationVersion(io::foundationBannerVersion(caseDir));
        if (const int v = io::foundationVersion(); v >= 14) {
            out << "OpenFOAM " << v << " case: run with OpenFOAM 13 forms (controlDict header)\n";
            io::notices().approximated("system/controlDict", "Version",
                                       "an OpenFOAM " + std::to_string(v) +
                                           " case is run with OpenFOAM 13's solver forms; results can differ where " +
                                           std::to_string(v) + " changed a solver or a default");
        } else if (v > 0 && v < 13) {
            // OpenFOAM 11 and 12 cases (solver modules) run with OpenFOAM
            // 13's forms; differences measured on their own tutorials are
            // named.
            out << "OpenFOAM " << v << " case: run with OpenFOAM 13 forms (controlDict header)\n";
            std::string known;
            try {
                const io::Dictionary d = io::readDictionary(caseDir + "/system/controlDict");
                if (d.findEntry("solver") && d.get<std::string>("solver") == "compressibleVoF")
                    known = " (compressibleVoF: OpenFOAM 12's depthCharge2D tutorial differs by 8e-5 in phi after "
                            "one step)";
            } catch (const std::exception&) {
            }
            io::notices().approximated("system/controlDict", "Version",
                                       "an OpenFOAM " + std::to_string(v) +
                                           " case is run with OpenFOAM 13's solver forms; results can differ where 13 "
                                           "changed a solver or a default" +
                                           known);
        }
        return;
    }
    // A legacy application on an OpenFOAM Foundation case (openfoam.org
    // banner, no foamRun module; OpenFOAM 13's legacy laplacianFoam, ...)
    // runs on OpenFOAM 13's libraries: its face centres and number reading.
    if (io::isFoundationCase(caseDir)) {
        io::setFoundationLegacy(true);
        // Older Foundation releases' applications (OpenFOAM 10 and before
        // had no solver modules) get the same mix: say so.
        if (const int v = io::foundationBannerVersion(caseDir); v > 0 && v < 13) {
            out << "OpenFOAM " << v << " case: run with v1912 solver equations on OpenFOAM 13 library forms\n";
            io::notices().approximated("system/controlDict", "Version",
                                       "an OpenFOAM " + std::to_string(v) +
                                           " case is run with v1912's solver equations on OpenFOAM 13's library "
                                           "forms; results can differ from OpenFOAM " +
                                           std::to_string(v));
        }
        return;
    }
    const char* env = std::getenv("VELA_OPENFOAM_DIALECT");
    const std::string forced = env ? env : "";
    if (!forced.empty() && forced != "v1912" && forced != "v2412")
        throw std::runtime_error("VELA_OPENFOAM_DIALECT must be v1912 or v2412, not '" + forced + "'");
    const int version = forced.empty() ? io::esiBannerVersion(caseDir) : (forced == "v2412" ? 2412 : 0);
    io::setEsiVersion(version);
    io::readOptimisationSwitches(caseDir);
    // A case written by OpenFOAM v2306 or later (ESI) follows v2412's rules
    // where they differ from v1912's (wall distance across touching wall
    // patches, ...).
    if (forced.empty() && version >= 2306) io::setV2412Dialect(true);
    // v1912 is the default and prints nothing (v1912 logs stay as they were).
    if (io::v2412Dialect() || !forced.empty())
        out << "OpenFOAM " << (io::v2412Dialect() ? "v2412" : "v1912") << " forms ("
            << (forced.empty() ? "controlDict header" : "VELA_OPENFOAM_DIALECT") << ")\n";
    // Releases between those Vela follows (v2006 to v2212 and older than
    // v1912 run with v1912's forms, v2306 to v2406 with v2412's) say so
    // once; a case without a version in its header is run with v1912's
    // forms and the log says that without a notice.
    if (forced.empty()) {
        const std::string vs = "v" + std::to_string(version);
        if (version > 0 && version != 1912 && version < 2306) {
            out << "OpenFOAM " << vs << " case: run with v1912 forms and the newer rules dated to " << vs
                << " or earlier (controlDict header)\n";
            io::notices().approximated("system/controlDict", "Version",
                                       "an OpenFOAM " + vs +
                                           " case is run with v1912's solver forms plus the newer rules dated to " +
                                           vs + " or earlier; results can differ where " + vs +
                                           " changed a solver or a default that is not dated yet");
        } else if (version >= 2306 && version < 2412) {
            io::notices().approximated("system/controlDict", "Version",
                                       "an OpenFOAM " + vs +
                                           " case is run with v2412's solver forms, without the rules dated to v2412 "
                                           "itself; results can differ where " + vs +
                                           " differs from v2412 in a rule that is not dated yet");
        } else if (version == 0 && !io::isFoundationCase(caseDir)) {
            out << "No OpenFOAM version in the controlDict header: run with v1912 forms\n";
        }
    }
    // v2606 changed heat diffusion in solids with anisotropic conductivity
    // (harmonic face-normal interpolation whatever the scheme) and with
    // several materials across cell zones. Vela follows v2412 there.
    if (forced.empty() && version >= 2606) {
        namespace fs = std::filesystem;
        std::vector<fs::path> files{fs::path(caseDir) / "constant" / "thermophysicalProperties"};
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(fs::path(caseDir) / "constant", ec))
            if (e.is_directory(ec)) files.push_back(e.path() / "thermophysicalProperties");
        for (const fs::path& f : files) {
            if (!fs::exists(f, ec)) continue;
            std::string text;
            try {
                text = io::readFileContents(f.string());
            } catch (const std::exception&) {
                continue;
            }
            if (text.find("AnIso") == std::string::npos && text.find("pureZoneMixture") == std::string::npos) continue;
            const std::string rel = fs::relative(f, caseDir, ec).string();
            io::notices().approximated(rel, "thermoType",
                                       "v" + std::to_string(version) +
                                           " changed heat diffusion in anisotropic and multi-material solids; "
                                           "Vela follows v2412 here, so solid temperatures can differ from v" +
                                           std::to_string(version));
            out << "OpenFOAM v" << version << " case: solid heat diffusion follows v2412, not v" << version << " ("
                << rel << ")\n";
            break;
        }
    }
}

// OpenFOAM 13 legacy applications that keep their own (v1912-like)
// equations: on an OpenFOAM 13 case they take only OpenFOAM 13's library
// rules (io::setFoundationLegacy, from selectEsiVersion), not the module
// forms of the Foundation dialect (div(phi,K), its stress form, ...).
bool foundationLibraryOnlyApp(const std::string& app) {
    return app == "rhoPorousSimpleFoam" || app == "porousSimpleFoam" || app == "adjointShapeOptimisationFoam";
}

// Runs one case with the solver its controlDict names (or -solver); the log
// goes to `out`, errors to std::cerr.
int runCase(const apps::Options& o, std::ostream& out) {
    std::string app = o.solver;
    try {
        // (-solver: set before the controlDict is read, which may use it.)
        if (!app.empty()) platform::setEnv("FOAM_EXECUTABLE", app.c_str(), false);
        // An OpenFOAM 14 case: its own syntax (values with units, ...) is
        // read from the first file on, the controlDict and what it includes.
        if (const int v = io::foundationBannerVersion(o.caseDir); v >= 14) {
            io::setFoundationDialect(true);
            io::setTypeDictFallback(true);
            io::setFoundationVersion(v);
        }
        if (app.empty()) {
            app = applicationOf(o.caseDir);
        } else if (app == "dsmcFoam" || app == "dsmcInitialise" || app == "mdFoam" || app == "mdEquilibrationFoam") {
            // OpenFOAM 13 keeps these as legacy applications whose
            // controlDicts name no application (v1912's always do).
            platform::setEnv("FOAM_EXECUTABLE", app.c_str(), false);
            const io::ControlDict c = io::readControlDict(o.caseDir);
            if (c.application.empty() && !c.dict.findEntry("solver")) io::setFoundationDialect(true);
        } else if (!foundationLibraryOnlyApp(app) && (foundationLegacyCase(o.caseDir, io::readControlDict(o.caseDir)) ||
                                                      legacyFoundationCase(o.caseDir))) {
            io::setFoundationDialect(true);
        } else if (!foundationLibraryOnlyApp(app) && io::readControlDict(o.caseDir).dict.findEntry("solver")) {
            // An OpenFOAM 13 application (potentialFoam, ...) run on a case
            // of a solver module.
            io::setFoundationDialect(true);
        }
        // (OpenFOAM 14 cases are read in the Foundation dialect from the
        // start; its legacy applications keep their own equations, as on an
        // OpenFOAM 13 case.)
        if (io::foundationVersion() >= 14 && foundationLibraryOnlyApp(app)) io::setFoundationLibraryOnly(true);
        selectEsiVersion(o.caseDir, out);
        // v2412 merged rhoCentralDyMFoam into rhoCentralFoam (the same
        // algorithm, plus LTS on a static mesh): a moving mesh runs as
        // rhoCentralDyMFoam.
        if (app == "rhoCentralFoam" && io::v2412Dialect()) {
            const std::filesystem::path dm = std::filesystem::path(o.caseDir) / "constant" / "dynamicMeshDict";
            if (std::filesystem::exists(dm)) {
                io::ParseOptions po;
                po.caseDir = o.caseDir;
                const io::Dictionary d = io::readDynamicMeshDict(dm.string(), po);
                std::string type = "staticFvMesh";
                d.readIfPresent("dynamicFvMesh", type);
                if (type != "staticFvMesh") app = "rhoCentralDyMFoam";
            }
        }
        // As OpenFOAM's argList (no-op when already set, e.g. under
        // `vela ensemble`, whose threads must not change the environment).
        platform::setEnv("FOAM_EXECUTABLE", app.c_str(), false);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    for (const auto& a : applications) {
        if (app != a.name) continue;
        // (moveDynamicMesh takes -overwrite.)
        bool moveFlagsOnly = a.kind == Kind::moveDynamicMesh && o.pName.empty();
        for (const auto& f : o.appFlags) moveFlagsOnly = moveFlagsOnly && f == "overwrite";
        solvers::MoveDynamicMeshSolver::overwrite() =
            moveFlagsOnly && std::find(o.appFlags.begin(), o.appFlags.end(), "overwrite") != o.appFlags.end();
        if ((!o.appFlags.empty() || !o.pName.empty()) && !moveFlagsOnly && a.kind != Kind::potential &&
            a.kind != Kind::overPotential) {
            std::cerr << "--> VelaCFD FATAL ERROR (vela):\n-" << (o.appFlags.empty() ? "pName" : o.appFlags.front())
                      << " is a potentialFoam option\n";
            return 1;
        }
        const std::string label = "vela (" + app + ")";
        apps::printBanner(out, label.c_str(), o.caseDir);
        switch (a.kind) {
            case Kind::simple:
                return apps::runSolver<solvers::SimpleSolver>(o, label.c_str(), out);
            case Kind::pimple:
                return apps::runSolver<solvers::PimpleSolver>(o, label.c_str(), out);
            case Kind::overPimple:
                return apps::runSolver<solvers::OversetPimpleSolver>(o, label.c_str(), out);
            case Kind::overSimple:
                return apps::runSolver<solvers::OversetSimpleSolver>(o, label.c_str(), out);
            case Kind::porousSimple:
                return apps::runSolver<solvers::PorousSimpleSolver>(o, label.c_str(), out);
            case Kind::srfSimple:
                return apps::runSolver<solvers::SrfSimpleSolver>(o, label.c_str(), out);
            case Kind::srfPimple:
                return apps::runSolver<solvers::SrfPimpleSolver>(o, label.c_str(), out);
            case Kind::adjointShape:
                return apps::runSolver<solvers::AdjointShapeSolver>(o, label.c_str(), out);
            case Kind::adjointOptimisation:
                mem::setHostVisibleArrays();
                solvers::AdjointOptimisationSolver::detectV2412Layout(o.caseDir);
                return apps::runSolver<solvers::AdjointOptimisationSolver>(o, label.c_str(), out);
            case Kind::ico:
                return apps::runSolver<solvers::IcoSolver>(o, label.c_str(), out);
            case Kind::dns:
                return apps::runSolver<solvers::DnsSolver>(o, label.c_str(), out);
            case Kind::shallowWater:
                return apps::runSolver<solvers::ShallowWaterSolver>(o, label.c_str(), out);
            case Kind::potentialFreeSurface:
                return apps::runSolver<solvers::PotentialFreeSurfaceSolver>(o, label.c_str(), out);
            case Kind::potentialFreeSurfaceDyM:
                return apps::runSolver<solvers::PotentialFreeSurfaceDyMSolver>(o, label.c_str(), out);
            case Kind::cavitating:
                return apps::runSolver<solvers::CavitatingSolver>(o, label.c_str(), out);
            case Kind::cavitatingDyM:
                return apps::runSolver<solvers::CavitatingDyMSolver>(o, label.c_str(), out);
            case Kind::nonNewtonianIco:
                return apps::runSolver<solvers::NonNewtonianIcoSolver>(o, label.c_str(), out);
            case Kind::rhoSimple:
                return apps::runSolver<solvers::RhoSimpleSolver>(o, label.c_str(), out);
            case Kind::rhoPimple:
                return apps::runSolver<solvers::RhoPimpleSolver>(o, label.c_str(), out);
            case Kind::reacting:
                return apps::runSolver<solvers::ReactingSolver>(o, label.c_str(), out);
            case Kind::rhoReacting:
                return apps::runSolver<solvers::RhoReactingSolver>(o, label.c_str(), out);
            case Kind::rhoReactingBuoyant:
                return apps::runSolver<solvers::RhoReactingBuoyantSolver>(o, label.c_str(), out);
            case Kind::coldEngine:
                return apps::runSolver<solvers::ColdEngineSolver>(o, label.c_str(), out);
            case Kind::xiEngine:
                return apps::runSolver<solvers::XiEngineSolver>(o, label.c_str(), out);
            case Kind::pdr:
                return apps::runSolver<solvers::PDRSolver>(o, label.c_str(), out);
            case Kind::xi:
                return apps::runSolver<solvers::XiSolver>(o, label.c_str(), out);
            case Kind::xiDyM:
                return apps::runSolver<solvers::XiDyMSolver>(o, label.c_str(), out);
            case Kind::chem:
                return apps::runSolver<solvers::ChemFoamSolver>(o, label.c_str(), out);
            case Kind::surfactant:
                return apps::runSolver<solvers::SurfactantSolver>(o, label.c_str(), out);
            case Kind::sphereSurfactant:
                return apps::runSolver<solvers::SphereSurfactantSolver>(o, label.c_str(), out);
            case Kind::liquidFilm:
                return apps::runSolver<solvers::LiquidFilmSolver>(o, label.c_str(), out);
            case Kind::savageHutter:
                return apps::runSolver<solvers::SavageHutterSolver>(o, label.c_str(), out);
            case Kind::fire:
                return apps::runSolver<solvers::FireSolver>(o, label.c_str(), out);
            case Kind::inter:
                return apps::runSolver<solvers::InterSolver>(o, label.c_str(), out);
            case Kind::interPhaseChange:
                return apps::runSolver<solvers::InterPhaseChangeSolver>(o, label.c_str(), out);
            case Kind::interCondensatingEvaporating:
                return apps::runSolver<solvers::InterCondensatingEvaporatingSolver>(o, label.c_str(), out);
            case Kind::multiphaseInter:
                return apps::runSolver<solvers::MultiphaseInterSolver>(o, label.c_str(), out);
            case Kind::driftFlux:
                return apps::runSolver<solvers::DriftFluxSolver>(o, label.c_str(), out);
            case Kind::twoLiquidMixing:
                return apps::runSolver<solvers::TwoLiquidMixingSolver>(o, label.c_str(), out);
            case Kind::interMixing:
                return apps::runSolver<solvers::InterMixingSolver>(o, label.c_str(), out);
            case Kind::interIso:
                return apps::runSolver<solvers::InterIsoSolver>(o, label.c_str(), out);
            case Kind::twoPhaseEuler:
                return apps::runSolver<solvers::TwoPhaseEulerSolver>(o, label.c_str(), out);
            case Kind::multiphaseEuler:
                return apps::runSolver<solvers::MultiphaseEulerSolver>(o, label.c_str(), out);
            case Kind::compressibleInter:
                return apps::runSolver<solvers::CompressibleInterSolver>(o, label.c_str(), out);
            case Kind::compressibleInterDyM:
                return apps::runSolver<solvers::CompressibleInterDyMSolver>(o, label.c_str(), out);
            case Kind::compressibleInterIso:
                return apps::runSolver<solvers::CompressibleInterIsoSolver>(o, label.c_str(), out);
            case Kind::compressibleMultiphaseInter:
                return apps::runSolver<solvers::CompressibleMultiphaseInterSolver>(o, label.c_str(), out);
            case Kind::icoReactingMultiphaseInter:
                return apps::runSolver<solvers::IcoReactingMultiphaseInterSolver>(o, label.c_str(), out);
            case Kind::boussinesqSimple:
                return apps::runSolver<solvers::BoussinesqSimpleSolver>(o, label.c_str(), out);
            case Kind::boussinesqPimple:
                return apps::runSolver<solvers::BoussinesqPimpleSolver>(o, label.c_str(), out);
            case Kind::buoyantSimple:
                return apps::runSolver<solvers::BuoyantSimpleSolver>(o, label.c_str(), out);
            case Kind::buoyantPimple:
                if (io::foundationDialect() && foundationMeshMoves(o.caseDir))
                    return apps::runSolver<solvers::FoundationMovingBuoyantPimpleSolver>(o, label.c_str(), out);
                return apps::runSolver<solvers::BuoyantPimpleSolver>(o, label.c_str(), out);
            case Kind::overBuoyantPimple:
                return apps::runSolver<solvers::OverBuoyantPimpleSolver>(o, label.c_str(), out);
            case Kind::overInter:
                return apps::runSolver<solvers::OverInterSolver>(o, label.c_str(), out);
            case Kind::overInterPhaseChange:
                return apps::runSolver<solvers::OverInterPhaseChangeSolver>(o, label.c_str(), out);
            case Kind::overCompressibleInter:
                return apps::runSolver<solvers::OverCompressibleInterSolver>(o, label.c_str(), out);
            case Kind::overRhoPimple:
                return apps::runSolver<solvers::OverRhoPimpleSolver>(o, label.c_str(), out);
            case Kind::overRhoSimple:
                return apps::runSolver<solvers::OverRhoSimpleSolver>(o, label.c_str(), out);
            case Kind::rhoPorousSimple:
                return apps::runSolver<solvers::RhoPorousSimpleSolver>(o, label.c_str(), out);
            case Kind::sonic:
                return apps::runSolver<solvers::SonicSolver>(o, label.c_str(), out);
            case Kind::sonicDyM:
                return apps::runSolver<solvers::SonicDyMSolver>(o, label.c_str(), out);
            case Kind::sonicLiquid:
                return apps::runSolver<solvers::SonicLiquidSolver>(o, label.c_str(), out);
            case Kind::rhoPimpleAdiabatic:
                return apps::runSolver<solvers::RhoPimpleAdiabaticSolver>(o, label.c_str(), out);
            case Kind::thermo:
                return apps::runSolver<solvers::ThermoSolver>(o, label.c_str(), out);
            case Kind::rhoCentral:
                return apps::runSolver<solvers::RhoCentralSolver>(o, label.c_str(), out);
            case Kind::rhoCentralDyM:
                return apps::runSolver<solvers::RhoCentralDyMSolver>(o, label.c_str(), out);
            case Kind::chtSimple:
                return apps::runSolver<solvers::ChtMultiRegionSimpleSolver>(o, label.c_str(), out);
            case Kind::cht:
                return apps::runSolver<solvers::ChtMultiRegionPimpleSolver>(o, label.c_str(), out);
            case Kind::chtTwoPhaseEuler:
                return apps::runSolver<solvers::ChtMultiRegionTwoPhaseEulerSolver>(o, label.c_str(), out);
            case Kind::acoustic:
                return apps::runSolver<solvers::AcousticSolver>(o, label.c_str(), out);
            case Kind::isothermalFilm:
                return apps::runSolver<solvers::IsothermalFilmSolver>(o, label.c_str(), out);
            case Kind::film:
                return apps::runSolver<solvers::FilmSolver>(o, label.c_str(), out);
            case Kind::solid:
                return apps::runSolver<solvers::SolidFoamSolver>(o, label.c_str(), out);
            case Kind::scalarTransport:
                return apps::runSolver<solvers::ScalarTransportSolver>(o, label.c_str(), out);
            case Kind::boundary:
                return apps::runSolver<solvers::BoundarySolver>(o, label.c_str(), out);
            case Kind::laplacian:
                return apps::runSolver<solvers::LaplacianSolver>(o, label.c_str(), out);
            case Kind::overLaplacian:
                return apps::runSolver<solvers::OverLaplacianSolver>(o, label.c_str(), out);
            case Kind::moveDynamicMesh:
                return apps::runSolver<solvers::MoveDynamicMeshSolver>(o, label.c_str(), out);
            case Kind::moveMeshApp:
                return apps::runSolver<solvers::MoveMeshSolver>(o, label.c_str(), out);
            case Kind::moveEngineMesh:
                return apps::runSolver<solvers::MoveEngineMeshSolver>(o, label.c_str(), out);
            case Kind::electrostatic:
                return apps::runSolver<solvers::ElectrostaticSolver>(o, label.c_str(), out);
            case Kind::magnetic:
                return apps::runSolver<solvers::MagneticSolver>(o, label.c_str(), out);
            case Kind::mhd:
                return apps::runSolver<solvers::MhdSolver>(o, label.c_str(), out);
            case Kind::financial:
                return apps::runSolver<solvers::FinancialSolver>(o, label.c_str(), out);
            case Kind::solidDisplacement:
                return apps::runSolver<solvers::SolidDisplacementSolver>(o, label.c_str(), out);
            case Kind::solidEquilibriumDisplacement:
                return apps::runSolver<solvers::SolidEquilibriumDisplacementSolver>(o, label.c_str(), out);
            case Kind::dsmc:
                return apps::runSolver<solvers::DsmcSolver>(o, label.c_str(), out);
            case Kind::dsmcInitialise:
                return apps::runSolver<solvers::DsmcInitialiseSolver>(o, label.c_str(), out);
            case Kind::md:
                return apps::runSolver<solvers::MdSolver>(o, label.c_str(), out);
            case Kind::mdEquilibration:
                return apps::runSolver<solvers::MdEquilibrationSolver>(o, label.c_str(), out);
            case Kind::mdInitialise:
                return apps::runSolver<solvers::MdInitialiseSolver>(o, label.c_str(), out);
            case Kind::kinematicParcel:
                if (!o.cloud.empty()) solvers::KinematicParcelSolver::cloudName() = o.cloud;
                return apps::runSolver<solvers::KinematicParcelSolver>(o, label.c_str(), out);
            case Kind::icoUncoupledKinematicParcel:
                if (!o.cloud.empty()) solvers::IcoUncoupledKinematicParcelSolver::cloudName() = o.cloud;
                return apps::runSolver<solvers::IcoUncoupledKinematicParcelSolver>(o, label.c_str(), out);
            case Kind::dpm:
                if (!o.cloud.empty()) solvers::DPMSolver::cloudName() = o.cloud;
                return apps::runSolver<solvers::DPMSolver>(o, label.c_str(), out);
            case Kind::mppic:
                if (!o.cloud.empty()) solvers::DPMSolver::cloudName() = o.cloud;
                solvers::DPMSolver::mppic() = true;
                return apps::runSolver<solvers::DPMSolver>(o, label.c_str(), out);
            case Kind::reactingParcel:
                if (!o.cloud.empty()) solvers::ReactingParcelSolver::cloudName() = o.cloud;
                return apps::runSolver<solvers::ReactingParcelSolver>(o, label.c_str(), out);
            case Kind::mppicInter:
                return apps::runSolver<solvers::MPPICInterSolver>(o, label.c_str(), out);
            case Kind::icoUncoupledKinematicParcelDyM:
                if (!o.cloud.empty()) solvers::IcoUncoupledKinematicParcelSolver::cloudName() = o.cloud;
                return apps::runSolver<solvers::IcoUncoupledKinematicParcelDyMSolver>(o, label.c_str(), out);
            case Kind::uncoupledKinematicParcel:
                if (!o.cloud.empty()) solvers::UncoupledKinematicParcelSolver::cloudName() = o.cloud;
                return apps::runSolver<solvers::UncoupledKinematicParcelSolver>(o, label.c_str(), out);
            case Kind::uncoupledKinematicParcelDyM:
                if (!o.cloud.empty()) solvers::UncoupledKinematicParcelSolver::cloudName() = o.cloud;
                return apps::runSolver<solvers::UncoupledKinematicParcelDyMSolver>(o, label.c_str(), out);
            case Kind::dpmDyM:
                if (!o.cloud.empty()) solvers::DPMSolver::cloudName() = o.cloud;
                return apps::runSolver<solvers::DPMDyMSolver>(o, label.c_str(), out);
            case Kind::mppicDyM:
                if (!o.cloud.empty()) solvers::DPMSolver::cloudName() = o.cloud;
                solvers::DPMSolver::mppic() = true;
                return apps::runSolver<solvers::DPMDyMSolver>(o, label.c_str(), out);
            case Kind::reactingHeterogenousParcel:
                if (!o.cloud.empty()) solvers::ReactingParcelSolver::cloudName() = o.cloud;
                solvers::ReactingParcelSolver::heterogeneous() = true;
                return apps::runSolver<solvers::ReactingParcelSolver>(o, label.c_str(), out);
            case Kind::sprayDyM:
                return apps::runSolver<solvers::SprayDyMSolver>(o, label.c_str(), out);
            case Kind::engineSpray:
                return apps::runSolver<solvers::EngineSpraySolver>(o, label.c_str(), out);
            case Kind::simpleSpray:
                return apps::runSolver<solvers::SimpleSpraySolver>(o, label.c_str(), out);
            case Kind::simpleReactingParcel:
                return apps::runSolver<solvers::SimpleReactingParcelSolver>(o, label.c_str(), out);
            case Kind::coalChemistry:
                return apps::runSolver<solvers::CoalChemistrySolver>(o, label.c_str(), out);
            case Kind::simpleCoalParcel:
                return apps::runSolver<solvers::SimpleCoalParcelSolver>(o, label.c_str(), out);
            case Kind::spray:
                return apps::runSolver<solvers::SpraySolver>(o, label.c_str(), out);
            case Kind::potential:
            case Kind::overPotential: {
                auto& po = solvers::PotentialSolver::options();
                for (const auto& f : o.appFlags) {
                    po.writep = po.writep || f == "writep";
                    po.writephi = po.writephi || f == "writephi";
                    po.writePhi = po.writePhi || f == "writePhi";
                    po.initialiseUBCs = po.initialiseUBCs || f == "initialiseUBCs";
                    // (OpenFOAM 13 names it -functionObjects.)
                    po.withFunctionObjects =
                        po.withFunctionObjects || f == "withFunctionObjects" || f == "functionObjects";
                }
                if (!o.pName.empty()) po.pName = o.pName;
                if (a.kind == Kind::overPotential)
                    return apps::runSolver<solvers::OverPotentialSolver>(o, label.c_str(), out);
                return apps::runSolver<solvers::PotentialSolver>(o, label.c_str(), out);
            }
        }
    }
    std::string when;
    for (const auto& p : planned)
        if (app == p.first) when = std::string(" (planned for ") + p.second + ")";
    std::string list;
    for (const auto& a : applications) list += std::string(list.empty() ? "" : ", ") + a.name;
    std::cerr << "--> VelaCFD FATAL ERROR (vela):\nunsupported [application]: " << app << " is not supported yet"
              << when << ". Supported: " << list << " (see vela -help)\n";
    return 2;
}

}  // namespace

namespace {

// `-parallel` of a utility that works on each processor mesh on its own.
void perProcessorTopoSetCheck(const std::vector<std::string>& args);

int perProcessor(const std::string& tool, const std::vector<std::string>& args,
                 int (*run)(const std::vector<std::string>&)) {
    try {
        if (tool == "topoSet") perProcessorTopoSetCheck(args);
        std::vector<std::string> a = args;
        if (tool == "checkMesh")
            for (std::size_t i = 0; i < a.size(); ++i)
                if (a[i] == "-writeFields" && i + 1 < a.size()) {
                    // (Quality fields on processor patches need the
                    // neighbouring processor's cells.)
                    io::notices().ignored("system", "-writeFields " + a[i + 1],
                                          "checkMesh -parallel writes no quality fields");
                    a.erase(a.begin() + static_cast<std::ptrdiff_t>(i), a.begin() + static_cast<std::ptrdiff_t>(i) + 2);
                    break;
                }
        // (topoSet: the set sizes summed over the processors, as OpenFOAM's)
        return utilities::runPerProcessor(tool, a, run, tool == "topoSet");
    } catch (const io::UnsupportedError& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << tool << "):\n" << e.what() << "\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << tool << "):\n" << e.what() << "\n";
        return 1;
    }
}

// topoSet -parallel per processor: sources that look across processors
// (a flood from a point, the nearest cell, a surface's inside) are refused.
void perProcessorTopoSetCheck(const std::vector<std::string>& args) {
    std::string caseDir = ".", dict;
    for (std::size_t i = 0; i + 1 < args.size(); ++i) {
        if (args[i] == "-case") caseDir = args[i + 1];
        if (args[i] == "-dict") dict = args[i + 1];
    }
    std::filesystem::path p = dict.empty()
                                  ? std::filesystem::path(caseDir) / "system" / "topoSetDict"
                                  : (std::filesystem::path(dict).is_absolute() ? std::filesystem::path(dict)
                                                                               : std::filesystem::path(caseDir) / dict);
    if (std::filesystem::is_directory(p)) p /= "topoSetDict";
    std::ifstream in(p);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    for (const char* src : {"regionToCell", "regionToFace", "nearestToCell", "nearestToPoint", "surfaceToCell",
                            "surfaceToPoint", "regionsToCell", "holeToFace", "targetVolumeToCell"})
        if (text.find(src) != std::string::npos)
            io::refuse("topoSet", std::string("-parallel with source ") + src + " (it looks across processors)");
    // OpenFOAM synchronises point sets over the processor patches (a point
    // a cell selects on one side is in the other side's set too) and counts
    // a cell's neighbours across them; run per processor these would differ
    // silently.
    for (const char* src : {"cellToPoint", "faceToPoint", "nbrToCell"})
        if (text.find(src) != std::string::npos)
            io::refuse("topoSet", std::string("-parallel with source ") + src +
                                      " (OpenFOAM synchronises it across processors; run topoSet before decomposePar)");
}

}  // namespace

int main(int argc, char** argv) {
    // `vela -listCommands`: the OpenFOAM application names `vela -solver`
    // runs and the utilities, one per line ("solver <name>" or "utility
    // <name>"); the OpenFOAM run environment (share/openfoam-env) makes its
    // command shims from it.
    if (argc == 2 && std::string(argv[1]) == "-listCommands") {
        for (const Application& a : applications) std::cout << "solver " << a.name << "\n";
        std::ostringstream help;
        std::streambuf* old = std::cout.rdbuf(help.rdbuf());
        printHelp();
        std::cout.rdbuf(old);
        std::istringstream in(help.str());
        bool utilities = false;
        for (std::string line; std::getline(in, line);) {
            if (line.rfind("Utilities", 0) == 0) {
                utilities = true;
                continue;
            }
            if (utilities && !line.empty() && line[0] != ' ') break;  // the next section
            if (!utilities || line.size() < 3 || line[0] != ' ' || line[1] != ' ' || line[2] == ' ') continue;
            std::cout << "utility " << line.substr(2, line.find(' ', 2) - 2) << "\n";
        }
        return 0;
    }
    vela::utilities::registerZonalInternalField();
    // -fileHandler, -ioRanks and -roots (any application or utility).
    try {
        io::fileHandler::takeOptions(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela):\n" << e.what() << "\n";
        return 1;
    }
    // OpenFOAM's argList sets FOAM_EXECUTABLE to the application name unless
    // it is already set; a utility runs as its OpenFOAM name.
    if (argc > 1 && argv[1][0] != '-') platform::setEnv("FOAM_EXECUTABLE", argv[1], false);
    // Utilities on an OpenFOAM Foundation case use OpenFOAM 13's dialect.
    if (argc > 1 && argv[1][0] != '-' && std::string(argv[1]) != "ensemble") {
        std::string caseDir = ".";
        for (int i = 2; i + 1 < argc; ++i)
            if (std::string(argv[i]) == "-case") caseDir = argv[i + 1];
        if (io::isFoundationCase(caseDir)) {
            io::setFoundationDialect(true);
            // OpenFOAM 14: model coefficients in a "<type>" sub-dictionary.
            if (const int v = io::foundationBannerVersion(caseDir); v >= 14) {
                io::setFoundationVersion(v);
                io::setTypeDictFallback(true);
            }
            // Utilities keep OpenFOAM 13 non-conformal couples as they are
            // (solvers below read them as cyclicAMI pairs).
            io::setNonConformalAsAMI(false);
        } else {
            // An ESI case's banner release (v2412 forms).
            io::setEsiVersion(io::esiBannerVersion(caseDir));
            io::readOptimisationSwitches(caseDir);
        }
    }
    if (argc > 1 && std::string(argv[1]) == "ensemble") {
        io::setNonConformalAsAMI(true);
        return apps::runEnsemble(std::vector<std::string>(argv + 2, argv + argc), runCase);
    }
    if (argc > 1 && std::string(argv[1]) == "setFields")
        return utilities::runSetFields(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "decomposePar") {
        io::setKeepOf14PatchForms(true);
        return utilities::runDecomposePar(std::vector<std::string>(argv + 2, argv + argc));
    }
    if (argc > 1 && std::string(argv[1]) == "reconstructPar") {
        io::setKeepOf14PatchForms(true);
        return utilities::runReconstructPar(std::vector<std::string>(argv + 2, argv + argc));
    }
    if (argc > 1 && std::string(argv[1]) == "mapFields")
        return utilities::runMapFields(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "checkMesh") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end()) {
            // The plain report: the serial check of the merged mesh, with
            // the processors' sums where OpenFOAM's decomposed run prints
            // them. Options that write sets or fields, or look at other
            // times, run per processor.
            bool plain = true;
            std::string region;
            for (std::size_t i = 0; i < args.size(); ++i) {
                const std::string& a = args[i];
                if ((a == "-case" || a == "-region") && i + 1 < args.size()) {
                    if (a == "-region") region = args[i + 1];
                    ++i;
                    continue;
                }
                if (a != "-parallel" && a != "-noTopology") plain = false;
            }
            if (plain) {
                utilities::MergedCaseHooks hooks;
                hooks.keepDecomposedFields = true;
                hooks.leaveUndecomposedMesh = true;
                hooks.exact = true;
                hooks.beforeRun = [region](const std::vector<label>&, const std::string& root) {
                    std::vector<std::string> dirs;
                    for (label p = 0;; ++p) {
                        const std::filesystem::path d = std::filesystem::path(root) /
                                                        ("processor" + std::to_string(p)) / "constant" / region /
                                                        "polyMesh";
                        if (!std::filesystem::is_directory(d)) break;
                        dirs.push_back(d.lexically_normal().string());
                    }
                    utilities::setCheckMeshProcessorMeshes(dirs);
                };
                const int rc = utilities::runOnMergedCase("checkMesh", args, utilities::runCheckMesh, hooks);
                utilities::setCheckMeshProcessorMeshes({});
                return rc;
            }
            return perProcessor("checkMesh", args, utilities::runCheckMesh);
        }
        return utilities::runCheckMesh(args);
    }
    if (argc > 1 && std::string(argv[1]) == "lumpedPointZones")
        return utilities::runLumpedPointZones(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "lumpedPointForces")
        return utilities::runLumpedPointForces(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "lumpedPointMovement")
        return utilities::runLumpedPointMovement(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamToVTK")
        return utilities::runFoamToVTK(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "topoSet") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end()) {
            return perProcessor("topoSet", args, utilities::runTopoSet);
        }
        return utilities::runTopoSet(args);
    }
    if (argc > 1 && std::string(argv[1]) == "blockMesh")
        return utilities::runBlockMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "createPatch") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end()) {
            try {
                return utilities::runCreatePatchParallel(args);
            } catch (const io::UnsupportedError& e) {
                std::cerr << "--> VelaCFD FATAL ERROR (vela createPatch):\n" << e.what() << "\n";
                return 2;
            } catch (const std::exception& e) {
                std::cerr << "--> VelaCFD FATAL ERROR (vela createPatch):\n" << e.what() << "\n";
                return 1;
            }
        }
        return utilities::runCreatePatch(args);
    }
    if (argc > 1 && std::string(argv[1]) == "subsetMesh") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end() &&
            io::isFoundationCase(std::filesystem::current_path().string())) {
            // OpenFOAM 13: each processor keeps its own selected cells, so a
            // kept cell stays on its processor (the cell map of the merged
            // run).
            utilities::MergedCaseHooks hooks;
            hooks.parentCells = [](const std::string&, label) { return utilities::subsetMeshLastCellMap(); };
            return utilities::runOnMergedCase("subsetMesh", args, utilities::runSubsetMesh, hooks);
        }
        return utilities::runSubsetMesh(args);
    }
    if (argc > 1 && std::string(argv[1]) == "changeDictionary") {
        // -parallel: each processor's files changed on their own, as
        // OpenFOAM's changeDictionary -parallel does.
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end())
            return perProcessor("changeDictionary", args, utilities::runChangeDictionary);
        return utilities::runChangeDictionary(args);
    }
    if (argc > 1 && std::string(argv[1]) == "createZones")
        return utilities::runCreateZones(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "createBaffles") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end())
            return utilities::runOnMergedCase("createBaffles", args, utilities::runCreateBaffles);
        return utilities::runCreateBaffles(args);
    }
    if (argc > 1 && std::string(argv[1]) == "surfacePointMerge")
        return utilities::runSurfacePointMerge(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceSplitByPatch")
        return utilities::runSurfaceSplitByPatch(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceFeatureConvert")
        return utilities::runSurfaceFeatureConvert(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceMeshConvert")
        return utilities::runSurfaceMeshConvert(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "objToVTK")
        return utilities::runObjToVTK(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceCheck")
        return utilities::runSurfaceCheck(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceInertia")
        return utilities::runSurfaceInertia(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamFormatConvert")
        return utilities::runFoamFormatConvert(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamDataToFluent")
        return utilities::runFoamDataToFluent(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "pdfPlot")
        return utilities::runPdfPlot(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "combinePatchFaces")
        return utilities::runCombinePatchFaces(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "collapseEdges")
        return utilities::runCollapseEdges(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "PDRMesh")
        return utilities::runPDRMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "refineWallLayer")
        return utilities::runRefineWallLayer(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "splitCells")
        return utilities::runSplitCells(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "postChannel")
        return utilities::runPostChannel(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceMeshImport")
        return utilities::runSurfaceMeshImport(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceMeshExport")
        return utilities::runSurfaceMeshExport(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "singleCellMesh")
        return utilities::runSingleCellMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "slopeMesh")
        return utilities::runSlopeMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "releaseAreaMapping")
        return utilities::runReleaseAreaMapping(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamToGMV")
        return utilities::runFoamToGMV(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceMeshExtract")
        return utilities::runSurfaceMeshExtract(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamToSurface")
        return utilities::runFoamToSurface(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "cumulativeDisplacement")
        return utilities::runCumulativeDisplacement(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "insideCells")
        return utilities::runInsideCells(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamToEnsightParts")
        return utilities::runFoamToEnsightParts(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamToEnsight")
        return utilities::runFoamToEnsight(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "orientFaceZone")
        return utilities::runOrientFaceZone(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "deformedGeom")
        return utilities::runDeformedGeom(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "createROMfields")
        return utilities::runCreateROMfields(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "temporalInterpolate")
        return utilities::runTemporalInterpolate(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamRestoreFields")
        return utilities::runFoamRestoreFields(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "postProcess")
        return utilities::runPostProcess(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamPostProcess") {
        // OpenFOAM 13's foamPostProcess -solver <module> runs the function
        // objects with that solver module's fields and models: the solver's
        // own -postProcess.
        bool withSolver = false;
        for (int i = 2; i + 1 < argc; ++i) withSolver = withSolver || std::string(argv[i]) == "-solver";
        // -solver multiphaseEuler with populationBalanceSetSizeDistribution
        // functions (system/<name> of that type) is foamPostProcess's own.
        if (withSolver) {
            std::string dir = ".";
            for (int i = 2; i + 1 < argc; ++i)
                if (std::string(argv[i]) == "-case") dir = argv[i + 1];
            for (int i = 2; i + 1 < argc; ++i) {
                if (std::string(argv[i]) != "-func") continue;
                const std::string file = dir + "/system/" + argv[i + 1];
                if (!std::filesystem::is_regular_file(file)) continue;
                io::ParseOptions po;
                po.caseDir = dir;
                po.foundation = true;
                io::Dictionary d = io::readDictionary(file, po);
                if (const io::Dictionary* sub = d.findDict(argv[i + 1])) d = *sub;
                if (d.getOrDefault<std::string>("type", "") == "populationBalanceSetSizeDistribution")
                    withSolver = false;
            }
        }
        if (!withSolver) return utilities::runFoamPostProcess(std::vector<std::string>(argv + 2, argv + argc));
        static std::string postFlag = "-postProcess";
        std::vector<char*> pargs{argv[0]};
        std::string caseDir = ".";
        for (int i = 2; i + 1 < argc; ++i)
            if (std::string(argv[i]) == "-case") caseDir = argv[i + 1];
        for (int i = 2; i < argc; ++i) {
            if (std::string(argv[i]) == "-solver" && i + 1 < argc) {
                // The module runs as foamRun runs the case: it must be the
                // controlDict's solver.
                std::string module;
                io::readControlDict(caseDir).dict.readIfPresent("solver", module);
                if (module != argv[i + 1]) {
                    std::cerr << "--> VelaCFD FATAL ERROR (vela foamPostProcess):\nunsupported [foamPostProcess]: "
                                 "-solver "
                              << argv[i + 1] << " in a case whose controlDict solver is "
                              << (module.empty() ? std::string("not set") : module) << "\n";
                    return 2;
                }
                ++i;
                continue;
            }
            pargs.push_back(argv[i]);
        }
        pargs.push_back(postFlag.data());
        int pargc = static_cast<int>(pargs.size());
        char** pargv = pargs.data();
        apps::Options po;
        if (!apps::parseOptions(pargc, pargv, "vela", true, po)) return 1;
        if (!apps::startParallel(pargc, pargv, "vela", po)) return 2;
        io::setNonConformalAsAMI(true);
        io::setSolverDimensionChecks(true);
        return runCase(po, std::cout);
    }
    if (argc > 1 && std::string(argv[1]) == "refinementLevel")
        return utilities::runRefinementLevel(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "autoPatch")
        return utilities::runAutoPatch(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "zipUpMesh")
        return utilities::runZipUpMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceLambdaMuSmooth")
        return utilities::runSurfaceLambdaMuSmooth(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "selectCells")
        return utilities::runSelectCells(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceInflate")
        return utilities::runSurfaceInflate(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceSplitNonManifolds")
        return utilities::runSurfaceSplitNonManifolds(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceCoarsen")
        return utilities::runSurfaceCoarsen(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "setSet")
        return utilities::runSetSet(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "redistributePar")
        return utilities::runRedistributePar(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceRedistributePar")
        return utilities::runSurfaceRedistributePar(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "modifyMesh")
        return utilities::runModifyMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceHookUp")
        return utilities::runSurfaceHookUp(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfacePatch")
        return utilities::runSurfacePatch(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceToPatch")
        return utilities::runSurfaceToPatch(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceClean")
        return utilities::runSurfaceClean(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceSplitByTopology")
        return utilities::runSurfaceSplitByTopology(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceAdd")
        return utilities::runSurfaceAdd(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceSubset")
        return utilities::runSurfaceSubset(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceOrient")
        return utilities::runSurfaceOrient(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceFind")
        return utilities::runSurfaceFind(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceMeshInfo")
        return utilities::runSurfaceMeshInfo(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceConvert")
        return utilities::runSurfaceConvert(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "flattenMesh")
        return utilities::runFlattenMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "rotateMesh")
        return utilities::runRotateMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "setsToZones")
        return utilities::runSetsToZones(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "mergeOrSplitBaffles")
        return utilities::runMergeOrSplitBaffles(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "createNonConformalCouples")
        return utilities::runCreateNonConformalCouples(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "splitBaffles") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end())
            return utilities::runOnMergedCase("splitBaffles", args, utilities::runSplitBaffles);
        return utilities::runSplitBaffles(args);
    }
    if (argc > 1 && std::string(argv[1]) == "setWaves")
        return utilities::runSetWaves(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "snappyHexMeshConfig")
        return utilities::runSnappyHexMeshConfig(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "setAtmBoundaryLayer")
        return utilities::runSetAtmBoundaryLayer(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "star3ToFoam")
        return utilities::runStar3ToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamSetupCHT")
        return utilities::runFoamSetupCHT(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "zeroDimensionalMesh")
        return utilities::runZeroDimensionalMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceFeatureExtract")
        return utilities::runSurfaceFeatureExtract(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceFeatures")
        return utilities::runSurfaceFeatures(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "setAlphaField")
        return utilities::runSetAlphaField(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "snappyRefineMesh")
        return utilities::runSnappyRefineMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "refineMesh") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end()) {
            // Each new cell stays on its parent's processor (the cellMap
            // refineMesh writes beside the mesh). OpenFOAM's refineMesh
            // reads no fields: the decomposed ones are left as they are.
            utilities::MergedCaseHooks hooks;
            hooks.keepDecomposedFields = true;
            // As OpenFOAM's: only the processor meshes change, each with
            // its own cellMap (v2412), the log shows the processors' sums.
            hooks.leaveUndecomposedMesh = true;
            hooks.beforeRun = [&args](const std::vector<label>& cellProc, const std::string& root) {
                utilities::setRefineMeshParallelLog(cellProc, root);
                utilities::stashRefineMeshProcessorMeshes(root, args);
            };
            // Each processor mesh refined on its own, as OpenFOAM's
            // decomposed refineMesh does, for its face and point numbering.
            hooks.exactMeshes = [](const std::string& root, const std::string& rel) {
                return utilities::refineMeshExactProcessorMeshes(root, rel);
            };
            hooks.procAddressing = [] {
                return io::foundationDialect() ? utilities::MergedCaseHooks::ProcAddressing::remove
                                               : utilities::MergedCaseHooks::ProcAddressing::keepOld;
            };
            // OpenFOAM 13/14 write each processor mesh after a topology
            // change: the compact note in owner and neighbour, and (OpenFOAM
            // 14, which reads the processor patches back from file) the
            // processor group on the processor patches.
            hooks.afterProcessorMesh = [](const std::string& dir) {
                if (!io::foundationDialect()) return;
                namespace fs = std::filesystem;
                static const std::regex note(
                    R"re(note(\s+)"nPoints: (\d+) nCells: (\d+) nFaces: (\d+) nInternalFaces: (\d+)";)re");
                for (const char* f : {"owner", "neighbour"}) {
                    const fs::path file = fs::path(dir) / f;
                    if (!fs::exists(file)) continue;
                    const std::string text = io::readFileContents(file.string());
                    const std::string out = std::regex_replace(
                        text, note, "note$1\"nPoints:$2  nCells:$3  nFaces:$4  nInternalFaces:$5\";",
                        std::regex_constants::format_first_only);
                    if (out != text) io::writeFileContents(file.string(), out, false);
                }
                if (io::foundationVersion() < 14) return;
                const fs::path boundary = fs::path(dir) / "boundary";
                if (!fs::exists(boundary)) return;
                const std::string text = io::readFileContents(boundary.string());
                static const std::regex proc(R"re((\n(\s+)type(\s+)processor;\n)(?!\s+inGroups))re");
                const std::string out =
                    std::regex_replace(text, proc, "$1$2inGroups        List<word> 1(processor);\n");
                if (out != text) io::writeFileContents(boundary.string(), out, false);
            };
            hooks.parentCells = [](const std::string& meshDir, label) {
                // (written to <time>/polyMesh/cellMap, also with -overwrite;
                // OpenFOAM 13/14's refineMesh writes no map: the parent
                // cells it was asked for, beside the merged case's system)
                namespace fs = std::filesystem;
                for (fs::path d = fs::path(meshDir).parent_path(); !d.empty() && d != d.parent_path();
                     d = d.parent_path()) {
                    if (!fs::is_directory(d / "system")) continue;
                    if (io::fileExists((d / ".velaRefineMeshParentCells").string()))
                        return io::readSetLabels((d / ".velaRefineMeshParentCells").string());
                    break;
                }
                const fs::path caseDir = fs::path(meshDir).parent_path().parent_path();
                std::error_code ec;
                for (const auto& e : fs::directory_iterator(caseDir, ec)) {
                    const fs::path map = e.path() / "polyMesh" / "cellMap";
                    if (e.is_directory(ec) && io::fileExists(map.string())) return io::readSetLabels(map.string());
                }
                return std::vector<label>{};
            };
            const auto run = [](const std::vector<std::string>& sargs) {
                std::string c = ".";
                for (std::size_t i = 0; i + 1 < sargs.size(); ++i)
                    if (sargs[i] == "-case") c = sargs[i + 1];
                utilities::setRefineMeshParentCellsFile(
                    (std::filesystem::path(c) / ".velaRefineMeshParentCells").string());
                const int rc = utilities::runRefineMesh(sargs);
                utilities::setRefineMeshParentCellsFile("");
                return rc;
            };
            const int rc = utilities::runOnMergedCase("refineMesh", args, run, hooks);
            utilities::clearRefineMeshProcessorStash();
            utilities::setRefineMeshParallelLog({}, "");
            return rc;
        }
        return utilities::runRefineMesh(args);
    }
    if (argc > 1 && std::string(argv[1]) == "renumberMesh")
        return utilities::runRenumberMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamListTimes")
        return utilities::runFoamListTimes(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamListRegions")
        return utilities::runFoamListRegions(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "snappyHexMesh")
        return utilities::runSnappyHexMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "createBoxTurb")
        return utilities::runCreateBoxTurb(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "PDRblockMesh")
        return utilities::runPDRblockMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "PDRsetFields")
        return utilities::runPDRsetFields(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "chemkinToFoam")
        return utilities::runChemkinToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "createZeroDirectory")
        return utilities::runCreateZeroDirectory(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "patchSummary") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end()) {
            return perProcessor("patchSummary", args, utilities::runPatchSummary);
        }
        return utilities::runPatchSummary(args);
    }
    if (argc > 1 && std::string(argv[1]) == "foamDictionary")
        return utilities::runFoamDictionary(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamMergeCase")
        return utilities::runFoamMergeCase(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamUnMergeCase")
        return utilities::runFoamUnMergeCase(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceTransformPoints")
        return utilities::runSurfaceTransformPoints(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceRefineRedGreen")
        return utilities::runSurfaceRefineRedGreen(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "reconstructParMesh")
        return utilities::runReconstructParMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "mergeMeshes")
        return utilities::runMergeMeshes(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "createExternalCoupledPatchGeometry")
        return utilities::runCreateExternalCoupledPatchGeometry(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "faceAgglomerate")
        return utilities::runFaceAgglomerate(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "viewFactorsGen")
        return utilities::runViewFactorsGen(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "netgenNeutralToFoam")
        return utilities::runNetgenNeutralToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "star4ToFoam")
        return utilities::runStar4ToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "applyBoundaryLayer")
        return utilities::runApplyBoundaryLayer(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "engineSwirl")
        return utilities::runEngineSwirl(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "wallFunctionTable")
        return utilities::runWallFunctionTable(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "profilingSummary")
        return utilities::runProfilingSummary(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "smapToFoam")
        return utilities::runSmapToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "engineCompRatio")
        return utilities::runEngineCompRatio(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "noise")
        return utilities::runNoise(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamToTetDualMesh")
        return utilities::runFoamToTetDualMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamHelp") {
        std::vector<std::string> names;
        for (const auto& a : applications) names.push_back(a.name);
        return utilities::runFoamHelp(std::vector<std::string>(argv + 2, argv + argc), names);
    }
    if (argc > 1 && std::string(argv[1]) == "setExprFields")
        return utilities::runSetExprFields(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "mapFieldsPar")
        return utilities::runMapFieldsPar(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "makeFaMesh")
        return utilities::runMakeFaMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && (std::string(argv[1]) == "writeMorpherCPs" || std::string(argv[1]) == "writeActiveDesignVariables"))
        return utilities::runAdjointPreProcessing(argv[1], std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "computeSensitivities") {
        apps::Options o;
        for (int i = 2; i < argc; ++i) {
            const std::string a = argv[i];
            if (a == "-case" && i + 1 < argc) {
                o.caseDir = argv[++i];
            } else if (a == "-strict") {
                o.strict = true;
            } else if (a == "-help" || a == "--help") {
                std::cout << "Usage: vela computeSensitivities [-case dir] [-strict]\n";
                return 0;
            } else {
                std::cerr << "--> VelaCFD FATAL ERROR (vela computeSensitivities):\nunsupported: option " << a << "\n";
                return 2;
            }
        }
        mem::setHostVisibleArrays();
        solvers::AdjointOptimisationSolver::setSensitivitiesOnly(true);
        solvers::AdjointOptimisationSolver::detectV2412Layout(o.caseDir);
        return apps::runSolver<solvers::AdjointOptimisationSolver>(o, "computeSensitivities");
    }
    if (argc > 1 && std::string(argv[1]) == "checkFaMesh")
        return utilities::runCheckFaMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "writeMeshObj")
        return utilities::runWriteMeshObj(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "setExprBoundaryFields")
        return utilities::runSetExprBoundaryFields(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamUpgradeCyclics")
        return utilities::runFoamUpgradeCyclics(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamToStarMesh")
        return utilities::runFoamToStarMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamToFireMesh")
        return utilities::runFoamToFireMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "fireToFoam")
        return utilities::runFireToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "vtkUnstructuredToFoam")
        return utilities::runVtkUnstructuredToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "cfx4ToFoam")
        return utilities::runCfx4ToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "gambitToFoam")
        return utilities::runGambitToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "plot3dToFoam")
        return utilities::runPlot3dToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "mshToFoam")
        return utilities::runMshToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "tetgenToFoam")
        return utilities::runTetgenToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "ideasUnvToFoam")
        return utilities::runIdeasUnvToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "fluent3DMeshToFoam")
        return utilities::runFluent3DMeshToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "fluentMeshToFoam")
        return utilities::runFluentMeshToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "adiabaticFlameT")
        return utilities::runAdiabaticFlameT(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "mixtureAdiabaticFlameT")
        return utilities::runMixtureAdiabaticFlameT(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "equilibriumFlameT")
        return utilities::runEquilibriumFlameT(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "equilibriumCO")
        return utilities::runEquilibriumCO(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamMeshToFluent")
        return utilities::runFoamMeshToFluent(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "boxTurb")
        return utilities::runBoxTurb(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "datToFoam")
        return utilities::runDatToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "ansysToFoam")
        return utilities::runAnsysToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "kivaToFoam")
        return utilities::runKivaToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "gmshToFoam")
        return utilities::runGmshToFoam(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "mirrorMesh")
        return utilities::runMirrorMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "polyDualMesh")
        return utilities::runPolyDualMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceToFMS")
        return utilities::runSurfaceToFMS(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "FMSToSurface")
        return utilities::runFMSToSurface(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "delaunayMesh")
        return utilities::runDelaunayMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "surfaceWrap")
        return utilities::runSurfaceWrap(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "cartesian2DMesh")
        return utilities::runCartesian2DMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "polyHexcoreMesh")
        return utilities::runPolyHexcoreMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "refineHexMesh")
        return utilities::runRefineHexMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "extrudeToRegionMesh") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end() &&
            io::isFoundationCase(std::filesystem::current_path().string())) {
            // OpenFOAM 13: each processor extrudes its own faces, so a region
            // cell goes to the processor of the cell its face belongs to; the
            // mesh extruded from keeps its cells.
            utilities::MergedCaseHooks hooks;
            hooks.parentCells = [](const std::string& meshDir, label) {
                const utilities::ExtrudedRegionCells& r = utilities::extrudeToRegionMeshLastCells();
                if (!r.region.empty() &&
                    std::filesystem::path(meshDir).lexically_normal().parent_path().filename() == r.region)
                    return r.parents;
                return std::vector<label>{};
            };
            return utilities::runOnMergedCase("extrudeToRegionMesh", args, utilities::runExtrudeToRegionMesh, hooks);
        }
        return utilities::runExtrudeToRegionMesh(args);
    }
    if (argc > 1 && std::string(argv[1]) == "steadyParticleTracks")
        return utilities::runSteadyParticleTracks(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "stitchMesh")
        return utilities::runStitchMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "removeFaces")
        return utilities::runRemoveFaces(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "attachMesh")
        return utilities::runAttachMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "splitMesh")
        return utilities::runSplitMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "particleTracks")
        return utilities::runParticleTracks(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamyHexMesh")
        return utilities::runFoamyHexMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "foamyQuadMesh")
        return utilities::runFoamyQuadMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "extrude2DMesh")
        return utilities::runExtrude2DMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "extrudeMesh")
        return utilities::runExtrudeMesh(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "transformPoints")
        return utilities::runTransformPoints(std::vector<std::string>(argv + 2, argv + argc));
    if (argc > 1 && std::string(argv[1]) == "splitMeshRegions") {
        const std::vector<std::string> args(argv + 2, argv + argc);
        if (std::find(args.begin(), args.end(), "-parallel") != args.end()) {
            // A region's cells come from the cells cellRegionAddressing names.
            utilities::MergedCaseHooks hooks;
            hooks.parentCells = [](const std::string& meshDir, label) {
                // (OpenFOAM 14 writes none: the split leaves a private copy)
                for (const char* n : {"/cellRegionAddressing", "/.velaCellRegionAddressing"}) {
                    const std::string f = meshDir + n;
                    if (io::fileExists(f)) return io::readSetLabels(f);
                }
                return std::vector<label>{};
            };
            const auto run = [](const std::vector<std::string>& a) {
                utilities::setSplitMeshRegionsPrivateAddressing(true);
                const int rc = utilities::runSplitMeshRegions(a);
                utilities::setSplitMeshRegionsPrivateAddressing(false);
                return rc;
            };
            return utilities::runOnMergedCase("splitMeshRegions", args, run, hooks);
        }
        return utilities::runSplitMeshRegions(args);
    }
    // `vela dsmcInitialise ...` is `vela -solver dsmcInitialise ...` (and
    // the same for mdInitialise).
    std::vector<char*> args(argv, argv + argc);
    std::string solverFlag = "-solver";
    if (argc > 1 && (std::string(argv[1]) == "dsmcInitialise" || std::string(argv[1]) == "mdInitialise"))
        args.insert(args.begin() + 1, solverFlag.data());
    argc = static_cast<int>(args.size());
    // argv[argc] is a null pointer, as MPI_Init expects (it walks argv to
    // the null when it records the command line).
    args.push_back(nullptr);
    argv = args.data();
    apps::Options o;
    if (!apps::parseOptions(argc, argv, "vela", true, o)) return 1;
    if (o.version) {
        std::cout << "VelaCFD " << VELA_VERSION_STRING << "\n";
        return 0;
    }
    if (o.help) {
        printHelp();
        return 0;
    }
    if (!apps::startParallel(argc, argv, "vela", o)) return 2;
    io::setNonConformalAsAMI(true);
    io::setRequireStartTime(true);
    io::setSolverDimensionChecks(true);
    return runCase(o, std::cout);
}
