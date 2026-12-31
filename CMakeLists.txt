cmake_minimum_required(VERSION 3.24)

project(VelaCFD VERSION 0.12.1 DESCRIPTION "GPU-native finite-volume CFD with OpenFOAM case compatibility" LANGUAGES CXX)

option(VELA_ENABLE_CUDA "Build the CUDA backend (otherwise the CPU reference backend)" ON)
option(VELA_SINGLE_PRECISION "Use float instead of double for vela::scalar" OFF)
option(VELA_BUILD_TESTS "Build unit tests" ON)
option(VELA_ENABLE_OPENMP "Use OpenMP in the CPU backend" ON)
option(VELA_ENABLE_MPI "Build with MPI for decomposed (multi-GPU) runs when an MPI library is found" ON)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(VELA_ENABLE_CUDA)
  # Default targets: A100 (80), RTX 30xx (86), RTX 40xx (89), H100 (90).
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES 80 86 89 90)
  endif()
  # Static CUDA runtime: binaries run on any machine with a driver, no toolkit needed.
  if(NOT DEFINED CMAKE_CUDA_RUNTIME_LIBRARY)
    set(CMAKE_CUDA_RUNTIME_LIBRARY Static)
  endif()
  enable_language(CUDA)
  set(CMAKE_CUDA_STANDARD 17)
  set(CMAKE_CUDA_STANDARD_REQUIRED ON)
  find_package(CUDAToolkit REQUIRED)
endif()

if(NOT VELA_ENABLE_CUDA AND VELA_ENABLE_OPENMP)
  find_package(OpenMP)
endif()

# ---------------------------------------------------------------------------
# Sources.
#   VELA_HOST_SOURCES: plain C++ (parsing, mesh topology, setup code).
#   VELA_CUDA_SOURCES: files that launch kernels (include vela/core/exec.hpp);
#                      compiled by nvcc in CUDA builds, by the C++ compiler in
#                      CPU builds.
# Add new files to the matching list.
# ---------------------------------------------------------------------------
set(VELA_HOST_SOURCES
  src/thermo/chemistry_isat.cpp
  src/core/profile.cpp
  src/core/env.cpp
  src/core/case_local.cpp
  src/core/host_parallel.cpp
  src/mesh/poly_mesh.cpp
  src/mesh/geometry.cpp
  src/mesh/box_mesh.cpp
  src/mesh/coupling.cpp
  src/mesh/ncc_mesh_phi.cpp
  src/mesh/ncc_remap.cpp
  src/mesh/ncc/ncc_mesh.cpp
  src/mesh/ncc/patch_intersection.cpp
  src/mesh/ncc/polygon_triangulate.cpp
  src/mesh/ncc/stitcher.cpp
  src/mesh/ncc/tri_intersect.cpp
  src/mesh/mapped.cpp
  src/mesh/mesh_to_mesh.cpp
  src/mesh/hex_refinement.cpp
  src/mesh/layer_addition_removal.cpp
  src/mesh/hexcore_octree.cpp
  src/mesh/layer_addition.cpp
  src/mesh/surface_offset.cpp
  src/mesh/refined_base_mesh.cpp
  src/mesh/dynamic_refinement.cpp
  src/mesh/cell_volume_weights.cpp
  src/mesh/gather_mesh.cpp
  src/mesh/overset.cpp
  src/mesh/overset_distributed.cpp
  src/mesh/overset_cell_volume_weight.cpp
  src/io/lexer.cpp
  src/io/values.cpp
  src/io/dictionary.cpp
  src/io/parser.cpp
  src/io/foundation_configs.cpp
  src/io/calc_expression.cpp
  src/io/expression.cpp
  src/io/writer.cpp
  src/io/file_handler.cpp
  src/io/mesh_io.cpp
  src/io/point_mesh_boundary.cpp
  src/io/field_io.cpp
  src/io/case.cpp
  src/io/foundation_fv_models.cpp
  src/io/notices.cpp
  src/functionObjects/function_object.cpp
  src/functionObjects/interface_tracking_fos.cpp
  src/functionObjects/func_specs.cpp
  src/functionObjects/solver_info.cpp
  src/functionObjects/point_interpolation.cpp
  src/functionObjects/stream_line.cpp
  src/functionObjects/wall_bounded_stream_line.cpp
  src/parallel/comm.cpp
  src/parallel/split_ami.cpp
  src/parallel/split_ncc.cpp
)
set(VELA_HOST_SOURCES ${VELA_HOST_SOURCES}
  src/linalg/ldu_addressing.cpp
  src/fv/schemes.cpp
  src/fv/fv_dicts.cpp
  src/models/wall_functions.cpp
  src/fv/coded_library.cpp
)

# Headers written next to codedFixedValue code, embedded in the library.
file(READ ${PROJECT_SOURCE_DIR}/src/fv/coded/vela_coded_api.H VELA_CODED_API_TEXT)
file(READ ${PROJECT_SOURCE_DIR}/src/fv/coded/vela_coded_abi.h VELA_CODED_ABI_TEXT)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
  ${PROJECT_SOURCE_DIR}/src/fv/coded/vela_coded_api.H ${PROJECT_SOURCE_DIR}/src/fv/coded/vela_coded_abi.h)
# Each text becomes raw string literals of at most 30000 characters (a
# single literal past 65536 characters is not portable: clang -Werror
# refuses it).
function(vela_raw_chunks text out)
  string(LENGTH "${text}" n)
  set(res "")
  set(i 0)
  while(i LESS n)
    string(SUBSTRING "${text}" ${i} 30000 part)
    string(APPEND res "    R\"VELACODED(${part})VELACODED\",\n")
    math(EXPR i "${i} + 30000")
  endwhile()
  set(${out} "${res}" PARENT_SCOPE)
endfunction()
vela_raw_chunks("${VELA_CODED_API_TEXT}" VELA_CODED_API_CHUNKS)
vela_raw_chunks("${VELA_CODED_ABI_TEXT}" VELA_CODED_ABI_CHUNKS)
configure_file(src/fv/coded/coded_texts.cpp.in ${PROJECT_BINARY_DIR}/generated/coded_texts.cpp @ONLY)
list(APPEND VELA_HOST_SOURCES ${PROJECT_BINARY_DIR}/generated/coded_texts.cpp)
set(VELA_CUDA_SOURCES
  src/core/memory.cpp
  src/core/fill.cpp
  src/core/deferred.cpp
  src/mesh/fv_mesh.cpp
  src/mesh/device_geometry.cpp
  src/mesh/overset_overlap_device.cpp
  src/mesh/ordered_wave.cpp
  src/models/wall_distance_device.cpp
  src/solvers/laplacian_motion_device.cpp
  src/linalg/vector_ops.cpp
  src/linalg/ldu_matrix.cpp
  src/linalg/solver.cpp
  src/linalg/krylov.cpp
  src/linalg/preconditioners.cpp
  src/linalg/gamg.cpp
  src/linalg/gathered.cpp
  src/linalg/sequential_pcg.cpp
  src/fv/fv_context.cpp
  src/fv/vol_field.cpp
  src/fv/patch_fields.cpp
  src/fv/thermal_shell_patch_field.cpp
  src/fv/velocity_film_shell_patch_field.cpp
  src/fv/vibration_shell_patch_field.cpp
  src/fv/electrostatic_deposition_patch_field.cpp
  src/fv/derived_patch_fields.cpp
  src/fv/turbulent_inlet_patch_fields.cpp
  src/fv/dfsem_kernels.cpp
  src/fv/boundary_data.cpp
  src/fv/time_varying_mapped_patch_field.cpp
  src/fv/mapped_mixed_field_patch_field.cpp
  src/fv/expr_patch_fields.cpp
  src/fv/free_surface_patch_fields.cpp
  src/fv/wave_models.cpp
  src/fv/foundation_waves.cpp
  src/fv/level_set13.cpp
  src/fv/wave13_patch_fields.cpp
  src/fv/wave_patch_fields.cpp
  src/fv/jump_cyclic.cpp
  src/fv/srf.cpp
  src/fv/coded_patch_fields.cpp
  src/fv/coded_patch_function1.cpp
  src/fv/acmi_scaling.cpp
  src/fv/coded_source.cpp
  src/fv/function1.cpp
  src/fv/fv_matrix.cpp
  src/fv/fv_ops.cpp
  src/fv/fvc_reconstruct.cpp
  src/fv/fvc_smooth.cpp
  src/fv/mules.cpp
  src/fv/iso_advection.cpp
  src/fv/iso_advection_device.cpp
  src/fv/mplic.cpp
  src/fv/fv_options.cpp
  src/fv/fv_option_sources.cpp
  src/fv/fv_option_topo.cpp
  src/fv/fv_option_mass_source.cpp
  src/fv/fv_option_propeller_disk.cpp
  src/fv/fv_option_volume_blockage.cpp
  src/fv/fv_option_ou_force.cpp
  src/fv/fv_option_wave_damping.cpp
  src/fv/fv_option_solid_thermal_equilibrium.cpp
  src/fv/fv_option_atm.cpp
  src/fv/sorption_patch_fields.cpp
  src/fv/fv_option_vof_turbulence_damping.cpp
  src/fv/fv_option_mangroves.cpp
  src/fv/fv_option_energy.cpp
  src/fv/mesh_motion.cpp
  src/fv/table_file.cpp
  src/fv/overset.cpp
  src/fv/mrf.cpp
  src/models/momentum_transport.cpp
  src/models/k_epsilon.cpp
  src/models/pdr_k_epsilon.cpp
  src/models/realizable_ke.cpp
  src/models/launder_sharma_ke.cpp
  src/models/low_re_k_epsilon.cpp
  src/models/nonlinear_k_epsilon.cpp
  src/models/q_zeta.cpp
  src/models/kkl_omega.cpp
  src/models/k_omega_sst_sas.cpp
  src/models/v2f.cpp
  src/models/k_epsilon_phit_f.cpp
  src/models/k_l.cpp
  src/models/spalart_allmaras.cpp
  src/models/les.cpp
  src/models/les_filter.cpp
  src/models/dynamic_k_eqn.cpp
  src/models/dynamic_lagrangian.cpp
  src/models/reynolds_stress.cpp
  src/models/generalized_newtonian.cpp
  src/models/maxwell.cpp
  src/models/des.cpp
  src/models/k_omega_sst_lm.cpp
  src/models/viscosity.cpp
  src/models/k_omega_sst.cpp
  src/solvers/case_fields.cpp
  src/solvers/incompressible.cpp
  src/solvers/simple.cpp
  src/solvers/steady_residual_notice.cpp
  src/solvers/srf.cpp
  src/solvers/adjoint_optimisation.cpp
  src/solvers/adjoint_turbulence.cpp
  src/solvers/adjoint_parameterisation.cpp
  src/solvers/adjoint_shape.cpp
  src/solvers/adjoint_topology.cpp
  src/solvers/adjoint_topology_iso.cpp
  src/solvers/adjoint_isqp.cpp
  src/solvers/adjoint_mma.cpp
  src/solvers/adjoint_komega_sst.cpp
  src/solvers/adjoint_shape_isqp.cpp
  src/solvers/basic.cpp
  src/solvers/boundary.cpp
  src/solvers/basic_more.cpp
  src/solvers/move_dynamic_mesh.cpp
  src/solvers/over_basic.cpp
  src/solvers/acoustic_foam.cpp
  src/solvers/isothermal_film.cpp
  src/solvers/electromagnetics.cpp
  src/solvers/dns.cpp
  src/solvers/shallow_water.cpp
  src/solvers/potential_free_surface.cpp
  src/solvers/pimple.cpp
  src/solvers/laplacian_motion.cpp
  src/solvers/coded_motion.cpp
  src/solvers/point_smoothing_motion.cpp
  src/solvers/lumped_point_movement.cpp
  src/solvers/wave_maker.cpp
  src/solvers/engine_motion.cpp
  src/solvers/multi_valve_engine_motion.cpp
  src/solvers/engine.cpp
  src/solvers/interface_tracking.cpp
  src/solvers/interface_tracking_fa.cpp
  src/solvers/sixdof_motion.cpp
  src/solvers/body_motion.cpp
  src/solvers/rigid_body_motion.cpp
  src/solvers/moving_mesh.cpp
  src/solvers/overset_pimple.cpp
  src/solvers/over_buoyant.cpp
  src/solvers/inter_overset.cpp
  src/solvers/over_inter.cpp
  src/solvers/over_inter_phase_change.cpp
  src/solvers/over_rho_pimple.cpp
  src/solvers/over_rho_simple.cpp
  src/solvers/mesh_refinement.cpp
  src/solvers/mesh_to_mesh_change.cpp
  src/solvers/inter.cpp
  src/solvers/compressible_inter.cpp
  src/solvers/compressible_vof_cavitation.cpp
  src/solvers/compressible_vof_film_transfer.cpp
  src/solvers/compressible_vof_mass_source.cpp
  src/solvers/compressible_vof_clouds.cpp
  src/solvers/inter_vof_cavitation.cpp
  src/solvers/inter_phase_transport.cpp
  src/solvers/compressible_inter_iso.cpp
  src/solvers/cavitating.cpp
  src/solvers/compressible_inter_phase_transport.cpp
  src/solvers/compressible_multiphase_inter.cpp
  src/solvers/ico_reacting_multiphase_inter.cpp
  src/solvers/inter_phase_change.cpp
  src/solvers/inter_condensating_evaporating.cpp
  src/solvers/multiphase_inter.cpp
  src/solvers/drift_flux.cpp
  src/solvers/two_liquid_mixing.cpp
  src/solvers/inter_mixing.cpp
  src/solvers/inter_iso.cpp
  src/solvers/two_phase_euler.cpp
  src/solvers/two_phase_euler_models.cpp
  src/solvers/reacting_multiphase_euler.cpp
  src/solvers/reacting_multiphase_alpha.cpp
  src/solvers/reacting_multiphase_pressure.cpp
  src/solvers/reacting_multiphase_face.cpp
  src/solvers/reacting_phase_change.cpp
  src/solvers/reacting_wall_boiling.cpp
  src/solvers/euler_cht.cpp
  src/solvers/reacting_iate.cpp
  src/solvers/reacting_phase_forces.cpp
  src/solvers/reacting_population_balance.cpp
  src/solvers/reacting_population_balance_of13.cpp
  src/solvers/reacting_phase_transfer.cpp
  src/solvers/reacting_species.cpp
  src/solvers/reacting_interface_composition.cpp
  src/solvers/reacting_face_momentum.cpp
  src/solvers/two_phase_euler_face.cpp
  src/solvers/two_phase_euler_of13.cpp
  src/solvers/two_phase_euler_of13_boiling.cpp
  src/solvers/two_phase_euler_of13_motion.cpp
  src/solvers/multiphase_euler.cpp
  src/solvers/p_rgh.cpp
  src/solvers/boussinesq.cpp
  src/solvers/buoyant.cpp
  src/solvers/buoyant_cloud.cpp
  src/solvers/radiation.cpp
  src/solvers/laser_dtrm.cpp
  src/solvers/surface_film.cpp
  src/solvers/thermal_baffle.cpp
  src/solvers/external_coupled.cpp
  src/solvers/solid_displacement.cpp
  src/lagrangian/track_mesh.cpp
  src/lagrangian/kinematic_cloud.cpp
  src/lagrangian/cloud13.cpp
  src/lagrangian/reacting_settings.cpp
  src/lagrangian/point_interpolation.cpp
  src/lagrangian/pair_collision.cpp
  src/lagrangian/mppic.cpp
  src/lagrangian/cloud_files.cpp
  src/lagrangian/dsmc_cloud.cpp
  src/lagrangian/md_cloud.cpp
  src/solvers/lagrangian.cpp
  src/solvers/kinematic_parcel.cpp
  src/solvers/dsmc.cpp
  src/solvers/md.cpp
  src/solvers/dpm.cpp
  src/solvers/mppic_inter.cpp
  src/solvers/reacting_parcel.cpp
  src/solvers/cht_multi_region.cpp
  src/solvers/compressible.cpp
  src/solvers/rho_central.cpp
  src/solvers/reacting.cpp
  src/solvers/single_step.cpp
  src/solvers/species.cpp
  src/solvers/chem.cpp
  src/solvers/fire.cpp
  src/solvers/pyrolysis.cpp
  src/solvers/xi.cpp
  src/solvers/xi14.cpp
  src/solvers/pdr.cpp
  src/solvers/active_baffles.cpp
  src/thermo/chemistry.cpp
  src/solvers/sonic_liquid.cpp
  src/solvers/thermo_foam.cpp
  src/thermo/fluid_thermo.cpp
  src/thermo/liquid_properties.cpp
  src/functionObjects/forces.cpp
  src/functionObjects/propeller_info.cpp
  src/functionObjects/dmd.cpp
  src/functionObjects/dmd_linalg.cpp
  src/functionObjects/comfort_age.cpp
  src/functionObjects/propeller_info.cpp
  src/functionObjects/scalar_transport.cpp
  src/functionObjects/electric_potential.cpp
  src/functionObjects/graph_function_object.cpp
  src/functionObjects/foam_report.cpp
  src/functionObjects/wall_fields.cpp
  src/functionObjects/external_coupled_function_object.cpp
  src/functionObjects/field_functions.cpp
  src/functionObjects/zone_sub_mesh.cpp
  src/functionObjects/field_operations.cpp
  src/functionObjects/obukhov_length.cpp
  src/functionObjects/field_utilities.cpp
  src/functionObjects/euler_function_objects.cpp
  src/functionObjects/map_fields.cpp
  src/functionObjects/energy_spectrum.cpp
  src/functionObjects/reaction_function_objects.cpp
  src/functionObjects/extract_eulerian_particles.cpp
  src/functionObjects/cloud_function_objects.cpp
  src/functionObjects/coded_function_object.cpp
  src/utilities/topo_sources.cpp
  src/utilities/set_fields.cpp
  src/utilities/decomposition.cpp
  src/utilities/poly_faces.cpp
  src/utilities/par.cpp
  src/utilities/refinement_history.cpp
  src/utilities/field_files.cpp
  src/utilities/cloud_files.cpp
  src/utilities/subset_mesh.cpp
  src/utilities/mesh_subset.cpp
  src/utilities/split_mesh_regions.cpp
  src/utilities/create_baffles.cpp
  src/utilities/coupled_order13.cpp
  src/utilities/create_zones.cpp
  src/utilities/merge_or_split_baffles.cpp
  src/utilities/split_baffles.cpp
  src/utilities/create_non_conformal_couples.cpp
  src/utilities/non_conformal13.cpp
  src/utilities/set_waves.cpp
  src/utilities/snappy_hex_mesh_config.cpp
  src/utilities/zero_dimensional_mesh.cpp
  src/utilities/foam_setup_cht.cpp
  src/utilities/star3_to_foam.cpp
  src/utilities/set_atm_boundary_layer.cpp
  src/utilities/duplicate_points.cpp
  src/utilities/sets_to_zones.cpp
  src/utilities/surface_convert.cpp
  src/utilities/surface_orient.cpp
  src/utilities/zip_up_mesh.cpp
  src/utilities/transform_points.cpp
  src/utilities/create_external_coupled_patch_geometry.cpp
  src/utilities/face_agglomerate.cpp
  src/utilities/primitive_patch.cpp
  src/utilities/view_factors_gen.cpp
  src/utilities/mirror_mesh.cpp
  src/utilities/poly_dual_mesh.cpp
  src/utilities/shape_mesh.cpp
  src/utilities/gmsh_to_foam.cpp
  src/utilities/kiva_to_foam.cpp
  src/utilities/ansys_to_foam.cpp
  src/utilities/dat_to_foam.cpp
  src/utilities/fa_mesh_tools.cpp
  src/fa/fa_mesh.cpp
  src/fa/fa_operators.cpp
  src/fa/film_ibm.cpp
  src/fa/kinematic_thin_film.cpp
  src/fa/external_file_source.cpp
  src/fa/kirchhoff_shell.cpp
  src/fa/thermal_shell.cpp
  src/fa/fa_io.cpp
  src/solvers/finite_area.cpp
  src/solvers/savage_hutter.cpp
  src/utilities/box_turb.cpp
  src/utilities/foam_mesh_to_fluent.cpp
  src/utilities/thermo_tools.cpp
  src/utilities/fluent_mesh_to_foam.cpp
  src/utilities/fluent_reader.cpp
  src/utilities/fluent_3d_mesh_to_foam.cpp
  src/utilities/ideas_unv_to_foam.cpp
  src/utilities/tet_mesh_converters.cpp
  src/utilities/plot3d_to_foam.cpp
  src/utilities/gambit_to_foam.cpp
  src/utilities/star4_to_foam.cpp
  src/utilities/vtk_unstructured_to_foam.cpp
  src/utilities/foam_to_fire_mesh.cpp
  src/utilities/foam_to_star_mesh.cpp
  src/utilities/apply_boundary_layer.cpp
  src/utilities/adjoint_preprocessing.cpp
  src/utilities/engine_swirl.cpp
  src/utilities/wall_function_table.cpp
  src/utilities/profiling_summary.cpp
  src/utilities/foam_help.cpp
  src/utilities/smap_to_foam.cpp
  src/utilities/engine_comp_ratio.cpp
  src/utilities/noise.cpp
  src/utilities/foam_to_tet_dual_mesh.cpp
  src/utilities/foam_upgrade_cyclics.cpp
  src/utilities/set_expr_boundary_fields.cpp
  src/utilities/set_expr_fields.cpp
  src/utilities/write_mesh_obj.cpp
  src/utilities/map_fields_par.cpp
  src/utilities/vol_expr.cpp
  src/utilities/poly_hexcore_mesh.cpp
  src/utilities/poly_hexcore_from_snappy.cpp
  src/utilities/cfmesh_tools.cpp
  src/utilities/surface_wrap.cpp
  src/utilities/delaunay_mesh.cpp
  src/utilities/fms_io.cpp
  src/utilities/refine_hex_mesh.cpp
  src/utilities/extrude_mesh.cpp
  src/utilities/extrude_to_region_mesh.cpp
  src/utilities/merge_meshes.cpp
  src/utilities/reconstruct_par_mesh.cpp
  src/utilities/refine_mesh.cpp
  src/utilities/set_alpha_field.cpp
  src/utilities/surface_feature_extract.cpp
  src/utilities/tri_surface_io.cpp
  src/utilities/surface_refine_red_green.cpp
  src/utilities/surface_transform_points.cpp
  src/utilities/meshed_surface_io.cpp
  src/utilities/surface_lambda_mu_smooth.cpp
  src/utilities/auto_patch.cpp
  src/utilities/obj_to_vtk.cpp
  src/utilities/surface_mesh_convert.cpp
  src/utilities/surface_feature_convert.cpp
  src/utilities/refinement_level.cpp
  src/utilities/post_process.cpp
  src/utilities/cell_decomposer.cpp
  src/utilities/time_selector.cpp
  src/utilities/foam_restore_fields.cpp
  src/utilities/surface_inertia.cpp
  src/utilities/surface_check.cpp
  src/utilities/foam_format_convert.cpp
  src/utilities/temporal_interpolate.cpp
  src/utilities/create_rom_fields.cpp
  src/utilities/deformed_geom.cpp
  src/utilities/orient_face_zone.cpp
  src/utilities/foam_to_ensight.cpp
  src/utilities/inside_cells.cpp
  src/utilities/surface_mesh_extract.cpp
  src/utilities/foam_to_surface.cpp
  src/utilities/cumulative_displacement.cpp
  src/utilities/foam_to_gmv.cpp
  src/utilities/foam_data_to_fluent.cpp
  src/utilities/single_cell_mesh.cpp
  src/utilities/slope_mesh.cpp
  src/utilities/release_area_mapping.cpp
  src/utilities/surface_mesh_import.cpp
  src/utilities/post_channel.cpp
  src/utilities/refine_wall_layer.cpp
  src/utilities/split_cells.cpp
  src/utilities/pdf_plot.cpp
  src/utilities/pdr_mesh.cpp
  src/utilities/collapse_edges.cpp
  src/utilities/combine_patch_faces.cpp
  src/utilities/surface_to_patch.cpp
  src/utilities/surface_patch.cpp
  src/utilities/extrude_2d_mesh.cpp
  src/utilities/delaunay_2d.cpp
  src/utilities/foamy_quad_mesh.cpp
  src/utilities/foamy_hex_mesh.cpp
  src/utilities/delaunay_3d.cpp
  src/utilities/particle_tracks.cpp
  src/utilities/split_mesh.cpp
  src/utilities/attach_mesh.cpp
  src/utilities/remove_faces.cpp
  src/utilities/stitch_mesh.cpp
  src/utilities/sliding_interface.cpp
  src/utilities/surface_hook_up.cpp
  src/utilities/modify_mesh.cpp
  src/utilities/select_cells.cpp
  src/utilities/surface_cell_classification.cpp
  src/utilities/snappy_refine_mesh.cpp
  src/utilities/surface_inflate.cpp
  src/utilities/surface_split_non_manifolds.cpp
  src/utilities/surface_coarsen.cpp
  src/utilities/set_set.cpp
  src/utilities/surface_redistribute_par.cpp
  src/utilities/redistribute_par.cpp
  src/utilities/topo_change.cpp
  src/utilities/foam_dictionary.cpp
  src/utilities/foam_list.cpp
  src/utilities/create_zero_directory.cpp
  src/utilities/create_zero_directory_templates.cpp
  src/utilities/chemkin_to_foam.cpp
  src/utilities/pdr_block_mesh.cpp
  src/utilities/create_box_turb.cpp
  src/utilities/snappy_hex_mesh.cpp
  src/utilities/snappy_parallel.cpp
  src/utilities/snappy_distribute.cpp
  src/utilities/mesh_quality.cpp
  src/utilities/ami_log.cpp
  src/utilities/mesh_cutter.cpp
  src/utilities/hex_refinement_faces.cpp
  src/utilities/pdr_set_fields.cpp
  src/utilities/renumber_mesh.cpp
  src/utilities/change_dictionary.cpp
  src/utilities/map_fields.cpp
  src/utilities/create_patch.cpp
  src/utilities/patch_entries.cpp
  src/utilities/block_mesh.cpp
  src/utilities/check_mesh.cpp
  src/utilities/foam_to_vtk.cpp
  src/utilities/lumped_point_tools.cpp
  src/utilities/topo_set.cpp
  src/utilities/per_processor.cpp
  src/functionObjects/field_modifiers.cpp
  src/functionObjects/iso_surface.cpp
  src/functionObjects/sets.cpp
  src/functionObjects/sets_of13.cpp
  src/functionObjects/iso_surface_cell.cpp
  src/functionObjects/iso_surface_topo.cpp
  src/functionObjects/area_write.cpp
  src/functionObjects/vtk_write.cpp
  src/functionObjects/ensight_write.cpp
  src/parallel/device_comm.cpp
  src/parallel/processor_patches.cpp
  src/parallel/shared_points.cpp
  src/parallel/remote_cells.cpp
  src/parallel/ami_halo.cpp
)

# Marks sources as CUDA when the CUDA backend is enabled.
function(vela_cuda_sources)
  if(VELA_ENABLE_CUDA)
    set_source_files_properties(${ARGN} PROPERTIES LANGUAGE CUDA)
  endif()
endfunction()
vela_cuda_sources(${VELA_CUDA_SOURCES})
# The moving-mesh geometry on the device must match the host's bit for bit:
# no fused multiply-adds there.
set_source_files_properties(src/mesh/device_geometry.cpp PROPERTIES COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
# The turbulentDFSEMInlet eddy sums match the host loop they replaced the
# same way.
set_source_files_properties(src/fv/dfsem_kernels.cpp PROPERTIES COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
set_source_files_properties(src/fv/iso_advection_device.cpp PROPERTIES COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
set_source_files_properties(src/mesh/overset_overlap_device.cpp PROPERTIES COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
# The device wall-distance wave matches the host wave it stands for.
set_source_files_properties(src/models/wall_distance_device.cpp PROPERTIES COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
# fieldAverage's running means (a mean + b x) round each product as
# OpenFOAM's field operations do.
set_source_files_properties(src/functionObjects/field_functions.cpp PROPERTIES COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
# The motion solvers' point interpolation matches the host loop it replaced.
set_source_files_properties(src/solvers/laplacian_motion_device.cpp PROPERTIES COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
# Particle tracking decides which side of a face a parcel is on from the
# sign of small differences (v2412 hits a face only below -detA*SMALL), and
# collisions and parcel sources follow from where the parcels are: a fused
# multiply-add rounds those differently from the host and moves parcels to
# the other cell. The cloud kernels round like the host.
set_source_files_properties(
  src/lagrangian/track_mesh.cpp src/lagrangian/kinematic_cloud.cpp src/lagrangian/cloud13.cpp
  src/lagrangian/reacting_settings.cpp src/lagrangian/point_interpolation.cpp src/lagrangian/pair_collision.cpp
  src/lagrangian/mppic.cpp src/lagrangian/cloud_files.cpp
  PROPERTIES COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")

add_library(vela STATIC ${VELA_HOST_SOURCES} ${VELA_CUDA_SOURCES})
add_library(Vela::vela ALIAS vela)
target_include_directories(vela PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_include_directories(vela PRIVATE ${PROJECT_SOURCE_DIR}/src/fv ${PROJECT_SOURCE_DIR}/src/fv/coded)
# codedFixedValue loads the libraries it compiles.
target_link_libraries(vela PUBLIC ${CMAKE_DL_LIBS})
# std::thread (host-side mesh geometry on moving meshes).
find_package(Threads REQUIRED)
target_link_libraries(vela PUBLIC $<LINK_ONLY:Threads::Threads>)
target_compile_features(vela PUBLIC cxx_std_17)

set(_vela_warn_cxx -Wall -Wextra -Wpedantic)
target_compile_options(vela PRIVATE $<$<COMPILE_LANGUAGE:CXX>:${_vela_warn_cxx}>)

target_compile_definitions(vela PUBLIC VELA_VERSION_STRING="${PROJECT_VERSION}")

if(VELA_SINGLE_PRECISION)
  target_compile_definitions(vela PUBLIC VELA_SINGLE_PRECISION)
endif()

# zlib is optional: it enables reading/writing compressed (*.gz) case files.
if(WIN32)
  # M_PI and friends; big object files for the large translation units (MinGW).
  target_compile_definitions(vela PUBLIC _USE_MATH_DEFINES NOMINMAX)
  if(MINGW)
    target_compile_options(vela PUBLIC $<$<COMPILE_LANGUAGE:CXX>:-Wa,-mbig-obj>)
  endif()
endif()
find_package(ZLIB)
if(ZLIB_FOUND)
  target_compile_definitions(vela PRIVATE VELA_HAVE_ZLIB)
  target_link_libraries(vela PUBLIC ZLIB::ZLIB)
else()
  message(STATUS "zlib not found: compressed (*.gz) case files are not supported")
endif()

# Scotch (CeCILL-C) is optional: it enables `vela decomposePar` method scotch.
find_path(SCOTCH_INCLUDE_DIR scotch.h PATH_SUFFIXES scotch)
find_library(SCOTCH_LIBRARY NAMES scotch)
find_library(SCOTCHERR_LIBRARY NAMES scotcherr)
if(SCOTCH_INCLUDE_DIR AND SCOTCH_LIBRARY AND SCOTCHERR_LIBRARY)
  set_source_files_properties(src/utilities/decomposition.cpp PROPERTIES INCLUDE_DIRECTORIES "${SCOTCH_INCLUDE_DIR}"
                                                                         COMPILE_DEFINITIONS VELA_HAVE_SCOTCH)
  target_link_libraries(vela PRIVATE ${SCOTCH_LIBRARY} ${SCOTCHERR_LIBRARY})
  message(STATUS "Scotch found: decomposePar method scotch enabled")
else()
  message(STATUS "Scotch not found (apt install libscotch-dev): decomposePar method scotch is refused")
endif()

# MPI is optional: without it, decomposed cases (-parallel) are refused.
if(VELA_ENABLE_MPI)
  enable_language(C)  # FindMPI probes the MPI C library with the C compiler
  find_package(MPI COMPONENTS C)
  if(MPI_C_FOUND)
    # Only src/parallel/comm.cpp includes mpi.h; keep MPI's compile flags
    # away from the nvcc-compiled sources.
    target_compile_definitions(vela PUBLIC VELA_ENABLE_MPI)
    set_source_files_properties(src/parallel/comm.cpp PROPERTIES INCLUDE_DIRECTORIES "${MPI_C_INCLUDE_DIRS}")
    target_link_libraries(vela PUBLIC $<LINK_ONLY:MPI::MPI_C>)
    message(STATUS "MPI found: decomposed (-parallel) runs enabled")
    # Extra mpiexec flags for the multi-rank tests, e.g. --oversubscribe.
    set(VELA_MPIEXEC_FLAGS "--oversubscribe" CACHE STRING "Extra mpiexec flags for multi-rank tests")
  else()
    message(STATUS "MPI not found: decomposed (-parallel) runs are disabled")
  endif()
endif()

if(VELA_ENABLE_CUDA)
  # Per-thread default streams: the cases of an ensemble run (one host
  # thread each) launch on their own streams and overlap on the GPU. A
  # single case behaves as before (one thread, one stream, same order).
  target_compile_definitions(vela PUBLIC VELA_ENABLE_CUDA CUDA_API_PER_THREAD_DEFAULT_STREAM=1)
  target_link_libraries(vela PUBLIC CUDA::cudart_static)
  target_compile_options(vela PUBLIC
    $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda --expt-relaxed-constexpr>)
  set_target_properties(vela PROPERTIES CUDA_SEPARABLE_COMPILATION OFF)
elseif(OpenMP_CXX_FOUND)
  target_link_libraries(vela PUBLIC OpenMP::OpenMP_CXX)
endif()

# ---------------------------------------------------------------------------
# Solver executables
# ---------------------------------------------------------------------------
option(VELA_BUILD_APPS "Build the solver executables" ON)
# The per-solver executables (velaSimple, ...) repeat what `vela` runs from
# controlDict, each a full copy of the library: packages leave them out.
option(VELA_INSTALL_SOLVER_EXECUTABLES "Install velaSimple and the other per-solver executables next to vela" ON)
if(VELA_BUILD_APPS)
  # `vela` picks the solver from controlDict; the library target is
  # already called vela, so the executable target is vela_cli.
  add_executable(vela_cli apps/vela.cpp)
  set_target_properties(vela_cli PROPERTIES OUTPUT_NAME vela)
  target_link_libraries(vela_cli PRIVATE vela)
  if(MINGW)
    # One self-contained vela.exe: no MinGW runtime, OpenMP or zlib DLLs to ship.
    target_link_options(vela_cli PRIVATE -static)
  endif()
  install(TARGETS vela_cli RUNTIME DESTINATION bin)
  foreach(_app velaSimple velaPimple velaRhoSimple velaRhoPorousSimple velaRhoPimple velaRhoPimpleAdiabatic velaSonic velaSonicLiquid velaIcoUncoupledKinematicParcel velaDPM velaMPPIC velaInter velaRhoCentral
               velaChtMultiRegionSimple velaChtMultiRegion)
    add_executable(${_app} apps/${_app}.cpp)
    target_link_libraries(${_app} PRIVATE vela)
    if(VELA_INSTALL_SOLVER_EXECUTABLES)
      install(TARGETS ${_app} RUNTIME DESTINATION bin)
    endif()
  endforeach()
endif()

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
if(VELA_BUILD_TESTS)
  enable_testing()
  # vela_add_test(<name> <source>...): one executable per test; sources are
  # compiled as CUDA in GPU builds so tests may launch kernels.
  # Per-test time limit (seconds), so a performance regression fails the
  # test run instead of only slowing it down.
  set(VELA_TEST_TIMEOUT 120 CACHE STRING "Time limit of each test in seconds")
  function(vela_add_test name)
    vela_cuda_sources(${ARGN})
    add_executable(${name} ${ARGN})
    target_link_libraries(${name} PRIVATE vela)
    target_include_directories(${name} PRIVATE ${PROJECT_SOURCE_DIR}/tests)
    add_test(NAME ${name} COMMAND ${name})
    set_tests_properties(${name} PROPERTIES TIMEOUT ${VELA_TEST_TIMEOUT})
  endfunction()
  add_subdirectory(tests)
endif()

if(VELA_ENABLE_CUDA)
  set(_vela_backend "cuda (archs: ${CMAKE_CUDA_ARCHITECTURES})")
else()
  set(_vela_backend "cpu")
endif()
message(STATUS "VelaCFD ${PROJECT_VERSION}: backend=${_vela_backend} single_precision=${VELA_SINGLE_PRECISION}")

# ---------------------------------------------------------------------------
# Packages (cpack): a .tar.gz and a Debian/Ubuntu .deb of the executables
# and the documentation. See docs/install.md.
# ---------------------------------------------------------------------------
set(CMAKE_INSTALL_DOCDIR "share/doc/velacfd" CACHE PATH "Documentation directory")
include(GNUInstallDirs)
install(FILES README.md LICENSE.md COMMERCIAL.md CHANGELOG.md DESTINATION ${CMAKE_INSTALL_DOCDIR})
install(DIRECTORY docs/ DESTINATION ${CMAKE_INSTALL_DOCDIR}/docs PATTERN "maintainers" EXCLUDE)
# The OpenFOAM run environment (docs/openfoam-env.md): source
# <prefix>/share/velacfd/openfoam-env/etc/bashrc to run OpenFOAM tutorial
# scripts unchanged.
install(DIRECTORY share/openfoam-env/ DESTINATION share/velacfd/openfoam-env USE_SOURCE_PERMISSIONS)

if(VELA_ENABLE_CUDA)
  set(_vela_pkg_flavour "cuda")
else()
  set(_vela_pkg_flavour "cpu")
endif()
if(VELA_SINGLE_PRECISION)
  string(APPEND _vela_pkg_flavour "-sp")
endif()
set(CPACK_PACKAGE_NAME "velacfd")
set(CPACK_PACKAGE_VENDOR "Omar Zaki")
set(CPACK_PACKAGE_CONTACT "https://github.com/OmarZaki96/VelaCFD/issues")
set(CPACK_PACKAGE_HOMEPAGE_URL "https://github.com/OmarZaki96/VelaCFD")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "${PROJECT_DESCRIPTION}")
if(WIN32)
  set(_vela_pkg_os windows)
else()
  set(_vela_pkg_os linux)
endif()
set(CPACK_PACKAGE_FILE_NAME "velacfd-${PROJECT_VERSION}-${_vela_pkg_os}-${CMAKE_SYSTEM_PROCESSOR}-${_vela_pkg_flavour}")
set(CPACK_RESOURCE_FILE_LICENSE "${PROJECT_SOURCE_DIR}/LICENSE.md")
if(WIN32)
  set(CPACK_GENERATOR "ZIP")
else()
  set(CPACK_GENERATOR "TGZ;DEB")
endif()
set(CPACK_STRIP_FILES ON)
# Debian: shared-library dependencies (OpenMP, zlib, MPI, Scotch) are found
# by dpkg-shlibdeps from the built executables.
set(CPACK_DEBIAN_PACKAGE_SHLIBDEPS ON)
# velacfd-cpu and velacfd-cuda both install /usr/bin/vela: one at a time.
set(CPACK_DEBIAN_PACKAGE_NAME "velacfd-${_vela_pkg_flavour}")
set(CPACK_DEBIAN_PACKAGE_PROVIDES "velacfd")
set(CPACK_DEBIAN_PACKAGE_CONFLICTS "velacfd")
set(CPACK_DEBIAN_PACKAGE_REPLACES "velacfd")
set(CPACK_DEBIAN_FILE_NAME "${CPACK_PACKAGE_FILE_NAME}.deb")
set(CPACK_DEBIAN_PACKAGE_SECTION "science")
set(CPACK_DEBIAN_PACKAGE_LICENSE "PolyForm-Noncommercial-1.0.0")
if(VELA_ENABLE_CUDA)
  # The CUDA runtime is linked statically; only the NVIDIA driver is needed.
  set(CPACK_DEBIAN_PACKAGE_DESCRIPTION "${PROJECT_DESCRIPTION}.\n Needs an NVIDIA driver for CUDA 12 (no CUDA toolkit).")
endif()
include(CPack)
