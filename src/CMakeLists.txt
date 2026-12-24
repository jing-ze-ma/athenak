#=========================================================================================
# AthenaXXX astrophysical plasma code
# Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
# Licensed under the 3-clause BSD License (the "LICENSE")
#=========================================================================================

# list of files to be compiled into executable name
add_executable(
    athena
        main.cpp
        globals.cpp
        parameter_input.cpp
        utils/recipe.cpp

        bvals/bvals.cpp
        bvals/buffs_cc.cpp
        bvals/buffs_fc.cpp
        bvals/bvals_cc.cpp
        bvals/bvals_fc.cpp
        bvals/bvals_part.cpp
        bvals/bvals_tasks.cpp
        bvals/flux_correct_cc.cpp
        bvals/flux_seam_cc.cpp
        bvals/flux_correct_fc.cpp
        bvals/prolongation.cpp
        bvals/prolong_prims.cpp
        bvals/physics/hydro_bcs.cpp
        bvals/physics/bfield_bcs.cpp
        bvals/physics/radiation_bcs.cpp
        bvals/physics/rad_vet_bcs.cpp
        bvals/physics/z4c_bcs.cpp

        coordinates/adm.cpp
        coordinates/coordinates.cpp
        coordinates/gnomonic_raisevel_frozen.cpp
        coordinates/excision.cpp

        diffusion/conduction.cpp
        diffusion/conduction_transverse.cpp
        diffusion/resistivity.cpp
        diffusion/viscosity.cpp
        diffusion/resistivity_rkg_tasks.cpp
        diffusion/resistivity_update.cpp
        diffusion/resistivity_ct.cpp
        diffusion/resistivity_gnomonic.cpp
        diffusion/resistivity_rkgdt.cpp
        diffusion/ambipolar.cpp

        driver/driver.cpp
        driver/dt_retry.cpp

        dyn_grmhd/dyn_grmhd.cpp
        dyn_grmhd/dyn_grmhd_fluxes.cpp
        dyn_grmhd/dyn_grmhd_fofc.cpp

        eos/eos.cpp
        eos/eos_table.cpp
        eos/general_hyd.cpp
        eos/general_hyd_floors.cpp
        eos/general_hyd_frozen.cpp
        eos/general_mhd.cpp
        eos/general_mhd_frozen.cpp
        eos/ideal_hyd.cpp
        eos/ideal_hyd_floors.cpp
        eos/ideal_mhd.cpp
        eos/isothermal_hyd.cpp
        eos/isothermal_mhd.cpp
        eos/ideal_srhyd.cpp
        eos/ideal_grhyd.cpp
        eos/ideal_srmhd.cpp
        eos/ideal_grmhd.cpp
        eos/primitive-solver/eos_compose.cpp
        eos/primitive-solver/eos_hybrid.cpp
        eos/primitive-solver/piecewise_polytrope.cpp
        eos/primitive-solver/unit_system.cpp

        geodesic-grid/geodesic_grid.cpp
        geodesic-grid/spherical_grid.cpp
	geodesic-grid/gauss_legendre.cpp

        gravity/gravity.cpp
        gravity/mg_gravity.cpp

        hydro/hydro.cpp
        hydro/hydro_wellbalance.cpp
        hydro/hydro_wball.cpp
        hydro/hydro_fluxes.cpp
        hydro/hydro_fofc.cpp
        hydro/dfloor_flux.cpp
        hydro/dual_energy.cpp
        hydro/fofc_etotgrav.cpp
        hydro/hydro_newdt.cpp
        hydro/hydro_tasks.cpp
        hydro/hydro_splitbval.cpp
        hydro/hydro_am.cpp
        hydro/hydro_mergelat.cpp
        hydro/hydro_ringavg.cpp
        hydro/hydro_update.cpp
        hydro/hydro_etotgrav.cpp

        ion-neutral/ion-neutral.cpp
        ion-neutral/ion-neutral_tasks.cpp

        mesh/build_tree.cpp
        mesh/load_balance.cpp
        mesh/mesh.cpp
        mesh/meshblock.cpp
        mesh/mesh_layers.cpp
        mesh/meshblock_pack.cpp
        mesh/meshblock_tree.cpp
        mesh/mesh_refinement.cpp
        mesh/refinement_criteria.cpp

        multigrid/multigrid.cpp
        multigrid/multigrid_bvals.cpp
        multigrid/multigrid_driver.cpp
        multigrid/multigrid_tasks.cpp

        mhd/mhd.cpp
        mhd/mhd_corner_e.cpp
        mhd/mhd_cs_seam.cpp
        mhd/mhd_ct.cpp
        mhd/mhd_fluxes.cpp
        mhd/mhd_fofc.cpp
        mhd/mhd_newdt.cpp
        mhd/mhd_tasks.cpp
        mhd/mhd_splitbval.cpp
        mhd/mhd_tracers.cpp
        mhd/mhd_update.cpp
        mhd/mhd_etotgrav.cpp
        mhd/mhd_wellbalance.cpp
        mhd/mhd_wball.cpp

        outputs/io_wrapper.cpp
        outputs/outputs.cpp
        outputs/basetype_output.cpp
        outputs/cartgrid.cpp
        outputs/derived_variables.cpp
        outputs/binary.cpp
        outputs/grid.cpp
        outputs/eventlog.cpp
        outputs/formatted_table.cpp
        outputs/history.cpp
        outputs/restart.cpp
        outputs/spherical_surface.cpp
        outputs/coarsened_binary.cpp
        outputs/track_prtcl.cpp
        outputs/vtk_mesh.cpp
        outputs/vtk_prtcl.cpp

        particles/particles.cpp
        particles/particles_pushers.cpp
        particles/particles_tasks.cpp
        outputs/pdf.cpp

        pgen/pgen.cpp
        pgen/pgen_eos_utils.cpp
        pgen/tests/advection.cpp
        pgen/tests/balsara_vortex.cpp
        pgen/tests/collapse.cpp
        pgen/tests/cpaw.cpp
        pgen/tests/cshock.cpp
        pgen/tests/diffusion.cpp
        pgen/tests/gr_bondi.cpp
        pgen/tests/gr_monopole.cpp
        pgen/tests/linear_wave.cpp
        pgen/tests/lw_implode.cpp
        pgen/tests/gresho_mhd.cpp
        pgen/tests/orszag_tang.cpp
        pgen/tests/mri3d.cpp
        pgen/tests/shock_tube.cpp
        pgen/tests/shwave.cpp
        pgen/tests/wb_atm.cpp
        pgen/tests/wb_all.cpp
        pgen/tests/am_wb.cpp
        pgen/tests/rad_beam.cpp
        pgen/tests/rad_diff2d.cpp
        pgen/tests/rad_vet_tests.cpp
        pgen/tests/rad_vet_tests2.cpp
        pgen/tests/rad_vet_rhse.cpp
        pgen/tests/rad_vet_limiter.cpp
        pgen/tests/rad_linear_wave.cpp
        pgen/tests/z4c_boosted_puncture.cpp
        pgen/tests/z4c_linear_wave.cpp
        pgen/tests/jeans_wave.cpp
        pgen/tests/binary_gravity.cpp
        pgen/tests/be_collapse.cpp

        rad_vet/rad_vet.cpp
        rad_vet/grid/rad_vet_bvals.cpp
        rad_vet/closure/rad_vet_closure.cpp
        rad_vet/closure/rad_vet_closure_td.cpp
        rad_vet/closure/rad_vet_closure_faces.cpp
        rad_vet/closure/rad_vet_closure_rays.cpp
        rad_vet/limits/rad_vet_fct.cpp
        rad_vet/solve/rad_vet_flux.cpp
        rad_vet/solve/rad_vet_seam.cpp
        rad_vet/matter/rad_vet_gas.cpp
        rad_vet/matter/rad_vet_reference.cpp
        rad_vet/grid/rad_vet_geometry.cpp
        rad_vet/solve/rad_vet_imex.cpp
        rad_vet/grid/rad_vet_init.cpp
        rad_vet/io/rad_vet_ledger.cpp
        rad_vet/rad_vet_newdt.cpp
        rad_vet/solve/rad_vet_newton.cpp
        rad_vet/matter/rad_vet_opacity.cpp
        rad_vet/matter/rad_vet_advect.cpp
        rad_vet/params/rad_vet_params.cpp
        rad_vet/params/rad_vet_params_closure.cpp
        rad_vet/params/rad_vet_params_implicit.cpp
        rad_vet/params/rad_vet_params_matter.cpp
        rad_vet/io/rad_vet_restart.cpp
        rad_vet/solve/rad_vet_rhs.cpp
        rad_vet/solve/rad_vet_solver.cpp
        rad_vet/solve/rad_vet_steady.cpp
        rad_vet/rad_vet_tasks.cpp
        rad_vet/solve/rad_vet_update.cpp
        rad_vet/closure/rays/sc_bandring.cpp
        rad_vet/closure/rays/sc_build.cpp
        rad_vet/closure/rays/sc_cart_setup.cpp
        rad_vet/closure/rays/sc_cs_halo.cpp
        rad_vet/closure/rays/sc_cs_overlap.cpp
        rad_vet/closure/rays/sc_cs_setup.cpp
        rad_vet/closure/rays/sc_cs_sweep.cpp
        rad_vet/closure/rays/sc_directions.cpp
        rad_vet/closure/rays/sc_setup.cpp
        rad_vet/closure/rays/sc_source.cpp
        rad_vet/closure/rays/sc_sph_globalband.cpp
        rad_vet/closure/rays/sc_sph_halo.cpp
        rad_vet/closure/rays/sc_sph_halo_exact.cpp
        rad_vet/closure/rays/sc_sph_sweep.cpp
        rad_vet/closure/rays/sc_sph_sweep_slab.cpp
        rad_vet/closure/rays/sc_fvc_wire.cpp
        rad_vet/closure/rays/sc_trk.cpp
        rad_vet/closure/rays/sc_trk_sp.cpp
        rad_vet/closure/rays/sc_trk_cs.cpp
        rad_vet/closure/rays/sc_trk_cart.cpp
        rad_vet/closure/rays/sc_trk_shell.cpp
        rad_vet/closure/rays/sc_trk_face.cpp
        rad_vet/closure/rays/sc_fvc_cart.cpp
        rad_vet/closure/rays/sc_fvc_sp.cpp
        rad_vet/closure/rays/sc_fvc_cs.cpp
        rad_vet/closure/rays/sc_fvc_halo.cpp
        rad_vet/closure/rays/sc_fvc_layer.cpp
        rad_vet/closure/rays/sc_sph_sweep_pol.cpp
        rad_vet/closure/rays/sc_book.cpp
        rad_vet/closure/rays/sc_book_sph.cpp
        rad_vet/closure/rays/sc_ov_build.cpp
        rad_vet/closure/rays/sc_overlap.cpp
        rad_vet/closure/rays/sc_overlap_sweep.cpp
        rad_vet/closure/rays/sc_loc_sweep.cpp
        rad_vet/closure/rays/sc_jlx.cpp
        rad_vet/closure/rays/sc_book_loc_x1.cpp
        rad_vet/closure/rays/sc_loc_cs.cpp
        rad_vet/closure/rays/sc_overlap_layer.cpp
        rad_vet/closure/rays/sc_sph_walls.cpp
        rad_vet/closure/rays/sc_tables.cpp
        rad_vet/closure/rays/sc_wall_table.cpp
        radiation/radiation.cpp
        radiation/radiation_fluxes.cpp
        radiation/radiation_newdt.cpp
        radiation/radiation_source.cpp
        radiation/radiation_tasks.cpp
        radiation/radiation_tetrad.cpp
        radiation/radiation_update.cpp

        shearing_box/orbital_advection.cpp
        shearing_box/orbital_advection_cc.cpp
        shearing_box/orbital_advection_fc.cpp
        shearing_box/orbital_advection_tasks.cpp
        shearing_box/shearing_box.cpp
        shearing_box/shearing_box_cc.cpp
        shearing_box/shearing_box_fc.cpp
        shearing_box/shearing_box_srcterms.cpp
        shearing_box/shearing_box_tasks.cpp

        srcterms/srcterms.cpp
        srcterms/srcterms_newdt.cpp
        srcterms/turb_driver.cpp

        tasklist/numerical_relativity.cpp

        units/units.cpp
        utils/c2p_track.cpp
        utils/change_rundir.cpp
        utils/derived_vars.cpp
        utils/show_config.cpp
        utils/lagrange_interpolator.cpp
        utils/tov/tov.cpp
        utils/tr_table.cpp
        utils/cart_grid.cpp
        utils/spherical_surface.cpp

        z4c/compact_object_tracker.cpp
        z4c/horizon_dump.cpp
        z4c/tmunu.cpp
        z4c/z4c.cpp
        z4c/z4c_adm.cpp
        z4c/z4c_calcrhs.cpp
        z4c/z4c_newdt.cpp
        z4c/z4c_tasks.cpp
        z4c/z4c_update.cpp
        z4c/z4c_gauge.cpp
        z4c/z4c_Sbc.cpp
        z4c/z4c_calculate_weyl_scalars.cpp
        z4c/z4c_wave_extr.cpp
        z4c/z4c_amr.cpp
        z4c/cce/cce.cpp
)

# custom problem generator to be included in compile
# specify on command line using '-D PROBLEM=file' where 'file' is name of file in
# pgen/ directory (not including .cpp extension)

if (NOT ${PROBLEM} STREQUAL "built_in_pgens")
  target_sources(athena
      PRIVATE
          pgen/${PROBLEM}.cpp
  )
endif()

# recipe::PgenEarlyDefaults (utils/recipe.hpp), the pre-physics fresh-start
# defaults of a problem generator; a no-op for every pgen without its own file
if (${PROBLEM} STREQUAL "deep_hot_jupiter_rt")
  target_sources(athena PRIVATE pgen/deep_hot_jupiter_rt_defaults.cpp)
elseif (${PROBLEM} STREQUAL "star_vet" OR ${PROBLEM} STREQUAL "ry_per_accretor")
  # the star_vet / accretor x1 well-balanced defaults
  target_sources(athena PRIVATE pgen/star_wb_defaults.cpp)
else()
  target_sources(athena PRIVATE pgen/early_defaults_none.cpp)
endif()

# The two-stream RT solver (utils/two_stream_rt.hpp) of the problem
# generators that include it is compiled in its own translation units: the column pass
# and the explicitly instantiated chain/grey launch templates (the bulk of the device
# compile).  Only these problem generators build them, so other builds do not grow.
if (${PROBLEM} STREQUAL "deep_hot_jupiter_rt" OR ${PROBLEM} STREQUAL "box_convection")
  target_sources(athena
      PRIVATE
          utils/two_stream_rt_pass.cpp
          utils/two_stream_rt_driver.cpp
          utils/two_stream_column_map.cpp
          utils/two_stream_rt_col3.cpp
          utils/two_stream_rt_chain_ss_f0.cpp
          utils/two_stream_rt_chain_ss_f12.cpp
          utils/two_stream_rt_chain_sn_f0.cpp
          utils/two_stream_rt_chain_sn_f12.cpp
          utils/two_stream_rt_chain_ns.cpp
          utils/two_stream_rt_chain_nn.cpp
  )
endif()
# The deep_hot_jupiter_rt problem generator is split by topic; its pieces
# share the private header pgen/deep_hot_jupiter_rt.hpp
if (${PROBLEM} STREQUAL "deep_hot_jupiter_rt")
  target_sources(athena
      PRIVATE
          pgen/deep_hot_jupiter_rt_hse.cpp
          pgen/deep_hot_jupiter_rt_src.cpp
          pgen/deep_hot_jupiter_rt_diag.cpp
  )
endif()
# The 4D par_for / ck CkParFor4 with LaunchBounds<256, 1> on HIP for the dhj
# build only (athena.hpp ATHENA_HIP_PARFOR_LB; bitwise, 8 % faster on 1 MI300A)
if (${PROBLEM} STREQUAL "deep_hot_jupiter_rt")
  target_compile_definitions(athena PRIVATE ATHENA_HIP_PARFOR_LB=1)
  # CUDA, bodies / functors >= 512 B launched from device memory
  # (athena.hpp AthBodyToDevice; bitwise)
  target_compile_definitions(athena PRIVATE ATHENA_CUDA_BODY_GLOBAL=512)
endif()
# -D Athena_EXTRA_DEFS="A=1;B=2": extra compile definitions (build-time tuning knobs such as
# ATHENA_CLEAN_FOR_MB or ATHENA_CUDA_BODY_GLOBAL)
if (DEFINED Athena_EXTRA_DEFS AND NOT "${Athena_EXTRA_DEFS}" STREQUAL "")
  target_compile_definitions(athena PRIVATE ${Athena_EXTRA_DEFS})
endif()
if (${PROBLEM} STREQUAL "star_vet")
  # the pieces of star_vet (shared state in pgen/star_vet.hpp)
  target_sources(athena PRIVATE pgen/star_vet_bc.cpp pgen/star_vet_column.cpp
                 pgen/star_vet_ic.cpp pgen/star_vet_io.cpp pgen/star_vet_mlt.cpp)
  # the live monopole gravity and the boundary ledgers
  target_sources(athena PRIVATE pgen/star_drive.cpp)
  # (ATHENA_CUDA_BODY_GLOBAL is not set by default: on H200 it costs 2 % per RSG cycle;
  # set it per arch with -D Athena_EXTRA_DEFS="ATHENA_CUDA_BODY_GLOBAL=512" where measured)
endif()

# -D Athena_VET_VGD_NMAX=<n> raises the vet_gd direction cap (default 432 in
# rad_vet.hpp): more directions than that stop with a FATAL
if (DEFINED Athena_M1_VGD_NMAX AND NOT DEFINED Athena_VET_VGD_NMAX)   # (the old name)
  set(Athena_VET_VGD_NMAX ${Athena_M1_VGD_NMAX})
endif()
if (DEFINED Athena_VET_VGD_NMAX AND NOT "${Athena_VET_VGD_NMAX}" STREQUAL "")
  target_compile_definitions(athena PRIVATE VET_VGD_NMAX_BUILD=${Athena_VET_VGD_NMAX})
endif()

# -D Athena_VET_RAY_FLOAT=ON keeps rad_vet's rays of the last steps and the closure's
# moment history in 5 bytes (RayReal, HistReal, rad_vet_defs.hpp); arithmetic stays
# in Real. Default OFF: double
option(Athena_VET_RAY_FLOAT "rad_vet: smaller storage of rays and moment history" OFF)
if (Athena_VET_RAY_FLOAT)
  target_compile_definitions(athena PRIVATE VET_RAY_FLOAT=1)
endif()

# HIP: the RHS and Newton translation units without VGPR spills to AGPRs.  On gfx942
# the AGPRs share the register file: cln_rhs's 32 AGPR spill slots left it 1 wave per SIMD
# (2 with its spills in scratch).  The arithmetic is unchanged (bitwise)
if (Kokkos_ENABLE_HIP)
  set_source_files_properties(rad_vet/solve/rad_vet_rhs.cpp
      rad_vet/solve/rad_vet_newton.cpp
      PROPERTIES COMPILE_OPTIONS "-mllvm;-amdgpu-spill-vgpr-to-agpr=0")
endif()

# enable include of header files with /src/ as root of path
target_include_directories(athena PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
