cmake_minimum_required(VERSION 3.20)
project(fem_app VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(FEM_WITH_DEALII "Build targets that depend on deal.II" ON)
option(FEM_REQUIRE_DEALII "Fail configuration when deal.II is not found" OFF)

add_library(fem_contracts INTERFACE)
target_include_directories(fem_contracts INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
target_compile_features(fem_contracts INTERFACE cxx_std_20)

# Vendored single-header HTTP server/client (cpp-httplib, MIT): see
# third_party/httplib/README.md.
find_package(Threads REQUIRED)
add_library(fem_httplib INTERFACE)
target_include_directories(fem_httplib INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/third_party/httplib>
)
target_link_libraries(fem_httplib INTERFACE Threads::Threads)

add_library(fem_modules src/modules/module_catalog.cc)
target_link_libraries(fem_modules PUBLIC fem_contracts)

add_library(fem_commands src/commands/command_registry.cc)
target_link_libraries(fem_commands PUBLIC fem_contracts)

add_library(fem_backends src/backends/backend_registry.cc)
target_link_libraries(fem_backends PUBLIC fem_contracts fem_modules)

add_library(fem_runtime src/runtime/study_runner.cc)
target_link_libraries(fem_runtime PUBLIC fem_backends fem_contracts fem_modules)

add_library(fem_study src/study/study_json.cc)
target_link_libraries(fem_study PUBLIC fem_contracts fem_modules)

# The project document behind the workbench UI: studies, active study and the
# JSON form. It has no Slint dependency, so it is tested without a UI toolkit.
add_library(fem_project src/project/project.cc)
target_link_libraries(fem_project PUBLIC fem_contracts fem_modules)

# Reader for the <study>.result.json document the fem_sidecar writes. Shared by
# the workbench API (result.summary) and the Slint UI results panel.
add_library(fem_results src/results/result_summary.cc)
target_link_libraries(fem_results PUBLIC fem_contracts)

# Headless workbench API: owns the open project and the command surface that
# the desktop UI, the web UI, the sidecar and MCP clients all share.
add_library(fem_api src/api/workbench_service.cc)
target_link_libraries(fem_api PUBLIC fem_commands fem_contracts fem_materials fem_modules fem_project fem_results)

add_library(fem_materials src/materials/material_card.cc)
target_link_libraries(fem_materials PUBLIC fem_contracts)

# Fatigue post-processing: ASTM E1049 rainflow counting, Basquin S-N curves,
# Goodman mean-stress correction and Miner damage. Pure C++, no deal.II.
add_library(fem_fatigue src/fatigue/fatigue.cc)
target_link_libraries(fem_fatigue PUBLIC fem_contracts)

# Details-panel mutations on one study payload (materials, boundary
# conditions, solver parameters, mesh path). Pure C++, shared by the Slint
# callbacks in ui/main.cc and the tests.
add_library(fem_study_edit src/project/study_edit.cc)
target_link_libraries(fem_study_edit PUBLIC fem_contracts fem_materials fem_project)

# FDTD photonics engine: plain C++20 Yee-grid Maxwell time stepping (1D and
# 2D), no deal.II dependency.
add_library(fem_fdtd src/fdtd/fdtd.cc)
target_link_libraries(fem_fdtd PUBLIC fem_contracts)

# Sequential geometric ray tracer behind the optics module (the Speos/Zemax
# analogue of the ANSYS portfolio). Pure C++, so it builds without deal.II.
add_library(fem_optics src/optics/ray_tracer.cc)
target_link_libraries(fem_optics PUBLIC fem_contracts)

# System simulation: block-diagram engine with state-space assembly and
# explicit/implicit time integration (the Twin Builder analogue of the ANSYS
# portfolio). Pure C++, so it builds without deal.II.
add_library(fem_systems src/systems/block_diagram.cc)
target_link_libraries(fem_systems PUBLIC fem_contracts)

# Uncertainty quantification: parameter distributions, Monte Carlo and Latin
# hypercube sampling, summary statistics and Saltelli-estimated Sobol
# sensitivity indices (the optiSLang/Dakota analogue of the ANSYS portfolio).
# Pure C++, so it builds without deal.II.
add_library(fem_uq src/uq/uncertainty.cc)
target_link_libraries(fem_uq PUBLIC fem_contracts)

include(CTest)

if(BUILD_TESTING)
  add_executable(test_mesh_meta tests/test_mesh_meta.cc)
  target_link_libraries(test_mesh_meta PRIVATE fem_contracts)
  add_test(NAME contracts.mesh_meta COMMAND test_mesh_meta)

  add_executable(test_module_catalog tests/test_module_catalog.cc)
  target_link_libraries(test_module_catalog PRIVATE fem_modules)
  add_test(NAME modules.catalog COMMAND test_module_catalog)

  add_executable(test_backend_registry tests/test_backend_registry.cc)
  target_link_libraries(test_backend_registry PRIVATE fem_backends)
  add_test(NAME backends.registry COMMAND test_backend_registry)

  add_executable(test_msh_meta tests/test_msh_meta.cc)
  target_link_libraries(test_msh_meta PRIVATE fem_contracts)
  target_compile_definitions(test_msh_meta PRIVATE
    FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
  )
  add_test(NAME io.msh_meta COMMAND test_msh_meta)

  add_executable(test_mesh_meta_json tests/test_mesh_meta_json.cc)
  target_link_libraries(test_mesh_meta_json PRIVATE fem_contracts)
  target_compile_definitions(test_mesh_meta_json PRIVATE
    FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
  )
  add_test(NAME io.mesh_meta_json COMMAND test_mesh_meta_json)

  add_executable(test_material_card tests/test_material_card.cc)
  target_link_libraries(test_material_card PRIVATE fem_materials)
  add_test(NAME contracts.material_card COMMAND test_material_card)

  add_executable(test_fatigue tests/test_fatigue.cc)
  target_link_libraries(test_fatigue PRIVATE fem_fatigue)
  add_test(NAME contracts.fatigue COMMAND test_fatigue)

  set_tests_properties(
    contracts.mesh_meta
    modules.catalog
    backends.registry
    io.msh_meta
    io.mesh_meta_json
    contracts.material_card
    contracts.fatigue
    PROPERTIES LABELS "contracts"
  )

  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(
      NAME verification.compare_csv_pass
      COMMAND Python3::Interpreter
              ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
              ${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/probe_result.csv
              ${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/probe_result.csv
              --atol 1e-12 --rtol 1e-9
    )

    add_test(
      NAME verification.compare_csv_detects_mismatch
      COMMAND Python3::Interpreter
              ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
              ${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/probe_result.csv
              ${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/probe_result_mismatch.csv
              --atol 1e-12 --rtol 1e-9
    )
    set_tests_properties(verification.compare_csv_detects_mismatch
      PROPERTIES WILL_FAIL TRUE
    )

    add_test(
      NAME verification.convergence_order
      COMMAND Python3::Interpreter
              ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
              ${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/convergence.csv
              --expect 2.0 --tol 1e-6
    )

    set_tests_properties(
      verification.compare_csv_pass
      verification.compare_csv_detects_mismatch
      verification.convergence_order
      PROPERTIES LABELS "contracts"
    )
  endif()
  add_executable(test_study_json tests/test_study_json.cc)
  target_link_libraries(test_study_json PRIVATE fem_study)
  add_test(NAME study.json COMMAND test_study_json)
  set_tests_properties(study.json PROPERTIES LABELS "contracts")

  add_executable(test_command_registry tests/test_command_registry.cc)
  target_link_libraries(test_command_registry PRIVATE fem_commands)
  add_test(NAME commands.registry COMMAND test_command_registry)
  set_tests_properties(commands.registry PROPERTIES LABELS "contracts")

  add_executable(test_project tests/test_project.cc)
  target_link_libraries(test_project PRIVATE fem_project)
  add_test(NAME project.model COMMAND test_project)
  set_tests_properties(project.model PROPERTIES LABELS "contracts")

  add_executable(test_study_edit tests/test_study_edit.cc)
  target_link_libraries(test_study_edit PRIVATE fem_study_edit)
  add_test(NAME project.study_edit COMMAND test_study_edit)
  set_tests_properties(project.study_edit PROPERTIES LABELS "contracts")

  add_executable(test_workbench_service tests/test_workbench_service.cc)
  target_link_libraries(test_workbench_service PRIVATE fem_api)
  add_test(NAME api.workbench_service COMMAND test_workbench_service)
  set_tests_properties(api.workbench_service PROPERTIES LABELS "contracts")

  add_executable(test_workbench_slices tests/test_workbench_slices.cc)
  target_link_libraries(test_workbench_slices PRIVATE fem_api)
  target_compile_definitions(test_workbench_slices PRIVATE
    FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
    DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/data"
  )
  add_test(NAME api.workbench_slices COMMAND test_workbench_slices)
  set_tests_properties(api.workbench_slices PROPERTIES LABELS "contracts")

  add_executable(test_study_runner tests/test_study_runner.cc)
  target_link_libraries(test_study_runner PRIVATE fem_runtime)
  add_test(NAME runtime.study_runner COMMAND test_study_runner)
  set_tests_properties(runtime.study_runner PROPERTIES LABELS "contracts")

  add_executable(test_fdtd tests/test_fdtd.cc)
  target_link_libraries(test_fdtd PRIVATE fem_fdtd)
  add_test(NAME photonics.fdtd COMMAND test_fdtd)
  set_tests_properties(photonics.fdtd PROPERTIES LABELS "contracts")

  add_executable(test_ray_optics tests/test_ray_optics.cc)
  target_link_libraries(test_ray_optics PRIVATE fem_optics)
  add_test(NAME contracts.ray_optics COMMAND test_ray_optics)
  set_tests_properties(contracts.ray_optics PROPERTIES LABELS "contracts")

  add_executable(test_block_diagram tests/test_block_diagram.cc)
  target_link_libraries(test_block_diagram PRIVATE fem_systems)
  add_test(NAME systems.block_diagram COMMAND test_block_diagram)
  set_tests_properties(systems.block_diagram PROPERTIES LABELS "contracts")

  add_executable(test_uncertainty tests/test_uncertainty.cc)
  target_link_libraries(test_uncertainty PRIVATE fem_uq)
  add_test(NAME uq.uncertainty COMMAND test_uncertainty)
  set_tests_properties(uq.uncertainty PROPERTIES LABELS "contracts")
endif()

if(FEM_WITH_DEALII)
  find_package(deal.II 9.5 QUIET)
  if(deal.II_FOUND)
    deal_ii_initialize_cached_variables()
    add_subdirectory(src)
    add_subdirectory(apps)

    # The deal.II-backed UI service builds without Slint. The final
    # fem_ui_local executable needs both toolchains in one environment; see
    # ui/README.md.
    add_library(fem_ui_local_service STATIC
      ui/local_fem_service.cc
    )
    target_include_directories(fem_ui_local_service PUBLIC
      ${CMAKE_CURRENT_SOURCE_DIR}/ui
    )
    target_link_libraries(fem_ui_local_service fem_solvers fem_modules)
    deal_ii_setup_target(fem_ui_local_service)

    if(BUILD_TESTING)
      add_executable(test_mesh_reader tests/test_mesh_reader.cc)
      target_link_libraries(test_mesh_reader fem_io)
      target_compile_definitions(test_mesh_reader PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_mesh_reader)
      add_test(NAME io.mesh_reader COMMAND test_mesh_reader)

      add_executable(test_linear_elasticity tests/test_linear_elasticity.cc)
      target_link_libraries(test_linear_elasticity fem_solvers)
      target_compile_definitions(test_linear_elasticity PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_linear_elasticity)
      add_test(NAME solvers.linear_elasticity COMMAND test_linear_elasticity)
      set_tests_properties(solvers.linear_elasticity
        PROPERTIES LABELS "structural" TIMEOUT 600
      )

      # MPI-parallel elasticity on the same plate fixture as the serial
      # solver. Runs with 2 ranks and checks serial/parallel agreement and
      # 1-rank vs 2-rank independence. See tests/test_mpi_elasticity.cc.
      if(DEAL_II_WITH_MPI AND DEAL_II_MPIEXEC)
        find_package(ZLIB REQUIRED)
        add_executable(test_mpi_elasticity tests/test_mpi_elasticity.cc)
        target_link_libraries(test_mpi_elasticity fem_solvers ZLIB::ZLIB)
        target_compile_definitions(test_mpi_elasticity PRIVATE
          FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
        )
        deal_ii_setup_target(test_mpi_elasticity)
        add_test(NAME solvers.mpi_elasticity
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_elasticity>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_elasticity
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel steady heat conduction on the plate fixture: bottom
        # fixed at 0 K, top flux 10 W/m^2, k = 1 W/m/K. Runs with 2 ranks and
        # checks agreement with the serial HeatTransfer backend and 1-rank vs
        # 2-rank independence. See tests/test_mpi_heat_transfer.cc.
        add_executable(test_mpi_heat_transfer tests/test_mpi_heat_transfer.cc)
        target_link_libraries(test_mpi_heat_transfer fem_solvers)
        target_compile_definitions(test_mpi_heat_transfer PRIVATE
          FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
        )
        deal_ii_setup_target(test_mpi_heat_transfer)
        add_test(NAME solvers.mpi_heat_transfer
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_heat_transfer>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_heat_transfer
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel modal analysis on the plate fixture, every boundary
        # clamped. Runs with 2 ranks and compares the first three frequencies
        # with the serial ModalAnalysis backend and with a 1-rank solve.
        # See tests/test_mpi_modal_analysis.cc.
        add_executable(test_mpi_modal_analysis tests/test_mpi_modal_analysis.cc)
        target_link_libraries(test_mpi_modal_analysis fem_solvers)
        target_compile_definitions(test_mpi_modal_analysis PRIVATE
          FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
        )
        deal_ii_setup_target(test_mpi_modal_analysis)
        add_test(NAME solvers.mpi_modal
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_modal_analysis>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_modal
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel acoustic cavity eigensolver on a unit cube. Runs with 2
        # ranks and compares the first three eigenvalues with the serial
        # Acoustics backend and with a 1-rank solve.
        # See tests/test_mpi_acoustics.cc.
        add_executable(test_mpi_acoustics tests/test_mpi_acoustics.cc)
        target_link_libraries(test_mpi_acoustics fem_solvers)
        deal_ii_setup_target(test_mpi_acoustics)
        add_test(NAME solvers.mpi_acoustics
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_acoustics>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_acoustics
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel Maxwell TM waveguide eigensolver on a rectangular PEC
        # guide. Runs with 2 ranks and compares the first cutoff k_c^2 with the
        # serial Maxwell backend and the analytical TM11 value, plus 1-rank vs
        # 2-rank independence. See tests/test_mpi_maxwell.cc.
        add_executable(test_mpi_maxwell tests/test_mpi_maxwell.cc)
        target_link_libraries(test_mpi_maxwell fem_solvers)
        deal_ii_setup_target(test_mpi_maxwell)
        add_test(NAME solvers.mpi_maxwell
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_maxwell>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_maxwell
          PROPERTIES LABELS "mpi;electromagnetics" TIMEOUT 900
        )

        # MPI-parallel 2D magnetostatics on the disk benchmark of the serial
        # magnetostatics test: A_z L2 norm and |B| at probe radii against the
        # serial backend and the analytical solution, plus 1-rank vs 2-rank
        # independence. See tests/test_mpi_magnetostatics.cc.
        add_executable(test_mpi_magnetostatics tests/test_mpi_magnetostatics.cc)
        target_link_libraries(test_mpi_magnetostatics fem_solvers)
        deal_ii_setup_target(test_mpi_magnetostatics)
        add_test(NAME solvers.mpi_magnetostatics
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_magnetostatics>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_magnetostatics
          PROPERTIES LABELS "mpi;electromagnetics" TIMEOUT 900
        )

        # MPI-parallel Stokes on the Poiseuille channel benchmark of the
        # serial test. Runs with 2 ranks and checks the velocity L2 error
        # against the exact profile, agreement with the serial Stokes
        # backend and 1-rank vs 2-rank independence.
        # See tests/test_mpi_stokes.cc.
        add_executable(test_mpi_stokes tests/test_mpi_stokes.cc)
        target_link_libraries(test_mpi_stokes fem_solvers)
        deal_ii_setup_target(test_mpi_stokes)
        add_test(NAME solvers.mpi_stokes
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_stokes>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_stokes
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel two-phase Darcy flow on the Buckley-Leverett benchmark
        # of the serial two-phase solver: the shock front position and the L1
        # saturation profile error are compared with the serial result, and
        # 1-rank vs 2-rank independence is checked. See
        # tests/test_mpi_two_phase.cc.
        add_executable(test_mpi_two_phase tests/test_mpi_two_phase.cc)
        target_link_libraries(test_mpi_two_phase fem_solvers)
        deal_ii_setup_target(test_mpi_two_phase)
        add_test(NAME solvers.mpi_two_phase
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_two_phase>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_two_phase
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel conjugate heat transfer on the regression case of the
        # serial CHT test: the mean interface temperature, the interface heat
        # flow and the temperature DoF norm are compared with the serial
        # ConjugateHeatTransfer backend, and 1-rank vs 2-rank independence is
        # checked. See tests/test_mpi_cht.cc.
        add_executable(test_mpi_cht tests/test_mpi_cht.cc)
        target_link_libraries(test_mpi_cht fem_solvers)
        deal_ii_setup_target(test_mpi_cht)
        add_test(NAME solvers.mpi_cht
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_cht>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_cht
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel fluid-structure interaction on the regression case of
        # the serial FSI test: the interface displacement, the outflow and the
        # fluid velocity norm are compared with the serial
        # FluidStructureInteraction backend, and 1-rank vs 2-rank independence
        # is checked. See tests/test_mpi_fsi.cc.
        add_executable(test_mpi_fsi tests/test_mpi_fsi.cc)
        target_link_libraries(test_mpi_fsi fem_solvers)
        deal_ii_setup_target(test_mpi_fsi)
        add_test(NAME solvers.mpi_fsi
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_fsi>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_fsi
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel J2 plasticity on the uniaxial bar of the serial
        # plasticity test. Runs with 2 ranks and compares the stress-strain
        # response and the displacement norm with the serial Plasticity
        # backend, and 1-rank vs 2-rank. See tests/test_mpi_plasticity.cc.
        add_executable(test_mpi_plasticity tests/test_mpi_plasticity.cc)
        target_link_libraries(test_mpi_plasticity fem_solvers)
        deal_ii_setup_target(test_mpi_plasticity)
        add_test(NAME solvers.mpi_plasticity
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_plasticity>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_plasticity
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel frictionless contact on the 3d block-compression case
        # of the serial contact test. Runs with 2 ranks and compares the
        # contact force, the maximum pressure and the displacement norm with
        # the serial ContactMechanics backend, plus 1-rank vs 2-rank
        # independence. See tests/test_mpi_contact.cc.
        add_executable(test_mpi_contact tests/test_mpi_contact.cc)
        target_link_libraries(test_mpi_contact fem_solvers)
        deal_ii_setup_target(test_mpi_contact)
        add_test(NAME solvers.mpi_contact
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_contact>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_contact
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )

        # MPI-parallel combustion on the two cases of the serial combustion
        # test: 0D auto-ignition on the triangular square fixture and 1D
        # advection of an ignition front on a quadrilateral strip. Runs with 2
        # ranks and compares the temperature/fuel histories and bounds with the
        # serial Combustion backend, plus 1-rank vs 2-rank independence.
        # See tests/test_mpi_combustion.cc.
        add_executable(test_mpi_combustion tests/test_mpi_combustion.cc)
        target_link_libraries(test_mpi_combustion fem_solvers)
        target_compile_definitions(test_mpi_combustion PRIVATE
          FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
        )
        deal_ii_setup_target(test_mpi_combustion)
        add_test(NAME solvers.mpi_combustion
          COMMAND ${DEAL_II_MPIEXEC} ${DEAL_II_MPIEXEC_NUMPROC_FLAG} 2
                  ${DEAL_II_MPIEXEC_PREFLAGS}
                  $<TARGET_FILE:test_mpi_combustion>
                  ${DEAL_II_MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(solvers.mpi_combustion
          PROPERTIES LABELS "mpi" TIMEOUT 900
        )
      endif()

      add_executable(test_plasticity tests/test_plasticity.cc)
      target_link_libraries(test_plasticity fem_solvers)
      target_compile_definitions(test_plasticity PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_plasticity)
      add_test(NAME solvers.plasticity COMMAND test_plasticity)
      set_tests_properties(solvers.plasticity
        PROPERTIES LABELS "structural" TIMEOUT 600
      )

      add_executable(test_finite_strain tests/test_finite_strain.cc)
      target_link_libraries(test_finite_strain fem_solvers)
      target_compile_definitions(test_finite_strain PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_finite_strain)
      add_test(NAME solvers.finite_strain COMMAND test_finite_strain)
      set_tests_properties(solvers.finite_strain
        PROPERTIES LABELS "structural" TIMEOUT 600
      )

      add_executable(test_contact tests/test_contact.cc)
      target_link_libraries(test_contact fem_solvers)
      target_compile_definitions(test_contact PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_contact)
      add_test(NAME solvers.contact COMMAND test_contact)
      set_tests_properties(solvers.contact
        PROPERTIES LABELS "structural" TIMEOUT 600
      )

      add_executable(test_contact_two_body tests/test_contact_two_body.cc)
      target_link_libraries(test_contact_two_body fem_solvers)
      deal_ii_setup_target(test_contact_two_body)
      add_test(NAME solvers.contact_two_body COMMAND test_contact_two_body)
      set_tests_properties(solvers.contact_two_body
        PROPERTIES LABELS "structural" TIMEOUT 600
      )

      add_executable(test_contact_friction tests/test_contact_friction.cc)
      target_link_libraries(test_contact_friction fem_solvers)
      deal_ii_setup_target(test_contact_friction)
      add_test(NAME solvers.contact_friction COMMAND test_contact_friction)
      set_tests_properties(solvers.contact_friction
        PROPERTIES LABELS "structural" TIMEOUT 600
      )

      add_executable(test_local_fem_service tests/test_local_fem_service.cc)
      target_link_libraries(test_local_fem_service fem_ui_local_service)
      target_compile_definitions(test_local_fem_service PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_local_fem_service)
      add_test(NAME ui.local_fem_service COMMAND test_local_fem_service)
      set_tests_properties(ui.local_fem_service
        PROPERTIES LABELS "ui" TIMEOUT 600
      )

      add_executable(test_modal_analysis tests/test_modal_analysis.cc)
      target_link_libraries(test_modal_analysis fem_solvers)
      target_compile_definitions(test_modal_analysis PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_modal_analysis)
      add_test(NAME solvers.modal_analysis COMMAND test_modal_analysis)
      set_tests_properties(solvers.modal_analysis
        PROPERTIES LABELS "modal" TIMEOUT 600
      )

      add_executable(test_heat_transfer tests/test_heat_transfer.cc)
      target_link_libraries(test_heat_transfer fem_solvers)
      target_compile_definitions(test_heat_transfer PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_heat_transfer)
      add_test(NAME solvers.heat_transfer COMMAND test_heat_transfer)
      set_tests_properties(solvers.heat_transfer
        PROPERTIES LABELS "thermal" TIMEOUT 600
      )

      # Surface-to-surface radiation coupled with conduction: analytical
      # two-plate exchange, cavity view-factor checks and an energy balance.
      # See tests/test_radiation_heat_transfer.cc.
      add_executable(test_radiation_heat_transfer tests/test_radiation_heat_transfer.cc)
      target_link_libraries(test_radiation_heat_transfer fem_solvers)
      deal_ii_setup_target(test_radiation_heat_transfer)
      add_test(NAME solvers.radiation_heat_transfer COMMAND test_radiation_heat_transfer)
      set_tests_properties(solvers.radiation_heat_transfer
        PROPERTIES LABELS "thermal" TIMEOUT 600
      )

      # Additive manufacturing: moving Gaussian laser source on a substrate,
      # verified against the Rosenthal quasi-steady solution and the
      # melt-pool monotonicity in power and speed.
      # See tests/test_additive_manufacturing.cc.
      add_executable(test_additive_manufacturing tests/test_additive_manufacturing.cc)
      target_link_libraries(test_additive_manufacturing fem_solvers)
      deal_ii_setup_target(test_additive_manufacturing)
      add_test(NAME solvers.additive_manufacturing COMMAND test_additive_manufacturing)
      set_tests_properties(solvers.additive_manufacturing
        PROPERTIES LABELS "additive" TIMEOUT 900
      )

      add_executable(test_acoustics tests/test_acoustics.cc)
      target_link_libraries(test_acoustics fem_solvers)
      deal_ii_setup_target(test_acoustics)
      add_test(NAME solvers.acoustics COMMAND test_acoustics)
      set_tests_properties(solvers.acoustics
        PROPERTIES LABELS "acoustics" TIMEOUT 600
      )

      add_executable(test_magnetostatics tests/test_magnetostatics.cc)
      target_link_libraries(test_magnetostatics fem_solvers)
      deal_ii_setup_target(test_magnetostatics)
      add_test(NAME solvers.magnetostatics COMMAND test_magnetostatics)
      set_tests_properties(solvers.magnetostatics
        PROPERTIES LABELS "electromagnetics" TIMEOUT 600
      )

      # 3D magnetostatics with the Nedelec edge element and the tree-cotree
      # gauge, verified against the exact radial solution of a coaxial
      # conductor. See tests/test_em_3d.cc.
      add_executable(test_em_3d tests/test_em_3d.cc)
      target_link_libraries(test_em_3d fem_solvers)
      deal_ii_setup_target(test_em_3d)
      add_test(NAME solvers.em_3d COMMAND test_em_3d)
      set_tests_properties(solvers.em_3d
        PROPERTIES LABELS "electromagnetics" TIMEOUT 600
      )

      add_executable(test_maxwell tests/test_maxwell.cc)
      target_link_libraries(test_maxwell fem_solvers)
      deal_ii_setup_target(test_maxwell)
      add_test(NAME solvers.maxwell COMMAND test_maxwell)
      set_tests_properties(solvers.maxwell
        PROPERTIES LABELS "electromagnetics" TIMEOUT 600
      )

      add_executable(test_stokes tests/test_stokes.cc)
      target_link_libraries(test_stokes fem_solvers)
      deal_ii_setup_target(test_stokes)
      add_test(NAME solvers.stokes COMMAND test_stokes)
      set_tests_properties(solvers.stokes
        PROPERTIES LABELS "cfd" TIMEOUT 600
      )

      # Two-phase Darcy flow (step-21): mixed RT/DG pressure-velocity with an
      # explicit upwind DG saturation transport, verified against the
      # analytical Buckley-Leverett profile. See tests/test_two_phase_flow.cc.
      add_executable(test_two_phase_flow tests/test_two_phase_flow.cc)
      target_link_libraries(test_two_phase_flow fem_solvers)
      deal_ii_setup_target(test_two_phase_flow)
      add_test(NAME solvers.two_phase_flow COMMAND test_two_phase_flow)
      set_tests_properties(solvers.two_phase_flow
        PROPERTIES LABELS "multiphase" TIMEOUT 600
      )

      # Volume-of-fluid interface capturing on FE_DGQ(0) with bounded
      # compressive FCT advection, verified on Zalesak's rotating slotted disk
      # (volume error, [0,1] bounds, L1 refinement) and a dam-break smoke case.
      # See tests/test_vof.cc.
      add_executable(test_vof tests/test_vof.cc)
      target_link_libraries(test_vof fem_solvers)
      deal_ii_setup_target(test_vof)
      add_test(NAME solvers.vof COMMAND test_vof)
      set_tests_properties(solvers.vof
        PROPERTIES LABELS "multiphase" TIMEOUT 600
      )

      add_executable(test_fsi tests/test_fsi.cc)
      target_link_libraries(test_fsi fem_solvers)
      deal_ii_setup_target(test_fsi)
      add_test(NAME solvers.fsi COMMAND test_fsi)
      set_tests_properties(solvers.fsi
        PROPERTIES LABELS "fsi" TIMEOUT 600
      )

      add_executable(test_cht tests/test_cht.cc)
      target_link_libraries(test_cht fem_solvers)
      deal_ii_setup_target(test_cht)
      add_test(NAME solvers.cht COMMAND test_cht)
      set_tests_properties(solvers.cht
        PROPERTIES LABELS "cht" TIMEOUT 600
      )

      # Coupled vibroacoustics (elastic wall + acoustic cavity): first coupled
      # frequency against the exact 1D eigencondition, interface continuity,
      # dense fallback and input validation. See tests/test_vibroacoustics.cc.
      add_executable(test_vibroacoustics tests/test_vibroacoustics.cc)
      target_link_libraries(test_vibroacoustics fem_solvers)
      deal_ii_setup_target(test_vibroacoustics)
      add_test(NAME solvers.vibroacoustics COMMAND test_vibroacoustics)
      set_tests_properties(solvers.vibroacoustics
        PROPERTIES LABELS "multiphysics" TIMEOUT 900
      )

      # Coupled piezoelectricity (displacement + electric potential): bimorph
      # tip deflection against the bilayer formula, open-electrode voltage
      # against the exact homogeneous solution, energy and reciprocity, plus
      # input validation. See tests/test_piezoelectricity.cc.
      add_executable(test_piezoelectricity tests/test_piezoelectricity.cc)
      target_link_libraries(test_piezoelectricity fem_solvers)
      deal_ii_setup_target(test_piezoelectricity)
      add_test(NAME solvers.piezoelectricity COMMAND test_piezoelectricity)
      set_tests_properties(solvers.piezoelectricity
        PROPERTIES LABELS "multiphysics" TIMEOUT 900
      )

      # Coupled thermoelectricity (electric potential + temperature): open-
      # circuit Seebeck voltage against S Delta T, Peltier/Joule temperature
      # profile against the closed-form 1D solution, plus input validation.
      # See tests/test_thermoelectricity.cc.
      add_executable(test_thermoelectricity tests/test_thermoelectricity.cc)
      target_link_libraries(test_thermoelectricity fem_solvers)
      deal_ii_setup_target(test_thermoelectricity)
      add_test(NAME solvers.thermoelectricity COMMAND test_thermoelectricity)
      set_tests_properties(solvers.thermoelectricity
        PROPERTIES LABELS "multiphysics" TIMEOUT 900
      )

      # Pseudo-2D (Newman) lithium-ion battery cell: Nernst equilibrium
      # voltage, potentiostatic current direction, galvanostatic discharge at
      # two C-rates with lithium and salt balances, plus input validation.
      # See tests/test_battery_cell.cc.
      add_executable(test_battery_cell tests/test_battery_cell.cc)
      target_link_libraries(test_battery_cell fem_solvers)
      deal_ii_setup_target(test_battery_cell)
      add_test(NAME solvers.battery_cell COMMAND test_battery_cell)
      set_tests_properties(solvers.battery_cell
        PROPERTIES LABELS "multiphysics" TIMEOUT 900
      )

      # Slotless permanent-magnet machine cross-section: the Maxwell-stress
      # torque over a rotor-angle sweep (periodicity, sign change, mean) against
      # the analytical slotless model, and the stator temperature rise against
      # the analytical thermal resistance of the ring. See
      # tests/test_motor_analysis.cc.
      add_executable(test_motor_analysis tests/test_motor_analysis.cc)
      target_link_libraries(test_motor_analysis fem_solvers)
      deal_ii_setup_target(test_motor_analysis)
      add_test(NAME solvers.motor_analysis COMMAND test_motor_analysis)
      set_tests_properties(solvers.motor_analysis
        PROPERTIES LABELS "multiphysics" TIMEOUT 900
      )

      # One-step Arrhenius combustion: 0D auto-ignition against an RK4 ODE
      # reference, 1D advection of an ignition front, input validation.
      # See tests/test_combustion.cc.
      add_executable(test_combustion tests/test_combustion.cc)
      target_link_libraries(test_combustion fem_solvers)
      target_compile_definitions(test_combustion PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(test_combustion)
      add_test(NAME solvers.combustion COMMAND test_combustion)
      set_tests_properties(solvers.combustion
        PROPERTIES LABELS "combustion" TIMEOUT 600
      )

      add_executable(test_topology_optimization tests/test_topology_optimization.cc)
      target_link_libraries(test_topology_optimization fem_optimization)
      deal_ii_setup_target(test_topology_optimization)
      add_test(NAME optimization.topology COMMAND test_topology_optimization)
      set_tests_properties(optimization.topology
        PROPERTIES LABELS "optimization" TIMEOUT 600
      )

      add_executable(test_shape_optimization tests/test_shape_optimization.cc)
      target_link_libraries(test_shape_optimization fem_optimization)
      deal_ii_setup_target(test_shape_optimization)
      add_test(NAME optimization.shape COMMAND test_shape_optimization)
      set_tests_properties(optimization.shape
        PROPERTIES LABELS "optimization" TIMEOUT 600
      )

      add_executable(test_topology_3d tests/test_topology_3d.cc)
      target_link_libraries(test_topology_3d fem_optimization)
      deal_ii_setup_target(test_topology_3d)
      add_test(NAME optimization.topology_3d COMMAND test_topology_3d)
      set_tests_properties(optimization.topology_3d
        PROPERTIES LABELS "optimization" TIMEOUT 600
      )

      add_executable(test_dem_particles tests/test_dem_particles.cc)
      target_link_libraries(test_dem_particles fem_dem)
      deal_ii_setup_target(test_dem_particles)
      add_test(NAME dem.particles COMMAND test_dem_particles)
      set_tests_properties(dem.particles
        PROPERTIES LABELS "dem" TIMEOUT 600
      )
      # Structural verification cases: tension patch test (exact linear
      # solution) and Lame cylinder convergence study. See
      # tests/verification/structural/README.md.
      set(verification_output_dir "${CMAKE_CURRENT_BINARY_DIR}/verification")
      add_executable(verify_linear_elasticity
        tests/verification/structural/verify_linear_elasticity.cc
      )
      target_link_libraries(verify_linear_elasticity fem_solvers)
      target_compile_definitions(verify_linear_elasticity PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
      )
      deal_ii_setup_target(verify_linear_elasticity)
      add_test(
        NAME structural.verification_linear_elasticity
        COMMAND verify_linear_elasticity ${verification_output_dir}
      )
      set_tests_properties(structural.verification_linear_elasticity
        PROPERTIES LABELS "structural" TIMEOUT 600
      )

      if(Python3_Interpreter_FOUND)
        foreach(case lame_quad lame_simplex)
          add_test(
            NAME structural.${case}_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${verification_output_dir}/${case}.csv
                    --expect 2.0 --tol 0.15
          )
          add_test(
            NAME structural.${case}_golden
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
                    ${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/structural/reference/${case}.csv
                    ${verification_output_dir}/${case}.csv
                    --atol 1e-12 --rtol 1e-4
          )
          set_tests_properties(
            structural.${case}_convergence
            structural.${case}_golden
            PROPERTIES
              LABELS "structural"
              DEPENDS structural.verification_linear_elasticity
          )
        endforeach()

        add_test(
          NAME structural.tension_patch_golden
          COMMAND Python3::Interpreter
                  ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
                  ${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/structural/reference/tension_patch.csv
                  ${verification_output_dir}/tension_patch.csv
                  --atol 1e-12 --rtol 1e-6
        )
        set_tests_properties(structural.tension_patch_golden
          PROPERTIES
            LABELS "structural"
            DEPENDS structural.verification_linear_elasticity
        )
      endif()

      # MMS verification: manufactured displacement on the unit square with an
      # exact body force and exact Dirichlet data. See
      # tests/verification/structural/README.md.
      add_executable(verify_mms_elasticity
        tests/verification/structural/verify_mms_elasticity.cc
      )
      target_link_libraries(verify_mms_elasticity fem_solvers)
      deal_ii_setup_target(verify_mms_elasticity)
      add_test(
        NAME structural.verification_mms_elasticity
        COMMAND verify_mms_elasticity ${verification_output_dir}
      )
      set_tests_properties(structural.verification_mms_elasticity
        PROPERTIES LABELS "structural" TIMEOUT 600
      )

      if(Python3_Interpreter_FOUND)
        foreach(case mms_elasticity_quad mms_elasticity_simplex)
          add_test(
            NAME structural.${case}_l2_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${verification_output_dir}/${case}.csv
                    --error-column l2 --expect 2.0 --tol 0.2
          )
          add_test(
            NAME structural.${case}_h1_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${verification_output_dir}/${case}.csv
                    --error-column h1 --expect 1.0 --tol 0.2
          )
          add_test(
            NAME structural.${case}_golden
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
                    ${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/structural/reference/${case}.csv
                    ${verification_output_dir}/${case}.csv
                    --atol 1e-12 --rtol 1e-6
          )
          set_tests_properties(
            structural.${case}_l2_convergence
            structural.${case}_h1_convergence
            structural.${case}_golden
            PROPERTIES
              LABELS "structural"
              DEPENDS structural.verification_mms_elasticity
          )
        endforeach()
      endif()

      # Thermal verification: 2D steady conduction on the unit square against
      # the Fourier-series solution. See tests/verification/thermal/README.md.
      set(thermal_verification_output_dir
        "${CMAKE_CURRENT_BINARY_DIR}/verification/thermal"
      )
      add_executable(verify_heat_conduction
        tests/verification/thermal/verify_heat_conduction.cc
      )
      target_link_libraries(verify_heat_conduction fem_solvers)
      deal_ii_setup_target(verify_heat_conduction)
      add_test(
        NAME thermal.verification_heat_conduction
        COMMAND verify_heat_conduction ${thermal_verification_output_dir}
      )
      set_tests_properties(thermal.verification_heat_conduction
        PROPERTIES LABELS "thermal" TIMEOUT 600
      )

      if(Python3_Interpreter_FOUND)
        foreach(case conduction_quad conduction_simplex)
          add_test(
            NAME thermal.${case}_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${thermal_verification_output_dir}/${case}.csv
                    --expect 1.0 --tol 0.05
          )
          add_test(
            NAME thermal.${case}_golden
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
                    ${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/thermal/reference/${case}.csv
                    ${thermal_verification_output_dir}/${case}.csv
                    --atol 1e-12 --rtol 1e-6
          )
          set_tests_properties(
            thermal.${case}_convergence
            thermal.${case}_golden
            PROPERTIES
              LABELS "thermal"
              DEPENDS thermal.verification_heat_conduction
          )
        endforeach()
      endif()

      # MMS verification: manufactured temperature on the unit cube with an
      # exact volumetric source and exact Dirichlet data. See
      # tests/verification/thermal/README.md.
      add_executable(verify_mms_heat
        tests/verification/thermal/verify_mms_heat.cc
      )
      target_link_libraries(verify_mms_heat fem_solvers)
      deal_ii_setup_target(verify_mms_heat)
      add_test(
        NAME thermal.verification_mms_heat
        COMMAND verify_mms_heat ${thermal_verification_output_dir}
      )
      set_tests_properties(thermal.verification_mms_heat
        PROPERTIES LABELS "thermal" TIMEOUT 600
      )

      if(Python3_Interpreter_FOUND)
        foreach(case mms_heat_quad mms_heat_simplex)
          add_test(
            NAME thermal.${case}_l2_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${thermal_verification_output_dir}/${case}.csv
                    --error-column l2 --expect 2.0 --tol 0.2
          )
          add_test(
            NAME thermal.${case}_h1_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${thermal_verification_output_dir}/${case}.csv
                    --error-column h1 --expect 1.0 --tol 0.2
          )
          add_test(
            NAME thermal.${case}_golden
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
                    ${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/thermal/reference/${case}.csv
                    ${thermal_verification_output_dir}/${case}.csv
                    --atol 1e-12 --rtol 1e-6
          )
          set_tests_properties(
            thermal.${case}_l2_convergence
            thermal.${case}_h1_convergence
            thermal.${case}_golden
            PROPERTIES
              LABELS "thermal"
              DEPENDS thermal.verification_mms_heat
          )
        endforeach()
      endif()

      # Electromagnetics MMS verification: manufactured 2D TM Maxwell
      # (-Delta E_z - k^2 E_z = f) and magnetostatics
      # (-div((1/mu) grad A_z) = J_z) solutions with exact Dirichlet data.
      # See tests/verification/electromagnetics/README.md.
      set(em_verification_output_dir
        "${CMAKE_CURRENT_BINARY_DIR}/verification/electromagnetics"
      )
      add_executable(verify_mms_maxwell
        tests/verification/electromagnetics/verify_mms_maxwell.cc
      )
      target_link_libraries(verify_mms_maxwell fem_solvers)
      deal_ii_setup_target(verify_mms_maxwell)
      add_test(
        NAME electromagnetics.verification_mms_maxwell
        COMMAND verify_mms_maxwell ${em_verification_output_dir}
      )
      set_tests_properties(electromagnetics.verification_mms_maxwell
        PROPERTIES LABELS "electromagnetics" TIMEOUT 600
      )

      add_executable(verify_mms_magnetostatics
        tests/verification/electromagnetics/verify_mms_magnetostatics.cc
      )
      target_link_libraries(verify_mms_magnetostatics fem_solvers)
      deal_ii_setup_target(verify_mms_magnetostatics)
      add_test(
        NAME electromagnetics.verification_mms_magnetostatics
        COMMAND verify_mms_magnetostatics ${em_verification_output_dir}
      )
      set_tests_properties(electromagnetics.verification_mms_magnetostatics
        PROPERTIES LABELS "electromagnetics" TIMEOUT 600
      )

      if(Python3_Interpreter_FOUND)
        foreach(case mms_maxwell_quad mms_maxwell_simplex)
          add_test(
            NAME electromagnetics.${case}_l2_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${em_verification_output_dir}/${case}.csv
                    --error-column l2 --expect 2.0 --tol 0.2
          )
          add_test(
            NAME electromagnetics.${case}_h1_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${em_verification_output_dir}/${case}.csv
                    --error-column h1 --expect 1.0 --tol 0.2
          )
          add_test(
            NAME electromagnetics.${case}_golden
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
                    ${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/electromagnetics/reference/${case}.csv
                    ${em_verification_output_dir}/${case}.csv
                    --atol 1e-12 --rtol 1e-6
          )
          set_tests_properties(
            electromagnetics.${case}_l2_convergence
            electromagnetics.${case}_h1_convergence
            electromagnetics.${case}_golden
            PROPERTIES
              LABELS "electromagnetics"
              DEPENDS electromagnetics.verification_mms_maxwell
          )
        endforeach()

        foreach(case mms_magnetostatics_quad mms_magnetostatics_simplex)
          add_test(
            NAME electromagnetics.${case}_l2_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${em_verification_output_dir}/${case}.csv
                    --error-column l2 --expect 2.0 --tol 0.2
          )
          add_test(
            NAME electromagnetics.${case}_h1_convergence
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/convergence_table.py
                    ${em_verification_output_dir}/${case}.csv
                    --error-column h1 --expect 1.0 --tol 0.2
          )
          add_test(
            NAME electromagnetics.${case}_golden
            COMMAND Python3::Interpreter
                    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_csv.py
                    ${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/electromagnetics/reference/${case}.csv
                    ${em_verification_output_dir}/${case}.csv
                    --atol 1e-12 --rtol 1e-6
          )
          set_tests_properties(
            electromagnetics.${case}_l2_convergence
            electromagnetics.${case}_h1_convergence
            electromagnetics.${case}_golden
            PROPERTIES
              LABELS "electromagnetics"
              DEPENDS electromagnetics.verification_mms_magnetostatics
          )
        endforeach()
      endif()

      # End-to-end test of the sidecar executable on a temporary watch folder:
      # a valid structural study and a malformed one are processed once.
      add_executable(test_fem_sidecar tests/test_fem_sidecar.cc)
      target_link_libraries(test_fem_sidecar fem_contracts)
      target_compile_definitions(test_fem_sidecar PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
        SIDECAR_BIN="$<TARGET_FILE:fem_sidecar>"
      )
      add_dependencies(test_fem_sidecar fem_sidecar)
      add_test(NAME apps.fem_sidecar COMMAND test_fem_sidecar)
      set_tests_properties(apps.fem_sidecar
        PROPERTIES LABELS "sidecar" TIMEOUT 600
      )

      # Registry coverage of the sidecar: the startup listing must name every
      # backend, and one small study per newly registered backend selects it
      # explicitly. Writes the hypercube meshes some backends need.
      add_executable(test_fem_sidecar_registry tests/test_fem_sidecar_registry.cc)
      target_link_libraries(test_fem_sidecar_registry fem_contracts)
      target_compile_definitions(test_fem_sidecar_registry PRIVATE
        FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
        SIDECAR_BIN="$<TARGET_FILE:fem_sidecar>"
      )
      add_dependencies(test_fem_sidecar_registry fem_sidecar)
      add_test(NAME apps.fem_sidecar_registry COMMAND test_fem_sidecar_registry)
      set_tests_properties(apps.fem_sidecar_registry
        PROPERTIES LABELS "sidecar" TIMEOUT 900
      )

      # HTTP API of the sidecar, driven from a native socket client:
      # the binary binds an ephemeral port (--http 0), a study is POSTed,
      # its stored result is fetched, and the error paths are checked. It is
      # POSIX-only because the test forks and signals the child.
      if(UNIX)
        add_executable(test_fem_sidecar_http tests/test_fem_sidecar_http.cc)
        target_link_libraries(test_fem_sidecar_http fem_contracts fem_httplib)
        target_compile_definitions(test_fem_sidecar_http PRIVATE
          FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
          SIDECAR_BIN="$<TARGET_FILE:fem_sidecar>"
        )
        add_dependencies(test_fem_sidecar_http fem_sidecar)
        add_test(NAME sidecar.http COMMAND test_fem_sidecar_http)
        set_tests_properties(sidecar.http
          PROPERTIES LABELS "sidecar" TIMEOUT 600
        )
      endif()
    endif()
  elseif(FEM_REQUIRE_DEALII)
    message(FATAL_ERROR
      "deal.II 9.5+ was not found. Install it, or configure with -DFEM_WITH_DEALII=OFF."
    )
  else()
    message(WARNING
      "deal.II not found: building contracts-only targets. "
      "Use -DFEM_WITH_DEALII=OFF to silence this warning."
    )
  endif()
endif()

option(FEM_BUILD_UI "Build the Slint desktop UI" ON)
if(FEM_BUILD_UI)
  add_subdirectory(ui)
endif()
