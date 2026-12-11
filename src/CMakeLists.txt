add_library(fem_io
  io/mesh_reader.cc
)
target_link_libraries(fem_io fem_contracts)
deal_ii_setup_target(fem_io)

add_library(fem_optimization
  optimization/shape_optimization.cc
  optimization/topology_optimization.cc
)
target_link_libraries(fem_optimization fem_contracts)
deal_ii_setup_target(fem_optimization)

add_library(fem_dem
  dem/dem_simulation.cc
)
target_link_libraries(fem_dem fem_contracts)
deal_ii_setup_target(fem_dem)

add_library(fem_solvers
  solvers/acoustics.cc
  solvers/additive_manufacturing.cc
  solvers/battery_cell.cc
  solvers/combustion.cc
  solvers/contact.cc
  solvers/conjugate_heat_transfer.cc
  solvers/finite_strain.cc
  solvers/fsi.cc
  solvers/heat_transfer.cc
  solvers/linear_elasticity.cc
  solvers/magnetostatics.cc
  solvers/magnetostatics3d.cc
  solvers/maxwell.cc
  solvers/modal_analysis.cc
  solvers/motor_analysis.cc
  solvers/parallel_acoustics.cc
  solvers/parallel_combustion.cc
  solvers/parallel_conjugate_heat_transfer.cc
  solvers/parallel_contact.cc
  solvers/parallel_elasticity.cc
  solvers/parallel_fsi.cc
  solvers/parallel_heat_transfer.cc
  solvers/parallel_magnetostatics.cc
  solvers/parallel_maxwell.cc
  solvers/parallel_modal_analysis.cc
  solvers/parallel_plasticity.cc
  solvers/parallel_stokes.cc
  solvers/parallel_two_phase_flow.cc
  solvers/piezoelectricity.cc
  solvers/plasticity.cc
  solvers/radiation.cc
  solvers/stokes.cc
  solvers/thermoelectricity.cc
  solvers/two_phase_flow.cc
  solvers/vibroacoustics.cc
  solvers/vof.cc
)
target_link_libraries(fem_solvers fem_contracts fem_modules fem_io fem_materials)
deal_ii_setup_target(fem_solvers)
