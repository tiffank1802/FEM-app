add_library(fem_io
  io/mesh_reader.cc
)
target_link_libraries(fem_io PUBLIC fem_contracts)
deal_ii_setup_target(fem_io)
