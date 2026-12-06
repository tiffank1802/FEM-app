add_executable(fem_app fem_app/main.cc)
target_link_libraries(fem_app PRIVATE fem_io)
deal_ii_setup_target(fem_app)
