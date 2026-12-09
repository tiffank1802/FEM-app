add_executable(fem_app fem_app/main.cc)
target_link_libraries(fem_app fem_io)
deal_ii_setup_target(fem_app)

# Headless sidecar for the SolidCraft handoff: watches a folder for
# *.study.json files and runs the selected solver backend, or serves the
# same pipeline over HTTP for the web UI.
add_executable(fem_sidecar fem_sidecar/main.cc)
target_link_libraries(fem_sidecar fem_solvers fem_runtime fem_study fem_httplib)
deal_ii_setup_target(fem_sidecar)
