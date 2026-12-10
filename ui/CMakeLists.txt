option(FEM_BUILD_WEB "Build the Slint UI for the web with Emscripten" OFF)
option(FEM_BUILD_WEB_TEST_HOOKS
  "Export the JS hooks the browser test drives the web UI with (test builds)" OFF)

if(FEM_BUILD_WEB AND NOT EMSCRIPTEN)
  message(FATAL_ERROR
    "FEM_BUILD_WEB=ON needs the Emscripten toolchain: configure through emcmake "
    "(see ui/web/README.md). Drop -DFEM_BUILD_WEB for the desktop build."
  )
endif()

if(FEM_BUILD_WEB_TEST_HOOKS AND NOT FEM_BUILD_WEB)
  message(FATAL_ERROR
    "FEM_BUILD_WEB_TEST_HOOKS=ON only applies to the web build: pass FEM_BUILD_WEB=ON.")
endif()

find_program(SLINT_COMPILER_EXECUTABLE NAMES slint-compiler)
if(SLINT_COMPILER_EXECUTABLE)
  set(SLINT_COMPILER "${SLINT_COMPILER_EXECUTABLE}" CACHE STRING "Path to slint-compiler")
endif()

# Homebrew ships native libraries only, so a web build has to compile Slint from
# source for wasm32-unknown-emscripten instead of using find_package().
if(NOT EMSCRIPTEN)
  find_package(Slint QUIET HINTS "$ENV{HOMEBREW_PREFIX}" /opt/homebrew /usr/local)
endif()

if(NOT Slint_FOUND)
  include(FetchContent)
  FetchContent_Declare(
    Slint
    GIT_REPOSITORY https://github.com/slint-ui/slint.git
    GIT_TAG release/1
    GIT_SHALLOW TRUE
    SOURCE_SUBDIR api/cpp
  )
  FetchContent_MakeAvailable(Slint)

  # The in-tree Slint CMake only defines the Slint::slint-compiler target and
  # slint_target_sources() when it builds the compiler itself. With an external
  # compiler (the native slint-compiler found above) it expects the installed
  # package config to provide both. Mirror that for the fetched sources so the
  # web build can reuse the native compiler instead of cross-building one.
  if(EMSCRIPTEN AND SLINT_COMPILER AND NOT TARGET Slint::slint-compiler)
    add_executable(Slint::slint-compiler IMPORTED GLOBAL)
    set_target_properties(Slint::slint-compiler PROPERTIES
      IMPORTED_LOCATION "${SLINT_COMPILER}"
    )
    include("${slint_SOURCE_DIR}/api/cpp/cmake/SlintMacro.cmake")
  endif()
endif()

# The Slint sources compile once into a library shared by every UI executable;
# slint_target_sources() exports the generated fem_ui.h include directory.
add_library(fem_ui_views STATIC)
slint_target_sources(fem_ui_views fem_ui.slint EDITION 1.19)
target_link_libraries(fem_ui_views PUBLIC Slint::Slint)

add_library(fem_ui_service STATIC
  fem_service.h
  stub_fem_service.cc
  stub_fem_service.h
  remote_fem_service.cc
  remote_fem_service.h
)
target_include_directories(fem_ui_service PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
# The result summary reader lives in fem_results so the workbench API and the
# UI share one parser; remote_fem_service.cc serialises the study it posts with
# fem_study, and the native transport uses the vendored cpp-httplib client.
target_link_libraries(fem_ui_service PUBLIC fem_contracts fem_results fem_study)
if(NOT EMSCRIPTEN)
  target_link_libraries(fem_ui_service PRIVATE fem_httplib)
else()
  # The service parses sidecar responses with try/catch (fem/io/json.h throws
  # on malformed JSON). Emscripten disables exception catching by default and
  # Slint's -fwasm-exceptions only reaches targets that link Slint, so without
  # this flag a throw aborts instead of reaching the catch. Do not add it to
  # fem_ui: Slint's run() leaves the event loop by throwing, and unwind tables
  # in main.cc would let that exception destroy the UI state on the way out.
  target_compile_options(fem_ui_service PRIVATE -fwasm-exceptions)
endif()

# JobRunner posts completions through slint::invoke_from_event_loop, so it
# depends on Slint while the service contract above stays Slint-free.
add_library(fem_ui_jobs STATIC
  job_runner.cc
  job_runner.h
)
target_include_directories(fem_ui_jobs PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(fem_ui_jobs PUBLIC Slint::Slint)

# Slint-only executable, no deal.II. The factory source next to main.cc picks
# the backend: StubFemService on desktop, RemoteFemService in the web build
# (see fem_service_factory.h).
add_executable(fem_ui main.cc)
if(EMSCRIPTEN)
  target_sources(fem_ui PRIVATE fem_service_factory_web.cc)
else()
  target_sources(fem_ui PRIVATE fem_service_factory_stub.cc)
endif()
target_link_libraries(fem_ui PRIVATE
  fem_ui_views
  fem_ui_service
  fem_ui_jobs
  fem_study_edit
)

if(EMSCRIPTEN)
  # Emit fem_ui.js + fem_ui.wasm and ship our own page next to them.
  set_target_properties(fem_ui PROPERTIES SUFFIX ".js")
  if(FEM_BUILD_WEB_TEST_HOOKS)
    # The browser test drives the Slint callbacks and reads the result
    # properties back through these exports (see scripts/test_web_ui.mjs).
    target_compile_definitions(fem_ui PRIVATE FEM_UI_WEB_TEST_HOOKS)
  endif()
  add_custom_command(
    TARGET fem_ui POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
            ${CMAKE_CURRENT_SOURCE_DIR}/web/index.html
            $<TARGET_FILE_DIR:fem_ui>/index.html
    COMMENT "Copying web/index.html next to fem_ui.js"
  )
endif()

# Native desktop shell that sends studies to fem_sidecar over HTTP.
if(NOT EMSCRIPTEN)
  add_executable(fem_ui_remote main.cc fem_service_factory_remote.cc)
  target_link_libraries(fem_ui_remote PRIVATE
    fem_ui_views
    fem_ui_service
    fem_ui_jobs
    fem_study_edit
  )
endif()

# Combined desktop executable: Slint renders the UI and deal.II runs the
# solver. fem_ui_local_service is defined by the deal.II block of the root
# CMakeLists.txt, so its presence means deal.II was found; Slint is available
# here either way (found above or fetched). The web build cannot embed deal.II,
# so fem_ui_local stays a native target.
if(NOT EMSCRIPTEN AND TARGET fem_ui_local_service)
  add_executable(fem_ui_local main.cc fem_service_factory_local.cc)
  target_link_libraries(fem_ui_local
    fem_ui_views
    fem_ui_service
    fem_ui_local_service
    fem_ui_jobs
    fem_study_edit
  )
  deal_ii_setup_target(fem_ui_local)
endif()

if(BUILD_TESTING)
  add_executable(test_stub_fem_service test_stub_fem_service.cc)
  target_link_libraries(test_stub_fem_service PRIVATE fem_ui_service)
  add_test(NAME ui.stub_fem_service COMMAND test_stub_fem_service)
  set_tests_properties(ui.stub_fem_service PROPERTIES LABELS "ui")

  add_executable(test_remote_fem_service test_remote_fem_service.cc)
  target_link_libraries(test_remote_fem_service PRIVATE
    fem_ui_service fem_httplib)
  add_test(NAME ui.remote_fem_service COMMAND test_remote_fem_service)
  set_tests_properties(ui.remote_fem_service PROPERTIES LABELS "ui")

  add_executable(test_job_runner ${PROJECT_SOURCE_DIR}/tests/test_job_runner.cc)
  target_link_libraries(test_job_runner PRIVATE fem_ui_jobs)
  add_test(NAME ui.job_runner COMMAND test_job_runner)
  set_tests_properties(ui.job_runner PROPERTIES LABELS "ui")

  add_executable(test_result_summary test_result_summary.cc)
  target_link_libraries(test_result_summary PRIVATE fem_ui_service)
  target_compile_definitions(test_result_summary PRIVATE
    FIXTURE_DIR="${PROJECT_SOURCE_DIR}/tests/data"
  )
  add_test(NAME ui.result_summary COMMAND test_result_summary)
  set_tests_properties(ui.result_summary PROPERTIES LABELS "ui")
endif()

if(WIN32)
  foreach(target fem_ui fem_ui_local fem_ui_remote)
    if(TARGET ${target})
      add_custom_command(
        TARGET ${target} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_RUNTIME_DLLS:${target}> $<TARGET_FILE_DIR:${target}>
        COMMAND_EXPAND_LISTS
      )
    endif()
  endforeach()
endif()
