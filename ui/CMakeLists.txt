option(FEM_BUILD_WEB "Build the Slint UI for the web with Emscripten" OFF)

if(FEM_BUILD_WEB AND NOT EMSCRIPTEN)
  message(FATAL_ERROR
    "FEM_BUILD_WEB=ON needs the Emscripten toolchain: configure through emcmake "
    "(see ui/web/README.md). Drop -DFEM_BUILD_WEB for the desktop build."
  )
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
    SOURCE_SUBDIR api/cpp
  )
  FetchContent_MakeAvailable(Slint)
endif()

add_library(fem_ui_service STATIC
  fem_service.h
  stub_fem_service.cc
  stub_fem_service.h
)
target_include_directories(fem_ui_service PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

# JobRunner posts completions through slint::invoke_from_event_loop, so it
# depends on Slint while the service contract above stays Slint-free.
add_library(fem_ui_jobs STATIC
  job_runner.cc
  job_runner.h
)
target_include_directories(fem_ui_jobs PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(fem_ui_jobs PUBLIC Slint::Slint)

add_executable(fem_ui main.cc)
slint_target_sources(fem_ui fem_ui.slint EDITION 1.19)
target_link_libraries(fem_ui PRIVATE Slint::Slint fem_ui_service fem_ui_jobs fem_modules)

if(EMSCRIPTEN)
  # Emit fem_ui.js + fem_ui.wasm and ship our own page next to them.
  set_target_properties(fem_ui PROPERTIES SUFFIX ".js")
  add_custom_command(
    TARGET fem_ui POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
            ${CMAKE_CURRENT_SOURCE_DIR}/web/index.html
            $<TARGET_FILE_DIR:fem_ui>/index.html
    COMMENT "Copying web/index.html next to fem_ui.js"
  )
endif()

if(BUILD_TESTING)
  add_executable(test_stub_fem_service test_stub_fem_service.cc)
  target_link_libraries(test_stub_fem_service PRIVATE fem_ui_service fem_modules)
  add_test(NAME ui.stub_fem_service COMMAND test_stub_fem_service)
  set_tests_properties(ui.stub_fem_service PROPERTIES LABELS "ui")

  add_executable(test_job_runner ${PROJECT_SOURCE_DIR}/tests/test_job_runner.cc)
  target_link_libraries(test_job_runner PRIVATE fem_ui_jobs)
  add_test(NAME ui.job_runner COMMAND test_job_runner)
  set_tests_properties(ui.job_runner PROPERTIES LABELS "ui")
endif()

if(WIN32)
  add_custom_command(
    TARGET fem_ui POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_RUNTIME_DLLS:fem_ui> $<TARGET_FILE_DIR:fem_ui>
    COMMAND_EXPAND_LISTS
  )
endif()
