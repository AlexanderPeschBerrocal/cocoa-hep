#----------------------------------------------------------------------------
# Setup the project
cmake_minimum_required(VERSION 2.6 FATAL_ERROR)
project(COCOA)
if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    add_compile_options(-Wno-shadow)
    add_compile_options(-Wc++17-extensions)
endif()
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules)
set(CMAKE_BUILD_TYPE RelWithDebInfo)
#----------------------------------------------------------------------------
# Find Geant4 package, activating all available UI and Vis drivers by default
# You can set WITH_GEANT4_UIVIS to OFF via the command line or ccmake/cmake-gui
# to build a batch mode only executable
#
option(WITH_GEANT4_UIVIS "Build example with Geant4 UI and Vis drivers" ON)
# Package locations (issue #165). A value given with -D, or already in the
# cache, is kept even when the environment suggests another one. An environment
# hint fills a value that is unset, and refreshes a value that COCOA itself took
# from the environment in an earlier configure. When a location changes in an
# existing build directory, dependency paths found through the old one stay in
# the cache: reconfigure with `cmake --fresh` (or remove CMakeCache.txt).
function(cocoa_package_hint var type doc hint)
  set(current "${${var}}")
  set(previous_hint "${_COCOA_HINT_${var}}")
  if(current AND NOT current MATCHES "-NOTFOUND$" AND NOT current STREQUAL previous_hint)
    if(hint AND NOT hint STREQUAL current)
      message(STATUS "COCOA: keeping ${var}=${current} (environment suggests ${hint})")
    endif()
    return()
  endif()
  if(NOT hint)
    return()
  endif()
  if(current AND NOT current MATCHES "-NOTFOUND$" AND NOT current STREQUAL hint)
    message(WARNING "COCOA: ${var} follows the environment from ${current} to ${hint}. "
                    "Paths found through the old location stay in the cache; "
                    "reconfigure with `cmake --fresh` if the build mixes installations.")
  endif()
  set(${var} "${hint}" CACHE ${type} "${doc}" FORCE)
  set(_COCOA_HINT_${var} "${hint}" CACHE INTERNAL "${var} as last taken from the environment")
endfunction()

set(_cocoa_hint "")
if(DEFINED ENV{GEANT4_DIR} AND EXISTS "$ENV{GEANT4_DIR}/Geant4Config.cmake")
  set(_cocoa_hint "$ENV{GEANT4_DIR}")
elseif(DEFINED ENV{GEANT4_HOME} AND EXISTS "$ENV{GEANT4_HOME}/lib64/cmake/Geant4/Geant4Config.cmake")
  set(_cocoa_hint "$ENV{GEANT4_HOME}/lib64/cmake/Geant4")
endif()
cocoa_package_hint(Geant4_DIR PATH "Geant4 CMake package directory" "${_cocoa_hint}")
cocoa_package_hint(VDT_INCLUDE_DIR PATH "Vdt include directory" "$ENV{VDT_INCLUDE_DIR}")
cocoa_package_hint(VDT_LIBRARY FILEPATH "Vdt library" "$ENV{VDT_LIBRARY}")
set(_cocoa_hint "")
if(DEFINED ENV{TBB_DIR} AND EXISTS "$ENV{TBB_DIR}/TBBConfig.cmake")
  set(_cocoa_hint "$ENV{TBB_DIR}")
endif()
cocoa_package_hint(TBB_DIR PATH "TBB CMake package directory" "${_cocoa_hint}")
list(APPEND CMAKE_PREFIX_PATH
  $ENV{GEANT4_HOME}
  $ENV{CLHEP_HOME}
  $ENV{VECGEOM_HOME}
  $ENV{XERCESC_HOME}
  $ENV{VC_HOME}
  $ENV{VDT_HOME}
  $ENV{TBB_HOME}
  $ENV{Qt5_DIR}/..
)
if(WITH_GEANT4_UIVIS)
  find_package(Geant4 REQUIRED ui_all vis_all)
else()
  find_package(Geant4 REQUIRED)
endif()
find_package(TBB REQUIRED)

find_package( FastJet REQUIRED)


#find_package (Acts REQUIRED)

find_package(JsonCpp REQUIRED)
include_directories(${JsonCpp_INCLUDE_DIR})
#----------------------------------------------------------------------------
# Setup Geant4 include directories and compile definitions
#
include(${Geant4_USE_FILE})

#----------------------------------------------------------------------------
# Find HepMC (required package)
#
include_directories(${HEPMC_INCLUDE_DIR})
find_package(HepMC REQUIRED)
#----------------------------------------------------------------------------

#----------------------------------------------------------------------------
# Find ROOT (required package)
#
set(_cocoa_hint "")
if(DEFINED ENV{ROOT_DIR} AND EXISTS "$ENV{ROOT_DIR}/ROOTConfig.cmake")
  set(_cocoa_hint "$ENV{ROOT_DIR}")
elseif(DEFINED ENV{ROOTSYS} AND EXISTS "$ENV{ROOTSYS}/cmake/ROOTConfig.cmake")
  set(_cocoa_hint "$ENV{ROOTSYS}/cmake")
elseif(EXISTS "/usr/share/root/cmake/ROOTConfig.cmake")
  set(_cocoa_hint "/usr/share/root/cmake")
endif()
cocoa_package_hint(ROOT_DIR PATH "ROOT CMake package directory" "${_cocoa_hint}")
list(APPEND CMAKE_PREFIX_PATH $ENV{ROOTSYS})
find_package(ROOT REQUIRED COMPONENTS RIO Net)
include("${ROOT_USE_FILE}")
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/cmake)
include_directories(${ROOT_INCLUDE_DIR})

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src)
ROOT_GENERATE_DICTIONARY(G__Event LINKDEF LinkDef.h )# H02RunAction.hh
#---Create a shared library with geneated dictionary
add_library(Event SHARED G__Event.cxx)
target_link_libraries(Event ${ROOT_LIBRARIES} TBB::tbb)


#----------------------------------------------------------------------------
# Find Pythia8 (required package)
#
find_package(Pythia8 REQUIRED)
if(Pythia8_FOUND)
  message(STATUS "G4 Examples: Pythia8 found. --> COCOA example with Pythia8 enabled.") 
  add_definitions(-DG4LIB_USE_PYTHIA8)
else()
  set(PYTHIA8_LIBRARIES "")
  #set(PYTHIA8_HEPMC_LIBRARY "")
endif()


#----------------------------------------------------------------------------
# Locate sources and headers for this project
#
include_directories(${PROJECT_SOURCE_DIR}/include
                    ${Geant4_INCLUDE_DIR}
                    ${HEPMC_INCLUDE_DIR}
                    ${PYTHIA8_INCLUDE_DIR}
                    ${ROOT_INCLUDE_DIR}
                    ${ROOTSYS}
                    ${FASTJET_INCLUDE_DIR}
                    ${JsonCpp_INCLUDE_DIR}

                    )
file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)


#----------------------------------------------------------------------------
#find_package(UUID REQUIRED uuid)
# Add the executable, and link it to the Geant4 libraries
#
add_executable(COCOA COCOAMain.cc ${sources} ${headers})

#----------------------------------------------------------------------------
# Git state of the source tree, written to the RunInfo tree of every output
# file. Regenerated at each build so that it matches the built sources.
#
set(COCOA_GENERATED_DIR ${CMAKE_CURRENT_BINARY_DIR}/generated)
add_custom_target(cocoa_git_version ALL
    COMMAND ${CMAKE_COMMAND}
            -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
            -DOUTPUT=${COCOA_GENERATED_DIR}/CocoaVersion.hh
            -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CocoaGitVersion.cmake
    BYPRODUCTS ${COCOA_GENERATED_DIR}/CocoaVersion.hh
    COMMENT "Recording git state of the COCOA sources")
add_dependencies(COCOA cocoa_git_version)
target_include_directories(COCOA PRIVATE ${COCOA_GENERATED_DIR})


target_include_directories(COCOA PUBLIC ${UUID_INCLUDE_DIRS})

target_link_libraries(COCOA ${Geant4_LIBRARIES}
                      ${HEPMC_LIBRARIES}
                      ${HEPMC_FIO_LIBRARIES}
                      ${PYTHIA6_LIBRARIES}
                      ${PYTHIA8_LIBRARIES}
                      ${FASTJET_LIBRARY}
                      ${JsonCpp_LIBRARIES}
                      #HepMCdict
                      ${ROOT_LIBRARIES}
                      # jsoncpp_object
                      # jsoncpp_static
                      #HepMCdict
                      Event
                      TBB::tbb
                      #clangBasic
                      #clangLex
                      #clangTooling
                      #clangSerialization
                      ${CMAKE_DL_LIBS}
                      ${UUID_LIBRARIES}
                      ${CMAKE_THREAD_LIBS_INIT}
                      #libuuid.so
                      #-llzma
                     )

# if pythia is compiled with g77, link with -lg2c instead.
#target_link_libraries(COCOA ${Geant4_LIBRARIES}
#                      ${HEPMC_LIBRARIES} ${HEPMC_FIO_LIBRARIES}
#                      ${PYTHIA6_LIBRARIES} g2c)

#----------------------------------------------------------------------------
# Copy all scripts to the build directory, i.e. the directory in which we
# build COCOA. This is so that we can run the executable directly because it
# relies on these scripts being in the current working directory.
#
# set(COCOA_SCRIPTS 
# #    macro/Pythia8/hepmc_pythia8_qcd.in macro/Pythia8/QuarkMacro.in macro/Pythia8/GluonMacro.in
#     )
set(COCOA_SCRIPTS 
    # macro
    init_vis.mac
    vis.mac
    )


add_custom_command(TARGET ${PROJECT_NAME} PRE_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_SOURCE_DIR}/tracking_configuration/ $<TARGET_FILE_DIR:${PROJECT_NAME}>/tracking_configuration)

add_custom_command(TARGET ${PROJECT_NAME} PRE_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_SOURCE_DIR}/pflow_configuration/ $<TARGET_FILE_DIR:${PROJECT_NAME}>/pflow_configuration)

add_custom_command(TARGET ${PROJECT_NAME} PRE_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
            ${CMAKE_SOURCE_DIR}/config/ $<TARGET_FILE_DIR:${PROJECT_NAME}>/config)

foreach(_script ${COCOA_SCRIPTS})
  configure_file(
    ${PROJECT_SOURCE_DIR}/${_script}
    ${PROJECT_BINARY_DIR}/${_script}
    COPYONLY
    )
endforeach()

#----------------------------------------------------------------------------
# Install the executable to 'bin' directory under CMAKE_INSTALL_PREFIX
#
install(TARGETS COCOA DESTINATION bin)

# Focused primary-conversion regressions; no shower transport is required.
option(COCOA_BUILD_HEPMC_TESTS "Build HepMC primary-conversion tests" OFF)
if(COCOA_BUILD_HEPMC_TESTS)
  enable_testing()
  add_executable(test_hepmc_conversion
    tests/test_hepmc_conversion.cc
    src/HepMCG4Interface.cc
    src/HepMCG4AsciiReader.cc
    src/HepMCG4AsciiReaderMessenger.cc
    src/TruthRecordGraph.cc
    src/Config_reader_var.cc)
  target_link_libraries(test_hepmc_conversion
    ${Geant4_LIBRARIES} ${HEPMC_LIBRARIES} ${ROOT_LIBRARIES})
  foreach(_case units ancestor shared_ancestor world_boundary grouping
                ancestor_boundary ancestor_multiple_parents ancestor_without_origin
                angular_order overlapping_family generated_mass mass_limits ascii_input ascii_records vertex_finiteness ancestry_graph
                endcap_boundary late_multi_parent shared_ancestry
                unknown_species lost_particles neutrino_ancestor generator_weights)
    add_test(NAME hepmc_${_case} COMMAND test_hepmc_conversion ${_case})
    set_tests_properties(hepmc_${_case} PROPERTIES TIMEOUT 30)
  endforeach()
  add_executable(test_hepmc_pythia
    tests/test_hepmc_pythia.cc
    src/HepMCG4Pythia8Interface.cc
    src/HepMCG4Pythia8Messenger.cc
    src/HepMCG4Interface.cc
    src/TruthRecordGraph.cc
    src/Config_reader_var.cc)
  target_link_libraries(test_hepmc_pythia
    ${Geant4_LIBRARIES} ${HEPMC_LIBRARIES} ${PYTHIA8_LIBRARIES} ${ROOT_LIBRARIES})
  foreach(_case bad_setting bad_init next_failure single_failure
                init_arguments missing_mode invalid_ranges
                eta_range species_modes)
    add_test(NAME hepmc_pythia_${_case} COMMAND test_hepmc_pythia ${_case})
    set_tests_properties(hepmc_pythia_${_case} PROPERTIES TIMEOUT 30)
  endforeach()
endif()

# Header-only unit tests (no Geant4 run required).
option(COCOA_BUILD_UNIT_TESTS "Build unit tests that need no events" OFF)
if(COCOA_BUILD_UNIT_TESTS)
  enable_testing()
  add_executable(test_calo_binning tests/test_calo_binning.cc)
  target_include_directories(test_calo_binning PRIVATE ${PROJECT_SOURCE_DIR}/include)
  add_test(NAME calo_binning COMMAND test_calo_binning)
  set_tests_properties(calo_binning PROPERTIES TIMEOUT 30)
  add_executable(test_csv_reader tests/test_csv_reader.cc src/CSVReader.cc)
  target_include_directories(test_csv_reader PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(test_csv_reader ${ROOT_LIBRARIES})
  # Reads the shipped tables from the source directory.
  add_test(NAME csv_reader COMMAND test_csv_reader WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
  set_tests_properties(csv_reader PROPERTIES TIMEOUT 30)
  # Links the objects of the application, without its main().
  add_executable(test_particle_flow tests/test_particle_flow.cc
    $<FILTER:$<TARGET_OBJECTS:COCOA>,EXCLUDE,COCOAMain>)
  target_link_libraries(test_particle_flow $<TARGET_PROPERTY:COCOA,LINK_LIBRARIES>)
  # Reads the default configuration and the templates from the source directory.
  add_test(NAME particle_flow COMMAND test_particle_flow WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
  set_tests_properties(particle_flow PROPERTIES TIMEOUT 60)
endif()
