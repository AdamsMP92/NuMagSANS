cmake_minimum_required(VERSION 3.13)
project(NuMagSANS_CPU LANGUAGES CXX)

option(NUMAGSANS_ENABLE_HDF5 "Enable optional HDF5 output backend" OFF)
find_package(Python3 REQUIRED COMPONENTS Interpreter)
include(CTest)

get_filename_component(NUMAGSANS_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../src" REALPATH)
set(NUMAGSANS_GENERATED_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")
set(NUMAGSANS_CPU_ENTRY "${NUMAGSANS_GENERATED_DIR}/NuMagSANS_CPU.cpp")
set(NUMAGSANS_SOURCE_LIST "${CMAKE_CURRENT_BINARY_DIR}/numagsans-sources.txt")
set(NUMAGSANS_SOURCE_GENERATOR "${CMAKE_CURRENT_SOURCE_DIR}/generate_sources.py")

file(GLOB_RECURSE NUMAGSANS_INPUTS LIST_DIRECTORIES false CONFIGURE_DEPENDS "${NUMAGSANS_SOURCE_DIR}/*")
string(REPLACE ";" "\n" NUMAGSANS_INPUT_LIST "${NUMAGSANS_INPUTS}")
file(GENERATE OUTPUT "${NUMAGSANS_SOURCE_LIST}" CONTENT "${NUMAGSANS_INPUT_LIST}\n")

set(NUMAGSANS_GENERATED_FILES "${NUMAGSANS_CPU_ENTRY}")
foreach(input IN LISTS NUMAGSANS_INPUTS)
    file(RELATIVE_PATH relative_path "${NUMAGSANS_SOURCE_DIR}" "${input}")
    if(NOT relative_path STREQUAL "NuMagSANS.cu")
        list(APPEND NUMAGSANS_GENERATED_FILES "${NUMAGSANS_GENERATED_DIR}/${relative_path}")
    endif()
endforeach()

add_custom_command(
    OUTPUT ${NUMAGSANS_GENERATED_FILES}
    COMMAND "${Python3_EXECUTABLE}" "${NUMAGSANS_SOURCE_GENERATOR}"
            "${NUMAGSANS_SOURCE_DIR}" "${NUMAGSANS_GENERATED_DIR}" "${NUMAGSANS_SOURCE_LIST}"
    DEPENDS "${NUMAGSANS_SOURCE_GENERATOR}" "${NUMAGSANS_SOURCE_LIST}" ${NUMAGSANS_INPUTS}
    COMMENT "Generating the CPU sources from the NuMagSANS sources"
    VERBATIM
)

add_custom_target(NuMagSANS_CPU_sources DEPENDS ${NUMAGSANS_GENERATED_FILES})
add_executable(NuMagSANS_CPU "${NUMAGSANS_CPU_ENTRY}")
add_dependencies(NuMagSANS_CPU NuMagSANS_CPU_sources)
target_compile_features(NuMagSANS_CPU PRIVATE cxx_std_17)
target_include_directories(NuMagSANS_CPU PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")

if(NUMAGSANS_ENABLE_HDF5)
    enable_language(C)
    find_package(HDF5 REQUIRED COMPONENTS C)
    target_include_directories(NuMagSANS_CPU PRIVATE ${HDF5_INCLUDE_DIRS})
    target_link_libraries(NuMagSANS_CPU PRIVATE ${HDF5_LIBRARIES})
    target_compile_definitions(NuMagSANS_CPU PRIVATE NUMAGSANS_ENABLE_HDF5)
endif()

if(BUILD_TESTING)
    set(NUMAGSANS_CPU_TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/tests/check_scattering.py")
    add_test(
        NAME cpu-saxs-analytic
        COMMAND "${Python3_EXECUTABLE}" -B "${NUMAGSANS_CPU_TEST_SCRIPT}" analytic "$<TARGET_FILE:NuMagSANS_CPU>"
    )
    add_test(
        NAME cpu-nuclear-sans-analytic
        COMMAND "${Python3_EXECUTABLE}" -B "${NUMAGSANS_CPU_TEST_SCRIPT}" nuclear "$<TARGET_FILE:NuMagSANS_CPU>"
    )
    add_test(
        NAME cpu-magnetic-sans-analytic
        COMMAND "${Python3_EXECUTABLE}" -B "${NUMAGSANS_CPU_TEST_SCRIPT}" magnetic "$<TARGET_FILE:NuMagSANS_CPU>"
    )
    add_test(
        NAME cpu-sans-saxs-combined
        COMMAND "${Python3_EXECUTABLE}" -B "${NUMAGSANS_CPU_TEST_SCRIPT}" combined "$<TARGET_FILE:NuMagSANS_CPU>"
    )
    set_tests_properties(
        cpu-saxs-analytic cpu-nuclear-sans-analytic cpu-magnetic-sans-analytic cpu-sans-saxs-combined
        PROPERTIES TIMEOUT 30
    )
endif()
