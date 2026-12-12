cmake_minimum_required(VERSION 4.2)
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/pyproject.toml" version_line REGEX "^version = " LIMIT_COUNT 1)
string(REGEX MATCH "[0-9]+[.][0-9]+[.][0-9]+" package_version "${version_line}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS pyproject.toml)
project(RayTracing VERSION ${package_version} LANGUAGES CXX)

option(RAYTRACING_BUILD_PYTHON "Build the Python extension module" OFF)
option(RAYTRACING_ENABLE_CUDA "Build the optional CUDA spectrum backend" OFF)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
find_package(Eigen3 CONFIG REQUIRED)
find_package(Threads REQUIRED)

add_library(raytracing STATIC
        src/antenna.cpp src/beam.cpp src/field.cpp src/geometry.cpp src/material.cpp
        src/refinement.cpp src/sequence.cpp src/solver.cpp src/spreading.cpp src/tracing.cpp
        src/scene.cpp src/bvh.cpp src/images.cpp src/diffraction.cpp src/channel.cpp src/layers.cpp
        src/sampling.cpp src/radar.cpp)
add_library(RayTracing::RayTracing ALIAS raytracing)
set_target_properties(raytracing PROPERTIES EXPORT_NAME RayTracing POSITION_INDEPENDENT_CODE ON)
target_compile_features(raytracing PUBLIC cxx_std_20)
target_include_directories(raytracing PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(raytracing PUBLIC Eigen3::Eigen Threads::Threads)
if (RAYTRACING_ENABLE_CUDA)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    target_sources(raytracing PRIVATE src/spectrum_cuda.cu)
    target_compile_definitions(raytracing PRIVATE RAYTRACING_HAS_CUDA=1)
    target_link_libraries(raytracing PRIVATE CUDA::cudart_static)
    set_target_properties(raytracing PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
endif ()

if (RAYTRACING_BUILD_PYTHON)
    add_subdirectory(python)
else ()
    install(TARGETS raytracing EXPORT RayTracingTargets ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
    install(DIRECTORY include/raytracing DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
    install(EXPORT RayTracingTargets NAMESPACE RayTracing::
            DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/RayTracing)
    configure_package_config_file(cmake/RayTracingConfig.cmake.in RayTracingConfig.cmake
            INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/RayTracing)
    write_basic_package_version_file(RayTracingConfigVersion.cmake COMPATIBILITY SameMajorVersion)
    install(FILES ${CMAKE_CURRENT_BINARY_DIR}/RayTracingConfig.cmake
            ${CMAKE_CURRENT_BINARY_DIR}/RayTracingConfigVersion.cmake
            DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/RayTracing)
endif ()

if (PROJECT_IS_TOP_LEVEL AND NOT RAYTRACING_BUILD_PYTHON)
    include(CTest)
    if (BUILD_TESTING)
        add_subdirectory(tests/cpp)
        add_subdirectory(examples/cpp)
    endif ()
endif ()
