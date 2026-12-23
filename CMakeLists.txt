cmake_minimum_required(VERSION 3.16)
project(nuclear_transport_research LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_subdirectory(experiments/001-implicit-capture-rr)
add_subdirectory(experiments/002-adjoint-weight-window)
add_subdirectory(experiments/003-source-bias-fw-cadis)
add_subdirectory(experiments/004-adjoint-driven-direction-bias)
add_subdirectory(experiments/005-fw-cadis-global-equalization)
add_subdirectory(experiments/006-source-bias-combination)
add_subdirectory(experiments/007-2d-grid-adjoint-bias)
