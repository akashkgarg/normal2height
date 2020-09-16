cmake_minimum_required(VERSION 3.1.0)

project(n2h)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)
set(CMAKE_AUTOUIC ON)


# Extra modules for cmake
#-------------------------------------------------------------------------------

set (CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${PROJECT_SOURCE_DIR}/cmake)
set(CMAKE_PREFIX_PATH "~/Qt/5.15.0/clang_64/")

#------------------------------------------------------------------------------

if(CMAKE_VERSION VERSION_LESS "3.7.0")
    set(CMAKE_INCLUDE_CURRENT_DIR ON)
endif()

find_package(Qt5 COMPONENTS Core Gui REQUIRED)
find_package(Eigen3 REQUIRED)

# Compile target
#------------------------------------------------------------------------------

add_executable(n2h
    main.cpp)

add_executable(n2hgeo
    geomethod.cpp)

add_executable(h2n
    h2n.cpp)

add_executable(h2mesh
    h2mesh.cpp)

include_directories(${PROJECT_SOURCE_DIR})
include_directories(${EIGEN3_INCLUDE_DIR})
target_link_libraries(n2hgeo Qt5::Gui)
target_link_libraries(n2h Qt5::Gui)
target_link_libraries(h2n Qt5::Gui)
target_link_libraries(h2mesh Qt5::Gui)
