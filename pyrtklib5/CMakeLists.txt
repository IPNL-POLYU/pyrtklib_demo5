cmake_minimum_required(VERSION 3.15)
project(pyrtklib5 LANGUAGES C CXX)

set(CMAKE_C_STANDARD 99)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(DEFINED PYTHON_INCLUDE_DIR AND NOT "${PYTHON_INCLUDE_DIR}" STREQUAL "")
    message(STATUS "Using python_include_dir from argument: ${PYTHON_INCLUDE_DIR}")
    include_directories(${PYTHON_INCLUDE_DIR})
endif()

if(DEFINED PYTHON_EXECUTABLE AND NOT "${PYTHON_EXECUTABLE}" STREQUAL "")
    set(PYBIND11_PYTHON_EXECUTABLE "${PYTHON_EXECUTABLE}")
endif()

add_subdirectory(pybind11)

set(RTKLIB_SRC_DIR "${PROJECT_SOURCE_DIR}/../third_party/RTKLIB/src")
if(NOT EXISTS "${RTKLIB_SRC_DIR}/rtklib.h")
    message(FATAL_ERROR "RTKLIB submodule not found at ${RTKLIB_SRC_DIR}. Run: git submodule update --init --recursive")
endif()

file(STRINGS "${PROJECT_SOURCE_DIR}/rtk_sources.txt" RTK_SRC_LINES)
set(RTK_SRCS "")
foreach(_line IN LISTS RTK_SRC_LINES)
    string(STRIP "${_line}" _trimmed)
    if(_trimmed AND NOT _trimmed MATCHES "^#")
        list(APPEND RTK_SRCS "${RTKLIB_SRC_DIR}/${_trimmed}")
    endif()
endforeach()

include(server_fields.cmake)

# Compile preceph.c once through the adapter so Python-created nav_t values
# use the same signal lookup as ephemerides loaded via readdcb().
list(REMOVE_ITEM RTK_SRCS "${RTKLIB_SRC_DIR}/preceph.c")
pybind11_add_module(pyrtklib5 MODULE NO_EXTRAS ${RTK_SRCS} bias_init.c pyrtklib5.cpp)

target_include_directories(pyrtklib5 PRIVATE
    "${RTKLIB_SRC_DIR}"
    "${PROJECT_SOURCE_DIR}"
)

target_compile_definitions(pyrtklib5 PRIVATE
    ENACMP
    ENAGAL
    ENAGLO
    ENAQZS
    ENAIRN
    TRACE
    DLL
)

if(APPLE)
    target_compile_definitions(pyrtklib5 PRIVATE _DARWIN_C_SOURCE)
endif()

if(WIN32)
    target_compile_definitions(pyrtklib5 PRIVATE WIN32 WIN_STATIC NOMINMAX)
endif()

if(MSVC)
    target_compile_definitions(pyrtklib5 PRIVATE _CRT_SECURE_NO_WARNINGS)
    target_compile_options(pyrtklib5 PRIVATE /bigobj /utf-8)
else()
    # Avoid expensive -O3 inlining across the large generated binding unit.
    # Leave the native GNSS algorithms at the default release optimization.
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(pyrtklib5 PRIVATE $<$<AND:$<CONFIG:Release>,$<COMPILE_LANGUAGE:CXX>>:-O1>)
    endif()
    if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(pyrtklib5 PRIVATE
            $<$<COMPILE_LANGUAGE:C>:-Wno-unused-but-set-variable -Wno-unused-result -Wpointer-to-int-cast>
        )
    endif()
endif()

if(WIN32)
    target_link_libraries(pyrtklib5 PRIVATE winmm ws2_32)
else()
    target_link_libraries(pyrtklib5 PRIVATE m pthread)
endif()

if(DEFINED PYRTKLIB_EXT_SUFFIX AND NOT "${PYRTKLIB_EXT_SUFFIX}" STREQUAL "")
    set_target_properties(pyrtklib5 PROPERTIES PREFIX "" SUFFIX "${PYRTKLIB_EXT_SUFFIX}")
elseif(WIN32)
    set_target_properties(pyrtklib5 PROPERTIES PREFIX "" SUFFIX ".pyd")
else()
    set_target_properties(pyrtklib5 PROPERTIES PREFIX "")
endif()

if(DEFINED PYRTKLIB_OUTPUT_DIR AND NOT "${PYRTKLIB_OUTPUT_DIR}" STREQUAL "")
    foreach(_cfg IN ITEMS "" "_DEBUG" "_RELEASE" "_RELWITHDEBINFO" "_MINSIZEREL")
        set_target_properties(pyrtklib5 PROPERTIES
            "LIBRARY_OUTPUT_DIRECTORY${_cfg}" "${PYRTKLIB_OUTPUT_DIR}"
            "RUNTIME_OUTPUT_DIRECTORY${_cfg}" "${PYRTKLIB_OUTPUT_DIR}"
        )
    endforeach()
endif()
