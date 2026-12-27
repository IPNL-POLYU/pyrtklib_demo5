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

if(WIN32)
    set(common "${RTKLIB_SRC_DIR}/rtkcmn.c")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${common}")
    file(READ "${common}" code)
    string(REGEX REPLACE "WIN32_FIND_DATA file;[^#]*FindClose\\(h\\);"
                         "n=pyrtk_expand(path,paths,nmax);" code "${code}")
    if(NOT code MATCHES "n=pyrtk_expand")
        message(FATAL_ERROR "Review Windows expath adapter for rtkcmn.c")
    endif()
    # RTKLIB launches external decompressors using a quoted command line.
    replace_required("STARTUPINFO si={0};" "STARTUPINFOW si={0};")
    replace_required("char cmds[1024];" "wchar_t cmds[4096]=L\"cmd /c \";")
    replace_required("sprintf(cmds,\"cmd /c %s\",cmd);"
                     "if (!MultiByteToWideChar(CP_UTF8,0,cmd,-1,cmds+7,4089)) return -1;")
    replace_required("CreateProcess(NULL,(LPTSTR)cmds" "CreateProcessW(NULL,cmds")
    file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/binding_rtkcmn.c" CONTENT "${code}")
    list(REMOVE_ITEM RTK_SRCS "${common}")
    list(APPEND RTK_SRCS "${CMAKE_CURRENT_BINARY_DIR}/binding_rtkcmn.c")
endif()

# Compile preceph.c once through the adapter so Python-created nav_t values
# use the same signal lookup as ephemerides loaded via readdcb().
list(REMOVE_ITEM RTK_SRCS "${RTKLIB_SRC_DIR}/preceph.c")
list(APPEND RTK_SRCS bias_init.c)
pybind11_add_module(pyrtklib5 MODULE NO_EXTRAS ${RTK_SRCS} pyrtklib5.cpp)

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
    # Visual Studio uses C++ for target-wide COMPILE_LANGUAGE checks in
    # mixed targets. Force the filesystem adapter on just the C sources.
    if(MSVC)
        set_property(SOURCE ${RTK_SRCS} APPEND PROPERTY COMPILE_OPTIONS "/FI${PROJECT_SOURCE_DIR}/win_paths.h")
    else()
        set_property(SOURCE ${RTK_SRCS} APPEND PROPERTY COMPILE_OPTIONS "-include${PROJECT_SOURCE_DIR}/win_paths.h")
    endif()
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
