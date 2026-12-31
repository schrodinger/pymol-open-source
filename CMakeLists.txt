cmake_minimum_required(VERSION 3.14)

project(${TARGET_NAME})

set(CMAKE_VERBOSE_MAKEFILE on)

add_library(${TARGET_NAME} SHARED ${ALL_SRC})

target_compile_options(${TARGET_NAME} PRIVATE ${ALL_COMP_ARGS})

set_target_properties(${TARGET_NAME} PROPERTIES SUFFIX ${SHARED_SUFFIX})

target_compile_features(${TARGET_NAME} PRIVATE cxx_std_17)

set_target_properties(${TARGET_NAME} PROPERTIES PREFIX "")

target_include_directories(${TARGET_NAME} PUBLIC ${ALL_INC_DIR})

target_link_directories(${TARGET_NAME} PUBLIC ${ALL_LIB_DIR})


if(APPLE)
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -undefined dynamic_lookup")
endif()

target_link_libraries(${TARGET_NAME}
    ${ALL_LIB}
    ${ALL_EXT_LINK}
)

target_compile_definitions(${TARGET_NAME} PUBLIC ${ALL_DEF})

# C++ tests (setup.py --testing)
if("_PYMOL_CTEST" IN_LIST ALL_DEF)
    # Static Catch2 packages on Linux are typically not built with -fPIC (e.g.
    # on Debian and Ubuntu) and can't be linked into a Python module, so only
    # use an installed Catch2 there if it's a shared library.
    if(UNIX AND NOT APPLE)
        find_library(CATCH2_SHARED_LIBRARY libCatch2.so)
    endif()

    if(APPLE OR WIN32 OR CATCH2_SHARED_LIBRARY)
        find_package(Catch2 3 CONFIG QUIET)
    endif()

    if(NOT Catch2_FOUND)
        include(FetchContent)
        set(CMAKE_POSITION_INDEPENDENT_CODE ON)
        set(CMAKE_CXX_STANDARD 17)
        FetchContent_Declare(Catch2
            GIT_REPOSITORY https://github.com/catchorg/Catch2.git
            GIT_TAG 08092139210881f01a34e60c5f2fd6afa0ea4024 # v3.16.1
        )
        FetchContent_MakeAvailable(Catch2)
    endif()

    target_link_libraries(${TARGET_NAME} Catch2::Catch2)
endif()
