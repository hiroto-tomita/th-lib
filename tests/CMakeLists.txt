cmake_minimum_required(VERSION 3.16)
project(th_lib_tests CXX)

# th_lib はヘッダオンリーである。本ディレクトリは th_lib 直下に何も置かずに
# 自己完結する。cmake -S th_lib/tests -B th_lib/tests/build で構成し、
# ctest で実行する。下流プロジェクトは th_lib を相対 include パスで参照して
# いるため、本ファイルの追加は下流に影響しない。
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# std::sph_bessel と std::sph_neumann は C++17 の数学特殊関数であり
# GNU 拡張を必要としない。-std=gnu++17 ではなく -std=c++17 を使う。
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
endif()

enable_testing()

add_executable(test_ThPhaseShift test_ThPhaseShift.cpp)
target_include_directories(test_ThPhaseShift PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(test_ThPhaseShift PRIVATE -Wall -Wextra)
endif()

add_test(NAME ThPhaseShift COMMAND test_ThPhaseShift)

add_executable(test_ThCubicSpline test_ThCubicSpline.cpp)
target_include_directories(test_ThCubicSpline PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(test_ThCubicSpline PRIVATE -Wall -Wextra)
endif()

add_test(NAME ThCubicSpline COMMAND test_ThCubicSpline)

add_executable(test_ThAtomicPotential test_ThAtomicPotential.cpp)
target_include_directories(test_ThAtomicPotential PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(test_ThAtomicPotential PRIVATE -Wall -Wextra)
endif()

add_test(NAME ThAtomicPotential COMMAND test_ThAtomicPotential)

# ThMapAPotential は th_lib で唯一 tm_lib に依存するヘッダである。XML の木の構築と
# 走査に TmBarnXml / TmBarnFile を使う。tm_lib の結線は本ターゲットにのみ与え、
# 上の2つには波及させない。
# tm_lib は SYSTEM で与える。-isystem 扱いになり、tm_lib 由来の警告が -Wall -Wextra
# に乗らない。ThMapAPotential.h 自身は通常の include なので警告は見える。
set(TM_LIB_DIR "C:/rep/3d-air-image-68/tm_lib" CACHE PATH "3d-air-image tm_lib source directory")

add_executable(test_ThMapAPotential
    test_ThMapAPotential.cpp
    ${TM_LIB_DIR}/tm_lib_std.cpp)
target_include_directories(test_ThMapAPotential PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)
target_include_directories(test_ThMapAPotential SYSTEM PRIVATE ${TM_LIB_DIR})
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    # -Wall -Wextra は自前のソースにのみ適用する。tm_lib_std.cpp には適用しない。
    set_source_files_properties(test_ThMapAPotential.cpp
        TARGET_DIRECTORY test_ThMapAPotential
        PROPERTIES COMPILE_OPTIONS "-Wall;-Wextra")
endif()

add_test(NAME ThMapAPotential COMMAND test_ThMapAPotential)
