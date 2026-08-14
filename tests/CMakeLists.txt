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
