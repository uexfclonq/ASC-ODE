cmake_minimum_required(VERSION 3.20)
project(ASC_ode)

find_package(pybind11 REQUIRED)

set (CMAKE_CXX_STANDARD 20)


include_directories(src nanoblas/src)

add_subdirectory (nanoblas)

add_subdirectory (mechsystem)

add_executable (test_ode demos/test_ode.cpp)
target_link_libraries (test_ode PUBLIC nanoblas)

add_executable (demo_autodiff demos/demo_autodiff.cpp)
target_link_libraries (demo_autodiff PUBLIC nanoblas)

add_executable (test_pendulum demos/test_pendulum.cpp)
target_link_libraries (test_pendulum PUBLIC nanoblas)

add_executable (demo_legendre demos/demo_legendre.cpp)
target_link_libraries (demo_legendre PUBLIC nanoblas)

# Runge-Kutta methods (exercise 19.5)
foreach (demo rk_tableaus rk_convergence rk_gausspoints rk_compare)
  add_executable (${demo} demos/${demo}.cpp)
  target_link_libraries (${demo} PUBLIC nanoblas)
endforeach()
# RC circuit demo (exercise 17.4.1)
add_executable (test_rc demos/test_rc.cpp)
target_link_libraries (test_rc PUBLIC nanoblas)

# Catch2 automated convergence test (exercise 17.4.1)
include(FetchContent)
FetchContent_Declare(
  Catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG        v3.5.2
)
FetchContent_MakeAvailable(Catch2)

add_executable (test_convergence demos/test_convergence.cpp)
target_link_libraries (test_convergence PUBLIC nanoblas PRIVATE Catch2::Catch2WithMain)

enable_testing()
add_test(NAME ConvergenceTest COMMAND test_convergence)
