#
# Minimum version of CMake required
#
cmake_minimum_required(VERSION 4.0)

#
# Project name and language
#
project(sym)
enable_language(Fortran)

#
# Conditional compilation flags
#
option(CBINDING "Optional C binding for public routines" ON)
if (CBINDING)
  add_definitions(-DCBINDING)
endif()

#
# Compiler-specific flags
#
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  set(dialect "-g -O3 -fbacktrace -cpp -ffree-form -fimplicit-none \
               -mavx2 -mfma -fopenmp")
  set(bounds "-fbounds-check")
endif()
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  # No -ipo: with -O3 -ipo, ifx 2025.3 transposes local allocatable
  # arrays (interprocedural array transposition) but keeps the extents of
  # the untransposed array, i.e. it writes outside the allocation
  set(dialect "-w -g -O3 -cpp -free -implicitnone -traceback \
               -qopenmp -xhost -auto -qopt-prefetch -fp-model precise \
               -check noarg_temp_created")
  set(bounds "-check bounds")
endif()

list(APPEND CMAKE_Fortran_FLAGS_DEBUG ${bounds})
list(APPEND CMAKE_Fortran_FLAGS ${dialect})

#
# Add sym library target (point-group symmetry of D2h and its subgroups
# in the standard orientation: group tables, images of atoms and basis
# functions, projectors, symmetry-unique grid points; no external
# dependencies). Other libraries of GRaCI link it through its bind(C)
# entry points.
#
file(GLOB_RECURSE SYMsources src/*)
add_library(sym SHARED ${SYMsources})

#
# Install
#
install(TARGETS sym DESTINATION lib)
