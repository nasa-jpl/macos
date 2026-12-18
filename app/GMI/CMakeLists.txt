# ==============================================================================
# GMI/CMakeLists.txt — Cross-platform CMake build for GMI MATLAB mex interface
#
# Replaces the existing Makefile (Linux-only, ifx/gfortran).
# Supports Linux (mexa64) and Windows (mexw64).
#
# Called from the main CMakeLists.txt via add_subdirectory() when BUILD_GMI=ON:
#
#   if(BUILD_GMI)
#     set(GMI_SRC_DIR "${CMAKE_CURRENT_SOURCE_DIR}/app/GMI"
#         CACHE PATH "Directory containing GMI.F and GMIG.F")
#     add_subdirectory("${GMI_SRC_DIR}" "${CMAKE_BINARY_DIR}/gmi")
#   endif()
#
# Prerequisites:
#   - smacos target must already be defined (BUILD_SMACOS=ON)
#   - MATLAB_ROOT must point to a valid MATLAB installation
#
# Linux output : GMI.mexa64
# Windows output: GMI.mexw64
# ==============================================================================

cmake_minimum_required(VERSION 3.21)

# file(WRITE) only when the content changes (cmake/macos_write_if_changed.cmake)
if(NOT COMMAND macos_write_if_changed)
  include("${CMAKE_CURRENT_LIST_DIR}/../../cmake/macos_write_if_changed.cmake")
endif()

# ==============================================================================
# 1. Validate prerequisites
# ==============================================================================
if(NOT TARGET smacos)
  message(FATAL_ERROR
    "GMI requires the 'smacos' target to be built first.\n"
    "Enable BUILD_SMACOS=ON in the main CMakeLists.txt.")
endif()

# ==============================================================================
# 2. MATLAB root auto-detection
# ==============================================================================
if(WIN32)
  if(NOT MATLAB_ROOT OR NOT EXISTS "${MATLAB_ROOT}")
    file(GLOB _matlab_candidates
        "C:/Program Files/MATLAB/R[0-9][0-9][0-9][0-9][ab]"
        "C:/Program Files/MATLAB/R[0-9][0-9][0-9][0-9]"
    )
    if(_matlab_candidates)
      list(SORT _matlab_candidates)
      list(GET _matlab_candidates -1 MATLAB_ROOT)
      message(STATUS "GMI: auto-detected MATLAB at ${MATLAB_ROOT}")
    else()
      message(FATAL_ERROR
        "No MATLAB installation found under C:/Program Files/MATLAB.\n"
        "Set MATLAB_ROOT on the cmake command line:\n"
        "  -DMATLAB_ROOT=\"C:/Program Files/MATLAB/R2025b\"")
    endif()
  endif()
else()
  if(NOT MATLAB_ROOT OR NOT EXISTS "${MATLAB_ROOT}")
    file(GLOB _matlab_candidates "/usr/local/MATLAB/R[0-9]*")
    if(_matlab_candidates)
      list(SORT _matlab_candidates)
      list(GET _matlab_candidates -1 MATLAB_ROOT)
      message(STATUS "GMI: auto-detected MATLAB at ${MATLAB_ROOT}")
    else()
      message(FATAL_ERROR
        "No MATLAB installation found under /usr/local/MATLAB.\n"
        "Set MATLAB_ROOT on the cmake command line:\n"
        "  -DMATLAB_ROOT=/usr/local/MATLAB/R2025b")
    endif()
  endif()
endif()

message(STATUS "GMI: MATLAB_ROOT = ${MATLAB_ROOT}")

if(NOT EXISTS "${MATLAB_ROOT}/extern/include/mex.h")
  message(FATAL_ERROR
    "MATLAB headers not found at ${MATLAB_ROOT}/extern/include/mex.h.\n"
    "Check MATLAB_ROOT is correct: ${MATLAB_ROOT}")
endif()

# ==============================================================================
# 3. Platform-specific MATLAB paths and MEX suffix
# ==============================================================================
if(WIN32)
  set(MATLAB_ARCH        "win64")
  set(MATLAB_LIB_DIR     "${MATLAB_ROOT}/extern/lib/win64/microsoft")
  set(MATLAB_BIN_DIR     "${MATLAB_ROOT}/bin/win64")
  set(MEX_SUFFIX         ".mexw64")
  set(MATLAB_LIBS
      "${MATLAB_LIB_DIR}/libmx.lib"
      "${MATLAB_LIB_DIR}/libmex.lib"
      "${MATLAB_LIB_DIR}/libmat.lib"
  )
else()
  set(MATLAB_ARCH        "glnxa64")
  set(MATLAB_LIB_DIR     "${MATLAB_ROOT}/bin/glnxa64")
  set(MEX_SUFFIX         ".mexa64")
  set(MATLAB_LIBS
      "-L${MATLAB_LIB_DIR}"
      "-l:libmx.so"
      "-l:libmex.so"
      "-lmat"
  )
endif()

message(STATUS "GMI: MEX suffix  = ${MEX_SUFFIX}")
message(STATUS "GMI: MATLAB libs = ${MATLAB_LIB_DIR}")

# ==============================================================================
# 4. Intel runtime paths (Linux ifx only — for RPATH)
# ==============================================================================
if(NOT WIN32 AND CMAKE_Fortran_COMPILER_ID MATCHES "IntelLLVM")
  get_filename_component(_ifx_bin   "${CMAKE_Fortran_COMPILER}" DIRECTORY)
  get_filename_component(_comp_root "${_ifx_bin}" DIRECTORY)
  set(INTEL_LIB_DIR "${_comp_root}/lib")
  get_filename_component(_oneapi_compiler "${_comp_root}" DIRECTORY)
  get_filename_component(_oneapi_root     "${_oneapi_compiler}" DIRECTORY)
  set(MKL_LIB_DIR "${_oneapi_root}/mkl/latest/lib")
  set(GMI_RPATHS "${INTEL_LIB_DIR};${MKL_LIB_DIR}")
elseif(NOT WIN32 AND CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  set(GMI_RPATHS "${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES}")
else()
  set(GMI_RPATHS "")
endif()

# ==============================================================================
# 5. GMI source files
# Windows: prepend a tiny fkprocs stub so the linker places a single ret
# at RVA 0x1000 (.text start), matching the layout MATLAB R2025b expects.
# ==============================================================================
if(WIN32)
  # Write a tiny Fortran stub -- FKPROCS_ must be first in .text
  # so the linker places ret at RVA 0x1000, matching working MEX layout.
  macos_write_if_changed("${CMAKE_CURRENT_BINARY_DIR}/gmi_stub.F"
    "      subroutine fkprocs()\n"
    "      return\n"
    "      end\n"
  )
  set(GMI_SOURCES
      "${CMAKE_CURRENT_BINARY_DIR}/gmi_stub.F"
      "${CMAKE_CURRENT_SOURCE_DIR}/GMI.F"
      "${CMAKE_CURRENT_SOURCE_DIR}/GMIG.F"
  )
else()
  set(GMI_SOURCES
      "${CMAKE_CURRENT_SOURCE_DIR}/GMI.F"
      "${CMAKE_CURRENT_SOURCE_DIR}/GMIG.F"
  )
endif()

foreach(_src ${GMI_SOURCES})
  if(NOT EXISTS "${_src}" AND NOT "${_src}" MATCHES "gmi_stub")
    message(FATAL_ERROR "GMI source not found: ${_src}")
  endif()
endforeach()

# ==============================================================================
# 6. NPSOL libs — auto-detect from smacos build tree
# ==============================================================================
get_target_property(_smacos_bin_dir smacos ARCHIVE_OUTPUT_DIRECTORY)
if(NOT _smacos_bin_dir)
  set(_smacos_lib_dir "${CMAKE_BINARY_DIR}/lib")
else()
  set(_smacos_lib_dir "${_smacos_bin_dir}")
endif()

set(NPSOL_GMI_LIBS "")
if(WIN32)
  # slsqplib included: libsmacos references slsqp_ (design_slsqp_optim_mod)
  # on sls-dev/opt-dev branches, but the slsqp_optmz.f objects live in
  # their own static archive (CMake target slsqplib) -- link it after
  # smacos so the reference resolves, same as the GMI Makefile's
  # explicit $(SLSQP_LIB) addition.
  set(_gmi_support_libs npsol.lib lapacklib.lib blaslib.lib)
  # In an integrated build slsqplib is a target: a file test would add it
  # only from the second configure on (it is not built yet at the first)
  # and change the link line.
  if(NOT TARGET slsqplib)
    list(APPEND _gmi_support_libs slsqplib.lib)
  endif()
  foreach(_lib IN LISTS _gmi_support_libs)
    if(EXISTS "${_smacos_lib_dir}/${_lib}")
      list(APPEND NPSOL_GMI_LIBS "${_smacos_lib_dir}/${_lib}")
    endif()
  endforeach()
else()
  set(_gmi_support_libs libnpsol.a liblapacklib.a libblaslib.a)
  if(NOT TARGET slsqplib)
    list(APPEND _gmi_support_libs libslsqplib.a)
  endif()
  foreach(_lib IN LISTS _gmi_support_libs)
    if(EXISTS "${_smacos_lib_dir}/${_lib}")
      list(APPEND NPSOL_GMI_LIBS "${_smacos_lib_dir}/${_lib}")
    endif()
  endforeach()
endif()

if(NPSOL_GMI_LIBS)
  message(STATUS "GMI: NPSOL libs found — linking ${NPSOL_GMI_LIBS}")
else()
  message(STATUS "GMI: NPSOL libs not found — building without NPSOL")
endif()

# ==============================================================================
# 7. GMI target
# ==============================================================================
add_library(GMI SHARED ${GMI_SOURCES})

set_target_properties(GMI PROPERTIES
    OUTPUT_NAME              "GMI"
    SUFFIX                   "${MEX_SUFFIX}"
    PREFIX                   ""
    Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/mod_gmi"
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
)

# ==============================================================================
# 8. Compile definitions
# ==============================================================================
if(WIN32)
  # MX_COMPAT_32 = API 700: GMIG.F passes plain INTEGER (4-byte) sizes to
  # mxCreateDoubleMatrix and the copy routines.  The default (API 800) names
  # read 8-byte sizes, so the upper half is garbage and call_GMI fails with
  # "Requested array exceeds the maximum possible variable size".  Same as
  # mmacos and as GMI on Linux and Mac.
  target_compile_definitions(GMI PRIVATE MSWIN MX_COMPAT_32)
else()
  target_compile_definitions(GMI PRIVATE MX_COMPAT_32 LNXOS)
endif()

# ==============================================================================
# 9. Compiler flags + Windows MATLAB API stubs
# ==============================================================================
if(WIN32)
  if(CMAKE_Fortran_COMPILER_ID MATCHES "IntelLLVM")
    # ifx default on Windows generates UPPERCASE_ symbols (same as
    # explicit /names:uppercase /assume:underscore). GMIG.F uses _800
    # API symbols. We bridge via /ALTERNATENAME linker aliases and a
    # small C stubs file that provides the mexFunction gateway.
    target_compile_options(GMI PRIVATE
        /fpp
        /nologo
        /extend-source:132
        /gen-interfaces
        /fp:strict
        /fno-omit-frame-pointer
        /O2
    )
  endif()

  # Windows MATLAB API stubs:
  # GMIG.F generates UPPERCASE_800_ calls (e.g. MXGETM800_).
  # libmx.dll exports MXGETM800 (no trailing _) and mxgetm800_ (lowercase).
  # We provide:
  #   1. mexFunction C gateway (MATLAB requires lowercase C symbol)
  #   2. mexErrMsgTxt wrapper (libmex exports mexerrmsgtxt_ lowercase)
  #   3. /ALTERNATENAME aliases for all _800_ -> _800 symbols
  macos_write_if_changed("${CMAKE_BINARY_DIR}/gmi_win_stubs.c"
"/* Windows MATLAB API gateway + stubs for GMI - generated by CMake */\n\
#include <stddef.h>\n\
#include <string.h>\n\
#include <mex.h>\n\
#include <matrix.h>\n\
\n\
/* mexFunction C gateway: MATLAB requires this exact symbol name.      */\n\
/* ifx generates MEXFUNCTION_ (uppercase+underscore); this C stub      */\n\
/* provides the canonical mexFunction entry point and forwards to it.  */\n\
extern void MEXFUNCTION_(int *nlhs, mxArray **plhs,\n\
                         int *nrhs, const mxArray **prhs);\n\
__declspec(dllexport)\n\
void mexFunction(int nlhs, mxArray *plhs[],\n\
                 int nrhs, const mxArray *prhs[]) {\n\
    MEXFUNCTION_(&nlhs, plhs, &nrhs, prhs);\n\
}\n\
\n\
/* mexErrMsgTxt wrapper - libmex exports mexerrmsgtxt_ (lowercase), as    */\n\
/* for mmacos.  No mexfilerequiredapiversion: an API-700 (MX_COMPAT_32)   */\n\
/* mex does not export one.                                               */\n\
extern void mexerrmsgtxt_(const char*, int, size_t);\n\
void MEXERRMSGTXT_(const char *s, int slen, size_t hidden) {\n\
    mexerrmsgtxt_(s, slen, hidden);\n\
}\n\
"
  )

  add_library(gmi_stubs STATIC "${CMAKE_BINARY_DIR}/gmi_win_stubs.c")
  target_include_directories(gmi_stubs PRIVATE "${MATLAB_ROOT}/extern/include")
  target_compile_definitions(gmi_stubs PRIVATE MSWIN MX_COMPAT_32)
  target_link_libraries(GMI PRIVATE gmi_stubs)

  # /ALTERNATENAME: alias UPPERCASE700_ -> UPPERCASE700 (libmx exports), as
  # for mmacos.  mxGetPr has no number in its name under MX_COMPAT_32 and
  # libmx exports it lowercase: MXGETPR_ -> mxgetpr_.
  target_link_options(GMI PRIVATE
      /Qoption,link,/EXPORT:mexFunction
      /Qoption,link,/ALTERNATENAME:MXGETM700_=MXGETM700
      /Qoption,link,/ALTERNATENAME:MXGETN700_=MXGETN700
      /Qoption,link,/ALTERNATENAME:MXGETNUMBEROFELEMENTS700_=MXGETNUMBEROFELEMENTS700
      /Qoption,link,/ALTERNATENAME:MXGETSTRING700_=MXGETSTRING700
      /Qoption,link,/ALTERNATENAME:MXGETPR_=mxgetpr_
      /Qoption,link,/ALTERNATENAME:MXCOPYPTRTOREAL8700_=MXCOPYPTRTOREAL8700
      /Qoption,link,/ALTERNATENAME:MXCOPYREAL8TOPTR700_=MXCOPYREAL8TOPTR700
      /Qoption,link,/ALTERNATENAME:MXCREATEDOUBLEMATRIX700_=MXCREATEDOUBLEMATRIX700
      /Qoption,link,/ALTERNATENAME:FKPROCS_=fkprocs_
  )

else()
  # Linux ifx
  if(CMAKE_Fortran_COMPILER_ID MATCHES "IntelLLVM")
    target_compile_options(GMI PRIVATE
        -fPIC
        -fpp
        -132
        -gen-interfaces
        -fp-model strict
        -fno-omit-frame-pointer
        -O2
        -xHOST
        -traceback
        -fstack-protector
    )
  # Linux gfortran
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    target_compile_options(GMI PRIVATE
        -fPIC
        -cpp
        -ffixed-line-length-132
        -fno-omit-frame-pointer
        -O2
        -march=native
        -fallow-argument-mismatch
        -std=legacy
        -fstack-protector
    )
  endif()
endif()

# ==============================================================================
# 10. Include directories
# ==============================================================================
target_include_directories(GMI PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}"
    "${CMAKE_BINARY_DIR}/mod_smacos"
    "${CMAKE_BINARY_DIR}/mod"
    "${MATLAB_ROOT}/extern/include"
)

get_target_property(_smacos_includes smacos INCLUDE_DIRECTORIES)
if(_smacos_includes)
  target_include_directories(GMI PRIVATE ${_smacos_includes})
endif()

# ==============================================================================
# 11. Link libraries
# ==============================================================================
if(WIN32)
  target_link_libraries(GMI PRIVATE
      smacos
      $<$<TARGET_EXISTS:fitslib>:fitslib>
      $<$<TARGET_EXISTS:slsqplib>:slsqplib>
      ${NPSOL_GMI_LIBS}
      ${MATLAB_LIBS}
      gdi32.lib
      user32.lib
  )
else()
  target_link_libraries(GMI PRIVATE
      smacos
      $<$<TARGET_EXISTS:fitslib>:fitslib>
      $<$<TARGET_EXISTS:slsqplib>:slsqplib>
      ${NPSOL_GMI_LIBS}
      ${MATLAB_LIBS}
      -lm
      -lstdc++
  )

  target_link_options(GMI PRIVATE
      "-Wl,--version-script,${MATLAB_ROOT}/extern/lib/glnxa64/fexport.map"
      -Wl,--no-undefined
      "-Wl,-rpath-link,${MATLAB_LIB_DIR}"
      -Wl,--disable-new-dtags
  )

  if(CMAKE_Fortran_COMPILER_ID MATCHES "IntelLLVM")
    target_link_options(GMI PRIVATE
        -shared-intel
        -reentrancy=none
    )
    target_link_libraries(GMI PRIVATE -lirc)
  endif()
endif()

# ==============================================================================
# 12. RPATH (Linux only)
# ==============================================================================
if(NOT WIN32 AND GMI_RPATHS)
  set_target_properties(GMI PROPERTIES
      BUILD_RPATH   "${GMI_RPATHS}"
      INSTALL_RPATH "${GMI_RPATHS}"
  )
endif()

# ==============================================================================
# 13. Summary
# ==============================================================================
message(STATUS "")
message(STATUS "  GMI target configured:")
message(STATUS "    Platform : ${CMAKE_SYSTEM_NAME}")
message(STATUS "    Compiler : ${CMAKE_Fortran_COMPILER_ID}")
message(STATUS "    MATLAB   : ${MATLAB_ROOT}")
message(STATUS "    Output   : GMI${MEX_SUFFIX}")
message(STATUS "")
