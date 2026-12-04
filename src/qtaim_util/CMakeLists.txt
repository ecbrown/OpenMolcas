#***********************************************************************
# This file is part of OpenMolcas.                                     *
#                                                                      *
# OpenMolcas is free software; you can redistribute it and/or modify   *
# it under the terms of the GNU Lesser General Public License, v. 2.1. *
# OpenMolcas is distributed in the hope that it will be useful, but it *
# is provided "as is" and without any express or implied warranties.   *
# For more details see the full text of the license in the file        *
# LICENSE or in <http://www.gnu.org/licenses/>.                        *
#***********************************************************************

find_package (Threads)

set (qtaim_sources
     ${CMAKE_CURRENT_SOURCE_DIR}/QTAIM.c
     ${CMAKE_CURRENT_SOURCE_DIR}/qtaim_host_basins.c
     ${CMAKE_CURRENT_SOURCE_DIR}/qtaim_molcas_bridge.F90
)

if (MSVC)
  set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/QTAIM.c ${CMAKE_CURRENT_SOURCE_DIR}/qtaim_host_basins.c
                APPEND_STRING PROPERTY COMPILE_FLAGS " /std:c17")
else ()
  set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/QTAIM.c ${CMAKE_CURRENT_SOURCE_DIR}/qtaim_host_basins.c
                APPEND_STRING PROPERTY COMPILE_FLAGS " -std=c17")
endif ()

set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/QTAIM.c APPEND PROPERTY COMPILE_DEFINITIONS QTAIM_HAVE_SYSTEM_BLAS_LAPACK=1)
if (ADDRMODE EQUAL 64)
  set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/QTAIM.c APPEND PROPERTY COMPILE_DEFINITIONS QTAIM_BLAS_ILP64=1)
endif ()

add_Molcas_library (qtaim_util STATIC ${qtaim_sources})
add_dependencies (qtaim_util mods_obj)
target_include_directories (qtaim_util PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${MAIN_MOD_DIR})
if (BUILD_SHARED_LIBS)
  set_target_properties (qtaim_util PROPERTIES POSITION_INDEPENDENT_CODE "TRUE")
endif ()
if (Threads_FOUND)
  target_link_libraries (qtaim_util INTERFACE Threads::Threads)
endif ()
if (UNIX)
  target_link_libraries (qtaim_util INTERFACE m)
endif ()
