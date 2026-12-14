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

set (aim_sources
     ${CMAKE_CURRENT_SOURCE_DIR}/aim.c
     ${CMAKE_CURRENT_SOURCE_DIR}/aim_host_basins.c
     ${CMAKE_CURRENT_SOURCE_DIR}/aim_molcas_bridge.F90
)

if (MSVC)
  set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/aim.c ${CMAKE_CURRENT_SOURCE_DIR}/aim_host_basins.c
                APPEND_STRING PROPERTY COMPILE_FLAGS " /std:c17")
else ()
  set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/aim.c ${CMAKE_CURRENT_SOURCE_DIR}/aim_host_basins.c
                APPEND_STRING PROPERTY COMPILE_FLAGS " -std=c17")
endif ()

set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/aim.c APPEND PROPERTY COMPILE_DEFINITIONS AIM_HAVE_SYSTEM_BLAS_LAPACK=1)
if (ADDRMODE EQUAL 64)
  set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/aim.c APPEND PROPERTY COMPILE_DEFINITIONS AIM_BLAS_ILP64=1)
endif ()
if (HDF5 AND HDF5_FOUND)
  set_property (SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/aim.c APPEND PROPERTY COMPILE_DEFINITIONS AIM_HAVE_HDF5=1)
endif ()

add_Molcas_library (aim_util STATIC ${aim_sources})
add_dependencies (aim_util mods_obj)
target_include_directories (aim_util PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${MAIN_MOD_DIR})
if (HDF5 AND HDF5_FOUND)
  target_include_directories (aim_util PRIVATE ${HDF5_INCLUDE_DIRS})
endif ()
if (BUILD_SHARED_LIBS)
  set_target_properties (aim_util PROPERTIES POSITION_INDEPENDENT_CODE "TRUE")
endif ()
if (Threads_FOUND)
  target_link_libraries (aim_util INTERFACE Threads::Threads)
endif ()
if (HDF5 AND HDF5_FOUND)
  target_link_libraries (aim_util INTERFACE ${HDF5_C_LIBRARIES})
endif ()
if (UNIX)
  target_link_libraries (aim_util INTERFACE m ${CMAKE_DL_LIBS})
endif ()
