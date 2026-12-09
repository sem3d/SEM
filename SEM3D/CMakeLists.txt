PROJECT(sem3d)
CMAKE_MINIMUM_REQUIRED(VERSION 3.12)
ENABLE_LANGUAGE(Fortran)

set(PRJ ${PROJECT_SOURCE_DIR})



set(SEM3D_SOURCES_C ${SEM_COMMON_SRC_C})

set(SEM3D_SOURCES_F
    ${SEM_COMMON_SRC_F}
    ${PRJ}/SRC/stat.f90
    ${PRJ}/SRC/geometrical_prop.f90
    ${PRJ}/SRC/dombase.F90
    ${PRJ}/SRC/snapdata.F90
    ${PRJ}/SRC/Solid/champs_solid.f90
    ${PRJ}/SRC/SolidDG/champs_solid_dg.f90
    ${PRJ}/SRC/Fluid/champs_fluid.f90
    ${PRJ}/SRC/Modules/Element.f90
    ${PRJ}/SRC/Modules/Face.f90
    ${PRJ}/SRC/Modules/Vertex.f90
    ${PRJ}/SRC/Modules/Sources.f90
    ${PRJ}/SRC/Modules/Extended_source.f90
    ${PRJ}/SRC/Modules/TimeP.f90
    ${PRJ}/SRC/Modules/logical_input.f90
    ${PRJ}/SRC/Modules/Subdomains.f90
    ${PRJ}/SRC/Modules/Fault.f90
    ${PRJ}/SRC/Modules/Interface.f90
    ${PRJ}/SRC/Modules/Domain.f90
    ${PRJ}/SRC/Modules/solid_fluid.f90
    ${PRJ}/SRC/Modules/Nonlinear.f90
    ${PRJ}/SRC/indexation.f90
    ${PRJ}/SRC/global_numbering.f90
    ${PRJ}/SRC/partial_deriv.f90
    ${PRJ}/SRC/orientation.f90
    ${PRJ}/SRC/Capteur.f90
    ${PRJ}/SRC/comm_utils.f90
    ${PRJ}/SRC/solid_fluid_coupling.f90
    ${PRJ}/SRC/SourcePosition.f90
    ${PRJ}/SRC/Modules/Edge.f90
    ${PRJ}/SRC/Modules/Comm.f90
    ${PRJ}/SRC/Modules/Neumann.f90
    ${PRJ}/SRC/Modules/PlaneW.f90
    ${PRJ}/SRC/Modules/Surface.f90
    ${PRJ}/SRC/Modules/tensor_util.f90
#   ${PRJ}/SRC/Solid/attenuation_solid.F90
    ${PRJ}/SRC/Solid/calcul_forces_iso.F90
    ${PRJ}/SRC/Solid/calcul_forces_aniso.F90
    ${PRJ}/SRC/Solid/calcul_forces_iso_atn.F90
    ${PRJ}/SRC/Solid/calcul_forces_aniso_atn.F90
    ${PRJ}/SRC/Solid/calcul_forces_iso_nl.F90
    ${PRJ}/SRC/Solid/calcul_forces_aniso_nl.F90
    # NOT WORKING
    # ${PRJ}/SRC/Solid/calcul_forces_atn_nl.F90
    ${PRJ}/SRC/Solid/dom_solid.F90
    ${PRJ}/SRC/Fluid/calcul_forces_fluid.F90
    ${PRJ}/SRC/Fluid/dom_fluid.F90
    ${PRJ}/SRC/SolidDG/calcul_forces_solid_dg.F90
    ${PRJ}/SRC/SolidDG/dom_solid_dg.F90
    ${PRJ}/SRC/compute_GLL.f90
    ${PRJ}/SRC/define_arrays.F90
    ${PRJ}/SRC/define_Neumann_properties.f90
    ${PRJ}/SRC/double_couple.f90
    ${PRJ}/SRC/mesh3d.f90
    ${PRJ}/SRC/read_input.f90
    ${PRJ}/SRC/read_restart.f90
    ${PRJ}/SRC/save_checkpoint.f90
    ${PRJ}/SRC/set_attenuation_param.F90
    ${PRJ}/SRC/shape8.F90
    ${PRJ}/SRC/shape27.F90
    ${PRJ}/SRC/ondelette.f90
    ${PRJ}/SRC/find_location.f90
    ${PRJ}/SRC/charFunctions.f90

    ${PRJ}/SRC/algo_comm.f90
    ${PRJ}/SRC/source_excit.F90
#    ${PRJ}/SRC/boundary_conditions_init.f90

    ${PRJ}/SRC/snapshots.F90

    ${PRJ}/SRC/build_prop_files.F90

    ${PRJ}/SRC/earth_models/earth_transform.f90
    ${PRJ}/SRC/earth_models/material_earthchunk.F90
    ${PRJ}/SRC/earth_models/material_prem.F90
    ${PRJ}/SRC/earth_models/model_earthchunk.f90
    ${PRJ}/SRC/earth_models/model_prem.f90

    ${PRJ}/SRC/SourceMT/parameters.f90
    ${PRJ}/SRC/SourceMT/mathfval.f90
    ${PRJ}/SRC/SourceMT/fvalue.f90
    ${PRJ}/SRC/SourceMT/func3D.f90
    ${PRJ}/SRC/SourceMT/func2D.f90
    ${PRJ}/SRC/SourceMT/func1D.f90
    ${PRJ}/SRC/SourceMT/fparser.f90
    ${PRJ}/SRC/SourceMT/ErrorWarning.f90
    ${PRJ}/SRC/SourceMT/Dimension.f90
    ${PRJ}/SRC/SourceMT/create_sem_surface_input.f90
    ${PRJ}/SRC/SourceMT/compute_surface_BC.f90
    ${PRJ}/SRC/SourceMT/DimensionalShape.f90
    ${PRJ}/SRC/SourceMT/selectsurfload.f90 
    ${PRJ}/SRC/Modules/Bspline.f90
    ${PRJ}/SRC/Modules/Mirror.f90
  )
set(GLLDEFS "GLLOPTMIN=${OPT_MIN_GLL_OPT};GLLOPTMAX=${OPT_MAX_GLL_OPT};GLLMAX=${OPT_MAX_GLL}")
set_source_files_properties(
  ${PRJ}/SRC/Solid/dom_solid.F90
  ${PRJ}/SRC/Solid/calcul_forces_iso.F90
  ${PRJ}/SRC/Solid/calcul_forces_aniso.F90
  ${PRJ}/SRC/Solid/calcul_forces_iso_atn.F90
  ${PRJ}/SRC/Solid/calcul_forces_aniso_atn.F90
  ${PRJ}/SRC/Solid/calcul_forces_iso_nl.F90
  ${PRJ}/SRC/Solid/calcul_forces_aniso_nl.F90
  ${PRJ}/SRC/SolidPML/calcul_forces_pml.F90
  ${PRJ}/SRC/Fluid/dom_fluid.F90
  ${PRJ}/SRC/Fluid/calcul_forces_fluid.F90

  PROPERTIES
  COMPILE_DEFINITIONS "${GLLDEFS}"
)

if (OPT_CPML)
  set(SEM3D_SOURCES_F ${SEM3D_SOURCES_F}
      ${PRJ}/SRC/pml.F90
      ${PRJ}/SRC/SolidCPML/champs_solidcpml.f90
      ${PRJ}/SRC/SolidCPML/calcul_forces_solidpml.F90
      ${PRJ}/SRC/SolidCPML/dom_solidcpml.F90
      ${PRJ}/SRC/FluidCPML/champs_fluidcpml.f90
      ${PRJ}/SRC/FluidCPML/calcul_forces_fluidpml.F90
      ${PRJ}/SRC/FluidCPML/dom_fluidcpml.F90
    )
else(OPT_CPML)
  
  set(SEM3D_SOURCES_F ${SEM3D_SOURCES_F}
      ${PRJ}/SRC/pml.F90
      ${PRJ}/SRC/SolidPML/champs_solidpml.f90
      ${PRJ}/SRC/SolidPML/calcul_forces_pml.F90
      ${PRJ}/SRC/SolidPML/dom_solidpml.F90
      ${PRJ}/SRC/FluidPML/champs_fluidpml.f90
      ${PRJ}/SRC/FluidPML/calcul_forces_fluidpml.F90
      ${PRJ}/SRC/FluidPML/dom_fluidpml.F90
    )
set_source_files_properties(
  ${PRJ}/SRC/SolidPML/dom_solidpml.F90
  #${PRJ}/SRC/SolidPML/calcul_forces_pml.F90
  PROPERTIES
  COMPILE_DEFINITIONS "${GLLDEFS}")
    
endif(OPT_CPML)

#if(NOT USE_MKL)
#set(SEM3D_SOURCES_F
#    ${SEM3D_SOURCES_F}
#    ${PRJ}/SRC/BLAS/dgemm.f90
#    ${PRJ}/SRC/BLAS/lsame.f90
#    ${PRJ}/SRC/BLAS/xerbla.f90
#)
#endif(NOT USE_MKL)

if(OPT_MPI)
  #set(SEM_EXTRA_LIBS ${MPI_LIBRARY} ${MPI_EXTRA_LIBRARY})
  # TODO: avec mpich MPI_LIBRARY contient libmpichcxx, qui a besoin des librairies de support
  # c++ et ne link pas semx.exe
else(OPT_MPI)
  set(SEM3D_SOURCES_F ${SEM3D_SOURCES_F} ${FTM_SOURCES})
endif(OPT_MPI)

### MAIN FILES
set(SEM3D_CORE_SOURCES_F
    ${SEM3D_SOURCES_F}
    ${PRJ}/SRC/deallocate_domain.f90
    ${PRJ}/SRC/allocate_domain.f90
    )
set(SEM3D_V1_EXTRA_SOURCES_F
    ${PRJ}/SRC/courant.f90
    ${PRJ}/SRC/Newmark.f90
    ${PRJ}/SRC/carl.F90
    ${PRJ}/SRC/drive_sem.f90
    )

include_directories(${PRJ}/SRC)

set(incflags "-I${PRJ}/SRC")
get_directory_property(dir_incdirs INCLUDE_DIRECTORIES)
foreach(dir ${dir_incdirs})
  list(APPEND incflags "-I${dir}")
endforeach()
get_directory_property(dir_defs COMPILE_DEFINITIONS)
foreach(defs ${dir_defs})
  list(APPEND incflags "-D${defs}")
endforeach()

separate_arguments(CUSTOM_FLAGS UNIX_COMMAND "-DGLLOPTMIN=${OPT_MIN_GLL_OPT} -DGLLOPTMAX=${OPT_MAX_GLL_OPT} -DGLLMAX=${OPT_MAX_GLL}")
list(APPEND CUSTOM_FLAGS ${incflags})

find_program(CPP_EXECUTABLE cpp)

function(sem3d_preprocess_list in_list out_var)
  set(res "")
  foreach(src ${${in_list}})
    file(RELATIVE_PATH rel ${CMAKE_SOURCE_DIR} ${src})
    set(out ${CMAKE_BINARY_DIR}/${rel})
    set(srcdep "${out}.d")
    get_filename_component(out_dir ${out} DIRECTORY)
    file(MAKE_DIRECTORY ${out_dir})
    add_custom_command(
        OUTPUT ${out}
        COMMAND ${CMAKE_COMMAND} -E make_directory ${out_dir}
        COMMAND ${CMAKE_COMMAND} -E touch ${srcdep}
        COMMAND ${CPP_EXECUTABLE} -nostdinc -MT ${out} -MD -MF ${srcdep} -C ${CUSTOM_FLAGS} -o ${out} ${src}
        COMMAND sed -i "s/ *%_NEWLINE_% */\\n/g" ${out}
        DEPENDS ${src}
        DEPFILE ${srcdep}
        COMMENT "Preprocessing ${rel}"
        VERBATIM
    )
    list(APPEND res ${out})
  endforeach()
  set(${out_var} "${res}" PARENT_SCOPE)
endfunction()

function(sem3d_preprocess_v2_list in_list out_var)
  set(res "")
  foreach(src ${${in_list}})
    get_filename_component(fname ${src} NAME)
    set(out ${CMAKE_BINARY_DIR}/v2_pre/${fname})
    set(srcdep "${out}.d")
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/v2_pre)
    add_custom_command(
        OUTPUT ${out}
        COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_BINARY_DIR}/v2_pre
        COMMAND ${CMAKE_COMMAND} -E touch ${srcdep}
        COMMAND ${CPP_EXECUTABLE} -nostdinc -MT ${out} -MD -MF ${srcdep} -C -DCARL_V2 ${CUSTOM_FLAGS} -o ${out} ${src}
        COMMAND sed -i "s/ *%_NEWLINE_% */\\n/g" ${out}
        DEPENDS ${src}
        DEPFILE ${srcdep}
        COMMENT "Preprocessing V2 ${fname}"
        VERBATIM
    )
    list(APPEND res ${out})
  endforeach()
  set(${out_var} "${res}" PARENT_SCOPE)
endfunction()

set(SEM3D_MAIN_F      ${PRJ}/SRC/main.F90)
set(SEM3D_MAIN_CARL_F ${PRJ}/SRC/main_carl.F90)
sem3d_preprocess_list(SEM3D_CORE_SOURCES_F     SEM3D_CORE_PRE)
sem3d_preprocess_list(SEM3D_V1_EXTRA_SOURCES_F SEM3D_V1_EXTRA_PRE)
sem3d_preprocess_list(SEM3D_MAIN_F             SEM3D_MAIN_PRE)
sem3d_preprocess_list(SEM3D_MAIN_CARL_F        SEM3D_MAIN_CARL_PRE)

add_library(sem3d_core_objs OBJECT ${SEM3D_CORE_PRE} ${SEM_COMMON_SRC_C})
set_target_properties(sem3d_core_objs PROPERTIES
  COMPILE_FLAGS "-I${SEMLIBDIR}/sem3d -I${SEMLIBDIR}/common"
  Fortran_MODULE_DIRECTORY ${SEMLIBDIR}/sem3d)

add_library(sem3d_v1_objs OBJECT ${SEM3D_V1_EXTRA_PRE})
set_target_properties(sem3d_v1_objs PROPERTIES
  COMPILE_FLAGS "-I${SEMLIBDIR}/sem3d -I${SEMLIBDIR}/common"
  Fortran_MODULE_DIRECTORY ${SEMLIBDIR}/sem3d)

add_executable(sem3d.exe $<TARGET_OBJECTS:sem3d_core_objs> $<TARGET_OBJECTS:sem3d_v1_objs> ${SEM3D_MAIN_PRE})
target_link_libraries(sem3d.exe ${SEM_EXTRA_LIBS})
set_target_properties(sem3d.exe PROPERTIES
  COMPILE_FLAGS "-I${SEMLIBDIR}/sem3d -I${SEMLIBDIR}/common"
  Fortran_MODULE_DIRECTORY ${SEMLIBDIR}/sem3d)
install(TARGETS sem3d.exe RUNTIME DESTINATION bin)

add_executable(sem3d_carl.exe $<TARGET_OBJECTS:sem3d_core_objs> $<TARGET_OBJECTS:sem3d_v1_objs> ${SEM3D_MAIN_CARL_PRE})
target_link_libraries(sem3d_carl.exe ${SEM_EXTRA_LIBS})
set_target_properties(sem3d_carl.exe PROPERTIES
  COMPILE_FLAGS "-I${SEMLIBDIR}/sem3d -I${SEMLIBDIR}/common"
  Fortran_MODULE_DIRECTORY ${SEMLIBDIR}/sem3d
  LINKER_LANGUAGE Fortran)
install(TARGETS sem3d_carl.exe RUNTIME DESTINATION bin)

# --- Non-intrusive CArl V2 target (sem3d_carl_v2.exe) ---
set(CARL_V2_SRC_DIR "/lus/work/CT10/cad17607/fgatti/carl-ssi/src/CArl/Cpp/src/common/carl_v2"
    CACHE PATH "Path to CArl V2 thin client sources")
if (EXISTS "${CARL_V2_SRC_DIR}/carl_ph_client.c")
  set(SEM3D_V2_SOURCES_F
      ${CARL_V2_SRC_DIR}/carl_ph_client_f.F90
      ${PRJ}/SRC/courant.f90
      ${PRJ}/SRC/carl_drm_v2.F90
      ${PRJ}/SRC/Newmark.f90
      ${PRJ}/SRC/carl_state_sem3d.F90
      ${PRJ}/SRC/carl.F90
      ${PRJ}/SRC/drive_sem.f90
      ${PRJ}/SRC/main_carl_v2.F90
      )
  sem3d_preprocess_v2_list(SEM3D_V2_SOURCES_F SEM3D_V2_PRE)
  add_library(carl_ph_client_sem3d STATIC ${CARL_V2_SRC_DIR}/carl_ph_client.c)
  set_target_properties(carl_ph_client_sem3d PROPERTIES C_STANDARD 11)
  add_executable(sem3d_carl_v2.exe $<TARGET_OBJECTS:sem3d_core_objs> ${SEM3D_V2_PRE})
  target_link_libraries(sem3d_carl_v2.exe carl_ph_client_sem3d ${SEM_EXTRA_LIBS})
  set_target_properties(sem3d_carl_v2.exe PROPERTIES
    COMPILE_FLAGS "-I${SEMLIBDIR}/sem3d_v2 -I${SEMLIBDIR}/sem3d -I${SEMLIBDIR}/common"
    Fortran_MODULE_DIRECTORY ${SEMLIBDIR}/sem3d_v2
    LINKER_LANGUAGE Fortran)
  install(TARGETS sem3d_carl_v2.exe RUNTIME DESTINATION bin)
endif()

# this might be needed since I don't expect cmake to infer CXX from the .ii extension
#set_property(SOURCE "${output_file}" TARGET_DIRECTORY my_target PROPERTY LANGUAGE CXX)


add_executable(test_pointlist
  ${SEMCOMMON}/pointlist.f90
  ${PRJ}/TESTS/UNITS/test_pointlist.f90
)

add_executable(test_index
      ${PRJ}/SRC/indexation.f90
      ${PRJ}/TESTS/SRC/test_indexation.f90
      )
