/*
 !=====================================================================
 !
 !                         S p e c f e m 3 D
 !                         -----------------
 !
 !     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
 !                              CNRS, France
 !                       and Princeton University, USA
 !                 (there are currently many more authors!)
 !                           (c) October 2017
 !
 ! This program is free software; you can redistribute it and/or modify
 ! it under the terms of the GNU General Public License as published by
 ! the Free Software Foundation; either version 3 of the License, or
 ! (at your option) any later version.
 !
 ! This program is distributed in the hope that it will be useful,
 ! but WITHOUT ANY WARRANTY; without even the implied warranty of
 ! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 ! GNU General Public License for more details.
 !
 ! You should have received a copy of the GNU General Public License along
 ! with this program; if not, write to the Free Software Foundation, Inc.,
 ! 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 !
 !=====================================================================
 */

#include "mesh_constants_gpu.h"

/* ----------------------------------------------------------------------------------------------- */

// ACOUSTIC - ELASTIC coupling

/* ----------------------------------------------------------------------------------------------- */

// coupling direction: elastic wavefield/domain -> acoustic wavefield/domain
//                                                 (updates acoustic potential_dot_dot wavefield)

extern EXTERN_LANG
void FC_FUNC_(compute_coupling_ac_el_cuda,
              COMPUTE_COUPLING_AC_EL_CUDA)(long* Mesh_pointer,
                                           int* iphasef,
                                           int* num_coupling_ac_el_facesf,
                                           int* FORWARD_OR_ADJOINT) {
  TRACE("compute_coupling_ac_el_cuda");
  //double start_time = get_time_val();

  Mesh* mp = (Mesh*)(*Mesh_pointer); //get mesh pointer out of fortran integer container
  int iphase = *iphasef;
  int num_coupling_ac_el_faces = *num_coupling_ac_el_facesf;

  // only add these contributions in first pass
  if (iphase != 1) return;

  // checks if anything to do
  if (num_coupling_ac_el_faces == 0) return;

  // way 1: exact blocksize to match NGLLSQUARE
  int blocksize = NGLL2;

  int num_blocks_x, num_blocks_y;
  get_blocks_xy(num_coupling_ac_el_faces,&num_blocks_x,&num_blocks_y);

  dim3 grid(num_blocks_x,num_blocks_y);
  dim3 threads(blocksize,1,1);

  // sets gpu arrays
  field* potential_dot_dot;
  realw* displ;
  int backward_simulation;

  if (*FORWARD_OR_ADJOINT == 1) {
    // forward fields
    backward_simulation = 0;
    if (mp->simulation_type == 1){
      // forward definition: \bfs=\frac{1}{\rho}\bfnabla\phi
      displ = mp->d_displ;
    }else{
      // handles adjoint runs coupling between adjoint potential and adjoint elastic wavefield
      // adjoint definition: \partial_t^2 \bfs^\dagger=-\frac{1}{\rho}\bfnabla\phi^\dagger
      displ = mp->d_accel;
    }
    potential_dot_dot = mp->d_potential_dot_dot_acoustic;
  } else {
    // for backward/reconstructed fields
    backward_simulation = 1;
    displ = mp->d_b_displ;
    potential_dot_dot = mp->d_b_potential_dot_dot_acoustic;
  }

  // launches GPU kernel
#ifdef USE_CUDA
  if (run_cuda){
    compute_coupling_acoustic_el_kernel<<<grid,threads,0,mp->compute_stream>>>(displ,
                                                          potential_dot_dot,
                                                          num_coupling_ac_el_faces,
                                                          mp->d_coupling_ac_el_ispec,
                                                          mp->d_coupling_ac_el_ijk,
                                                          mp->d_coupling_ac_el_normal,
                                                          mp->d_coupling_ac_el_jacobian2Dw,
                                                          mp->d_ibool,
                                                          mp->simulation_type,
                                                          backward_simulation);
  }
#endif
#ifdef USE_HIP
  if (run_hip){
    hipLaunchKernelGGL(compute_coupling_acoustic_el_kernel, dim3(grid), dim3(threads), 0, mp->compute_stream,
                                                            displ,
                                                            potential_dot_dot,
                                                            num_coupling_ac_el_faces,
                                                            mp->d_coupling_ac_el_ispec,
                                                            mp->d_coupling_ac_el_ijk,
                                                            mp->d_coupling_ac_el_normal,
                                                            mp->d_coupling_ac_el_jacobian2Dw,
                                                            mp->d_ibool,
                                                            mp->simulation_type,
                                                            backward_simulation);
  }
#endif

  //double end_time = get_time_val();
  //printf("Elapsed time: %e\n",end_time-start_time);

  GPU_ERROR_CHECKING("compute_coupling_acoustic_el_kernel");
}


/* ----------------------------------------------------------------------------------------------- */

// ELASTIC - ACOUSTIC coupling

/* ----------------------------------------------------------------------------------------------- */

// coupling direction: acoustic wavefield/domain -> elastic wavefield/domain
//                                                  (updates elastic acceleration wavefield)

extern EXTERN_LANG
void FC_FUNC_(compute_coupling_el_ac_cuda,
              COMPUTE_COUPLING_EL_AC_CUDA)(long* Mesh_pointer,
                                           int* iphasef,
                                           int* num_coupling_ac_el_facesf,
                                           int* FORWARD_OR_ADJOINT) {
  TRACE("compute_coupling_el_ac_cuda");
  //double start_time = get_time_val();

  Mesh* mp = (Mesh*)(*Mesh_pointer); //get mesh pointer out of fortran integer container
  int iphase = *iphasef;
  int num_coupling_ac_el_faces = *num_coupling_ac_el_facesf;

  // only add these contributions in first pass
  if (iphase != 1) return;

  // checks if anything to do
  if (num_coupling_ac_el_faces == 0) return;

  // way 1: exact blocksize to match NGLLSQUARE
  int blocksize = NGLL2;

  int num_blocks_x, num_blocks_y;
  get_blocks_xy(num_coupling_ac_el_faces,&num_blocks_x,&num_blocks_y);

  dim3 grid(num_blocks_x,num_blocks_y);
  dim3 threads(blocksize,1,1);

  // sets gpu arrays
  field* potential_dot_dot;
  field* potential;
  realw *accel;
  int backward_simulation;

  if (*FORWARD_OR_ADJOINT == 1) {
    // forward fields
    backward_simulation = 0;
    if (mp->simulation_type == 1){
      // forward definition: pressure = - potential_dot_dot
      potential_dot_dot = mp->d_potential_dot_dot_acoustic;
    }else{
      // handles adjoint runs coupling between adjoint potential and adjoint elastic wavefield
      // adjoint definition: pressure^\dagger = potential^\dagger
      potential_dot_dot = mp->d_potential_acoustic;
    }
    potential = mp->d_potential_acoustic;
    accel = mp->d_accel;
  } else {
    // for backward/reconstructed fields
    backward_simulation = 1;
    potential_dot_dot = mp->d_b_potential_dot_dot_acoustic;
    potential = mp->d_b_potential_acoustic;
    accel = mp->d_b_accel;
  }


  // launches GPU kernel
#ifdef USE_CUDA
  if (run_cuda){
    compute_coupling_elastic_ac_kernel<<<grid,threads,0,mp->compute_stream>>>(potential_dot_dot,
                                                                              accel,
                                                                              num_coupling_ac_el_faces,
                                                                              mp->d_coupling_ac_el_ispec,
                                                                              mp->d_coupling_ac_el_ijk,
                                                                              mp->d_coupling_ac_el_normal,
                                                                              mp->d_coupling_ac_el_jacobian2Dw,
                                                                              mp->d_ibool,
                                                                              mp->gravity,
                                                                              mp->d_minus_g,
                                                                              mp->d_xiz,
                                                                              mp->d_etaz,
                                                                              mp->d_gammaz,
                                                                              mp->d_irregular_element_number,
                                                                              mp->xix_regular,
                                                                              mp->d_hprime_xx,
                                                                              potential,
                                                                              mp->simulation_type,
                                                                              backward_simulation);
  }
#endif
#ifdef USE_HIP
  if (run_hip){
    hipLaunchKernelGGL(compute_coupling_elastic_ac_kernel, dim3(grid), dim3(threads), 0, mp->compute_stream,
                                                           potential_dot_dot,
                                                           accel,
                                                           num_coupling_ac_el_faces,
                                                           mp->d_coupling_ac_el_ispec,
                                                           mp->d_coupling_ac_el_ijk,
                                                           mp->d_coupling_ac_el_normal,
                                                           mp->d_coupling_ac_el_jacobian2Dw,
                                                           mp->d_ibool,
                                                           mp->gravity,
                                                           mp->d_minus_g,
                                                           mp->d_xiz,
                                                           mp->d_etaz,
                                                           mp->d_gammaz,
                                                           mp->d_irregular_element_number,
                                                           mp->xix_regular,
                                                           mp->d_hprime_xx,
                                                           potential,
                                                           mp->simulation_type,
                                                           backward_simulation);
  }
#endif

  //double end_time = get_time_val();
  //printf("Elapsed time: %e\n",end_time-start_time);

  GPU_ERROR_CHECKING("compute_coupling_el_ac_cuda");
}

/* ----------------------------------------------------------------------------------------------- */

/* APPROXIMATE_OCEAN_LOAD load on free surface */

/* ----------------------------------------------------------------------------------------------- */

extern EXTERN_LANG
void FC_FUNC_(compute_coupling_ocean_cuda,
              COMPUTE_COUPLING_OCEAN_CUDA)(long* Mesh_pointer,
                                           int* FORWARD_OR_ADJOINT) {

  TRACE("compute_coupling_ocean_cuda");

  Mesh* mp = (Mesh*)(*Mesh_pointer); //get mesh pointer out of fortran integer container

  // safety check
  if (*FORWARD_OR_ADJOINT != 1 && *FORWARD_OR_ADJOINT != 3) {
    exit_on_error("Error invalid FORWARD_OR_ADJOINT in compute_coupling_ocean_cuda() routine");
  }

  int size = mp->npoin_oceans;

  // checks if anything to do
  if (size <= 0) return;

  int blocksize = BLOCKSIZE_KERNEL3;
  int size_padded = ((int)ceil(((double)size)/((double)blocksize)))*blocksize;

  int num_blocks_x, num_blocks_y;
  get_blocks_xy(size_padded/blocksize,&num_blocks_x,&num_blocks_y);

  dim3 grid(num_blocks_x,num_blocks_y);
  dim3 threads(blocksize,1,1);

  // sets gpu arrays
  realw *accel;
  if (*FORWARD_OR_ADJOINT == 1) {
    accel = mp->d_accel;
  } else {
    // for backward/reconstructed fields
    accel = mp->d_b_accel;
  }

#ifdef USE_CUDA
  if (run_cuda){
    compute_coupling_ocean_cuda_kernel<<<grid,threads,0,mp->compute_stream>>>(accel,
                                                                              mp->d_rmassx,mp->d_rmassy,mp->d_rmassz,
                                                                              mp->npoin_oceans,
                                                                              mp->d_ibool_ocean_load,
                                                                              mp->d_rmass_ocean_load,
                                                                              mp->d_normal_ocean_load);
  }
#endif
#ifdef USE_HIP
  if (run_hip){
    hipLaunchKernelGGL(compute_coupling_ocean_cuda_kernel, dim3(grid), dim3(threads), 0, mp->compute_stream,
                                                           accel,
                                                           mp->d_rmassx,mp->d_rmassy,mp->d_rmassz,
                                                           mp->npoin_oceans,
                                                           mp->d_ibool_ocean_load,
                                                           mp->d_rmass_ocean_load,
                                                           mp->d_normal_ocean_load);
  }
#endif

  GPU_ERROR_CHECKING("compute_coupling_ocean_cuda");
}

