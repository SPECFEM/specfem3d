/*
!=====================================================================
!
!                          S p e c f e m 3 D
!                          -----------------
!
!    Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                             CNRS, France
!                      and Princeton University, USA
!                (there are currently many more authors!)
!                          (c) October 2017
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


__global__ void compute_coupling_elastic_ac_kernel(field* potential_dot_dot_acoustic,
                                                    realw* accel,
                                                    int num_coupling_ac_el_faces,
                                                    int* coupling_ac_el_ispec,
                                                    int* coupling_ac_el_ijk,
                                                    realw* coupling_ac_el_normal,
                                                    realw* coupling_ac_el_jacobian2Dw,
                                                    int* d_ibool,
                                                    int gravity,
                                                    realw* minus_g,
                                                    realw* d_xiz,
                                                    realw* d_etaz,
                                                    realw* d_gammaz,
                                                    const int* d_irregular_element_number,
                                                    const realw xix_regular,
                                                    realw_const_p d_hprime_xx,
                                                    field_const_p d_potential_acoustic,
                                                    int simulation_type,
                                                    int backward_simulation) {

  int igll = threadIdx.x;
  int iface = blockIdx.x + gridDim.x*blockIdx.y;

  int i,j,k,iglob,ispec;
  field pressure;
  realw nx,ny,nz;
  realw jacobianw;

  if (iface < num_coupling_ac_el_faces){

    // don't compute points outside NGLLSQUARE==NGLL2==25
    // way 2: no further check needed since blocksize = 25
    //  if (igll<NGLL2) {

    // "-1" from index values to convert from Fortran-> C indexing
    ispec = coupling_ac_el_ispec[iface] - 1;

    i = coupling_ac_el_ijk[INDEX3(NDIM,NGLL2,0,igll,iface)] - 1;
    j = coupling_ac_el_ijk[INDEX3(NDIM,NGLL2,1,igll,iface)] - 1;
    k = coupling_ac_el_ijk[INDEX3(NDIM,NGLL2,2,igll,iface)] - 1;

    iglob = d_ibool[INDEX4_PADDED(NGLLX,NGLLX,NGLLX,i,j,k,ispec)] - 1;

    // gets associated normal on GLL point
    // note: normal points away from acoustic element
    nx = coupling_ac_el_normal[INDEX3(NDIM,NGLL2,0,igll,iface)]; // (1,igll,iface)
    ny = coupling_ac_el_normal[INDEX3(NDIM,NGLL2,1,igll,iface)]; // (2,igll,iface)
    nz = coupling_ac_el_normal[INDEX3(NDIM,NGLL2,2,igll,iface)]; // (3,igll,iface)

    // gets associated, weighted jacobian
    jacobianw = coupling_ac_el_jacobian2Dw[INDEX2(NGLL2,igll,iface)];

    // acoustic pressure on global point
    if (gravity){
      // note: uses potential chi such that displacement s = 1/rho grad(chi),
      //       pressure becomes: p = - kappa ( div( s ) ) = - dot_dot_chi + grad(chi) * g
      //
      // g only acting in negative z-direction, i.e. g = - g z_hat and term: + grad(chi) * g = - g \partial_z \chi
      //
      // derivative along x, y, z for node (i,j,k)
      // first double loop over GLL points to compute and store gradients
      field temp1l,temp2l,temp3l;
      field dpotentialdzl;

      temp1l = Make_field(0.f);
      temp2l = Make_field(0.f);
      temp3l = Make_field(0.f);
      // we can merge the loops because NGLLX == NGLLY == NGLLZ
      for(int l = 0; l < NGLLX; l++){
        temp1l = temp1l + d_potential_acoustic[d_ibool[INDEX4_PADDED(NGLLX,NGLLX,NGLLX,l,j,k,ispec)] - 1] * d_hprime_xx[l*NGLLX+i];
        temp2l = temp2l + d_potential_acoustic[d_ibool[INDEX4_PADDED(NGLLX,NGLLX,NGLLX,i,l,k,ispec)] - 1] * d_hprime_xx[l*NGLLX+j];
        temp3l = temp3l + d_potential_acoustic[d_ibool[INDEX4_PADDED(NGLLX,NGLLX,NGLLX,i,j,l,ispec)] - 1] * d_hprime_xx[l*NGLLX+k];
      }

      // grad(potential)
      int ispec_irreg = d_irregular_element_number[ispec] - 1;
      if (ispec_irreg >= 0) {
        // irregular element
        int offset = INDEX4_PADDED(NGLLX,NGLLX,NGLLX,i,j,k,ispec_irreg);
        // get derivatives of ux, uy and uz with respect to x, y and z
        //xixl = xixstore(i,j,k,ispec_irreg)
        //xiyl = xiystore(i,j,k,ispec_irreg)
        realw xizl = d_xiz[offset];
        //etaxl = etaxstore(i,j,k,ispec_irreg)
        //etayl = etaystore(i,j,k,ispec_irreg)
        realw etazl = d_etaz[offset];
        //gammaxl = gammaxstore(i,j,k,ispec_irreg)
        //gammayl = gammaystore(i,j,k,ispec_irreg)
        realw gammazl = d_gammaz[offset];
        // derivatives of potential
        //dpotentialdxl = xixl*temp1l + etaxl*temp2l + gammaxl*temp3l
        //dpotentialdyl = xiyl*temp1l + etayl*temp2l + gammayl*temp3l
        dpotentialdzl = xizl*temp1l + etazl*temp2l + gammazl*temp3l;
      } else {
        // regular element
        // derivatives of potential
        //dpotentialdxl = xix_regular * temp1l
        //dpotentialdyl = xix_regular * temp2l
        dpotentialdzl = xix_regular * temp3l;
      }

      // coupling term: \int_\Gamma (\partial_t^2 chi - nabla chi \cdot \mathbf{g}) \mathbf{w} \cdot \mathbf{n} d\Gamma
      //                with normal pointing outwards of acoustic element by reference, we need to switch signs:
      //                p = - \partial_t^2 chi + nabla chi \cdot g
      //                and term becomes
      //                \int_\Gamma p \mathbf{w} \cdot \mathbf{n} d\Gamma
      pressure = - potential_dot_dot_acoustic[iglob] + minus_g[iglob] * dpotentialdzl;

      // approximation: g parallel to surface normal n
      //                for example, for flat horizontal interfaces
      //
      //                then term: grad(chi) * g = -g rho [ (1/rho grad(chi)) * n ] = -g rho [ displ_z * nz ]
      //                replacing s_fluid * n = s_solid * n  due to continuity of displacement in normal direction
      //pressure = - potential_dot_dot_acoustic[iglob] + minus_g[iglob] * rhostore[INDEX4_PADDED(NGLLX,NGLLX,NGLLX,i,j,k,ispec)] * coupling_ac_el_dpotentialdz[iglob*3+2] * nz;

      //debug
      //if (iface == 128 && igll == 5){
      //  printf("coupling acoustic: %f %f %f\n",potential_dot_dot_acoustic[iglob],minus_g[iglob] * displ[iglob*3+2],pressure);
      //}
    }else{
      // no gravity: uses potential chi such that displacement s = 1/rho grad(chi)
      //                  pressure p = - kappa ( div( s )) then becomes: p = - dot_dot_chi
      //                  ( multiplied with factor 1/kappa due to setup of equation of motion )
      pressure = - potential_dot_dot_acoustic[iglob];
    }

    if (simulation_type != 1 && backward_simulation == 0){
      // handles adjoint runs coupling between adjoint potential and adjoint elastic wavefield
      // adjoint definition: pressure^\dagger = potential^\dagger
      pressure = - pressure;
    }

    // continuity of displacement and pressure on global point
    //
    // note: Newmark time scheme together with definition of scalar potential:
    //          pressure = - chi_dot_dot
    //          requires that this coupling term uses the *UPDATED* pressure (chi_dot_dot), i.e.
    //          pressure at time step [t + delta_t]
    //          (see e.g. Chaljub & Vilotte, Nissen-Meyer thesis...)
    //          it means you have to calculate and update the acoustic pressure first before
    //          calculating this term...
    atomicAdd(&accel[iglob*3],+ jacobianw*nx*pressure);
    atomicAdd(&accel[iglob*3+1],+ jacobianw*ny*pressure);
    atomicAdd(&accel[iglob*3+2],+ jacobianw*nz*pressure);
    //  }
  }
}


