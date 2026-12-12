!=====================================================================
!
!                          S p e c f e m 3 D
!                          -----------------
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

! for elastic solver

  subroutine compute_coupling_viscoelastic_ac(NSPEC_AB,NGLOB_AB, &
                                              ibool,accel,potential_dot_dot_acoustic, &
                                              num_coupling_ac_el_faces, &
                                              coupling_ac_el_ispec,coupling_ac_el_ijk, &
                                              coupling_ac_el_normal, &
                                              coupling_ac_el_jacobian2Dw, &
                                              iphase, &
                                              PML_CONDITIONS, &
                                              SIMULATION_TYPE,backward_simulation, &
                                              potential_acoustic,potential_dot_acoustic)

! returns the updated acceleration array: accel

  use constants, only: CUSTOM_REAL,NDIM,NGLLX,NGLLY,NGLLZ,NGLLSQUARE
  use pml_par, only: rmemory_coupling_el_ac_potential_dot_dot,is_CPML,spec_to_CPML,NSPEC_CPML

  ! for gravity
  use specfem_par, only: GRAVITY,minus_g,irregular_element_number,hprime_xx,hprime_yy,hprime_zz,xix_regular, &
                         xizstore,etazstore,gammazstore

  implicit none

  integer,intent(in) :: NSPEC_AB,NGLOB_AB,SIMULATION_TYPE
  logical,intent(in) :: backward_simulation

  ! displacement and pressure
  real(kind=CUSTOM_REAL), dimension(NDIM,NGLOB_AB),intent(inout) :: accel
  real(kind=CUSTOM_REAL), dimension(NGLOB_AB),intent(in) :: potential_dot_dot_acoustic,potential_dot_acoustic,potential_acoustic

  ! global indexing
  integer, dimension(NGLLX,NGLLY,NGLLZ,NSPEC_AB),intent(in) :: ibool

  ! acoustic-elastic coupling surface
  integer,intent(in) :: num_coupling_ac_el_faces
  real(kind=CUSTOM_REAL),intent(in) :: coupling_ac_el_normal(NDIM,NGLLSQUARE,num_coupling_ac_el_faces)
  real(kind=CUSTOM_REAL),intent(in) :: coupling_ac_el_jacobian2Dw(NGLLSQUARE,num_coupling_ac_el_faces)
  integer,intent(in) :: coupling_ac_el_ijk(3,NGLLSQUARE,num_coupling_ac_el_faces)
  integer,intent(in) :: coupling_ac_el_ispec(num_coupling_ac_el_faces)

  ! communication overlap
  integer,intent(in) :: iphase

  ! local parameters
  real(kind=CUSTOM_REAL) :: pressure,pressure_x,pressure_y,pressure_z
  real(kind=CUSTOM_REAL) :: nx,ny,nz,jacobianw

  integer :: iface,igll,ispec,iglob
  integer :: i,j,k

  ! for gravity
  integer :: ispec_irreg,l
  real(kind=CUSTOM_REAL) :: temp1l,temp2l,temp3l,dpotentialdzl
  real(kind=CUSTOM_REAL) :: xizl,etazl,gammazl

  ! CPML
  integer :: ispec_CPML
  logical :: PML_CONDITIONS

  ! only add these contributions in first pass
  if (iphase /= 1) return

  ! loops on all coupling faces
  do iface = 1,num_coupling_ac_el_faces

    ! gets corresponding spectral element
    ! (note: can be either acoustic or elastic element, no need to specify since
    !           no material properties are needed for this coupling term)
    ! (for gravity: it needs to compute grad(chi), thus the reference element is the acoustic one)
    ispec = coupling_ac_el_ispec(iface)

    ! loops over common GLL points
    do igll = 1, NGLLSQUARE
      i = coupling_ac_el_ijk(1,igll,iface)
      j = coupling_ac_el_ijk(2,igll,iface)
      k = coupling_ac_el_ijk(3,igll,iface)

      ! gets global index of this common GLL point
      ! (note: should be the same as for corresponding i',j',k',ispec_elastic or ispec_elastic )
      iglob = ibool(i,j,k,ispec)

      ! gets associated normal on GLL point
      ! (note convention: pointing outwards of acoustic element)
      nx = coupling_ac_el_normal(1,igll,iface)
      ny = coupling_ac_el_normal(2,igll,iface)
      nz = coupling_ac_el_normal(3,igll,iface)

      ! acoustic pressure on global point
      if (GRAVITY) then
        ! note: uses potential chi such that displacement s = 1/rho grad(chi),
        !       pressure becomes: p = - kappa ( div( s ) ) = - dot_dot_chi + grad(chi) * g
        !
        !  g only acting in negative z-direction, i.e. g = - g z_hat and term: + grad(chi)* g = - g \partial_z \chi
        ! derivative along x, y, z for node (i,j,k)
        ! first double loop over GLL points to compute and store gradients
        temp1l = 0._CUSTOM_REAL
        temp2l = 0._CUSTOM_REAL
        temp3l = 0._CUSTOM_REAL
        ! we can merge the loops because NGLLX == NGLLY == NGLLZ
        do l = 1,NGLLX
          temp1l = temp1l + potential_acoustic(ibool(l,j,k,ispec)) * hprime_xx(i,l)
          temp2l = temp2l + potential_acoustic(ibool(i,l,k,ispec)) * hprime_yy(j,l)
          temp3l = temp3l + potential_acoustic(ibool(i,j,l,ispec)) * hprime_zz(k,l)
        enddo
        ! grad(potential)
        ispec_irreg = irregular_element_number(ispec)
        if (ispec_irreg /= 0) then
          ! irregular element
          ! get derivatives of ux, uy and uz with respect to x, y and z
          !xixl = xixstore(i,j,k,ispec_irreg)
          !xiyl = xiystore(i,j,k,ispec_irreg)
          xizl = xizstore(i,j,k,ispec_irreg)
          !etaxl = etaxstore(i,j,k,ispec_irreg)
          !etayl = etaystore(i,j,k,ispec_irreg)
          etazl = etazstore(i,j,k,ispec_irreg)
          !gammaxl = gammaxstore(i,j,k,ispec_irreg)
          !gammayl = gammaystore(i,j,k,ispec_irreg)
          gammazl = gammazstore(i,j,k,ispec_irreg)
          ! derivatives of potential
          !dpotentialdxl = xixl*temp1l + etaxl*temp2l + gammaxl*temp3l
          !dpotentialdyl = xiyl*temp1l + etayl*temp2l + gammayl*temp3l
          dpotentialdzl = xizl*temp1l + etazl*temp2l + gammazl*temp3l
        else
          ! regular element
          ! derivatives of potential
          !dpotentialdxl = xix_regular * temp1l
          !dpotentialdyl = xix_regular * temp2l
          dpotentialdzl = xix_regular * temp3l
        endif

        ! coupling term: \int_\Gamma (\partial_t^2 chi - nabla chi \cdot \mathbf{g}) \mathbf{w} \cdot \mathbf{n} d\Gamma
        !                with normal pointing outwards of acoustic element by reference, we need to switch signs:
        !                p = - \partial_t^2 chi + nabla chi \cdot g
        !                and term becomes
        !                \int_\Gamma p \mathbf{w} \cdot \mathbf{n} d\Gamma
        pressure = - potential_dot_dot_acoustic(iglob) + minus_g(iglob) * dpotentialdzl

        ! approximation: g parallel to surface normal n
        !                for example, for flat horizontal interfaces
        !
        !                then term: grad(chi) * g = -g rho [ (1/rho grad(chi)) * n ] = -g rho [ displ_z * nz ]
        !                replacing s_fluid * n = s_solid * n  due to continuity of displacement in normal direction
        !pressure = - potential_dot_dot_acoustic(iglob) + minus_g(iglob) * rhostore(i,j,k,ispec) * displ(3,iglob) * nz
      else
        ! no gravity: uses potential chi such that displacement s = 1/rho grad(chi)
        !             pressure p = - kappa ( div( s )) then becomes: p = - dot_dot_chi
        !             ( multiplied with factor 1/kappa due to setup of equation of motion )
        pressure = - potential_dot_dot_acoustic(iglob)
      endif

      ! adjoint wavefield case
      if (SIMULATION_TYPE /= 1 .and. (.not. backward_simulation)) then
        ! handles adjoint runs coupling between adjoint potential and adjoint elastic wavefield
        ! adjoint definition: pressure^\dagger = potential^\dagger
        pressure = - pressure
      endif

      ! convert to 3-components in case of PMLs
      pressure_x = pressure
      pressure_y = pressure
      pressure_z = pressure

      ! CPML overwrite cases
      if (PML_CONDITIONS .and. (.not. backward_simulation) .and. NSPEC_CPML > 0) then
        if (is_CPML(ispec)) then
          if (SIMULATION_TYPE == 1) then
            ispec_CPML = spec_to_CPML(ispec)
            call pml_compute_memory_variables_elastic_acoustic(ispec_CPML,iface,iglob,i,j,k, &
                                                               pressure_x,pressure_y,pressure_z,potential_acoustic, &
                                                               potential_dot_acoustic,potential_dot_dot_acoustic, &
                                                               num_coupling_ac_el_faces,rmemory_coupling_el_ac_potential_dot_dot)
            pressure_x = - pressure_x
            pressure_y = - pressure_y
            pressure_z = - pressure_z
          endif

          if (SIMULATION_TYPE == 3) then
            ispec_CPML = spec_to_CPML(ispec)
            call pml_compute_memory_variables_elastic_acoustic(ispec_CPML,iface,iglob,i,j,k, &
                                                               pressure_x,pressure_y,pressure_z,potential_acoustic, &
                                                               potential_dot_acoustic,potential_dot_dot_acoustic, &
                                                               num_coupling_ac_el_faces,rmemory_coupling_el_ac_potential_dot_dot)
          endif
        endif
      endif

      ! gets associated, weighted 2D jacobian
      ! (note: should be the same for elastic and acoustic element)
      jacobianw = coupling_ac_el_jacobian2Dw(igll,iface)

      ! continuity of displacement and pressure on global point
      !
      ! note: Newmark time scheme together with definition of scalar potential:
      !          pressure = - chi_dot_dot
      !          requires that this coupling term uses the *UPDATED* pressure (chi_dot_dot), i.e.
      !          pressure at time step [t + delta_t]
      !          (see e.g. Chaljub & Vilotte, Nissen-Meyer thesis...)
      !          it means you have to calculate and update the acoustic pressure first before
      !          calculating this term...
      accel(1,iglob) = accel(1,iglob) + jacobianw * nx * pressure_x
      accel(2,iglob) = accel(2,iglob) + jacobianw * ny * pressure_y
      accel(3,iglob) = accel(3,iglob) + jacobianw * nz * pressure_z

    enddo ! igll

  enddo ! iface

  end subroutine compute_coupling_viscoelastic_ac

!
!-------------------------------------------------------------------------------------------------
!

  subroutine compute_coupling_ocean(NGLOB_AB,accel, &
                                    rmassx,rmassy,rmassz, &
                                    npoin_oceans,ibool_ocean_load,rmass_ocean_load_selected,normal_ocean_load)

! updates acceleration with ocean load term:
! approximates ocean-bottom continuity of pressure & displacement for longer period waves (> ~20s ),
! assuming incompressible fluid column above bathymetry ocean bottom
!
! this routine loops over global `npoin_oceans` using corresponding ocean load arrays prepared in `prepare_oceans()`.
! the ocean load contribution is added once on selected global nodes, using previously assembled values for normals and rmass.
! this avoids looping over all free surface elements and calculating local contributions instead.

  use constants, only: CUSTOM_REAL,NDIM

  implicit none

  integer,intent(in) :: NGLOB_AB

  real(kind=CUSTOM_REAL),dimension(NDIM,NGLOB_AB),intent(inout) :: accel
  real(kind=CUSTOM_REAL),dimension(NGLOB_AB),intent(in) :: rmassx,rmassy,rmassz

  integer,intent(in) :: npoin_oceans
  integer,dimension(npoin_oceans),intent(in) :: ibool_ocean_load
  real(kind=CUSTOM_REAL),dimension(npoin_oceans),intent(in) :: rmass_ocean_load_selected
  real(kind=CUSTOM_REAL),dimension(NDIM,npoin_oceans),intent(in) :: normal_ocean_load

  ! local parameters
  real(kind=CUSTOM_REAL) :: nx,ny,nz,rmass
  real(kind=CUSTOM_REAL) :: force_normal_comp
  integer :: ipoin,iglob

  ! for surface nodes exactly at the free surface (ocean bottom)

  ! checks if anything to do
  if (npoin_oceans == 0) return

  ! for surface elements exactly at the top of the model (ocean bottom)
  do ipoin = 1,npoin_oceans

    ! get global point number
    iglob = ibool_ocean_load(ipoin)

    ! get normal
    nx = normal_ocean_load(1,ipoin)
    ny = normal_ocean_load(2,ipoin)
    nz = normal_ocean_load(3,ipoin)

    ! make updated component of right-hand side
    ! we divide by rmass() which is 1 / M
    ! we use the total force which includes the Coriolis term above
    force_normal_comp = accel(1,iglob)*nx / rmassx(iglob) &
                      + accel(2,iglob)*ny / rmassy(iglob) &
                      + accel(3,iglob)*nz / rmassz(iglob)

    rmass = rmass_ocean_load_selected(ipoin)

    accel(1,iglob) = accel(1,iglob) + (rmass - rmassx(iglob)) * force_normal_comp * nx
    accel(2,iglob) = accel(2,iglob) + (rmass - rmassy(iglob)) * force_normal_comp * ny
    accel(3,iglob) = accel(3,iglob) + (rmass - rmassz(iglob)) * force_normal_comp * nz
  enddo

  end subroutine compute_coupling_ocean

!
!-------------------------------------------------------------------------------------------------
!

! old routine, left here for reference...
!
!  subroutine compute_coupling_ocean(NSPEC_AB,NGLOB_AB, &
!                                    ibool,rmassx,rmassy,rmassz, &
!                                    rmass_ocean_load,accel, &
!                                    free_surface_normal,free_surface_ijk,free_surface_ispec, &
!                                    num_free_surface_faces)
!
!! updates acceleration with ocean load term:
!! approximates ocean-bottom continuity of pressure & displacement for longer period waves (> ~20s ),
!! assuming incompressible fluid column above bathymetry ocean bottom
!
!  use constants
!
!  implicit none
!
!  integer,intent(in) :: NSPEC_AB,NGLOB_AB
!
!  real(kind=CUSTOM_REAL),dimension(NDIM,NGLOB_AB),intent(inout) :: accel
!  real(kind=CUSTOM_REAL),dimension(NGLOB_AB),intent(in) :: rmassx,rmassy,rmassz
!  real(kind=CUSTOM_REAL),dimension(NGLOB_AB),intent(in) :: rmass_ocean_load
!
!  integer, dimension(NGLLX,NGLLY,NGLLZ,NSPEC_AB),intent(in) :: ibool
!
!  ! free surface
!  integer,intent(in) :: num_free_surface_faces
!  real(kind=CUSTOM_REAL),intent(in) :: free_surface_normal(NDIM,NGLLSQUARE,num_free_surface_faces)
!  integer,intent(in) :: free_surface_ijk(3,NGLLSQUARE,num_free_surface_faces)
!  integer,intent(in) :: free_surface_ispec(num_free_surface_faces)
!
!! local parameters
!  real(kind=CUSTOM_REAL) :: nx,ny,nz
!  real(kind=CUSTOM_REAL) :: force_normal_comp
!  integer :: i,j,k,ispec,iglob
!  integer :: igll,iface
!  logical,dimension(NGLOB_AB) :: updated_dof_ocean_load
!
!  !   initialize the updates
!  updated_dof_ocean_load(:) = .false.
!
!  ! for surface elements exactly at the top of the model (ocean bottom)
!  do iface = 1,num_free_surface_faces
!
!    ispec = free_surface_ispec(iface)
!    do igll = 1, NGLLSQUARE
!      i = free_surface_ijk(1,igll,iface)
!      j = free_surface_ijk(2,igll,iface)
!      k = free_surface_ijk(3,igll,iface)
!
!      ! get global point number
!      iglob = ibool(i,j,k,ispec)
!
!      ! only update once
!      if (.not. updated_dof_ocean_load(iglob)) then
!
!        ! get normal
!        nx = free_surface_normal(1,igll,iface)
!        ny = free_surface_normal(2,igll,iface)
!        nz = free_surface_normal(3,igll,iface)
!
!        ! make updated component of right-hand side
!        ! we divide by rmass() which is 1 / M
!        ! we use the total force which includes the Coriolis term above
!        force_normal_comp = accel(1,iglob)*nx / rmassx(iglob) &
!                            + accel(2,iglob)*ny / rmassy(iglob) &
!                            + accel(3,iglob)*nz / rmassz(iglob)
!
!        accel(1,iglob) = accel(1,iglob) &
!          + (rmass_ocean_load(iglob) - rmassx(iglob)) * force_normal_comp * nx
!        accel(2,iglob) = accel(2,iglob) &
!          + (rmass_ocean_load(iglob) - rmassy(iglob)) * force_normal_comp * ny
!        accel(3,iglob) = accel(3,iglob) &
!          + (rmass_ocean_load(iglob) - rmassz(iglob)) * force_normal_comp * nz
!
!        ! done with this point
!        updated_dof_ocean_load(iglob) = .true.
!
!      endif
!
!    enddo ! igll
!  enddo ! iface
!
!  end subroutine compute_coupling_ocean


!
!-------------------------------------------------------------------------------------------------
!

! old routine, left here for reference...
!
!  subroutine compute_coupling_ocean_backward(NSPEC_AB,NGLOB_AB, &
!                                    ibool,rmassx,rmassy,rmassz,rmass_ocean_load, &
!                                    free_surface_normal,free_surface_ijk,free_surface_ispec, &
!                                    num_free_surface_faces,SIMULATION_TYPE, &
!                                    NGLOB_ADJOINT,b_accel)
!
!! updates acceleration with ocean load term:
!! approximates ocean-bottom continuity of pressure & displacement for longer period waves (> ~20s ),
!! assuming incompressible fluid column above bathymetry ocean bottom
!
!  use constants
!
!  implicit none
!
!  integer :: NSPEC_AB,NGLOB_AB
!
!  real(kind=CUSTOM_REAL),dimension(NGLOB_AB),intent(in) :: rmassx,rmassy,rmassz
!  real(kind=CUSTOM_REAL),dimension(NGLOB_AB),intent(in) :: rmass_ocean_load
!
!  integer, dimension(NGLLX,NGLLY,NGLLZ,NSPEC_AB),intent(in) :: ibool
!
!  ! free surface
!  integer :: num_free_surface_faces
!  real(kind=CUSTOM_REAL) :: free_surface_normal(NDIM,NGLLSQUARE,num_free_surface_faces)
!  integer :: free_surface_ijk(3,NGLLSQUARE,num_free_surface_faces)
!  integer :: free_surface_ispec(num_free_surface_faces)
!
!  ! adjoint simulations
!  integer :: SIMULATION_TYPE,NGLOB_ADJOINT
!  real(kind=CUSTOM_REAL),dimension(NDIM,NGLOB_ADJOINT):: b_accel
!
!! local parameters
!  real(kind=CUSTOM_REAL) :: nx,ny,nz
!  integer :: i,j,k,ispec,iglob
!  integer :: igll,iface
!  logical,dimension(NGLOB_AB) :: updated_dof_ocean_load
!  ! adjoint locals
!  real(kind=CUSTOM_REAL) :: b_force_normal_comp
!
!  ! checks if anything to do
!  if (SIMULATION_TYPE /= 3) return
!
!  !   initialize the updates
!  updated_dof_ocean_load(:) = .false.
!
!  ! for surface elements exactly at the top of the model (ocean bottom)
!  do iface = 1,num_free_surface_faces
!
!    ispec = free_surface_ispec(iface)
!    do igll = 1, NGLLSQUARE
!      i = free_surface_ijk(1,igll,iface)
!      j = free_surface_ijk(2,igll,iface)
!      k = free_surface_ijk(3,igll,iface)
!
!      ! get global point number
!      iglob = ibool(i,j,k,ispec)
!
!      ! only update once
!      if (.not. updated_dof_ocean_load(iglob)) then
!
!        ! get normal
!        nx = free_surface_normal(1,igll,iface)
!        ny = free_surface_normal(2,igll,iface)
!        nz = free_surface_normal(3,igll,iface)
!
!        ! make updated component of right-hand side
!        ! we divide by rmass() which is 1 / M
!        ! we use the total force which includes the Coriolis term above
!
!        ! adjoint simulations
!        b_force_normal_comp = b_accel(1,iglob)*nx / rmassx(iglob) &
!                              + b_accel(2,iglob)*ny / rmassy(iglob) &
!                              + b_accel(3,iglob)*nz / rmassz(iglob)
!
!        b_accel(1,iglob) = b_accel(1,iglob) &
!          + (rmass_ocean_load(iglob) - rmassx(iglob)) * b_force_normal_comp * nx
!        b_accel(2,iglob) = b_accel(2,iglob) &
!          + (rmass_ocean_load(iglob) - rmassy(iglob)) * b_force_normal_comp * ny
!        b_accel(3,iglob) = b_accel(3,iglob) &
!          + (rmass_ocean_load(iglob) - rmassz(iglob)) * b_force_normal_comp * nz
!
!        ! done with this point
!        updated_dof_ocean_load(iglob) = .true.
!
!      endif
!
!    enddo ! igll
!  enddo ! iface
!
!  end subroutine compute_coupling_ocean_backward
