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

! static solver
! by Nanqiao Du

program xstatic3D

  use static_module
  use specfem_par

#ifdef WITH_PETSC
  use petscsys
#endif

  implicit none

#ifdef WITH_PETSC
  integer :: ierr
#endif

  ! MPI initialization
  call init_mpi()

#ifdef WITH_PETSC
  call PetscInitialize(PETSC_NULL_CHARACTER, ierr)
#endif

  ! force Flush-To-Zero if available to avoid very slow Gradual Underflow trapping
  call force_ftz()

  ! reads in parameters
  call initialize_simulation()

  ! reads in external mesh
  call read_mesh_databases()

  ! reads in moho mesh
  call read_mesh_databases_moho()

  ! reads adjoint parameters
  call read_mesh_databases_adjoint()

  ! sets up local time stepping (LTS)
  if (LTS_MODE) call lts_setup()

  ! for coupling with external codes
  call couple_with_injection_setup()

  ! sets up reference element GLL points/weights/derivatives
  call setup_GLL_points()

  ! detects surfaces
  call detect_mesh_surfaces()

  ! prepares sources and receivers
  call setup_sources_receivers()

  ! sets up and precomputes simulation arrays
  call prepare_timerun()

  ! run static solver
  call initialize_static_module()
  call solve_static_problem()
  call finalize_static_module()

  ! saves last time frame and finishes kernel calculations
  call finalize_simulation()

#ifdef WITH_PETSC
  call PetscFinalize(ierr)
#endif

  ! MPI finish
  call finalize_mpi()

end program xstatic3D
