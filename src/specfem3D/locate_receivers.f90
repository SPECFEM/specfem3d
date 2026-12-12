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

!----
!---- locate_receivers finds the correct position of the receivers
!----
  subroutine locate_receivers(rec_filename,utm_x_source,utm_y_source)

  use constants

  use specfem_par, only: USE_SOURCES_RECEIVERS_Z,SUPPRESS_UTM_PROJECTION,USE_LUNAR_PROJECTIONS,INVERSE_FWI_FULL_PROBLEM, &
                         ibool,myrank,NSPEC_AB,NGLOB_AB, &
                         xstore,ystore,zstore, &
                         nrec,islice_selected_rec,ispec_selected_rec, &
                         xi_receiver,eta_receiver,gamma_receiver,nu_rec, &
                         station_name,network_name, &
                         stlat,stlon,stbur, &
                         x_target_station,y_target_station,z_target_station, &
                         NPROC
  ! PML
  use pml_par, only: is_CPML

  implicit none

  ! input receiver file name
  character(len=*), intent(in) :: rec_filename

  ! source position for distances
  double precision,intent(in) :: utm_x_source,utm_y_source

  ! local parameters
  double precision, allocatable, dimension(:) :: x_target,y_target,z_target
  double precision, allocatable, dimension(:) :: x_found,y_found,z_found

  integer :: irec,ier,ispec,islice

  ! timer MPI
  double precision, external :: wtime
  double precision :: tstart,tCPU

  ! use dynamic allocation
  double precision, dimension(:), allocatable :: final_distance
  double precision :: final_distance_max

  ! receiver information
  ! station information for writing the seismograms
  double precision, allocatable, dimension(:) :: stutm_x,stutm_y,elevation

  ! domains
  integer, dimension(:),allocatable :: idomain

  ! location search
  real(kind=CUSTOM_REAL) :: distance_min_glob,distance_max_glob
  real(kind=CUSTOM_REAL) :: elemsize_min_glob,elemsize_max_glob
  real(kind=CUSTOM_REAL) :: x_min_glob,x_max_glob
  real(kind=CUSTOM_REAL) :: y_min_glob,y_max_glob
  real(kind=CUSTOM_REAL) :: z_min_glob,z_max_glob

  double precision :: x,y,z,x_new,y_new,z_new
  double precision :: xi,eta,gamma,final_distance_squared
  double precision, dimension(NDIM,NDIM) :: nu_found

  integer :: ispec_found,idomain_found

  ! subset arrays
  double precision, dimension(NREC_SUBSET_MAX) :: xi_receiver_subset,eta_receiver_subset,gamma_receiver_subset
  double precision, dimension(NREC_SUBSET_MAX) :: x_found_subset,y_found_subset,z_found_subset
  double precision, dimension(NREC_SUBSET_MAX) :: final_distance_subset
  double precision, dimension(NDIM,NDIM,NREC_SUBSET_MAX) :: nu_subset
  integer, dimension(NREC_SUBSET_MAX) :: ispec_selected_rec_subset,idomain_subset
  integer :: nrec_subset_current_size,irec_in_this_subset,irec_already_done
  integer :: num_output_info

  logical :: is_done_stations

  logical,dimension(:),allocatable :: is_CPML_rec,is_CPML_rec_all

  ! get MPI starting time
  tstart = wtime()

  ! user output
  if (myrank == 0) then
    write(IMAIN,*)
    write(IMAIN,*) '********************'
    write(IMAIN,*) ' locating receivers'
    write(IMAIN,*) '********************'
    write(IMAIN,*)
    write(IMAIN,*) 'reading receiver information from ',trim(rec_filename),' file'
    write(IMAIN,*)
    if (USE_SOURCES_RECEIVERS_Z) then
      write(IMAIN,*) 'using sources/receivers Z:'
      write(IMAIN,*) '  (depth) becomes directly (z) coordinate'
      write(IMAIN,*)
    endif
    call flush_IMAIN()

    ! output frequency for large number of receivers
    ! number to output about ~50 steps, rounds to the next multiple of 500
    num_output_info = max(500,int(ceiling(ceiling(nrec/50.0)/500.0)*500))
  endif

  ! compute typical size of elements
  ! gets mesh dimensions
  call check_mesh_distances(myrank,NSPEC_AB,NGLOB_AB,ibool,xstore,ystore,zstore, &
                            x_min_glob,x_max_glob,y_min_glob,y_max_glob,z_min_glob,z_max_glob, &
                            elemsize_min_glob,elemsize_max_glob, &
                            distance_min_glob,distance_max_glob)

  ! reads STATIONS file
  call read_stations(rec_filename)

  ! checks if station locations already available
  if (.not. INVERSE_FWI_FULL_PROBLEM) then
    ! reads stations_info.bin if available in OUTPUT_FILES/ folder
    call read_stations_from_previous_run(is_done_stations)

    ! check if done
    if (is_done_stations) then
      ! user output
      if (myrank == 0) then
        ! elapsed time since beginning of mesh generation
        tCPU = wtime() - tstart
        write(IMAIN,*)
        write(IMAIN,*) 'Elapsed time for receiver detection in seconds = ',sngl(tCPU)
        write(IMAIN,*)
        write(IMAIN,*) 'End of receiver detection - done'
        write(IMAIN,*)
        call flush_IMAIN()
      endif
      ! all done
      return
    endif
  endif

  ! allocate memory for additional arrays using number of stations
  allocate(stutm_x(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1959')
  allocate(stutm_y(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1960')
  allocate(elevation(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1961')
  stutm_x(:) = 0.d0
  stutm_y(:) = 0.d0
  elevation(:) = 0.d0

  allocate(x_target(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1962')
  allocate(y_target(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1963')
  allocate(z_target(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1964')
  x_target(:) = 0.d0
  y_target(:) = 0.d0
  z_target(:) = 0.d0

  allocate(x_found(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1965')
  allocate(y_found(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1966')
  allocate(z_found(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1967')
  x_found(:) = 0.d0
  y_found(:) = 0.d0
  z_found(:) = 0.d0

  allocate(final_distance(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1968')
  allocate(idomain(nrec),stat=ier)
  if (ier /= 0) call exit_MPI_without_rank('error allocating array 1969')
  if (ier /= 0) stop 'Error allocating arrays for locating receivers'
  final_distance(:) = HUGEVAL
  idomain(:) = 0

  ! determines target point locations (need to locate z coordinate of all receivers)
  ! note: we first locate all the target positions in the mesh to reduces the need of MPI communication
  call get_elevation_and_z_coordinate_all(nrec,stlon,stlat,stbur,stutm_x,stutm_y,elevation,x_target,y_target,z_target)

  ! note: we loop over subsets of receivers to fill first MPI buffers, thus reducing the MPI communication for each receiver
  !
  ! loop on all the stations to locate the stations
  do irec_already_done = 0, nrec, NREC_SUBSET_MAX

    ! the size of the subset can be the maximum size, or less (if we are in the last subset,
    ! or if there are fewer sources than the maximum size of a subset)
    nrec_subset_current_size = min(NREC_SUBSET_MAX, nrec - irec_already_done)

    ! initializes search results
    final_distance_subset(:) = HUGEVAL

    ! loop over the stations within this subset
    do irec_in_this_subset = 1,nrec_subset_current_size

      ! mapping from station number in current subset to real station number in all the subsets
      irec = irec_in_this_subset + irec_already_done

      x = x_target(irec)
      y = y_target(irec)
      z = z_target(irec)

      ! locates point in mesh
      call locate_point_in_mesh(x, y, z, &
                                RECEIVERS_CAN_BE_BURIED, elemsize_max_glob, &
                                ispec_found, xi, eta, gamma, &
                                x_new, y_new, z_new, &
                                idomain_found, nu_found, final_distance_squared)

      ispec_selected_rec_subset(irec_in_this_subset) = ispec_found

      x_found_subset(irec_in_this_subset) = x_new
      y_found_subset(irec_in_this_subset) = y_new
      z_found_subset(irec_in_this_subset) = z_new

      xi_receiver_subset(irec_in_this_subset) = xi
      eta_receiver_subset(irec_in_this_subset) = eta
      gamma_receiver_subset(irec_in_this_subset) = gamma

      idomain_subset(irec_in_this_subset) = idomain_found
      nu_subset(:,:,irec_in_this_subset) = nu_found(:,:)
      final_distance_subset(irec_in_this_subset) = sqrt(final_distance_squared)

      ! user output progress
      if (myrank == 0 .and. nrec > 1000) then
        if (mod(irec,num_output_info) == 0) then
          tCPU = wtime() - tstart
          write(IMAIN,*) '  located receivers ',irec,'out of',nrec,' - elapsed time: ',sngl(tCPU),'s'
          call flush_IMAIN()
        endif
      endif
    enddo ! loop over subset

    ! main process locates best location in all slices
    call locate_MPI_slice(nrec_subset_current_size,irec_already_done, &
                          ispec_selected_rec_subset, &
                          x_found_subset, y_found_subset, z_found_subset, &
                          xi_receiver_subset,eta_receiver_subset,gamma_receiver_subset, &
                          idomain_subset,nu_subset,final_distance_subset, &
                          nrec,ispec_selected_rec, islice_selected_rec, &
                          x_found,y_found,z_found, &
                          xi_receiver, eta_receiver, gamma_receiver, &
                          idomain,nu_rec,final_distance)

  enddo ! loop over stations

  ! bcast from main process
  call bcast_all_i(islice_selected_rec,nrec)
  ! note: in principle, only islice must be updated on all secondary processes, the ones containing the best location
  !       could have valid entries in all other arrays set before already.
  !       nevertheless, for convenience we broadcast all needed receiver arrays back to the secondarys
  call bcast_all_i(idomain,nrec)
  call bcast_all_i(ispec_selected_rec,nrec)

  call bcast_all_dp(xi_receiver,nrec)
  call bcast_all_dp(eta_receiver,nrec)
  call bcast_all_dp(gamma_receiver,nrec)

  call bcast_all_dp(x_found,nrec)
  call bcast_all_dp(y_found,nrec)
  call bcast_all_dp(z_found,nrec)

  call bcast_all_dp(nu_rec,NDIM*NDIM*nrec)
  call bcast_all_dp(final_distance,nrec)

  ! checks if we got valid receiver elements
  ! locate point might return a zero ispec if point outside/above mesh
  do irec = 1,nrec
    ! slice the receiver is in
    islice = islice_selected_rec(irec)

    ! checks slice
    if (islice < 0 .or. islice > NPROC-1) then
      print *,'Error locating station # ',irec,'    ',trim(network_name(irec)),'    ',trim(station_name(irec))
      print *,'  found in an invalid slice: ',islice
      call exit_MPI(myrank,'Error something is wrong with the slice number of receiver')
    endif

    ! checks found element
    if (myrank == islice_selected_rec(irec)) then
      ! element index
      ispec = ispec_selected_rec(irec)
      ! checks if valid
      if (ispec < 1 .or. ispec > NSPEC_AB) then
        ! invalid element
        print *,'Error locating station # ',irec,'    ',trim(network_name(irec)),'    ',trim(station_name(irec))
        if (SUPPRESS_UTM_PROJECTION) then
          print *,'  original x: ',sngl(stutm_x(irec))
          print *,'  original y: ',sngl(stutm_y(irec))
        else
          if (USE_LUNAR_PROJECTIONS) then
            ! Moon
            print *,'  original LTM/LPS x: ',sngl(stutm_x(irec))
            print *,'  original LTM/LPS y: ',sngl(stutm_y(irec))
          else
            print *,'  original UTM x: ',sngl(stutm_x(irec))
            print *,'  original UTM y: ',sngl(stutm_y(irec))
          endif
        endif
        if (USE_SOURCES_RECEIVERS_Z) then
          print *,'  original z: ',sngl(stbur(irec))
        else
          print *,'  original depth: ',sngl(stbur(irec)),' m'
        endif
        print *,'  found in an invalid element: slice         :',islice_selected_rec(irec)
        print *,'                               ispec         :',ispec_selected_rec(irec),'out of ',NSPEC_AB
        print *,'                               domain        :',idomain(irec)
        print *,'                               xi/eta/gamma  :',xi_receiver(irec),eta_receiver(irec),gamma_receiver(irec)
        print *,'                               final_distance:',final_distance(irec)
        print *
        print *,'Please check your receiver position in file DATA/STATIONS, and move it closer to the mesh geometry - exiting...'
        print *
        call exit_MPI(myrank,'Error locating receiver')
      endif
    endif
  enddo
  call synchronize_all()

  ! warning if receiver in C-PML region
  allocate(is_CPML_rec(nrec),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating is_CPML_rec array')
  if (myrank == 0) then
    ! only main collects
    allocate(is_CPML_rec_all(nrec),stat=ier)
  else
    ! dummy
    allocate(is_CPML_rec_all(1),stat=ier)
  endif
  ! sets flag if receiver element in PML
  is_CPML_rec(:) = .false.
  do irec = 1,nrec
    if (islice_selected_rec(irec) == myrank) then
      ispec = ispec_selected_rec(irec)
      ! check if PML element
      if (is_CPML(ispec)) then
        is_CPML_rec(irec) = .true.
        ! debug
        !print *,'Warning: rank ',myrank,' has receiver ', &
        !         irec,trim(network_name(irec))//'.'//trim(station_name(irec)),' in C-PML region'
      endif
    endif
  enddo
  call any_all_1Darray_l(is_CPML_rec,is_CPML_rec_all,nrec)

  ! this is executed by main process only
  if (myrank == 0) then

    do irec = 1,nrec

      ! checks stations location
      if (final_distance(irec) == HUGEVAL) then
        write(IMAIN,*) 'Error locating station # ',irec,'    ',trim(network_name(irec)),'    ',trim(station_name(irec))
        call exit_MPI(myrank,'Error locating receiver')
      endif

      ! limits user output if too many receivers
      if (nrec < 1000) then

        ! receiver info
        write(IMAIN,*)
        write(IMAIN,*) 'Station # ',irec,'    ',trim(network_name(irec)),'    ',trim(station_name(irec))

        ! location info
        write(IMAIN,*) '     original latitude     : ',sngl(stlat(irec))
        write(IMAIN,*) '              longitude    : ',sngl(stlon(irec))
        if (SUPPRESS_UTM_PROJECTION) then
          write(IMAIN,*) '              x            : ',sngl(stutm_x(irec))
          write(IMAIN,*) '              y            : ',sngl(stutm_y(irec))
        else
          if (USE_LUNAR_PROJECTIONS) then
            ! Moon
            write(IMAIN,*) '              LTM/LPS x    : ',sngl(stutm_x(irec))
            write(IMAIN,*) '              LTM/LPS y    : ',sngl(stutm_y(irec))
          else
            write(IMAIN,*) '              UTM x        : ',sngl(stutm_x(irec))
            write(IMAIN,*) '              UTM y        : ',sngl(stutm_y(irec))
          endif
        endif
        if (USE_SOURCES_RECEIVERS_Z) then
          write(IMAIN,*) '              z            : ',sngl(stbur(irec))
        else
          write(IMAIN,*) '              depth        : ',sngl(stbur(irec)),' m'
        endif
        write(IMAIN,*) '     horizontal distance   : ',sngl(dsqrt((stutm_y(irec)-utm_y_source)**2 &
                                                             + (stutm_x(irec)-utm_x_source)**2) / 1000.d0),' km'
        write(IMAIN,*) '     target x, y, z        : ',sngl(x_target(irec)),sngl(y_target(irec)),sngl(z_target(irec))

        write(IMAIN,*) '     closest estimate found: ',sngl(final_distance(irec)),' m away'
        write(IMAIN,*)

        write(IMAIN,*) '     receiver located in slice ',islice_selected_rec(irec)
        write(IMAIN,*) '                      in element ',ispec_selected_rec(irec)
        if (idomain(irec) == IDOMAIN_ACOUSTIC) then
          write(IMAIN,*) '                      in acoustic domain'
        else if (idomain(irec) == IDOMAIN_ELASTIC) then
          write(IMAIN,*) '                      in elastic domain'
        else if (idomain(irec) == IDOMAIN_POROELASTIC) then
          write(IMAIN,*) '                      in poroelastic domain'
        else
          write(IMAIN,*) '                      in unknown domain'
        endif

        write(IMAIN,*) '     at coordinates: '
        write(IMAIN,*) '       xi    = ',xi_receiver(irec)
        write(IMAIN,*) '       eta   = ',eta_receiver(irec)
        write(IMAIN,*) '       gamma = ',gamma_receiver(irec)

        write(IMAIN,*) '     rotation matrix: '
        write(IMAIN,*) '       nu1 = ',sngl(nu_rec(1,1,irec)),sngl(nu_rec(1,2,irec)),sngl(nu_rec(1,3,irec))
        write(IMAIN,*) '       nu2 = ',sngl(nu_rec(2,1,irec)),sngl(nu_rec(2,2,irec)),sngl(nu_rec(2,3,irec))
        write(IMAIN,*) '       nu3 = ',sngl(nu_rec(3,1,irec)),sngl(nu_rec(3,2,irec)),sngl(nu_rec(3,3,irec))

        if (SUPPRESS_UTM_PROJECTION) then
          write(IMAIN,*) '     found x: ',x_found(irec)
          write(IMAIN,*) '           y: ',y_found(irec)
        else
          if (USE_LUNAR_PROJECTIONS) then
            ! Moon
            write(IMAIN,*) '     found LTM/LPS x: ',x_found(irec)
            write(IMAIN,*) '           LTM/LPS y: ',y_found(irec)
          else
            write(IMAIN,*) '     found UTM x: ',x_found(irec)
            write(IMAIN,*) '           UTM y: ',y_found(irec)
          endif
        endif
        if (USE_SOURCES_RECEIVERS_Z) then
          write(IMAIN,*) '           z: ',z_found(irec)
        else
          write(IMAIN,*) '           z: ',z_found(irec)
          write(IMAIN,*) '           depth: ',dabs(z_found(irec) - elevation(irec)),' m'
        endif
        write(IMAIN,*)

        ! add warning if estimate is poor
        ! (usually means receiver outside the mesh given by the user)
        if (final_distance(irec) > elemsize_max_glob) then
          write(IMAIN,*) '*******************************************************'
          write(IMAIN,*) '***** WARNING: receiver location estimate is poor *****'
          write(IMAIN,*) '*******************************************************'
        endif
        ! add warning if located in PML
        if (is_CPML_rec_all(irec)) then
          write(IMAIN,*) '*******************************************************'
          write(IMAIN,*) '***** WARNING: receiver located in C-PML region *******'
          write(IMAIN,*) '*******************************************************'
          write(IMAIN,*)
        endif
        write(IMAIN,*)
      endif
    enddo

    ! compute maximal distance for all the receivers
    final_distance_max = maxval(final_distance(:))

    ! display maximum error for all the receivers
    write(IMAIN,*)
    write(IMAIN,*) 'maximum error in location of all the receivers: ',sngl(final_distance_max),' m'
    write(IMAIN,*)

    ! add warning if estimate is poor
    ! (usually means receiver outside the mesh given by the user)
    if (final_distance_max > elemsize_max_glob) then
      write(IMAIN,*) '************************************************************'
      write(IMAIN,*) '************************************************************'
      write(IMAIN,*) '***** WARNING: at least one receiver is poorly located *****'
      write(IMAIN,*) '************************************************************'
      write(IMAIN,*) '************************************************************'
      write(IMAIN,*)
    endif

    ! write the locations of stations, so that we can load them and write them to SU headers later
    open(unit=IOUT_SU,file=trim(OUTPUT_FILES)//'/output_list_stations.txt', &
         status='unknown',action='write',iostat=ier)
    if (ier /= 0) &
      call exit_mpi(myrank,'error opening file '//trim(OUTPUT_FILES)//'/output_list_stations.txt')
    ! writes station infos
    do irec = 1,nrec
      write(IOUT_SU,'(a32,a8,3f24.12)') station_name(irec),network_name(irec),x_found(irec),y_found(irec),z_found(irec)
    enddo
    ! closes output file
    close(IOUT_SU)

    ! stores station infos for later runs
    call write_stations_for_next_run(x_found,y_found,z_found)

    ! elapsed time since beginning of mesh generation
    tCPU = wtime() - tstart
    write(IMAIN,*) 'Elapsed time for receiver detection in seconds = ',sngl(tCPU)
    write(IMAIN,*)
    write(IMAIN,*) 'End of receiver detection - done'
    write(IMAIN,*)
    call flush_IMAIN()
  endif    ! end of section executed by main process only

  ! inverse problem might need station locations for damping
  if (INVERSE_FWI_FULL_PROBLEM) then
    ! (re-)allocate location arrays
    if (allocated(x_target_station)) deallocate(x_target_station,y_target_station,z_target_station)
    allocate(x_target_station(nrec),y_target_station(nrec),z_target_station(nrec),stat=ier)
    if (ier /= 0) call exit_MPI_without_rank('error allocating x/y/z_target_station arrays')
    ! store target locations
    x_target_station(:) = x_target(:)
    y_target_station(:) = y_target(:)
    z_target_station(:) = z_target(:)
  endif

  ! deallocate temporary arrays
  deallocate(stutm_x)
  deallocate(stutm_y)
  deallocate(elevation)
  deallocate(x_target)
  deallocate(y_target)
  deallocate(z_target)
  deallocate(x_found)
  deallocate(y_found)
  deallocate(z_found)
  deallocate(final_distance)
  deallocate(idomain)
  deallocate(is_CPML_rec,is_CPML_rec_all)

  ! synchronize all the processes to make sure everybody has finished
  call synchronize_all()

  end subroutine locate_receivers

