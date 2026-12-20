  ! Read the total land surface area from initial condition file.
  !
  ! NOTE: This needs to be in its own file to avoid circular references.
  subroutine carma_getLANDFRAC(ngcols, nglat, nglon, landfrac)
    use shr_kind_mod,   only: r8 => shr_kind_r8
    use cam_initfiles,  only: initial_file_get_id
    use pio,            only: file_desc_t, var_desc_t, pio_inq_dimid, pio_inq_dimlen, &
                              pio_inq_varid, pio_get_var
    use cam_pio_utils,  only: cam_pio_get_var
    use pmgrid,         only: plat, plon
    use cam_abortutils, only: endrun
    use carma_constants_mod, only: PI, DEG2RAD 

    implicit none

    integer, intent(in)        :: ngcols             ! number of grid columns 
    real(r8), intent(in)       :: nglat(ngcols)      ! latitudes for grid columns
    real(r8), intent(in)       :: nglon(ngcols)      ! longitudes for grid columns
    real(r8), intent(out)      :: landfrac(ngcols)   ! land fraction for grid columns

    integer                    :: i, ilat, ilon, nlat, nlon
    integer                    :: ierr
    type(file_desc_t), pointer :: ncid_ini
    integer                    :: dimid
    type(var_desc_t)           :: vid
    logical                    :: found
    real(r8), pointer          :: init_landfrac(:,:)
    real(r8), allocatable      :: lat(:)
    real(r8), allocatable      :: lon(:)
    real(r8)                   :: dlat
    real(r8)                   :: dlon

    ! For an initial run, if the file is missing, then create one using the
    ! average concentration from the initial condition file.
    ncid_ini  => initial_file_get_id()
    nullify(init_landfrac)

    allocate(init_landfrac(plon,plat))
    call cam_pio_get_var('LANDFRAC', ncid_ini, init_landfrac, found=found)
            
    if (.not. found) then
      call endrun('carma_init::infld failed to find field LANDFRAC.')
    end if

    ! Get the latitude and longitude values
    ierr = pio_inq_dimid(ncid_ini, 'lat', dimid)
    ierr = pio_inq_dimlen(ncid_ini, dimid, nlat)
    allocate(lat(nlat), stat=ierr)
    if( ierr /= 0 ) then
       call endrun('carma_getLANDFRAC: lat allocation error = ',ierr)
    end if
    ierr = pio_inq_varid(ncid_ini, 'lat', vid)
    ierr = pio_get_var(ncid_ini, vid, lat)
    lat(:nlat) = lat(:nlat) * DEG2RAD
    dlat = abs(lat(2) - lat(1))

    ierr = pio_inq_dimid(ncid_ini, 'lon', dimid)
    ierr = pio_inq_dimlen(ncid_ini, dimid, nlon)
    allocate(lon(nlon), stat=ierr)
    if( ierr /= 0 ) then
       call endrun('carma_getLANDFRAC: lon allocation error = ',ierr)
    end if
    ierr = pio_inq_varid(ncid_ini, 'lon', vid)
    ierr = pio_get_var(ncid_ini, vid, lon)
    lon(:nlon) = lon(:nlon) * DEG2RAD
    dlon = abs(lon(2) - lon(1))
    
    ! Lookup the land fraction for each column in ngcols    
    do i = 1, ngcols

      ! NOTE: Assume a regular grid for now.
      ilat = nint((nglat(i) + (PI / 2._r8)) / dlat) + 1
      ilon = nint(nglon(i) / dlon) + 1
      
      landfrac(i) = init_landfrac(ilon, ilat)
    end do
    
    deallocate(lat)
    deallocate(lon)
    deallocate(init_landfrac)
    
    return
  end
