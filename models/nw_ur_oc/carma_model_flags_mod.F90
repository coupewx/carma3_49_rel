!! This module handles reading the namelist and provides access to some other flags
!! that control a specific CARMA model's behavior.
!!
!! By default the specific CARMA model does not have any unique namelist values. If
!! a CARMA model wishes to have its own namelist, then this file needs to be copied
!! from physics/cam to physics/model/<model_name> and the code needed to read in the
!! namelist values added there. This file will take the place of the one in
!! physics/cam. 
!!
!! It needs to be in its own file to resolve some circular dependencies.
!!
!! @author  Chuck Bardeen
!! @version Nov-2017
module carma_model_flags_mod

  use shr_kind_mod,   only: r8 => shr_kind_r8
  use spmd_utils,     only: masterproc

  ! Flags for integration with CAM Microphysics
  public carma_model_readnl                   ! read the carma model namelist
  

  ! Namelist flags
  !
  ! Create a public definition of any new namelist variables that you wish to have,
  ! and default them to an inital value.
  real(r8), public               :: carma_emis_soot           = 0._r8     !! Total soot emission for the event (kg)
  real(r8), public               :: carma_emis_ctrlat         = 0._r8     !! impact latitude
  real(r8), public               :: carma_emis_ctrlon         = 0._r8     !! impact longitude
  real(r8), public               :: carma_emis_soot_radius    = 20000._r8 !! distance from impact affected by soot (km)
  real(r8), public               :: carma_emis_fire_trop_frac = 0.5_r8    !! fraction of soot placed at tropopasue (fraction)
  integer, public                :: carma_emis_startdate      = 1     !! start year and day of year (yyyyddd)
  integer, public                :: carma_emis_stopdate       = 1     !! stop year and day of year (yyyyddd)
  integer, public                :: carma_emis_starttime      = 0     !! start time of day (s)
  integer, public                :: carma_emis_stoptime       = 0     !! stop time of day (s)
  logical, public                :: carma_fractal_soot        = .false. !! fractal Soot
  logical, public                :: carma_emis_fire_land_only = .false.   !! emit from fires only over land
  character(len=256), public     :: carma_msulfate_file       = "index_H2SO4-300K_palmer.nc" !! sulfate refractive index file
  real(r8),public                :: carma_emis_fracpuresoa    = 0.80_r8   !! Fraction of "smoke" emission that is pure SOA.
  real(r8)                       :: carma_emis_fracsoot       = 0.10_r8   !! Fraction of BC emission in mixed
  real(r8)                       :: carma_gamma_OH            = 0.1_r8    !! reaction rate OH and organics (JPL > 0.1)
  real(r8)                       :: carma_gamma_O3            = 1.e-6_r8  !! reaction rate O3 and organics (JPL 10-3 to 10-6)
contains


  !! Read the CARMA model runtime options from the namelist
  !!
  !! @author  Chuck Bardeen
  !! @version Mar-2011
  subroutine carma_model_readnl(nlfile)
  
    ! Read carma namelist group.
  
    use cam_abortutils,  only: endrun
    use namelist_utils,  only: find_group_name
    use units,           only: getunit, freeunit
    use mpishorthand
  
    ! args
  
    character(len=*), intent(in) :: nlfile  ! filepath for file containing namelist input
  
    ! local vars
  
    integer :: unitn, ierr
  
    ! read namelist for CARMA
    namelist /carma_model_nl/ &
      carma_emis_soot, & 
      carma_emis_startdate, carma_emis_stopdate, &
      carma_emis_starttime, carma_emis_stoptime, carma_emis_ctrlat, carma_emis_ctrlon, &
      carma_emis_soot_radius, carma_fractal_soot, &
      carma_emis_fire_trop_frac, carma_emis_fire_land_only, carma_msulfate_file, &
      carma_emis_fracpuresoa, carma_emis_fracsoot, carma_gamma_OH, carma_gamma_O3
      
    if (masterproc) then
       unitn = getunit()
       open( unitn, file=trim(nlfile), status='old' )
       call find_group_name(unitn, 'carma_model_nl', status=ierr)
       if (ierr == 0) then
          read(unitn, carma_model_nl, iostat=ierr)
          if (ierr /= 0) then
             call endrun('carma_model_readnl: ERROR reading namelist')
          end if
       end if
       close(unitn)
       call freeunit(unitn)
    end if
  
#ifdef SPMD
    call mpibcast(carma_emis_soot,           1,  mpir8,   0, mpicom)
    call mpibcast(carma_emis_startdate,      1,  mpiint,  0, mpicom)
    call mpibcast(carma_emis_stopdate,       1,  mpiint,  0, mpicom)
    call mpibcast(carma_emis_starttime,      1,  mpiint,  0, mpicom)
    call mpibcast(carma_emis_stoptime,       1,  mpiint,  0, mpicom)
    call mpibcast(carma_emis_ctrlat,         1,  mpir8,   0, mpicom)
    call mpibcast(carma_emis_ctrlon,         1,  mpir8,   0, mpicom)
    call mpibcast(carma_emis_soot_radius,    1,  mpir8,   0, mpicom)
    call mpibcast(carma_emis_fire_trop_frac, 1,  mpir8,   0, mpicom)
    call mpibcast(carma_fractal_soot,        1,  mpilog,  0, mpicom)
    call mpibcast(carma_emis_fire_land_only, 1,  mpilog,  0, mpicom)
    call mpibcast(carma_msulfate_file,       len(carma_msulfate_file),  mpichar,   0, mpicom)
    call mpibcast(carma_emis_fracpuresoa,    1,  mpir8,   0, mpicom)
    call mpibcast(carma_emis_fracsoot,       1,  mpir8,   0, mpicom)
    call mpibcast(carma_emis_carma_gamma_OH, 1,  mpir8,   0, mpicom)
    call mpibcast(carma_emis_carma_gamma_O3, 1,  mpir8,   0, mpicom)
#endif
  
  end subroutine carma_model_readnl

end module carma_model_flags_mod
