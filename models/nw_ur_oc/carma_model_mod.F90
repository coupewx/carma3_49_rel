!! This module is used to define a particular CARMA microphysical model. For 
!! simple cases, this may be the only code that needs to be modified. This module
!! defines several constants and has three methods:
!!
!!   - CARMA_DefineModel()
!!   - CARMA_EmitParticle()
!!   - CARMA_InitializeParticle()
!!
!! These methods define the microphysical model, the particle emissions and
!! the initial conditions of the particles. Each realization of CARMA
!! microphysics has its own version of this file.
!!
!! This file is used to model a soot from nuclear war. This model is
!! preliminary. Please talk to Chuck Bardeen (bardeenc@colorado.edu) if you are
!! interested in this model.
!!
!! @version Nov-2017 
!! @author  Chuck Bardeen 
module carma_model_mod

  use carma_precision_mod
  use carma_enums_mod
  use carma_constants_mod
  use carma_types_mod
  use carmaelement_mod
  use carmagas_mod
  use carmagroup_mod
  use carmasolute_mod
  use carmastate_mod
  use carma_mod
  use carma_flags_mod
  use carma_model_flags_mod
  
  use shr_kind_mod,   only: r8 => shr_kind_r8
  use cam_abortutils, only: endrun
  use physics_types,  only: physics_state, physics_ptend
  use ppgrid,         only: pcols, pver
  use physics_buffer, only: physics_buffer_desc

  implicit none

  private

  ! Declare the public methods.
  public CARMA_DefineModel
  public CARMA_Detrain
  public CARMA_DiagnoseBins
  public CARMA_DiagnoseBulk
  public CARMA_EmitGas
  public CARMA_EmitParticle
  public CARMA_InitializeModel
  public CARMA_InitializeParticle
  public CARMA_WetDeposition
  
! Include this defintion to add an extra group for pure SOA. This will slow down the
! simulation.
!
! MOTE: Also need to switch CARMA models between war_sootmix and war_sootmixsoa.
!#define USE_SOA    

  ! Declare public constants
#if (defined USE_SOA)
  integer, public, parameter      :: NGROUP   = 3               !! Number of particle groups
  integer, public, parameter      :: NELEM    = 4              !! Number of particle elements
#else
  integer, public, parameter      :: NGROUP   = 2              !! Number of particle groups
  integer, public, parameter      :: NELEM    = 3              !! Number of particle elements
#endif
  integer, public, parameter      :: NBIN     = 21              !! Number of particle bins
  integer, public, parameter      :: NSOLUTE  = 0               !! Number of particle solutes
  integer, public, parameter      :: NGAS     = 2               !! Number of gases


  !! Relative humidities for mie and radiation calculations. The RRTMG radiation code will interpolate
  !! based upon the current relative humidity from a table built using the specified relative
  !! humidities.
  integer, public, parameter      :: NMIE_RH  = 8               !! Number of relative humidities for mie calculations
  real(kind=f), public            :: mie_rh(NMIE_RH) = (/ 0._f, 0.5_f, 0.7_f, 0.8_f, 0.9_f, 0.95_f, 0.98_f, 0.99_f /)
  
  ! Defines whether the groups should undergo deep convection in phase 1 or phase 2.
  ! Water vapor and cloud particles are convected in phase 1, while all other constituents
  ! are done in phase 2.
  logical, public                 :: is_convtran1(NGROUP) = .false.  !! Should the group be transported in the first phase?

  ! Define any particle compositions that are used. Each composition type
  ! should have a unique number.
  integer, public, parameter      :: I_SOOT         = 1         !! soot composition
  integer, public, parameter      :: I_SOA          = 2         !! organic composition

  ! Define group, element, solute and gas indexes.
#if (defined USE_SOA)
  integer, public, parameter      :: I_GRP_SOOT     = 1         !! soot aerosol group
  integer, public, parameter      :: I_GRP_SOA      = 2         !! pure organic aerosol group
  integer, public, parameter      :: I_GRP_MIX      = 3         !! mixed soot/organic aerosol group
#else
  integer, public, parameter      :: I_GRP_SOOT     = 1         !! soot aerosol group
  integer, public, parameter      :: I_GRP_MIX      = 2         !! mixed soot/organic aerosol group
#endif

#if (defined USE_SOA)
  integer, public, parameter      :: I_ELEM_SOOT    = 1         !! pure soot aerosol element
  integer, public, parameter      :: I_ELEM_SOA     = 2         !! pure organic aerosol element
  integer, public, parameter      :: I_ELEM_MIX     = 3         !! mixed organic aerosol element
  integer, public, parameter      :: I_ELEM_CRBC    = 4         !! mixed soot coremass element
#else
  integer, public, parameter      :: I_ELEM_SOOT    = 1         !! pure soot aerosol element
  integer, public, parameter      :: I_ELEM_MIX     = 2         !! mixed organic aerosol element
  integer, public, parameter      :: I_ELEM_CRBC    = 3         !! mixed soot coremass element
#endif

  integer, public, parameter      :: I_GAS_O3       = 1         !! ozone
  integer, public, parameter      :: I_GAS_OH       = 2         !! hydroxyl
  real(kind=f), parameter         :: OMOC           = 1.4_f     !! Organic matter to organic carbon mass ratio

  ! Physics buffer index for sulfate surface area density
  real(kind=f)                    :: carma_sootbinfactor(NBIN)  !! bin weighting factor for soot emissions
  real(kind=f)                    :: carma_soabinfactor(NBIN)   !! bin weighting factor for soa emissions
  real(kind=f)                    :: carma_emis_dtime           !! duration of the fire event (s)
  real(kind=f)                    :: carma_emis_soot_area       !! surface area where soot emissions are happening (m2)

  ! At some point, these should be moved to CARMA flags and added to the namelist and the
  ! number of regions should be increased.
  integer, parameter              :: maxRegions = 2             !! Maximum number of regions that can be defined
  real(r8)     :: carma_emis_rgnFraction(maxRegions) = (/ 0.45_r8, 0.55_r8 /)
  real(r8)     :: carma_emis_rgnMinLat(maxRegions)   = (/ 28._r8, 48._r8 /)
  real(r8)     :: carma_emis_rgnMaxLat(maxRegions)   = (/ 56._r8, 76._r8 /)
  real(r8)     :: carma_emis_rgnMinLon(maxRegions)   = (/ -122.5_r8, 27.5_r8 /)
  real(r8)     :: carma_emis_rgnMaxLon(maxRegions)   = (/ -72.5_r8, 157.5_r8 /)
  real(r8)     :: carma_emis_rgnMinP(maxRegions)     = (/ 150._r8, 150._r8 /)
  real(r8)     :: carma_emis_rgnMaxP(maxRegions)     = (/ 300._r8, 300._r8 /)

  ! This part stays here.
  integer                         :: nRegions   = 0             !! Number of regions that are defined.
  real(r8)     :: carma_emis_rgnArea(maxRegions)                !! Emission surface area within the region. 

  complex(kind=f)                 :: carma_refidx_sulfate(NWAVE)   !! sulfate refractive indicies
 
contains


  !! Defines all the CARMA components (groups, elements, solutes and gases) and process
  !! (coagulation, growth, nucleation) that will be part of the microphysical model.
  !!
  !!  @version May-2009 
  !!  @author  Chuck Bardeen 
  subroutine CARMA_DefineModel(carma, rc)
    use ioFileMod,                     only: getfil
    use wrap_nf
    use mpishorthand
    use physics_buffer, only: pbuf_add_field, dtype_r8

    type(carma_type), intent(inout)    :: carma     !! the carma object
    integer, intent(out)               :: rc        !! return code, negative indicates failure
    
    ! Local variables
    real(kind=f)                       :: WTPCT_SULFATE        ! density of sulfate (g/cm)
    real(kind=f)                       :: RHO_SULFATE          ! density of sulfate (g/cm)
    real(kind=f)                       :: RHO_CARBON           ! density of soot (g/cm)
    real(kind=f)                       :: RHO_SOOT             ! density of sulfate/soot particles (g/cm)
    real(kind=f)                       :: RHO_SOA              ! density of organic particles (g/cm)
    real(kind=f), parameter            :: soot_rmin  = 20.e-7_f ! soot minimum radius (cm)
    real(kind=f), parameter            :: soot_vmrat = 2.49_f   ! soot volume ratio
    real(kind=f), parameter            :: soa_rmin   = 20.e-7_f ! soa minimum radius (cm)
    real(kind=f), parameter            :: soa_vmrat  = 2.49_f   ! soa volume ratio
    complex(kind=f)                    :: refidx(NWAVE)        ! refractice indices of particle

    integer                            :: LUNOPRT               ! logical unit number for output
    logical                            :: do_print              ! do print output?
    real(kind=f)                       :: soot_rmon     = 30.e-7_f  ! soot monomer radius (cm)
    real(kind=f)                       :: soot_df(NBIN) = 2.2_f ! soot fractal dimension
!    real(kind=f)                       :: soot_falpha   = 1._f    ! soot fractal packing coefficient
    real(kind=f)                       :: soot_falpha   = 1.3_f    ! soot fractal packing coefficient

    integer                            :: i
    integer                            :: j
    integer                            :: irgn
    real(kind=f)                       :: wave(NWAVE)           ! CAM band wavelength centers (cm)
    integer                            :: fid
    integer                            :: wave_did
    integer                            :: wave_vid
    integer                            :: wtpct_did
    integer                            :: wtpct_vid
    integer                            :: real_vid
    integer                            :: imag_vid
    character(len=256)                 :: efile                 ! sulfate refractive index file name
    real(kind=f)                       :: interp
    integer                            :: sulfate_nwave         ! number of sulfate wavelengths in file
    integer                            :: sulfate_nwtpct        ! number of sulfate weight percents in file
    real(r8), allocatable, dimension(:)   :: sulfate_wave       ! sulfate wavelengths
    real(r8), allocatable, dimension(:)   :: sulfate_wtpct      ! sulfate weight percents
    real(r8), allocatable, dimension(:,:) :: sulfate_real       ! sulfate, real part of m
    real(r8), allocatable, dimension(:,:) :: sulfate_imag       ! sulfate, imag part of m
    integer                            :: astat              ! allocate status
    real(kind=f)                       :: wtdiff
    integer                            :: iwtpct


    ! Default return code.
    rc = RC_OK

    ! Determine how many emission regions are defined.
    nRegions = 0
    do irgn = 1, maxRegions
      if (carma_emis_rgnMinLat(irgn) .ne. carma_emis_rgnMaxLat(irgn)) then
        nRegions = nRegions + 1
      end if
    end do
    
    ! Report model specific namelist configuration parameters.
    if (masterproc) then
      call CARMA_Get(carma, rc, do_print=do_print, LUNOPRT=LUNOPRT, wave=wave)
      if (rc < 0) call endrun("CARMA_InitializeModel: CARMA_Get failed.")
    
      if (do_print) write(LUNOPRT,*) ''
      if (do_print) write(LUNOPRT,*) 'CARMA ', trim(carma_model), ' specific settings :'
      if (do_print) write(LUNOPRT,*) '  carma_emis_startdate      = ', carma_emis_startdate
      if (do_print) write(LUNOPRT,*) '  carma_emis_starttime      = ', carma_emis_starttime
      if (do_print) write(LUNOPRT,*) '  carma_emis_stopdate       = ', carma_emis_stopdate
      if (do_print) write(LUNOPRT,*) '  carma_emis_stoptime       = ', carma_emis_stoptime
      if (do_print) write(LUNOPRT,*) '  carma_emis_ctrlat         = ', carma_emis_ctrlat
      if (do_print) write(LUNOPRT,*) '  carma_emis_ctrlon         = ', carma_emis_ctrlon
      if (do_print) write(LUNOPRT,*) '  carma_emis_soot           = ', carma_emis_soot, ' (kg)'
      if (do_print) write(LUNOPRT,*) '  carma_emis_soot_radius    = ', carma_emis_soot_radius
      if (do_print) write(LUNOPRT,*) '  carma_emis_fire_trop_frac = ', carma_emis_fire_trop_frac
      if (do_print) write(LUNOPRT,*) '  carma_emis_fire_land_only = ', carma_emis_fire_land_only
      if (do_print) write(LUNOPRT,*) '  carma_emis_fracpuresoa    = ', carma_emis_fracpuresoa
      if (do_print) write(LUNOPRT,*) '  carma_emis_fracsoot       = ', carma_emis_fracsoot
      if (do_print) write(LUNOPRT,*) '  carma_fractal_soot        = ', carma_fractal_soot
      if (do_print) write(LUNOPRT,*) '  carma_msulfate_file       = ', carma_msulfate_file
      if (do_print) write(LUNOPRT,*) '  carma_gamma_OH            = ', carma_gamma_OH
      if (do_print) write(LUNOPRT,*) '  carma_gamma_O3            = ', carma_gamma_O3

      if (do_print) then
        do irgn = 1, nRegions
          write(LUNOPRT,*) ''
          write(LUNOPRT,*) '  region                    = ', irgn
          write(LUNOPRT,*) '    carma_emis_rgnFraction    = ', carma_emis_rgnFraction(irgn)
          write(LUNOPRT,*) '    carma_emis_rgnMinLat      = ', carma_emis_rgnMinLat(irgn)
          write(LUNOPRT,*) '    carma_emis_rgnMaxLat      = ', carma_emis_rgnMaxLat(irgn)
          write(LUNOPRT,*) '    carma_emis_rgnMinLon      = ', carma_emis_rgnMinLon(irgn)
          write(LUNOPRT,*) '    carma_emis_rgnMaxLon      = ', carma_emis_rgnMaxLon(irgn)
          write(LUNOPRT,*) '    carma_emis_rgnMinP        = ', carma_emis_rgnMinP(irgn)
          write(LUNOPRT,*) '    carma_emis_rgnMaxP        = ', carma_emis_rgnMaxP(irgn)
          write(LUNOPRT,*) ''
        end do
      end if
    end if

    ! Define the Groups
    !
    ! NOTE: If NWAVE > 0 then the group should have refractive indices defined.
    !
    ! NOTE: For CAM, the optional do_wetdep and do_drydep flags should be
    ! defined. If wetdep is defined, then the optional solubility factor
    ! should also be defined.

    ! Use the same refractive index at all wavelengths. This value is typical of soot and
    ! is recommended by Toon et al. 2012.
    !
    ! NOTE: Use recommendation from Bond instead.
!    refidx(:) = (1.8_f, 0.67_f)
    refidx(:) = (1.95_f, 0.79_f)

    ! Treat this as a sulfate sphere with fixed 2% composition of soot.
!      RHO_SULFATE   = 1.55_f   ! From Yue et al, 1994 for sulfate near the tropopause.
    RHO_SULFATE   = 1.4_f     ! From Hallquist et al, 2009 for organics.
    RHO_SOA       = 1.4_f     ! From Hallquist et al, 2009 for organics.
    RHO_CARBON    = 1.8_f     ! Pure BC      
    WTPCT_SULFATE = 75._f

    ! Read in optical properties for sulfate as a function of wavelength and weight
    ! percent. These are from Palmer.
    !
    ! For simplicity, use the 75% weight percent value. Could interpolate both in
    ! wavelength and weight percent.
    if (masterproc) then 
  
      ! Open the netcdf file (read only)
      call getfil(carma_msulfate_file, efile, fid)
      if (do_print) write(LUNOPRT,*) 'carma_init(): Reading sulfate refractive indexes from ', efile

      call wrap_open(efile, 0, fid)

      ! Alocate the table arrays
      call wrap_inq_dimid(fid, "wvlen", wave_did)
      call wrap_inq_dimlen(fid, wave_did, sulfate_nwave)
      call wrap_inq_dimid(fid, "wtpct", wtpct_did)
      call wrap_inq_dimlen(fid, wtpct_did, sulfate_nwtpct)

      allocate(sulfate_wave(sulfate_nwave))
      allocate(sulfate_wtpct(sulfate_nwtpct))
      allocate(sulfate_real(sulfate_nwtpct, sulfate_nwave))
      allocate(sulfate_imag(sulfate_nwtpct, sulfate_nwave))

      ! Read in the tables.
      call wrap_inq_varid(fid, 'wvlen', wave_vid)
      call wrap_get_var_realx(fid, wave_vid, sulfate_wave)
      sulfate_wave = sulfate_wave * 1e-4_f          ! um -> cm

      call wrap_inq_varid(fid, 'wtpct', wtpct_vid)
      call wrap_get_var_realx(fid, wtpct_vid, sulfate_wtpct)

      call wrap_inq_varid(fid, 'm_r', real_vid)
      astat = nf90_get_var(fid, real_vid, sulfate_real)
      if (astat /= NF90_NOERR) call endrun('CARMA_DefineModel::nf90_get_var failed.')
!        call wrap_get_var_realx(fid, real_vid, sulfate_real)

      call wrap_inq_varid(fid, 'm_i', imag_vid)
      astat = nf90_get_var(fid, imag_vid, sulfate_imag)
      if (astat /= NF90_NOERR) call endrun('CARMA_DefineModel::nf90_get_var failed.')
!        call wrap_get_var_realx(fid, imag_vid, sulfate_imag)

      ! Close the file.
      call wrap_close(fid)
      
      ! Find the 75% wt pct values
      wtdiff = abs(75._f - sulfate_wtpct(1))
      iwtpct = 1

      do i = 2, sulfate_nwtpct
        if (abs(WTPCT_SULFATE - sulfate_wtpct(i)) .lt. wtdiff) then
          iwtpct = i
          wtdiff = abs(WTPCT_SULFATE - sulfate_wtpct(i))
        end if
      end do 
      
      ! Interpolate the values.
      if (do_print) write(LUNOPRT,*) 'wvlen(um)    m_sulfate'

      do i = 1, NWAVE
        do j = 1, sulfate_nwave
          if (wave(i) >= sulfate_wave(j)) then
            if ((j > 1) .and. (wave(i) /= sulfate_wave(j))) then
              interp = (wave(i) - sulfate_wave(j-1)) / (sulfate_wave(j) - sulfate_wave(j-1))
              carma_refidx_sulfate(i) = cmplx( &
                sulfate_real(iwtpct, j-1) + interp*(sulfate_real(iwtpct, j) - sulfate_real(iwtpct, j-1)), &
                sulfate_imag(iwtpct, j-1) + interp*(sulfate_imag(iwtpct, j) - sulfate_imag(iwtpct, j-1)))
            else
              carma_refidx_sulfate(i) = cmplx(sulfate_real(iwtpct, j), sulfate_imag(iwtpct, j))
            endif
        
            exit
          else if (j == sulfate_nwave) then
            carma_refidx_sulfate(i) = cmplx(sulfate_real(iwtpct, j), sulfate_imag(iwtpct, j))
          end if
        end do

        if (do_print) write(LUNOPRT,*) wave(i)*1e4_f, carma_refidx_sulfate(i)
      end do
    end if
    
    ! NOTE: Optical properties used for MSTM did not use this lookup table, and
    ! had fixed values for the refactrive indices, but they were different for
    ! longwave and shortwave.
    !  Index of refraction for soot
    !    mr_soot  = 1.95
    !    mi_soot  = 0.79
    !    rho_soot = 1.8e3
    !
    !  Index of refraction for organics
    !    mr_organics  = 1.4
    !    mi_organics  = 0.0
    !    mrlw_organics  = 1.4
    !    milw_organics  = 1.0
    !    rho_organics = 1.4e3
    carma_refidx_sulfate(:nlwbands) = (1.4_r8, 1.0_r8)
    carma_refidx_sulfate(nswbands:) = (1.4_r8, 0.0_r8)

#if ( defined SPMD )
    call mpibcast(carma_refidx_sulfate,  NWAVE, mpic16, 0, mpicom)
#endif

    
    if (carma_fractal_soot) then

      RHO_SOOT     = RHO_CARBON     ! Density of black carbon

      ! This matches the df profile used by Wolf and Toon [2010].
!      soot_df(:) = (/ 3.0000_f, 3.0000_f, 1.5033_f, 1.5082_f, 1.5494_f, 1.6168_f, 1.7589_f, &
!                      1.9957_f, 2.2519_f, 2.3840_f, 2.4000_f, 2.4000_f, 2.4000_f, 2.4000_f, &
!                      2.4000_f, 2.4000_f, 2.4000_f, 2.4000_f, 2.4000_f, 2.4000_f, 2.4000_f /)

      call CARMAGROUP_Create(carma, I_GRP_SOOT, "Soot", soot_rmin, soot_vmrat, I_SPHERE, 1._f, .false., &
                             rc, do_wetdep=.true., do_drydep=.true., solfac=0.1_f, &
                             scavcoef=0.1_f, shortname="CRSOOT", refidx=refidx, do_mie=.true., &
                             is_fractal=.true., rmon=soot_rmon, df=soot_df, falpha=soot_falpha, &
                             imiertn=I_MIERTN_BOTET1997)
    else
           
      RHO_SOOT     = 1.0_f     ! Density of spherical BC partical

      call CARMAGROUP_Create(carma, I_GRP_SOOT, "Soot", soot_rmin, soot_vmrat, I_SPHERE, 1._f, .false., &
                             rc, do_wetdep=.true., do_drydep=.true., solfac=0.1_f, &
                             scavcoef=0.1_f, shortname="CRSOOT", refidx=refidx, &
                             do_mie=.true.)
    end if
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddGroup failed.')

#if (defined USE_SOA)
    call CARMAGROUP_Create(carma, I_GRP_SOA, "SOA", soa_rmin, soa_vmrat, I_SPHERE, 1._f, .false., &
                           rc, do_wetdep=.true., do_drydep=.true., solfac=0.1_f, &
                           scavcoef=0.1_f, shortname="CRSOA", refidx=carma_refidx_sulfate, &
                           do_mie=.true.)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddGroup failed.')
#endif

    if (carma_fractal_soot) then

      ! Assume the initial soot fraction is the fraction specified for emission of the mixed
      ! particles.
      !
      ! NOTE: Use optics from a lookup table built by using MSTM or other optics code that
      ! can handle complicated fractal shapes
      call CARMAGROUP_Create(carma, I_GRP_MIX, "Mixed", soa_rmin, soa_vmrat, I_SPHERE, 1._f, .false., &
                             rc, do_wetdep=.true., do_drydep=.true., solfac=0.1_f, &
                             scavcoef=0.1_f, shortname="CRMIX", refidx=carma_refidx_sulfate, &
                             fraccore=carma_emis_fracsoot, rhopart=RHO_SOA, rhocore=RHO_CARBON, &
                             refidx_core=refidx, do_mie=.false., is_mixed=.true., &
                             is_fractal=.true., rmon=soot_rmon, df=soot_df, falpha=soot_falpha )
    else
    
      ! Assume the initial soot fraction is the fraction specified for emission of the mixed
      ! particles.
      !
      ! NOTE: This will generate optics for core shell, but we will need to change that for
      ! fractal and via a lookup table.
      call CARMAGROUP_Create(carma, I_GRP_MIX, "Mixed", soa_rmin, soa_vmrat, I_SPHERE, 1._f, .false., &
                             rc, do_wetdep=.true., do_drydep=.true., solfac=0.1_f, &
                             scavcoef=0.1_f, shortname="CRMIX", refidx=carma_refidx_sulfate, &
                             fraccore=carma_emis_fracsoot, rhopart=RHO_SOA, rhocore=RHO_CARBON, &
                             refidx_core=refidx, do_mie=.true., is_mixed=.true.)
    end if

    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddGroup failed.')
   
    ! Define the Elements
    !
    ! NOTE: For CAM, the optional shortname needs to be provided for the group. These names
    ! should be 6 characters or less and without spaces.
    call CARMAELEMENT_Create(carma, I_ELEM_SOOT, I_GRP_SOOT, "Pure Soot", RHO_SOOT, I_INVOLATILE, I_SOOT, rc, shortname="CRSOOT")
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddElement failed.')

#if (defined USE_SOA)
    call CARMAELEMENT_Create(carma, I_ELEM_SOA, I_GRP_SOA, "Pure SOA", RHO_SOA, I_VOLATILE, I_SOA, rc, shortname="CRSOA")
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddElement failed.')
#endif
    call CARMAELEMENT_Create(carma, I_ELEM_MIX, I_GRP_MIX, "Mixed Sulfate", RHO_SOA, I_VOLATILE, I_SOA, rc, shortname="CRMIX")
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddElement failed.')

    call CARMAELEMENT_Create(carma, I_ELEM_CRBC, I_GRP_MIX, "Soot Core", RHO_CARBON, I_COREMASS, I_SOOT, rc, shortname="CRBCCR")
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddElement failed.')

    ! Define the Solutes

    
    ! Define the Gases
    !
    ! NOTE: Gases are defined just for emissions. They don't currently interact with the
    ! particles.
    
    ! NOTE: We are only using these gases for oxidation of organics.
    call CARMAGAS_Create(carma, I_GAS_O3, "Ozone", WTMOL_O3, &
         I_VAPRTN_NONE, I_GCOMP_O3, rc, shortname="O3")
    if (rc < RC_OK) call endrun('CARMA_DefineModel::CARMAGAS_Create failed.')

    call CARMAGAS_Create(carma, I_GAS_OH, "Hydroxyl", WTMOL_OH, &
         I_VAPRTN_NONE, I_GCOMP_OH, rc, shortname="OH")
    if (rc < RC_OK) call endrun('CARMA_DefineModel::CARMAGAS_Create failed.')

    
    ! Define the Processes
    call CARMA_AddCoagulation(carma, I_GRP_SOOT, I_GRP_SOOT, I_GRP_SOOT, I_COLLEC_DATA, rc)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')

#if (defined USE_SOA)
    call CARMA_AddCoagulation(carma, I_GRP_SOA, I_GRP_SOA, I_GRP_SOA, I_COLLEC_DATA, rc)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')

    call CARMA_AddCoagulation(carma, I_GRP_SOOT, I_GRP_SOA, I_GRP_MIX, I_COLLEC_DATA, rc)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')
#endif

    call CARMA_AddCoagulation(carma, I_GRP_MIX, I_GRP_MIX, I_GRP_MIX, I_COLLEC_DATA, rc)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')

    call CARMA_AddCoagulation(carma, I_GRP_SOOT, I_GRP_MIX, I_GRP_MIX, I_COLLEC_DATA, rc)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')

#if (defined USE_SOA)
    call CARMA_AddCoagulation(carma, I_GRP_SOA, I_GRP_MIX, I_GRP_MIX, I_COLLEC_DATA, rc)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')

    
    call CARMA_AddOxidation(carma, I_ELEM_SOA, I_GAS_O3, carma_gamma_O3, OMOC*WTMOL_C, rc)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')

    call CARMA_AddOxidation(carma, I_ELEM_SOA, I_GAS_OH, carma_gamma_OH, OMOC*WTMOL_C, rc)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')
#endif

    call CARMA_AddOxidation(carma, I_ELEM_MIX, I_GAS_O3, carma_gamma_O3, OMOC*WTMOL_C, rc, I_ELEM_SOOT)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')

    call CARMA_AddOxidation(carma, I_ELEM_MIX, I_GAS_OH, carma_gamma_OH, OMOC*WTMOL_C, rc, I_ELEM_SOOT)
    if (rc < 0) call endrun('CARMA_DefineModel::CARMA_AddCoagulation failed.')
    
    return
  end subroutine CARMA_DefineModel


  !! Defines all the CARMA components (groups, elements, solutes and gases) and process
  !! (coagulation, growth, nucleation) that will be part of the microphysical model.
  !!
  !!  @version May-2009 
  !!  @author  Chuck Bardeen 
  !!
  !!  @see CARMASTATE_SetDetrain
  subroutine CARMA_Detrain(carma, cstate, cam_in, dlf, state, icol, dt, rc, rliq, prec_str, snow_str, &
      tnd_qsnow, tnd_nsnow)
    use camsrfexch,         only: cam_in_t
    use physconst,          only: latice, latvap, cpair

    implicit none
    
    type(carma_type), intent(in)         :: carma            !! the carma object
    type(carmastate_type), intent(inout) :: cstate           !! the carma state object
    type(cam_in_t),  intent(in)          :: cam_in           !! surface input
    real(r8), intent(in)                 :: dlf(pcols, pver) !! Detraining cld H20 from convection (kg/kg/s)
    type(physics_state), intent(in)      :: state            !! physics state variables
    integer, intent(in)                  :: icol             !! column index
    real(r8), intent(in)                 :: dt               !! time step (s)
    integer, intent(out)                 :: rc               !! return code, negative indicates failure
    real(r8), intent(inout), optional    :: rliq(pcols)      !! vertical integral of liquid not yet in q(ixcldliq)
    real(r8), intent(inout), optional    :: prec_str(pcols)  !! [Total] sfc flux of precip from stratiform (m/s) 
    real(r8), intent(inout), optional    :: snow_str(pcols)  !! [Total] sfc flux of snow from stratiform (m/s)
    real(r8), intent(out), optional      :: tnd_qsnow(pcols,pver) !! snow mass tendency (kg/kg/s)
    real(r8), intent(out), optional      :: tnd_nsnow(pcols,pver) !! snow number tendency (#/kg/s)
    
    ! Default return code.
    rc = RC_OK
        
    return
  end subroutine CARMA_Detrain


  !! For diagnostic groups, sets up up the CARMA bins based upon the CAM state.
  !!
  !!  @version July-2009 
  !!  @author  Chuck Bardeen 
  subroutine CARMA_DiagnoseBins(carma, cstate, state, pbuf, icol, dt, rc, rliq, prec_str, snow_str)
    use time_manager,     only: is_first_step

    implicit none
    
    type(carma_type), intent(in)          :: carma        !! the carma object
    type(carmastate_type), intent(inout)  :: cstate       !! the carma state object
    type(physics_state), intent(in)       :: state        !! physics state variables
    type(physics_buffer_desc), pointer    :: pbuf(:)      !! physics buffer
    integer, intent(in)                   :: icol         !! column index
    real(r8), intent(in)                  :: dt           !! time step
    integer, intent(out)                  :: rc           !! return code, negative indicates failure
    real(r8), intent(in), optional        :: rliq(pcols)      !! vertical integral of liquid not yet in q(ixcldliq)
    real(r8), intent(inout), optional     :: prec_str(pcols)  !! [Total] sfc flux of precip from stratiform (m/s) 
    real(r8), intent(inout), optional     :: snow_str(pcols)  !! [Total] sfc flux of snow from stratiform (m/s)
    
    real(r8)                             :: mmr(pver) !! elements mass mixing ratio
    integer                              :: ibin      !! bin index
    
    ! Default return code.
    rc = RC_OK
    
    ! By default, do nothing. If diagnosed groups exist, this needs to be replaced by
    ! code to determine the mass in each bin from the CAM state.
    
    return
  end subroutine CARMA_DiagnoseBins
  
  
  !! For diagnostic groups, determines the tendencies on the CAM state from the CARMA bins.
  !!
  !!  @version July-2009 
  !!  @author  Chuck Bardeen 
  subroutine CARMA_DiagnoseBulk(carma, cstate, cam_out, state, pbuf, ptend, icol, dt, rc, rliq, prec_str, snow_str, &
    prec_sed, snow_sed, tnd_qsnow, tnd_nsnow, re_ice)
    use camsrfexch,       only: cam_out_t
    use physics_buffer,   only: pbuf_get_field

    implicit none
    
    type(carma_type), intent(in)         :: carma     !! the carma object
    type(carmastate_type), intent(inout) :: cstate    !! the carma state object
    type(cam_out_t),      intent(inout)  :: cam_out   !! cam output to surface models
    type(physics_state), intent(in)      :: state     !! physics state variables
    type(physics_buffer_desc), pointer   :: pbuf(:)   !! physics buffer
    type(physics_ptend), intent(inout)   :: ptend     !! constituent tendencies
    integer, intent(in)                  :: icol      !! column index
    real(r8), intent(in)                 :: dt        !! time step
    integer, intent(out)                 :: rc        !! return code, negative indicates failure
    real(r8), intent(inout), optional    :: rliq(pcols)      !! vertical integral of liquid not yet in q(ixcldliq)
    real(r8), intent(inout), optional    :: prec_str(pcols)  !! [Total] sfc flux of precip from stratiform (m/s) 
    real(r8), intent(inout), optional    :: snow_str(pcols)  !! [Total] sfc flux of snow from stratiform (m/s)
    real(r8), intent(inout), optional    :: prec_sed(pcols)       !! total precip from cloud sedimentation (m/s)
    real(r8), intent(inout), optional    :: snow_sed(pcols)       !! snow from cloud ice sedimentation (m/s)
    real(r8), intent(inout), optional    :: tnd_qsnow(pcols,pver) !! snow mass tendency (kg/kg/s)
    real(r8), intent(inout), optional    :: tnd_nsnow(pcols,pver) !! snow number tendency (#/kg/s)
    real(r8), intent(out), optional      :: re_ice(pcols,pver)    !! ice effective radius (m)
    
    integer                              :: ielem     ! element index
    integer                              :: ibin      ! bin index
    real(r8)                             :: mmr(pver) ! mass mixing ration (kg/kg)
    real(r8)                             :: sflx      ! surface flux (kg/m2/s)

    ! Default return code.
    rc = RC_OK

    ! Add the sedimentation and dry deposition fluxes to the hydrophilic black carbon.
    !
    ! NOTE: Don't give the surface model negative values for the surface fluxes.
    ielem = I_ELEM_SOOT
    do ibin = 1, NBIN
    
      call CARMASTATE_GetBin(cstate, ielem, ibin, mmr, rc, sedimentationFlux=sflx)
      if (rc < 0) call endrun('CARMA_DiagnoseBulk::CARMA_GetBin failed.')
      
      cam_out%bcphidry(icol) = cam_out%bcphidry(icol) + max(sflx, 0._r8)
    end do
    
    return
  end subroutine CARMA_DiagnoseBulk


  !! Calculates the emissions for gases associated with the CARMA model. By default,
  !! there is no emission, but this routine can be overridden for models that wish
  !! to have a gas emission related to the aerosol emission.
  !!
  !! @author  Chuck Bardeen
  !! @version August-2016
  subroutine CARMA_EmitGas(carma, igas, icnst, dt, state, cam_in, tendency, surfaceFlux, rc)
    use shr_kind_mod,  only: r8 => shr_kind_r8
    use ppgrid,        only: pcols, pver
    use physics_types, only: physics_state
    use phys_grid,     only: get_rlon_all_p, get_rlat_all_p
    use time_manager,  only: get_curr_date, get_perp_date, get_curr_calday, &
                             is_perpetual, is_first_step
    use camsrfexch,    only: cam_in_t
    use tropopause,    only: tropopause_find
    use physconst,     only: gravit
    
    implicit none
    
    type(carma_type), intent(in)       :: carma                 !! the carma object
    integer, intent(in)                :: igas                  !! gas index
    integer, intent(in)                :: icnst                 !! consituent index
    real(r8), intent(in)               :: dt                    !! time step (s)
    type(physics_state), intent(in)    :: state                 !! physics state
    type(cam_in_t), intent(in)         :: cam_in                !! surface inputs
    real(r8), intent(out)              :: tendency(pcols, pver) !! constituent tendency (kg/kg/s)
    real(r8), intent(out)              :: surfaceFlux(pcols)    !! constituent surface flux (kg/m^2/s)
    integer, intent(out)               :: rc                    !! return code, negative indicates failure
    
    real(r8), parameter                :: mu_dust = 6.6_r8  ! width parameter, dust, tropopause (km)
    real(r8), parameter                :: mu_soot_gnd  = 1._r8  ! width parameter, soot, ground (km)
    real(r8), parameter                :: mu_soot_trop = 3._r8  ! width parameter, soot, tropopause (km)

    integer       :: tropLev(pcols)           ! tropopause level index   
    real(r8)      :: tropP(pcols)             ! tropopause pressure (Pa)  
    real(r8)      :: tropT(pcols)             ! tropopause temperature (K) 
    real(r8)      :: tropZ(pcols)             ! tropopause height (m) 

    real(r8)     :: lon(pcols)              ! longitude
    real(r8)     :: lat(pcols)              ! latitude
    integer      :: igroup                  ! group index
    integer      :: lchnk                   ! chunk identifier
    integer      :: ncol                    ! number of columns in chunk
    integer      :: icol                    ! column index
    integer      :: k                       ! vertical index
    real(r8)     :: calday                  ! current calendar day
    integer      :: currentDate             ! current date (yyyydoy)
    integer      :: yr                      ! year
    integer      :: mon                     ! month
    integer      :: day                     ! day of month
    integer      :: ncsec                   ! time of day (seconds)
    integer      :: doy                     ! day of year
    real(r8)     :: startyear               ! start year
    real(r8)     :: stopyear                ! stop year
    real(r8)     :: startdoy                ! start year
    real(r8)     :: stopdoy                 ! stop year
    integer      :: emis_time               ! length of time for emission
    real(r8)     :: vfunc(pver)             ! scaling factor to preserve total emission
    character(len=32) :: shortname          ! the shortname of the group
    real(r8)     :: zmid                    ! layer midpoint altitude (km)
    real(r8)     :: ztrop                   ! tropopause altitude (km)
    real(r8)     :: rate                    ! emission rate (kg/s/m)
    real(r8)     :: massflux                ! mass flux (kg/m3/s)
    real(r8)     :: thickness               ! layer thickness (m)
    real(r8)     :: dist                    ! great circle distance
    real(r8)     :: tendency_splash(pcols, pver) !! constituent tendency - splash (kg/kg/s)
    real(r8)     :: tendency_fire(pcols, pver)   !! constituent tendency - fire (kg/kg/s)
    real(r8)     :: tendency_impact(pcols, pver) !! constituent tendency - ballistic (kg/kg/s)
    integer      :: elapsed_dtime           ! time since start of event (sec)

    ! Default return code.
    rc = RC_OK

    ncol = state%ncol

    ! Add any surface flux here.
    surfaceFlux(:ncol) = 0.0_r8
    
    ! For emissions into the atmosphere, put the emission here.
    tendency(:ncol, :pver) = 0.0_r8
    
    return
  end subroutine CARMA_EmitGas
  

  !! Calculates the emissions for CARMA aerosol particles. By default, there is no
  !! emission, but this routine can be overridden for models that wish to have
  !! an aerosol emission.
  !!
  !! Set up an emissions routine for the nuclear war scenarios from Robock et al. 2007.
  !! The following details are more than are indicated in the paper and come from Luke
  !! Oman. For now we will hard code this, but may generalize it later.
  !!
  !!   Emissions split 55% Russia, 45% US
  !!
  !!   For US's area we used 28-56N, 122.5W-72.5W
  !!   For Russia's area we used 48N-76N, 27.5E-157.5E
  !!
  !!   150-300 hPa vertical range equal mass in each of 3 layers in ModelE
  !!
  !!   Daily Emissions in Tg for the 150 Tg case split into each timestep over the
  !!   coarse of the full day and decreasing over the course of the week
  !!     Day      Russia , US
  !!     Day 1 - 23.5, 19.2
  !!     Day 2 - 19.7, 16.1
  !!     Day 3 - 15.8, 12.8
  !!     Day 4 - 11.9, 9.6
  !!     Day 5 -  7.9, 6.4
  !!     Day 6 -  3.9, 3.2
  !!     Day 7 - 0.0, 0.0
  !!   NOTE: This ramps can be fit with the following equations
  !!
  !!   Day 1 is May 15th
  !!
  !!   These values were divided by 3 for the 50 Tg case
  !!
  !!   Emission mass split equally into each grid box for US and Russia, respectively
  !!
  !! @author  Chuck Bardeen
  !! @version Nov-2017
  subroutine CARMA_EmitParticle(carma, ielem, ibin, icnst, dt, state, cam_in, tendency, surfaceFlux, rc)
    use shr_kind_mod,  only: r8 => shr_kind_r8
    use ppgrid,        only: pcols, pver
    use physics_types, only: physics_state
    use phys_grid,     only: get_rlon_all_p, get_rlat_all_p
    use time_manager,  only: get_curr_date, get_perp_date, get_curr_calday, &
                             is_perpetual, is_first_step
    use camsrfexch,    only: cam_in_t
    use physconst,     only: gravit
    
    implicit none
    
    type(carma_type), intent(in)       :: carma                 !! the carma object
    integer, intent(in)                :: ielem                 !! element index
    integer, intent(in)                :: ibin                  !! bin index
    integer, intent(in)                :: icnst                 !! consituent index
    real(r8), intent(in)               :: dt                    !! time step (s)
    type(physics_state), intent(in)    :: state                 !! physics state
    type(cam_in_t), intent(in)         :: cam_in                !! surface inputs
    real(r8), intent(out)              :: tendency(pcols, pver) !! constituent tendency (kg/kg/s)
    real(r8), intent(out)              :: surfaceFlux(pcols)    !! constituent surface flux (kg/m^2/s)
    integer, intent(out)               :: rc                    !! return code, negative indicates failure
    
    real(r8)     :: lon(pcols)              ! longitude
    real(r8)     :: lat(pcols)              ! latitude
    integer      :: igroup                  ! group index
    integer      :: lchnk                   ! chunk identifier
    integer      :: ncol                    ! number of columns in chunk
    integer      :: icol                    ! column index
    integer      :: irgn                    ! emission region index
    integer      :: k                       ! vertical index
    real(r8)     :: calday                  ! current calendar day
    integer      :: currentDate             ! current date (yyyydoy)
    integer      :: yr                      ! year
    integer      :: mon                     ! month
    integer      :: day                     ! day of month
    integer      :: ncsec                   ! time of day (seconds)
    integer      :: doy                     ! day of year
    real(r8)     :: startyear               ! start year
    real(r8)     :: stopyear                ! stop year
    real(r8)     :: startdoy                ! start year
    real(r8)     :: stopdoy                 ! stop year
    integer      :: emis_time               ! length of time for emission
    real(r8)     :: vfunc(pver)             ! scaling factor to preserve total emission
    character(len=32) :: shortname          ! the shortname of the group
    real(r8)     :: rate                    ! emission rate (kg/s/m)
    real(r8)     :: massflux                ! mass flux (kg/m3/s)
    integer      :: elapsed_dtime           ! time since start of event (sec)
    real(r8)     :: mnlon
    real(r8)     :: mxlon
    

    ! Default return code.
    rc = RC_OK

    ! Determine the day of year.
    calday = get_curr_calday()
    if ( is_perpetual() ) then
      call get_perp_date(yr, mon, day, ncsec)
    else
      call get_curr_date(yr, mon, day, ncsec)
    end if
    doy = floor(calday)

    ! Determine the latitude and longitude of each column.
    lchnk = state%lchnk
    ncol = state%ncol
    
    lat(:ncol)  = state%lat(:ncol)
    lon(:ncol)  = state%lon(:ncol)
    
    ! Add any surface flux here.
    surfaceFlux(:ncol) = 0.0_r8
    
    ! For emissions into the atmosphere, put the emission here.
    !
    ! Use Toon et al. [2012] as the source function for soot and dust
    ! from a 1 km meteor impact.
    !
    ! For soot, it is assumed that the soot is emitted in one column
    ! containing the impact and that there are two gaussian
    ! distributions: one centered at the surface and one centered at
    ! the tropopause. The emission rate of soot is given as g/s/km and
    ! we assume that the total mass is delivered in one time step.
    !
    ! NOTE: Perhaps some of these fields should end up in the CARMA
    ! model namelist, so different experiments can be run more easily.
    tendency(:ncol, :pver) = 0.0_r8
    
    ! Determine the start and stop year and day of year from the namelist
    ! variables.
    currentDate = yr * 1000 + doy
    startyear = carma_emis_startdate / 1000
    stopyear  = carma_emis_stopdate  / 1000
    
    startdoy  = mod(carma_emis_startdate, 1000)
    stopdoy   = mod(carma_emis_stopdate, 1000)

    ! Make sure to emit for at least one timestep and in multiples of the time
    ! step length.
    ! TBD - This has a leap year problem, but works otherwise ...
    carma_emis_dtime = INT((((stopyear - startyear) * 365._f + (stopdoy - startdoy)) * 24._f * 3600._f + &
                 (carma_emis_stoptime - carma_emis_starttime)) / dt) * dt

    elapsed_dtime = INT((((yr - startyear) * 365._f + (doy - startdoy)) * 24._f * 3600._f + &
               (ncsec - carma_emis_starttime)) / dt) * dt
  
    call CARMAELEMENT_GET(carma, ielem, rc, igroup=igroup, shortname=shortname)
    if (RC < RC_ERROR) return
    
    if ((shortname == "CRMIX") .or. (shortname == "CRBCCR")) then
            
      ! For soot it is assumed to be injected during the entire time period.
      if (((currentDate > carma_emis_startdate) .or. &
           ((currentDate == carma_emis_startdate) .and. (ncsec >= carma_emis_starttime))) .and. &
          ((currentDate < carma_emis_stopdate) .or. &
           ((currentDate == carma_emis_stopdate) .and. (ncsec < carma_emis_stoptime)))) then

        ! Loop over all of the columns.
        do icol = 1, ncol

          ! Check each region. Regions should not overlap.
          do irgn = 1, nRegions
          
            ! grid lons are 0-360, but specification can be -180 to +180, so convert lons
            mnlon =  carma_emis_rgnMinLon(irgn)
            if (mnlon .lt. 0._r8) mnlon = 360._r8 + mnlon
            mnlon = mnlon*DEG2RAD

            mxlon =  carma_emis_rgnMaxLon(irgn)
            if (mxlon .lt. 0._r8) mxlon = 360._r8 + mxlon
            mxlon = mxlon*DEG2RAD
            
            ! Determine if this column is in the range of the regions.
            if ((lat(icol) .ge. carma_emis_rgnMinLat(irgn)*DEG2RAD) .and. (lat(icol) .le. carma_emis_rgnMaxLat(irgn)*DEG2RAD) .and. &
                (lon(icol) .ge. mnlon) .and. (lon(icol) .le. mxlon)) then
              
              ! In the vertical, split the mass evenly between levels, so scale mixing
              ! ratio by 1/density
              vfunc(:) = 0._r8
              
              do k = 1, pver
                ! state is in Pa, and namelist is in hPa
                if ((state%pmid(icol, k) .ge. carma_emis_rgnMinP(irgn) * 100._r8) .and. &
                    (state%pmid(icol, k) .le. carma_emis_rgnMaxP(irgn) * 100._r8)) then
                  vfunc(k) = 1._r8 / state%pdel(icol, k)
                end if
             
                ! The rate is a combination of the overall soot, the fraction of soot in
                ! this region, the temporal scaling of the soot, and the bin factor.
!                rate = carma_emis_soot * &
!                       carma_emis_rgnFraction(irgn) * &
!                       2._r8 * max(0._r8, (1._r8 - elapsed_dtime / carma_emis_dtime)) * &
!                       carma_sootbinfactor(ibin)
                rate = carma_emis_soot * &
                       carma_emis_rgnFraction(irgn) * &
                       2._r8 * max(0._r8, (1._r8 - (2._r8 * elapsed_dtime + dt) / (2._r8 * carma_emis_dtime))) * &
                       carma_sootbinfactor(ibin)

                ! Calculate a rate by dividing by total emission time.
                rate = rate  * vfunc(k) / carma_emis_dtime
                
                ! Scale for the fraction of the total surface area that is emitting and
                ! convert to kg/m2/s
                massflux = rate / carma_emis_rgnArea(irgn)
              
                ! If only emitting over land, then scale by land fraction.
                if (carma_emis_fire_land_only) then
                  massflux = massflux * cam_in.landfrac(icol)
                end if
                
                ! Since total emission assumes all soot, then scale up the total mass
                ! according to the soot fraction, but the core mass will be the same.
                if (shortname == "CRMIX") then
                  massflux = (1._r8 - carma_emis_fracpuresoa) * massflux / carma_emis_fracsoot
                end if
              
                ! Convert the mass flux to a tendency on the mass mixing ratio.
                tendency(icol, k) = massflux / (state%pdel(icol, k) / gravit)
              end do
              
              ! Now normalize in the vertical to preserve the total mass.
              tendency(icol, :) = tendency(icol, :) / sum(vfunc(:))
            end if
          end do
        end do
      end if
    end if


    if (shortname == "CRSOA") then
            
      ! For soot it is assumed to be injected during the entire time period.
      if (((currentDate > carma_emis_startdate) .or. &
           ((currentDate == carma_emis_startdate) .and. (ncsec >= carma_emis_starttime))) .and. &
          ((currentDate < carma_emis_stopdate) .or. &
           ((currentDate == carma_emis_stopdate) .and. (ncsec < carma_emis_stoptime)))) then

        ! Loop over all of the columns.
        do icol = 1, ncol

          ! Check each region. Regions should not overlap.
          do irgn = 1, nRegions
          
            ! grid lons are 0-360, but specification can be -180 to +180, so convert lons
            mnlon =  carma_emis_rgnMinLon(irgn)
            if (mnlon .lt. 0._r8) mnlon = 360._r8 + mnlon
            mnlon = mnlon*DEG2RAD

            mxlon =  carma_emis_rgnMaxLon(irgn)
            if (mxlon .lt. 0._r8) mxlon = 360._r8 + mxlon
            mxlon = mxlon*DEG2RAD
            
            ! Determine if this column is in the range of the regions.
            if ((lat(icol) .ge. carma_emis_rgnMinLat(irgn)*DEG2RAD) .and. (lat(icol) .le. carma_emis_rgnMaxLat(irgn)*DEG2RAD) .and. &
                (lon(icol) .ge. mnlon) .and. (lon(icol) .le. mxlon)) then
              
              ! In the vertical, split the mass evenly between levels, so scale mixing
              ! ratio by 1/density
              vfunc(:) = 0._r8
              
              do k = 1, pver
                ! state is in Pa, and namelist is in hPa
                !
                ! NOTE, if namelist is negative, then is levels above the tropopause.
                if ((state%pmid(icol, k) .ge. carma_emis_rgnMinP(irgn) * 100._r8) .and. &
                    (state%pmid(icol, k) .le. carma_emis_rgnMaxP(irgn) * 100._r8)) then
                  vfunc(k) = 1._r8 / state%pdel(icol, k)
                end if
 
 
                ! The rate is a combination of the overall soot, the fraction of soot in
                ! this region, the temporal scaling of the soot, and the bin factor.
!                rate = carma_emis_soot * &
!                       carma_emis_rgnFraction(irgn) * &
!                       2._r8 * max(0._r8, (1._r8 - elapsed_dtime / carma_emis_dtime)) * &
!                       carma_sootbinfactor(ibin)
                rate = carma_emis_soot * &
                       carma_emis_rgnFraction(irgn) * &
                       2._r8 * max(0._r8, (1._r8 - (2._r8 * elapsed_dtime + dt) / (2._r8 * carma_emis_dtime))) * &
                       carma_soabinfactor(ibin)

                ! Calculate a rate by dividing by total emission time.
                rate = rate  * vfunc(k) / carma_emis_dtime
                
                ! Scale for the fraction of the total surface area that is emitting and
                ! convert to kg/m2/s
                massflux = rate / carma_emis_rgnArea(irgn)
              
                ! If only emitting over land, then scale by land fraction.
                if (carma_emis_fire_land_only) then
                  massflux = massflux * cam_in.landfrac(icol)
                end if
              
                ! Since total emission assumes all soot, then scale up the total mass
                ! according to the soot fraction, but the core mass will be the same.
                massflux = carma_emis_fracpuresoa * massflux / carma_emis_fracsoot
                
                ! Convert the mass flux to a tendency on the mass mixing ratio.
                tendency(icol, k) = massflux / (state%pdel(icol, k) / gravit)
              end do
              
              ! Now normalize in the vertical to preserve the total mass.
              tendency(icol, :) = tendency(icol, :) / sum(vfunc(:))
            end if
          end do
        end do
      end if
    end if
    
    return
  end subroutine CARMA_EmitParticle


  !! Allows the model to perform its own initialization in addition to what is done
  !! by default in CARMA_init.
  !!
  !! NOTE: If CARMA constituents appear in the initial condition file, then those
  !! values will override anything set here.
  !!
  !! @author  Chuck Bardeen
  !! @version May-2009
  subroutine CARMA_InitializeModel(carma, lq_carma, rc)
    use constituents, only: pcnst
    use dyn_grid, only: get_horiz_grid_dim_d, get_horiz_grid_d
    use time_manager, only: is_first_step

    implicit none
    
    type(carma_type), intent(in)       :: carma                 !! the carma object
    logical, intent(inout)             :: lq_carma(pcnst)       !! flags to indicate whether the constituent
                                                                !! could have a CARMA tendency
    integer, intent(out)               :: rc                    !! return code, negative indicates failure
    
    ! NOTE: The dust distribution has not been specified yet, but it should be different
    ! from the soot.
!    real(kind=f), parameter            :: rm_soot    = 0.11_f     ! soot mean radius (um)
!    real(kind=f), parameter            :: sigma_soot = 1.6_f      ! soot variance
!    real(kind=f), parameter            :: rm_soot    = 0.136_f    ! soot mean radius (um)
!    real(kind=f), parameter            :: sigma_soot = 1.32_f     ! soot variance
    real(kind=f), parameter            :: rm_soot    = 0.100_f    ! soot mean radius (um)
    real(kind=f), parameter            :: sigma_soot = 1.32_f     ! soot variance
    real(kind=f), parameter            :: rm_soa     = 0.112_f    ! soa mean radius (um)
    real(kind=f), parameter            :: sigma_soa  = 1.33_f     ! soa variance

    integer                            :: i
    integer                            :: irgn
    integer                            :: hdim1_d
    integer                            :: hdim2_d
    integer                            :: ngcols
    real(kind=f)                       :: dist                  ! great circle distance
    real(kind=f)                       :: r(NBIN)
    real(kind=f)                       :: dr(NBIN)
    real(kind=f)                       :: rmass(NBIN)
    real(kind=f)                       :: dM(NBIN)
    real(kind=f), allocatable          :: lat(:)
    real(kind=f), allocatable          :: lon(:)
    real(kind=f), allocatable          :: colarea(:)
    real(kind=f), allocatable          :: landfrac(:)
    character(len=32)                  :: shortname             ! the shortname of the group
    real(r8)                           :: mnlon
    real(r8)                           :: mxlon
    
    integer                            :: LUNOPRT               ! logical unit number for output
    logical                            :: do_print              ! do print output?

  1 format(i3,5x,e10.3) 

    ! Default return code.
    rc = RC_OK
    
    ! Determine the weight of mass in each soot bin based upon the size distribution specified
    ! in Toon et al. [2012], for soot.
    call CARMAGROUP_GET(carma, I_GRP_MIX, rc, shortname=shortname, r=r, dr=dr, rmass=rmass)
    if (RC < RC_ERROR) return
    
    dM(:) = rmass(:) * &
         exp(-(log(r(:) * 1e4_f / rm_soot) ** 2) / (2._f * (log(sigma_soot) ** 2))) / &
         log(sigma_soot) * (dr(:) / r(:))
    carma_sootbinfactor(:)  = dM / sum(dM)

#if (defined USE_SOA)    
    ! Determine the weight of mass in each soa bin based upon the size distribution specified
    ! in Toon et al. [2012], for soot.
    call CARMAGROUP_GET(carma, I_GRP_SOA, rc, shortname=shortname, r=r, dr=dr, rmass=rmass)
    if (RC < RC_ERROR) return
    
    dM(:) = rmass(:) * &
         exp(-(log(r(:) * 1e4_f / rm_soa) ** 2) / (2._f * (log(sigma_soa) ** 2))) / &
         log(sigma_soot) * (dr(:) / r(:))
    carma_soabinfactor(:)  = dM / sum(dM)
#endif

    ! Determine the total area in which debris will be emitted. This is used to scale
    ! the emission per column, based upon the fraction of surface area. This assumes a
    ! regular physics grid.
    call get_horiz_grid_dim_d(hdim1_d, hdim2_d)
  
    ngcols = hdim1_d*hdim2_d
  
    allocate(lat(ngcols))
    allocate(lon(ngcols))
    allocate(colarea(ngcols))
  
    call get_horiz_grid_d(ngcols, clat_d_out=lat, clon_d_out=lon, area_d_out=colarea)

    ! If only doing fires on land, then get landfrac to the global column list.
    !
    ! NOTE: LANDFRAC must be in the ic file, and the IC is only available on an
    ! initial run. Need to put these results into the restate file for the
    ! general case. This will work for now if emissions are completed in the
    ! initial run.
    if (carma_emis_fire_land_only) then
      allocate(landfrac(ngcols))
    
      if (is_first_step()) then      
        call carma_getLANDFRAC(ngcols, lat, lon, landfrac)
      else
        landfrac(:) = 0._f
      end if
    end if
  
    ! rad2 -> m2
    colarea = colarea * REARTH * REARTH / 1e4

    ! Include grid boxes that are within a certain radius of the impact center.
    carma_emis_soot_area = 0._f
    carma_emis_rgnArea(:) = 0._f
  
    do i = 1, ngcols

      ! Calculate the great circle distance (in km).
      if (carma_emis_soot_radius .gt. 0._r8) then
        dist = REARTH / 1e5_f * &
               abs(acos(sin(lat(i))*sin(carma_emis_ctrlat*DEG2RAD) + &
                    cos(lat(i))*cos(carma_emis_ctrlat*DEG2RAD)*cos(lon(i)-(carma_emis_ctrlon*DEG2RAD))))
                  
        if (dist <= carma_emis_soot_radius) then
          if (carma_emis_fire_land_only) then
            carma_emis_soot_area = carma_emis_soot_area + colarea(i) * landfrac(i)
          else 
            carma_emis_soot_area = carma_emis_soot_area + colarea(i)
          end if
        end if
      end if

      ! Calculate the soot area in the regions.
      do irgn = 1, nRegions      

        ! grid lons are 0-360, but specification can be -180 to +180, so convert lons
        mnlon =  carma_emis_rgnMinLon(irgn)
        if (mnlon .lt. 0._r8) mnlon = 360._r8 + mnlon
        mnlon = mnlon*DEG2RAD

        mxlon =  carma_emis_rgnMaxLon(irgn)
        if (mxlon .lt. 0._r8) mxlon = 360._r8 + mxlon
        mxlon = mxlon*DEG2RAD

        if ((lat(i) .ge. carma_emis_rgnMinLat(irgn)*DEG2RAD) .and. (lat(i) .le. carma_emis_rgnMaxLat(irgn)*DEG2RAD) .and. &
            (lon(i) .ge. mnlon) .and. (lon(i) .le. mxlon)) then
          
          if (carma_emis_fire_land_only) then
            carma_emis_rgnArea(irgn) = carma_emis_rgnArea(irgn) + colarea(i) * landfrac(i)
          else 
            carma_emis_rgnArea(irgn) = carma_emis_rgnArea(irgn) + colarea(i)
          end if
        end if
      end do
    end do
  
    deallocate(lat)
    deallocate(lon)
    deallocate(colarea)
  
    if (carma_emis_fire_land_only) then
      deallocate(landfrac)
    end if
 
 
    ! Report model specific namelist configuration parameters.
    if (masterproc) then
      call CARMA_Get(carma, rc, do_print=do_print, LUNOPRT=LUNOPRT)
      if (rc < 0) call endrun("CARMA_InitializeModel: CARMA_Get failed.")
    
      
      if (do_print) then
        write(LUNOPRT,*) ''
        write(LUNOPRT,*) 'CARMA Initialization ...'
        
        write(LUNOPRT,*) ''
        write(LUNOPRT,*) 'ibin  sootfactor'

        do i = 1, NBIN
          write(LUNOPRT,1) i, carma_sootbinfactor(i)
        end do

        write(LUNOPRT,*) ''
        write(LUNOPRT,*) '  Soot area         :  ', carma_emis_soot_area / 1e6_f, ' (km^2)'
        write(LUNOPRT,*) ''

        write(LUNOPRT,*) ''
        do irgn = 1, nRegions
          write(LUNOPRT,*) '  Region area         :  ', irgn, carma_emis_rgnArea(irgn) / 1e6_f, ' (km^2)'
        end do
        write(LUNOPRT,*) ''

      end if
    end if
    
    return
  end subroutine CARMA_InitializeModel


  !! Sets the initial condition for CARMA aerosol particles. By default, there are no
  !! particles, but this routine can be overridden for models that wish to have an
  !! initial value.
  !!
  !! NOTE: If CARMA constituents appear in the initial condition file, then those
  !! values will override anything set here.
  !!
  !! @author  Chuck Bardeen
  !! @version May-2009
  subroutine CARMA_InitializeParticle(carma, ielem, ibin, q, gcid, rc)
    use shr_kind_mod,   only: r8 => shr_kind_r8
    use pmgrid,         only: plat, plev, plon

    implicit none
    
    type(carma_type), intent(in)       :: carma                 !! the carma object
    integer, intent(in)                :: ielem                 !! element index
    integer, intent(in)                :: ibin                  !! bin index
    real(r8), intent(inout)            :: q(:,:)   ! kg tracer/kg dry air (gcol, plev)
    integer, intent(in)                :: gcid(:)  ! global column id
    integer, intent(out)               :: rc                    !! return code, negative indicates failure

    ! Default return code.
    rc = RC_OK

    ! Add initial condition here.
    
    return
  end subroutine CARMA_InitializeParticle

    
  !!  Called after wet deposition has been performed. Allows the specific model to add
  !!  wet deposition of CARMA aerosols to the aerosols being communicated to the surface.
  !!
  !!  @version July-2011 
  !!  @author  Chuck Bardeen 
  subroutine CARMA_WetDeposition(carma, ielem, ibin, sflx, cam_out, state, rc)
    use camsrfexch,       only: cam_out_t

    implicit none
    
    type(carma_type), intent(in)         :: carma       !! the carma object
    integer, intent(in)                  :: ielem       !! element index
    integer, intent(in)                  :: ibin        !! bin index
    real(r8), intent(in)                 :: sflx(pcols) !! surface flux (kg/m2/s)
    type(cam_out_t), intent(inout)       :: cam_out     !! cam output to surface models
    type(physics_state), intent(in)      :: state       !! physics state variables
    integer, intent(out)                 :: rc          !! return code, negative indicates failure
    
    integer    :: icol
 
    ! Default return code.
    rc = RC_OK
    
    ! Add the wet deposition fluxes to the hydrophilic black carbon.
    !
    ! NOTE: Don't give the surface model negative values for the surface fluxes.
    if (ielem == I_ELEM_SOOT) then
      do icol = 1, state%ncol
        cam_out%bcphiwet(icol) = cam_out%bcphiwet(icol) + max(sflx(icol), 0._r8)
      end do
    end if
    
    return
  end subroutine CARMA_WetDeposition 
  
end module
