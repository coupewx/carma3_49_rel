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
  
  use spmd_utils,     only: masterproc
  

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

  integer                             :: carma_emis_nLevs        ! number of levels
  integer                             :: carma_emis_nTargets     ! number of targets
  real(r8), allocatable, dimension(:,:) :: carma_emis_tgtSmoke   ! target smoke emission (g)
  real(r8), allocatable, dimension(:) :: carma_emis_tgtSurface   ! target smoke deposition (g)
  real(r8), allocatable, dimension(:) :: carma_emis_tgtLev       ! target levels (hPa)
  real(r8), allocatable, dimension(:) :: carma_emis_tgtLat       ! target latitudes (deg)
  real(r8), allocatable, dimension(:) :: carma_emis_tgtLon       ! target longitude (deg)
  integer, allocatable, dimension(:)  :: carma_emis_tgtDate      ! target day (offset from start date)
  integer, allocatable, dimension(:)  :: carma_emis_tgtTime      ! target time of day (s)
  
  complex(kind=f)                 :: carma_refidx_sulfate(NWAVE)   !! sulfate refractive indicies

contains

  !! 1-D Interpolation
  !!
  !!  @version Jul-2018 
  !!  @author  Chuck Bardeen 
  subroutine interp1d(inN, inVal, inData, outN, outVal, outData)
    implicit none

    integer, intent(in)               :: inN
    real(kind=f), intent(in)          :: inVal(inN)
    real(kind=f), intent(in)          :: inData(inN)
    integer, intent(in)               :: outN
    real(kind=f), intent(in)          :: outVal(outN)
    real(kind=f), intent(out)         :: outData(outN)
    
    integer                           :: i, j
    integer                           :: inMIn, inMax, inIncr
    integer                           :: outMIn, outMax, outIncr

    if (inVal(1) .lt. inVal(2)) then
      inMin  = 1
      inMax  = inN
      inIncr = 1
    else
      inMin  = inN
      inMax  = 1
      inIncr = -1
    end if

    if (outVal(1) .lt. outVal(2)) then
      outMin  = 1
      outMax  = outN
      outIncr = 1
    else
      outMin  = outN
      outMax  = 1
      outIncr = -1
    end if
    
    j = inMin

    do i = outMin, outMax, outIncr
      
      ! Check for extrapolation. Set to 0.
      if (outVal(i) .lt. inVal(inMin)) then
        outData(i) = 0._r8
        cycle
      end if
      
      if (outVal(i) .gt. inVal(inMax)) then
        outData(i) = 0._r8
        cycle
      end if

      ! Check for the edges. Set to the edge.
      if (outVal(i) .eq. inVal(inMin)) then
        outData(i) = inData(inMin)
        cycle
      end if

      if (outVal(i) .eq. inVal(inMax)) then
        outData(i) = inData(inMax)
        cycle
      end if
      
      ! Interpolate in the interior
      do while ((outVal(i) .ge. inVal(j)) .and. (j .ne. inMax))
        j = j + inIncr
      end do
      
      outData(i) = inData(j-inIncr) + (inData(j) - inData(j-inIncr)) * (outVal(i) - inVal(j-inIncr)) / (inVal(j) - inVal(j-inIncr))
        
    end do
  end subroutine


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
    
    ! Report model specific namelist configuration parameters.
    if (masterproc) then
      call CARMA_Get(carma, rc, do_print=do_print, LUNOPRT=LUNOPRT, wave=wave)
      if (rc < 0) call endrun("CARMA_DefineModel: CARMA_Get failed.")
    
      if (do_print) write(LUNOPRT,*) ''
      if (do_print) write(LUNOPRT,*) 'CARMA ', trim(carma_model), ' specific settings :'
      if (do_print) write(LUNOPRT,*) '  carma_emis_startdate      = ', carma_emis_startdate
      if (do_print) write(LUNOPRT,*) '  carma_emis_fracpuresoa    = ', carma_emis_fracpuresoa
      if (do_print) write(LUNOPRT,*) '  carma_emis_fracsoot       = ', carma_emis_fracsoot
      if (do_print) write(LUNOPRT,*) '  carma_fractal_soot        = ', carma_fractal_soot
      if (do_print) write(LUNOPRT,*) '  carma_emis_file           = ', trim(carma_emis_file)
      if (do_print) write(LUNOPRT,*) '  carma_msulfate_file       = ', carma_msulfate_file
      if (do_print) write(LUNOPRT,*) '  carma_gamma_OH            = ', carma_gamma_OH
      if (do_print) write(LUNOPRT,*) '  carma_gamma_O3            = ', carma_gamma_O3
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
  !! Set up an emissions routine for the nuclear war scenarios that contain a
  !! list of emissions for specific targets. Each target is characterized by:
  !!   - date
  !!   - time
  !!   - lat
  !!   - lon
  !!   - smoke(levs)
  !! It is assumed that all the smoke for a target is emitted at one time in
  !! one grid box. This emission is not meant to be the initial smoke for the fire,
  !! but rather the resulting smoke that survives and is lofted into the upper
  !! troposphere.
  !!
  !! @author  Chuck Bardeen
  !! @version July-2018
  subroutine CARMA_EmitParticle(carma, ielem, ibin, icnst, dt, state, cam_in, tendency, surfaceFlux, rc)
    use shr_kind_mod,  only: r8 => shr_kind_r8
    use ppgrid,        only: pcols, pver
    use physics_types, only: physics_state
    use phys_grid,     only: get_rlon_all_p, get_rlat_all_p
    use time_manager,  only: get_curr_date, get_perp_date, get_curr_calday, &
                             is_perpetual, is_first_step
    use camsrfexch,    only: cam_in_t
    use physconst,     only: gravit
    use pmgrid,        only: plat, plon
    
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
    integer      :: itgt                    ! target index
    integer      :: k                       ! vertical index
    real(r8)     :: calday                  ! current calendar day
    integer      :: currentDate             ! current date (yyyydoy)
    integer      :: yr                      ! year
    integer      :: mon                     ! month
    integer      :: day                     ! day of month
    integer      :: ncsec                   ! time of day (seconds)
    integer      :: doy                     ! day of year
    real(r8)     :: startyear               ! start year
    real(r8)     :: startdoy                ! start year
    real(r8)     :: vfunc(pver)             ! scaling factor to preserve total emission
    character(len=32) :: shortname          ! the shortname of the group
    real(r8)     :: dlon
    real(r8)     :: dlat
    real(r8)     :: tlon
    real(r8)     :: colarea                 ! column area (m2)
    real(r8)     :: massflux(pver)          ! emission mass flux (kg/m2/s)
    integer      :: ienconc
    

    ! Default return code.
    rc = RC_OK
    
    ! Determine grid spacings. Assumes uniform grid.
    dlon = 360._r8 / plon * DEG2RAD
    dlat = 180._r8 / (plat-1) * DEG2RAD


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
    startdoy  = mod(carma_emis_startdate, 1000)

    call CARMAELEMENT_GET(carma, ielem, rc, igroup=igroup, shortname=shortname)
    if (RC < RC_ERROR) return
      
    if ((shortname == "CRMIX") .or. (shortname == "CRBCCR")) then
            
      ! Check to see if any of the targets should emit during this timestep
      !
      ! NOTE: carma_emis_stopdate provides a quick check to determine
      ! whether there is any need to check the target list; however, the
      ! user must make sure that the stop date is large enough to handle
      ! span of the targetlist.
      !
      ! NOTE: This logic won't work if the date wraps around the end of the year.
      if ((carma_emis_startdate .le. currentDate) .and. (carma_emis_stopdate .ge. currentDate)) then
        do itgt = 1, carma_emis_nTargets
          if (((carma_emis_startdate + carma_emis_tgtDate(itgt)) .eq. currentDate) .and. &
              ((carma_emis_tgtTime(itgt) .ge. ncsec) .and. (carma_emis_tgtTime(itgt) .lt. (ncsec + dt)))) then

            ! Loop over all of the columns.
            do icol = 1, ncol

              ! grid lons are 0-360, but specification can be -180 to +180, so convert lons
              tlon =  carma_emis_tgtLon(itgt)
              if (tlon .lt. 0._r8) tlon = 360._r8 + tlon
              tlon = tlon*DEG2RAD
            
              ! Determine if this column is in the range of the regions.
              !
              ! NOTE: May not handle the pole points.
              if (((lat(icol) + dlat/2._r8) .ge. carma_emis_tgtLat(itgt)*DEG2RAD) .and. &
                  ((lat(icol) - dlat/2._r8) .lt. carma_emis_tgtLat(itgt)*DEG2RAD) .and. &
                  ((lon(icol) + dlon/2._r8) .ge. tlon) .and. &
                  ((lon(icol) - dlon/2._r8) .lt. tlon)) then

                colarea = ((REARTH / 100._r8)**2) * abs(sin(lat(icol) - dlat/2._r8) - sin(lat(icol) + dlat/2._r8)) * dlon

                ! Add deposition of soot that rained to the surface.
!                surfaceFlux(icol) = surfaceFlux(icol) + carma_emis_tgtSurface(itgt) / 1000._r8 / colarea / dt

                ! The vertical distribution is from the target file, so interpolate
                ! from that to the model leves, and normalize this so that the
                ! vertical weights add to 1.
                call interp1d(carma_emis_nLevs, carma_emis_tgtLev(:) * 100._r8, carma_emis_tgtSmoke(:, itgt), pver, state%pmid(icol,:), vfunc(:))
                vfunc(:) = vfunc(:) / sum(vfunc(:))
              
                ! Add smoke emissions (kg/kg/s) to the smoke already emitted into this grid box
                ! from this timestep.
                massflux(:) = (sum(carma_emis_tgtSmoke(:, itgt)) / 1000._r8) * vfunc(:) / & 
                  colarea / (state%pdel(icol, :) / gravit)
                  
                ! Since target list smoke assumes all soot, then scale up the total mass
                ! according to the soot fraction, but the core mass will be the same.
                if (shortname == "CRMIX") then
                  massflux(:) = massflux(:) / carma_emis_fracsoot
                end if
                
                tendency(icol, :) = tendency(icol, :) + (massflux(:) * carma_sootbinfactor(ibin) / dt)
              end if
            end do
          end if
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
    use ioFileMod,    only: getfil
    use constituents, only: pcnst
    use wrap_nf
    use time_manager, only: is_first_step
    use mpishorthand
    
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
    integer                            :: itgt
    integer                            :: ilev
    real(kind=f)                       :: r(NBIN)
    real(kind=f)                       :: dr(NBIN)
    real(kind=f)                       :: rmass(NBIN)
    real(kind=f)                       :: dM(NBIN)
    character(len=32)                  :: shortname             ! the shortname of the group
    
    integer                            :: fid                   ! file id
    integer                            :: lev_did               ! level dimension id
    integer                            :: lev_vid               ! level variable id
    integer                            :: tgt_did               ! target dimension id
    integer                            :: tgt_vid               ! target variable id
    integer                            :: date_vid              ! date variable
    integer                            :: time_vid              ! time variable
    integer                            :: lat_vid               ! lat variable
    integer                            :: lon_vid               ! lon variable
    integer                            :: smoke_vid             ! smoke variable
    integer                            :: surface_vid           ! deposition variable
    integer                            :: start(2)
    integer                            :: count(2)
    integer                            :: tmp
    character(len=256)                 :: efile                 ! emission file name
    integer                            :: ret                   ! NetCDF return code
    
    integer                            :: LUNOPRT               ! logical unit number for output
    logical                            :: do_print              ! do print output?

  1 format(i3,5x,e10.3) 

    ! Default return code.
    rc = RC_OK
    
    call CARMA_Get(carma, rc, do_print=do_print, LUNOPRT=LUNOPRT)
    if (rc < 0) call endrun("CARMA_InitializeModel: CARMA_Get failed.")

    ! Determine the weight of mass in each bin based upon the size distribution specified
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

    ! Read in the target list.
    if (masterproc) then

      ! Open the netcdf file (read only)
      call getfil(carma_emis_file, efile, fid)
      if (do_print) write(LUNOPRT,*) 'carma_init(): Reading targets from ', efile

      call wrap_open(efile, 0, fid)

      ! Alocate the table arrays
      call wrap_inq_dimid(fid, "lev", lev_did)
      call wrap_inq_dimlen(fid, lev_did, carma_emis_nLevs)
      call wrap_inq_dimid(fid, "target", tgt_did)
      call wrap_inq_dimlen(fid, tgt_did, carma_emis_nTargets)
    endif
    
#if ( defined SPMD )
    call mpibcast(carma_emis_nLevs, 1, mpiint, 0, mpicom)
    call mpibcast(carma_emis_nTargets, 1, mpiint, 0, mpicom)
#endif


    allocate(carma_emis_tgtLev(carma_emis_nLevs))
    allocate(carma_emis_tgtLat(carma_emis_nTargets))
    allocate(carma_emis_tgtLon(carma_emis_nTargets))
    allocate(carma_emis_tgtDate(carma_emis_nTargets))
    allocate(carma_emis_tgtTime(carma_emis_nTargets))
    allocate(carma_emis_tgtSurface(carma_emis_nTargets))
    allocate(carma_emis_tgtSmoke(carma_emis_nLevs, carma_emis_nTargets))

    if (masterproc) then

      ! Read in the tables.
      call wrap_inq_varid(fid, 'date', date_vid)
      call wrap_get_var_int(fid, date_vid, carma_emis_tgtDate)

      call wrap_inq_varid(fid, 'time', time_vid)
      call wrap_get_var_int(fid, time_vid, carma_emis_tgtTime)

      call wrap_inq_varid(fid, 'lev', lev_vid)
      call wrap_get_var_realx(fid, lev_vid, carma_emis_tgtLev)

      call wrap_inq_varid(fid, 'lat', lat_vid)
      call wrap_get_var_realx(fid, lat_vid, carma_emis_tgtLat)

      call wrap_inq_varid(fid, 'lon', lon_vid)
      call wrap_get_var_realx(fid, lon_vid, carma_emis_tgtLon)

      call wrap_inq_varid(fid, 'smokeDeposition', surface_vid)
      call wrap_get_var_realx(fid, surface_vid, carma_emis_tgtSurface)

      start(1) = 1
      count(1) = carma_emis_nLevs
      start(2) = 1
      count(2) = carma_emis_nTargets
      call wrap_inq_varid(fid, 'smoke', smoke_vid)
!      call wrap_get_vara_realx(fid, smoke_vid, start, count, carma_emis_tgtSmoke)

      ret = nf90_get_var(fid, smoke_vid, carma_emis_tgtSmoke, start, count)
      if (ret/=NF90_NOERR) then
        write(LUNOPRT,*)'WRAP_GET_VARA_REALX: error reading varid =', smoke_vid
        call endrun("CARMA_InitializeModel: CARMA_Get failed.")
      end if
      
      ! Close the file.
      call wrap_close(fid)

      if (do_print) then
        write(LUNOPRT,*) 'nLevs = ', carma_emis_nLevs
        write(LUNOPRT,*) 'nTargets = ', carma_emis_nTargets
        write(LUNOPRT,*) ''
        write(LUNOPRT,*) 'target, date, time, lat, lon, deposition (g), smoke (g)'
        do itgt = 1, carma_emis_nTargets
          write(LUNOPRT,*) itgt, carma_emis_tgtDate(itgt), carma_emis_tgtTime(itgt), carma_emis_tgtLat(itgt), carma_emis_tgtLon(itgt), carma_emis_tgtSurface(itgt), sum(carma_emis_tgtSmoke(:,itgt))
        end do
      
        write(LUNOPRT,*) 'carma_init(): Total Deposition = ', sum(carma_emis_tgtSurface)
        write(LUNOPRT,*) 'carma_init(): Total Emission = ', sum(carma_emis_tgtSmoke)
        write(LUNOPRT,*) 'carma_init(): Done with emission table.'
      end if
    endif

#if ( defined SPMD )
    call mpibcast(carma_emis_tgtDate,  carma_emis_nTargets, mpiint, 0, mpicom)
    call mpibcast(carma_emis_tgtTime,  carma_emis_nTargets, mpiint, 0, mpicom)
    call mpibcast(carma_emis_tgtLev,   carma_emis_nLevs, mpir8, 0, mpicom)
    call mpibcast(carma_emis_tgtLat,   carma_emis_nTargets, mpir8, 0, mpicom)
    call mpibcast(carma_emis_tgtLon,   carma_emis_nTargets, mpir8, 0, mpicom)
    call mpibcast(carma_emis_tgtSurface, carma_emis_nTargets, mpir8, 0, mpicom)
    call mpibcast(carma_emis_tgtSmoke, carma_emis_nTargets*carma_emis_nLevs, mpir8, 0, mpicom)
#endif

 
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
