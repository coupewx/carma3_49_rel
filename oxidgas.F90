! Include shortname defintions, so that the F77 code does not have to be modified to
! reference the CARMA structure.
#include "carma_globaer.h"

!! This routine evaluate particle loss rates due to particle heating.
!!
!! The net energy absorbed by each particle is calculatated as <qrad>, and
!! this heating rate is included in the caclulation of <dmdt> in growevapl. The
!! particle temperature perturbation realtive to atmospheric temperature <dtpart>
!! and the radiative heating of the atmosphere by particles <partheat>
!! are also calculated.
!!
!! This algorithm is based upon the model described in the appendix of
!!   Toon et al., J. Geophys. Res., 94, 11359-11380, 1989.
!!
!! This routine assumes that the following variable/tables have already been
!! set up:
!!
!!   <radint> intensity of incoming radiance (solar+ir) [erg/cm2/sr/s/cm]
!!   <wave>   wavelengths used for integration [cm]
!!   <dwave>  width of wavelength bands for integration [cm]
!!   <do_wave_emit> whether planck emission should be doen for the band
!!   <qext>   extinction [cm2]
!!   <ssa>    single scattering albedo
!!
!! @author Chuck Bardeen
!! @version Jun-2019
subroutine oxidgas(carma, cstate, iz, igroup, iepart, ibin, igas, gamma, wtmol_rxn, dmdt, rc)

  ! types
  use carma_precision_mod
  use carma_enums_mod
  use carma_constants_mod
  use carma_types_mod
  use carmastate_mod
  use carma_mod
  
  implicit none
  
    
  type(carma_type), intent(in)         :: carma   !! the carma object
  type(carmastate_type), intent(inout) :: cstate  !! the carma state object
  integer, intent(in)                  :: iz      !! vertical index
  integer, intent(in)                  :: igroup  !! group index
  integer, intent(in)                  :: iepart  !! group's concentration element index
  integer, intent(in)                  :: ibin    !! bin index
  integer, intent(in)                  :: igas    !! gas index
  real(kind=f), intent(in)             :: gamma   !! reaction probability
  real(kind=f), intent(in)             :: wtmol_rxn !! molecular weight of particle removed by oxidation
  real(kind=f), intent(out)            :: dmdt    !! particle oxidation rate (g/s)
  integer, intent(inout)               :: rc      !! return code, negative indicates failure

  ! Local declarations
  real(kind=f)                         :: S
  real(kind=f)                         :: vth
  real(kind=f)                         :: ni
  real(kind=f)                         :: Fi
  
  ! Consider oxidation of average particle at radius <rup(ibin,igroup)>.

  ! <dmdt> is oxidation rate in mass space [g/s].
  !
  ! NOTE: From Turco et al., 1989
  !   Eq. 1  :  S = 4 * pi * r^2 * np
  !   Eq. 6  :  vth = (8*kb*T*AVG / (pi * MWoxid)
  !   Eq. 20 :  Fi=S*ni*gamma*vth/4    (mol/s)
  !   assuming 1 Carbon lost per reaction, 
  !   dm/dt = -Fi * mc
  S    = 4._f * PI * rlow_wet(iz,ibin+1,igroup)**2
  vth  = sqrt((8._f * BK * t(iz) * AVG) / (PI*gwtmol(igas)))
  ni   = gc(iz,igas) / (xmet(iz) * ymet(iz) * zmet(iz)) / gwtmol(igas) * AVG
  Fi   = (S * ni * gamma * vth) / 4._f
  dmdt = - Fi * wtmol_rxn / AVG

  !  Return to caller with particle loss rates for growth and evaporation
  !  evaluated.
  return
end
