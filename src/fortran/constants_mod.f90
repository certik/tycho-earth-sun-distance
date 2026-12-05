! ─────────────────────────────────────────────────────────────────────
!  constants_mod — pure mathematical and physical constants
!
!  No modern Solar System ephemeris, planetary mass, AU, obliquity or
!  Earth-shape constants appear here. R_EARTH_KM is the unit of length
!  used only to display distances in kilometres; every distance is
!  determined in Earth radii from Tycho Brahe's notebooks alone.
! ─────────────────────────────────────────────────────────────────────
module constants_mod
  implicit none
  integer, parameter :: dp = kind(1.0d0)

  real(dp), parameter :: PI          = 3.14159265358979323846264338327950288_dp
  real(dp), parameter :: TAU         = 2.0_dp * PI
  real(dp), parameter :: DEG2RAD     = PI / 180.0_dp
  real(dp), parameter :: RAD2DEG     = 180.0_dp / PI
  real(dp), parameter :: DAY_S       = 86400.0_dp         ! seconds per day
  real(dp), parameter :: C_LIGHT_KMS = 299792.458_dp      ! speed of light (km/s), scaled by fitted aberration factor
  real(dp), parameter :: R_EARTH_KM  = 6378.137_dp        ! Earth radius (km), length unit for display
end module constants_mod
