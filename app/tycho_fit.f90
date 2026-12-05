! ═══════════════════════════════════════════════════════════════════════
!  tycho_fit — Earth–Sun distance from Tycho Brahe's notebooks alone
!              (Method A: Moon–star sextant distances + all Sun readings)
!
!  Standalone N-body Sun–Earth–Moon orbit fitter using only Tycho's raw
!  observation logs (from tycho-notebooks) and his 1601.0 star catalogue.
!  No modern ephemeris, no modern star catalogue, no planetary perturbers,
!  no Earth oblateness, no ellipsoid, no modern Solar System constants.
!
!  Usage:
!    tycho_fit selftest
!    tycho_fit <obs.dat> [epoch_jd]
!
!  Environment options:
!    TYCHO_JACK=0         skip the 22-year leave-one-year-out jackknife
!    TYCHO_JACK_YEARS=... run jackknife for selected years only
!    TYCHO_PROFILE=...    override the chi^2 profile grid (M km, comma list)
!    TYCHO_SUBSET=...     override the Method A selection (default: Method A)
!    TYCHO_OUTER=N        max outer-loop fixed-point passes (default: 200)
!    TYCHO_SYNTH_X=FILE   generate noiseless synthetic sky from a BLIND line
!    TYCHO_SYNTH_AE=...   at the given a_E value(s) in M km (self-control)
! ═══════════════════════════════════════════════════════════════════════
module tycho_fit_mod
  use constants_mod
  implicit none

  ! NMON 30-day windows from JD 2300000.5 (1585-1595): a declination zero
  ! (x(96:220)), an altitude zero (x(221:345)), a zero of the Moon's
  ! distances (x(346:470)) and an excess of the distances read to the far
  ! limb (x(471:595)) of each window
  integer, parameter :: NMON = 125
  ! reference stars of the distances: an offset (east, north; arcmin) of
  ! each from the catalogue, x(596:...), "rstar" (random effects)
  integer, parameter :: NSTAR = 80, IST0 = 95 + 4*NMON
  ! "limbld": a limb read on the lit side lies outward by x(IDL0+1)
  ! (irradiation), one on the dark side falls short of the lit figure's
  ! extreme by x(IDL0+2) (fading horns and terminator), arcmin
  integer, parameter :: IDL0 = IST0 + 2*NSTAR
  integer, parameter :: NP_ORB = 14, NP_NUIS = 81 + 4*NMON + 2*NSTAR + 4, NP0 = NP_ORB + NP_NUIS
  ! years beyond the first eight (1576-1585, 1589, 1593, 1596-1598): a block of 9 each after NP0
  ! (the layout of the first NP0 parameters is unchanged)
  integer, parameter :: NYX = 15, NP = NP0 + 9*NYX
  integer, parameter :: MAXOBS = 20000
  real(dp), parameter :: LAT0_DEG = 55.0_dp + 54.0_dp/60 + 27.0_dp/3600
  ! latitude used by the predictions: LAT0_DEG + x(20) (arcmin); refraction
  ! scaled by x(19); the Moon's radius MOON_RADIUS*x(18).  Set from x at the
  ! start of predict_all.  x(18:20) are fitted only where param_on allows.
  real(dp) :: lat_deg = LAT0_DEG, ref_scale = 1.0_dp
  real(dp) :: ld_lit = 0.0_dp, ld_dark = 0.0_dp
  logical :: use_ld = .false.
  ! "limbdarkns": the dark-side shortfall separately for the north limb
  ! (x(IDL0+1)) and the south limb (x(IDL0+2)) of a declination
  logical :: use_ldns = .false.
  ! "mra": the Moon's right ascensions on the armillae (hour angles and
  ! right-ascension differences) read west of the truth by x(IDL0+3), arcmin
  logical :: use_mra = .false.
  ! whether the limb of each declination reading lies on the dark side of
  ! the Moon (set in the predictions, from the model's own Sun), and whether
  ! the last lit_sd was on the dark side; "nodarkdec" (subset) leaves out
  ! the declinations of limbs on the dark side
  logical :: decdark(MAXOBS) = .false., lsd_dark = .false.
  ! the star's angle from the Moon's line of the horns (deg) for a distance
  ! whose limb Tycho did not name, from the model's own Sun; "nohorns"
  ! (subset) leaves out those within 20 deg, where the lit limb is not
  ! defined and the limb read flips between near and far
  real(dp) :: hornang(MAXOBS) = 90.0_dp, lsd_ct = 1.0_dp
  ! "litrule": a distance to a limb Tycho did not name is to the lit limb
  ! (near if the other body lies on the sunward side, else far), as in 97 %
  ! of his named ones, not the limb that fits best
  logical :: lit_rule = .false.
  ! "staraberr": the stars of the distances get the same annual aberration
  ! (from the fitted Earth's velocity) as the Moon and the Sun; the
  ! catalogue gives mean places
  logical :: star_aberr = .false.
  ! DIAGNOSTIC TYCHO_ABERR_AE=<M km>: the aberration's size held at that of an Earth at this
  ! distance (v_E scaled by aberr_ae/a_E), so that a_E is not informed through v_E/c
  real(dp) :: aberr_ae = 0.0_dp, aberr_fac = 1.0_dp
  ! DIAGNOSTIC TYCHO_ABERR_SCALE=f: the aberration times f (the speed of light in Earth radii per
  ! second divided by f: an Earth radius f times the 6378.137 km assumed)
  real(dp) :: aberr_scale = 1.0_dp
  ! x(26:29): 1594's altitude offset, Moon radius, refraction, latitude
  ! (peryear); x(30): 1594's declination offset
  ! x(43:87): one block of 9 for each further year (1587, 1588, 1590, 1591,
  ! 1592): altitude offset, declination offset, Moon radius, refraction,
  ! latitude (peryear), armillary tilts (armil), quadrant tilt and azimuth
  ! zero (ewinst); see ip_year
  integer :: ii_
  logical :: param_on(NP) = [(.true., ii_ = 1, 17), (.false., ii_ = 18, 29), .true., (.false., ii_ = 31, NP)]
  ! x(37:39): tilt of the altitude quadrants, an altitude error growing with
  ! sin(azimuth) (east minus west), arcmin; x(40:42): zero of the azimuths,
  ! arcmin; each for 1586, 1594, 1595 ("ewinst")
  logical :: use_ew = .false.
  ! altitude of the body read (the lower of it and the Sun for readings
  ! against the Sun), deg, under the last predicted orbits
  real(dp) :: alt_read(MAXOBS) = 90.0_dp
  ! hour angle of the body read (deg, west +), under the last predicted orbits
  real(dp) :: ha_read(MAXOBS) = 0.0_dp
  ! x(31:36): tilt of the armillary sphere's polar axis (arcmin) along the
  ! meridian and east-west, for 1586, 1594, 1595 ("armil"); applied to every
  ! reading on the armillae (declinations, hour angles, RA differences and
  ! the clock stars)
  logical :: use_armil = .false.
  ! "phase": a limb reading of the Moon is the extreme point of its LIT part
  ! in the direction read (a horn of the crescent, the edge of the
  ! terminator of a gibbous Moon), from the model's own Sun
  logical :: use_phase = .false.
  ! "irr" (x(88), arcmin): irradiation, the Moon's apparent semidiameter
  ! grows by x(88) times its lit fraction (1 - cos elongation)/2;
  ! "kew" (x(89)): the east and west limbs (and distances' near/far lit
  ! limbs) with their own radius scale instead of k_moon
  logical :: use_irr = .false., use_kew = .false.
  ! "dfar" (x(90)), "dnear" (x(91)), arcmin: offsets of the Moon-star and
  ! Moon-Sun distances read to the Moon's limb on the far side from the
  ! other body (across the disk) and on the near side
  logical :: use_dfar = .false., use_dnear = .false.
  ! "limbew" (x(92:93)) / "limbo" (x(92:95)), arcmin: each named limb of the
  ! Moon (W, E, U, L) read outward by its own amount, in every kind of
  ! reading (the bright limb read differently on the two sides)
  logical :: use_limbo = .false.
  ! "decns": the upper/lower limb of a declination reading is the north/south one
  logical :: dec_ns = .false.
  ! "mdec" / "malt": the zero of the declinations / of the altitudes in each
  ! 30-day window (Sun and Moon together; the year's own offset is then off)
  logical :: use_mdec = .false., use_malt = .false., use_mdist = .false., use_mfar = .false.
  logical :: auto_sel = .false.
  ! Method A defaults (fixed in code; no modern ephemeris or constants)
  logical :: alien = .true.
  character(len=*), parameter :: ALIEN_MODEL = &
      'tycho+aberr,moonr,refr,lat,phase,nosunpar,decns,litrule,tgroup,staraberr,rdec,ralt,rdist,huber,fitaberr'
  character(len=*), parameter :: ALIEN_SUBSET = &
      'moonstar+nodarkdec+nohorns+nofar+xHA+xALT+xAZ+xDEC+xRADIFF'
  character(len=*), parameter :: DEFAULT_PROFILE = &
      '80,90,100,110,120,130,140,150,160,170,200,250,300'
  real(dp), parameter :: ALIEN_GAP = 5.0_dp
  integer, parameter :: ALIEN_OUTER_MAX = 60
  real(dp), parameter :: OBJ_TOL = 0.01_dp
  logical :: reff(5) = .false.
  real(dp) :: tau_re(5) = 1.0_dp
  real(dp) :: star_dp(2, MAXOBS) = 0.0_dp
  logical :: use_rstar = .false.
  integer :: cur_i = 0
  real(dp) :: win_days = 30.0_dp
  real(dp) :: camp_gap = 0.0_dp
  logical :: farlimb(MAXOBS) = .false.
  logical :: no_sun_par = .true.
  logical :: tycho_model = .true., use_aberr = .true.
  logical :: sun_sd_fixed = .true.
  real(dp) :: h_scale = 1.0_dp
  real(dp) :: SUN_SD_RAD = 16.0_dp/60.0_dp*3.14159265358979324_dp/180.0_dp
  integer :: robust_kind = 0
  logical :: freeze_wr = .false., huber_outer = .false.
  real(dp) :: wr_fix(MAXOBS) = 1.0_dp
  logical :: peryear = .false.
  real(dp) :: elong(MAXOBS) = 0.0_dp
  ! Length unit for the freely fitted Moon radius scale k_M (x(18));
  ! in stage 5 k_M is completely free (fitted without prior).
  real(dp), parameter :: MOON_RADIUS = 1737.4_dp
  real(dp) :: STEP_S = 3600.0_dp
  real(dp) :: FD_AE = 1.0d-3
  real(dp) :: init_rot = 0.0_dp
  ! Three bodies only: 1 Sun, 2 Earth, 3 Moon (massless Moon, spherical Earth).
  integer, parameter :: NBODY = 3
  real(dp), parameter :: RE_KM = R_EARTH_KM
  character(len=6), parameter :: PNAME0(95) = [character(len=6) :: &
      'e_E', 'i_E', 'Om_E', 'w_E', 'M0_E', 'n_E', 'a_E', &
      'e_M', 'i_M', 'Om_M', 'w_M', 'M0_M', 'n_M', 'a_M', &
      'b_alt', 'b_d86', 'b_d95', 'k_moon', 'k_refr', 'd_lat', 'b_al95', 'k_mo95', 'k_re95', 'd_la95', 'h_atm', 'b_al94', 'k_mo94', 'k_re94', 'd_la94', 'b_d94', &
      'ar_m86', 'ar_e86', 'ar_m94', 'ar_e94', 'ar_m95', 'ar_e95', &
      'qt86', 'qt94', 'qt95', 'az86', 'az94', 'az95', &
      'b_al87', 'b_d87', 'k_mo87', 'k_re87', 'd_la87', 'ar_m87', 'ar_e87', 'qt87', 'az87', &
      'b_al88', 'b_d88', 'k_mo88', 'k_re88', 'd_la88', 'ar_m88', 'ar_e88', 'qt88', 'az88', &
      'b_al90', 'b_d90', 'k_mo90', 'k_re90', 'd_la90', 'ar_m90', 'ar_e90', 'qt90', 'az90', &
      'b_al91', 'b_d91', 'k_mo91', 'k_re91', 'd_la91', 'ar_m91', 'ar_e91', 'qt91', 'az91', &
      'b_al92', 'b_d92', 'k_mo92', 'k_re92', 'd_la92', 'ar_m92', 'ar_e92', 'qt92', 'az92', &
      'irr', 'k_ew', 'd_far', 'd_near', 'o_W', 'o_E', 'o_U', 'o_L']
  character(len=6) :: PNAME(NP)

  type :: reading
    character(len=12) :: id
    integer :: year, body          ! body 1 = Sun, 2 = Moon
    character(len=6) :: qty
    character(len=1) :: point, refpoint
    character(len=4) :: refkind
    real(dp) :: jd, last, M(3,3), sra, sdec, value
    integer :: group
    ! blind files (tycho_obs_blind.dat): how the moment is found
    !   S true moment (star clock) | A local apparent time lat_h, turned
    !   into a moment with the model's own Sun | M meridian transit near jd,
    !   found with the model's own Sun or Moon
    character(len=1) :: tkind = 'S', sgn = '+'
    real(dp) :: lat_h = 0.0_dp
    ! observing session of an A reading (one clock); the clock correction
    ! (minutes, + = true time later than written) found with the model's
    ! own Sun; clk = 'x' if the logbook says not to use it for the clock
    integer :: sess = 0
    character(len=1) :: clk = '-'
    real(dp) :: dclock = 0.0_dp
    ! window (observing campaign) of the reading, for the window zeros
    integer :: win = 1
    ! reference star (1..nstar_used), 0 if none
    integer :: star = 0
  end type

  type(reading) :: obs(MAXOBS), obs_all(MAXOBS)
  ! integrated states at each reading for the orbits of c_key (predict_all)
  integer, parameter :: KEYN = 24
  real(dp), allocatable :: c_pos(:,:,:), c_vel(:,:,:)
  real(dp) :: c_key(KEYN) = -1.0d300
  integer :: nobs = 0, nall = 0
  ! limb chosen for a reading whose limb is not named (point n or v); kept
  ! fixed while the Jacobian is formed
  character(len=1) :: lchoice(MAXOBS) = 'C'
  logical :: fix_choice = .false.
  ! choice_frozen: the limb choices held through a whole least-squares run
  ! (fit_lm), decided again at its end; otherwise a choice that switches
  ! (the lit-limb rule with the star near the line of the horns: near <->
  ! far, a lunar diameter) is a cliff in chi2 that stops the fit at its edge
  logical :: choice_frozen = .false., trace_choices = .false.
  ! the side (N near, F far) of a named limb (U, L, E, W) of the Moon in a
  ! distance, and of the Sun's named limb, decided and held with the limb
  ! choices: with the other body near the limb's own direction a small step
  ! moves it across, a jump of a lunar diameter (environment
  ! TYCHO_SIDEFREEZE=0: decided afresh at every prediction, as before)
  character(len=1) :: nfchoice(MAXOBS) = '?', rfchoice(MAXOBS) = '?'
  logical :: freeze_side = .true.
  ! of the last fit_lm: the priors' part of the objective it minimises
  ! (last_chi2 is the readings' part), passes, iterations, the last lambda,
  ! choices changed at the end of its last pass; with conv_check
  ! (environment TYCHO_CONV) the decrease of the objective a Gauss-Newton
  ! step from its end still predicts, and that step's change of a_E (km)
  real(dp) :: last_prior = 0.0_dp, last_lam = 0.0_dp, last_gn_dec = -1.0_dp, last_gn_dae = 0.0_dp
  integer :: last_iters = 0, last_passes = 0, last_nflip = 0
  logical :: conv_check = .false.
  ! DIAGNOSTIC (environment TYCHO_GN_PROBE=1): at the end of the main fit's last fixed-weight
  ! fit_lm, its iterations printed and the objective evaluated along the Gauss-Newton step that
  ! conv_check reports (same weights, readings, sigmas, choices); nothing is changed
  logical :: gn_probe = .false., probe_now = .false.
  ! fit_lm's first pass keeps the limb choices it is given instead of
  ! deciding them at its start (the profile's second start on each point)
  logical :: hold_initial_choices = .false.
  ! the outer loop (alien_outer): most passes (environment TYCHO_OUTER, 0
  ! = the procedure's fixed sequence), and how the last one ended
  integer :: outer_max = 0, outer_passes = 0
  logical :: outer_conv = .false., outer_conv_main = .false.
  real(dp) :: outer_orange = -1.0_dp    ! objective range over the outer loop's last three passes
  ! a_E (km) over the last 10 passes and over the last 3 (those of the test)
  real(dp) :: outer_lo = 0.0_dp, outer_hi = 0.0_dp, outer_lo3 = 0.0_dp, outer_hi3 = 0.0_dp
  real(dp) :: t_used(MAXOBS) = 0.0_dp ! moment each reading was predicted at (JD TT)
  integer, parameter :: nb_used = 3   ! Sun, Earth, Moon only
  ! Elements 1-7 describe the Earth-Moon barycentre about the Sun (instead
  ! of the Earth); its orbit is a clean ellipse whatever the Earth-Sun
  ! distance, while the Earth's own osculating elements carry its monthly
  ! wobble about the barycentre
  logical :: emb_param = .false.
  integer :: order(MAXOBS)          ! obs sorted by time
  real(dp) :: epoch_jd
    real(dp) :: coslat_rho, sinlat_rho

  ! Groups (year x body x quantity) for robust weighting
  ! groups: year x body x quantity (NGB), times three timing classes of the
  ! Moon's readings when tgroup is set (star clock, local time, transit)
  integer, parameter :: NQ = 8, NY = 8 + NYX, NGB = NY*2*NQ, NG = 3*NGB
  integer, parameter :: YEARS(NY) = [1586, 1594, 1595, 1587, 1588, 1590, 1591, 1592, &
      1576, 1577, 1578, 1579, 1580, 1581, 1582, 1583, 1584, 1585, 1589, 1593, 1596, 1597, 1598]
  character(len=6), parameter :: QNAMES(NQ) = [character(len=6) :: &
      'DEC', 'ALT', 'ALTM', 'HA', 'AZ', 'DIST', 'RADIFF', 'DIAM']
  real(dp) :: sigma_g(NG)
  logical :: freeze_sigma = .false.   ! keep sigma_g fixed during a fit (profiles)
  ! DIAGNOSTIC: group sigmas read from the file in TYCHO_SIGMAS and kept for
  ! the whole run (the same weights for simulated and real readings)
  logical :: sigma_fixed = .false.
  ! (mode alien) the sigmas of TYCHO_SIGMAS, applied from stage 5 on
  logical :: sigma_deferred = .false.
  real(dp) :: sigma_file(NG) = 1.0_dp
  logical :: freeze_use = .false.     ! keep the set of used readings fixed (profiles)
  logical :: kepler_moon = .false.    ! Moon on an unperturbed Kepler ellipse about the Earth
  real(dp) :: last_chi2 = 0.0_dp

  ! OpenMP: what a prediction writes as scratch is private to each thread
  !$omp threadprivate(lat_deg, ref_scale, h_scale, ld_lit, ld_dark, coslat_rho, sinlat_rho, cur_i, alt_read, ha_read, &
  !$omp&   decdark, hornang, lsd_dark, lsd_ct, aberr_fac, &
  !$omp&   star_dp, farlimb, elong, t_used, c_pos, c_vel, c_key)

contains

  ! ── small helpers ─────────────────────────────────────────────────
  ! a value at the 1e-6 resolution of the OUTER lines' objective (F17.6)
  elemental function rnd6(x) result(y)
    real(dp), intent(in) :: x
    real(dp) :: y
    y = anint(x*1.0d6)/1.0d6
  end function

  ! the objective of the last three outer passes h(n-2:n), at the printed resolution, spans at most tol
  pure logical function obj_window_ok(h, n, tol)
    real(dp), intent(in) :: h(:), tol
    integer, intent(in) :: n
    obj_window_ok = .false.
    if (n < 3) return
    obj_window_ok = maxval(rnd6(h(n - 2:n))) - minval(rnd6(h(n - 2:n))) <= tol
  end function

  pure function wrap180(x) result(y)
    real(dp), intent(in) :: x
    real(dp) :: y
    y = modulo(x + 180.0_dp, 360.0_dp) - 180.0_dp
  end function

  ! index into YEARS (1586, 1594, 1595, then the further years); a year not in
  ! YEARS stops the program (it used to count as 1595)
  integer function yidx(year)
    integer, intent(in) :: year
    integer :: k
    yidx = 0
    do k = 1, NY
      if (YEARS(k) == year) yidx = k
    end do
    if (yidx == 0) then
      print '(A,I6)', ' yidx: a year not in YEARS: ', year
      stop 'yidx: unknown year'
    end if
  end function

  ! the parameters written out: the first NP0 unless a year beyond the first eight has readings
  integer function np_out()
    np_out = NP0
    if (any(obs_all(1:nall)%year < 1586 .or. obs_all(1:nall)%year == 1589 .or. obs_all(1:nall)%year == 1593 &
            .or. obs_all(1:nall)%year > 1595)) np_out = NP
  end function

  ! a year with readings in the file (its own parameters are switched on only then)
  logical function year_used(year)
    integer, intent(in) :: year
    year_used = any(obs_all(1:nall)%year == year)
  end function

  ! index of the further year's parameter j (0 altitude offset, 1
  ! declination offset, 2 Moon radius, 3 refraction, 4 latitude, 5-6
  ! armillary tilts, 7 quadrant tilt, 8 azimuth zero); 0 for 1586/94/95
  integer function ip_year(year, j)
    integer, intent(in) :: year, j
    ip_year = 0
    if (yidx(year) >= 4 .and. yidx(year) <= 8) ip_year = 43 + 9*(yidx(year) - 4) + j
    if (yidx(year) >= 9) ip_year = NP0 + 9*(yidx(year) - 9) + j + 1
  end function

  ! the reference stars: the same star has the same place in the frame of
  ! the readings file (the date's place rotated back with the reading's
  ! matrix M)
  subroutine set_stars()
    real(dp) :: v(3), u(3), list(3, NSTAR)
    integer :: i, k, ns
    ns = 0
    do i = 1, nobs
      obs(i)%star = 0
      if (trim(obs(i)%refkind) /= 'STAR') cycle
      u = [cos(obs(i)%sdec*DEG2RAD)*cos(obs(i)%sra*DEG2RAD), cos(obs(i)%sdec*DEG2RAD)*sin(obs(i)%sra*DEG2RAD), &
           sin(obs(i)%sdec*DEG2RAD)]
      v = matmul(transpose(obs(i)%M), u)
      do k = 1, ns
        if (dot_product(v, list(:, k)) > cos(5.0_dp/60.0_dp*DEG2RAD)) exit
      end do
      if (k > ns) then
        if (ns == NSTAR) stop 'set_stars: more than NSTAR reference stars'
        ns = ns + 1; list(:, ns) = v; k = ns
      end if
      obs(i)%star = k
    end do
    print '(A,I4,A)', '   reference stars of the distances:', ns, ' (an offset each with rstar)'
  end subroutine

  ! window of every reading: fixed win_days windows, or campaigns of Moon
  ! readings separated by pauses longer than camp_gap days (the Sun's
  ! readings join the campaign nearest in time)
  subroutine set_windows()
    real(dp) :: t(MAXOBS), edge(NMON + 1), tk
    integer :: i, n, ne, k
    if (camp_gap <= 0.0_dp) then
      do i = 1, nobs
        obs(i)%win = mon_of(obs(i)%jd)
      end do
      return
    end if
    n = 0
    do i = 1, nobs
      if (obs(i)%body == 2) then
        n = n + 1; t(n) = obs(i)%jd
      end if
    end do
    do i = 2, n                                ! insertion sort
      tk = t(i); k = i - 1
      do while (k >= 1)
        if (t(k) <= tk) exit
        t(k + 1) = t(k); k = k - 1
      end do
      t(k + 1) = tk
    end do
    ne = 0
    do i = 2, n
      if (t(i) - t(i - 1) > camp_gap) then
        ne = ne + 1
        if (ne > NMON - 1) stop 'set_windows: too many campaigns; raise NMON or TYCHO_GAP'
        edge(ne) = 0.5_dp*(t(i) + t(i - 1))
      end if
    end do
    do i = 1, nobs
      k = 1
      do while (k <= ne)
        if (obs(i)%jd < edge(k)) exit
        k = k + 1
      end do
      obs(i)%win = k
    end do
    print '(A,F6.1,A,I4,A)', '   campaigns: pauses of more than ', camp_gap, ' days give ', ne + 1, ' windows'
  end subroutine

  ! Forward selection of the per-campaign corrections by the Bayesian
  ! information criterion: a candidate with k parameters (campaigns that
  ! have such readings) is adopted when it lowers chi2 by more than
  ! k ln N, N the readings used; the best candidate first, until none is
  ! worth its parameters.  Weights and the set of readings are frozen
  ! during the tests, so the chi2 are comparable.
  subroutine select_corrections(xb, v, act, cv, u, rms)
    real(dp), intent(inout) :: xb(NP), cv(NP,NP), rms
    real(dp), intent(in) :: v(nobs)
    logical, intent(in) :: act(NP)
    logical, intent(inout) :: u(nobs)
    character(len=6), parameter :: CAND(4) = [character(len=6) :: 'mdec', 'mfar', 'malt', 'mdist']
    logical :: taken(4)
    real(dp) :: chi0, chi1, best, xt(NP), xbest(NP), sgf(NG), crit
    integer :: c, k, kbest, nused, i, kpar
    logical :: haswin(NMON)
    taken = .false.
    sgf = sigma_g
    freeze_sigma = .true.; freeze_use = .true.; freeze_wr = huber_outer
    call fit_lm(xb, v, act, 4.0_dp, cv, u, rms, .false.)
    chi0 = last_chi2; nused = count(u)
    print '(/A,F12.2,A,I6,A)', '   choosing the corrections per campaign (chi2 ', chi0, ', ', nused, ' readings)'
    do
      best = 0.0_dp; kbest = 0
      do c = 1, 4
        if (taken(c)) cycle
        call switch_corr(CAND(c), .true.)
        ! parameters: campaigns with readings of that kind
        haswin = .false.
        do i = 1, nobs
          if (.not. u(i)) cycle
          select case (c)
          case (1); if (trim(obs(i)%qty) == 'DEC') haswin(obs(i)%win) = .true.
          case (2); if (trim(obs(i)%qty) == 'DIST' .and. obs(i)%body == 2 .and. farlimb(i)) haswin(obs(i)%win) = .true.
          case (3); if (obs(i)%qty(1:3) == 'ALT') haswin(obs(i)%win) = .true.
          case (4); if (trim(obs(i)%qty) == 'DIST' .and. obs(i)%body == 2) haswin(obs(i)%win) = .true.
          end select
        end do
        kpar = count(haswin)
        xt = xb
        call fit_lm(xt, v, act, 4.0_dp, cv, u, rms, .false.)
        chi1 = last_chi2
        crit = (chi0 - chi1) - kpar*log(real(nused, dp))
        print '(A,A6,A,I4,A,F12.2,A,F10.2,A,F14.1)', '      + ', CAND(c), ': ', kpar, ' parameters, chi2 ', chi1, &
            '   gain - penalty ', crit, '   a_E ', xt(7)
        if (crit > best) then
          best = crit; kbest = c; xbest = xt
        end if
        call switch_corr(CAND(c), .false.)
      end do
      if (kbest == 0) exit
      taken(kbest) = .true.
      call switch_corr(CAND(kbest), .true.)
      xb = xbest
      call fit_lm(xb, v, act, 4.0_dp, cv, u, rms, .false.)
      chi0 = last_chi2
      print '(A,A6,A,F12.2)', '      adopted ', CAND(kbest), ';  chi2 ', chi0
    end do
    freeze_sigma = .false.; freeze_use = .false.; freeze_wr = .false.
    sigma_g = sgf
    call fit_lm(xb, v, act, 4.0_dp, cv, u, rms, .false.)
    print '(A,4(1X,A6,L2))', '   corrections adopted:', (CAND(c), taken(c), c = 1, 4)
  end subroutine

  ! DIAGNOSTIC TYCHO_PROFILE_GROUPS=1: while a profile is being written, append
  ! each point's weighted chi2 by body and quantity (the frozen Huber weights
  ! and group sigmas of the solution). The fit itself is unchanged.
  subroutine write_profile_groups(ae_mkm, x, values, use)
    real(dp), intent(in) :: ae_mkm, x(NP), values(nobs)
    logical, intent(in) :: use(nobs)
    character(len=8) :: ev
    integer :: st, i, g, ng, un, jg
    character(len=12) :: key(80), k
    real(dp) :: chi(80)
    real(dp), allocatable :: p(:)
    integer :: nn(80)
    character(len=1) :: lc(nobs), nf(nobs), rf(nobs)
    logical :: ex
    call get_environment_variable('TYCHO_PROFILE_GROUPS', ev, status=st)
    if (.not. (st == 0 .and. trim(ev) == '1')) return
    allocate(p(nobs))
    lc = lchoice(1:nobs); nf = nfchoice(1:nobs); rf = rfchoice(1:nobs)
    call predict_all(x, p)
    lchoice(1:nobs) = lc; nfchoice(1:nobs) = nf; rfchoice(1:nobs) = rf
    ng = 0
    chi = 0.0_dp
    nn = 0
    do i = 1, nobs
      if (.not. use(i) .or. obs(i)%body == 3) cycle
      if (obs(i)%body == 1) then
        k = 'S '//trim(obs(i)%qty)
      else
        k = 'M '//trim(obs(i)%qty)
      end if
      g = 0
      do jg = 1, ng
        if (key(jg) == k) g = jg
      end do
      if (g == 0) then
        if (ng >= 80) cycle
        ng = ng + 1
        key(ng) = k
        g = ng
      end if
      nn(g) = nn(g) + 1
      chi(g) = chi(g) + merge(wr_fix(i), 1.0_dp, freeze_wr) &
          *(dresid(obs(i), values(i), p(i))/sigma_g(obs(i)%group))**2
    end do
    inquire(file='profile_groups.dat', exist=ex)
    if (ex) then
      open(newunit=un, file='profile_groups.dat', status='old', position='append', action='write')
    else
      open(newunit=un, file='profile_groups.dat', status='replace', action='write')
      write(un, '(A)') '# a_E_Mkm body_qty n chi2   (frozen weights of the solution; nuisances refitted)'
    end if
    do g = 1, ng
      write(un, '(F10.3,1X,A12,I6,F16.4)') ae_mkm, key(g), nn(g), chi(g)
    end do
    close(un)
  end subroutine

  ! DIAGNOSTIC (mode alien, environment TYCHO_ALIEN_PROFILE = values of a_E
  ! in M km, comma separated): the objective (readings + priors) against
  ! a_E with the weights, the readings used, the clocks and the spreads of
  ! the random effects of the solution held fixed and everything else
  ! refitted, each point started from its neighbour nearer the solution;
  ! the limb choices are decided anew at each point and counted against
  ! the solution's ("branch").  First the solution polished under the same
  ! fixed weights (the profile's reference), last, if a point lies lower, a
  ! free fit (same fixed weights) from the lowest point.
  subroutine alien_profile(xb, v, act, u)
    real(dp), intent(in) :: xb(NP), v(nobs)
    logical, intent(in) :: act(NP)
    logical, intent(inout) :: u(nobs)
    character(len=1024) :: pv
    integer :: st, n, k, j, kk, nbr, kb, nst, j2
    real(dp) :: ae(64), xs(NP), xp(NP), xf(NP), xq(NP), rr, sgf(NG), tot0, tot(64), aa(65), tt(65), c(3), am, ta, sa(7)
    character(len=1) :: lcn(MAXOBS), nfn(MAXOBS), rfn(MAXOBS), lca(MAXOBS), nfa(MAXOBS), rfa(MAXOBS)
    real(dp), allocatable :: cv(:,:), xpt(:,:)
    logical :: actp(NP), u0(nobs), done(64)
    character(len=1) :: lc0(MAXOBS), nf0(MAXOBS), rf0(MAXOBS)
    call get_environment_variable('TYCHO_PROFILE', pv, status=st)
    if (st /= 0 .or. len_trim(pv) == 0) call get_environment_variable('TYCHO_ALIEN_PROFILE', pv, status=st)
    if (st /= 0) then
      pv = DEFAULT_PROFILE
    else if (trim(pv) == 'none' .or. trim(pv) == '0') then
      return
    end if
    n = 1 + count([(pv(k:k) == ',', k = 1, len_trim(pv))])
    read(pv, *) ae(1:n)
    allocate(cv(NP, NP), xpt(NP, n))
    sgf = sigma_g; u0 = u
    freeze_sigma = .true.; freeze_use = .true.; freeze_wr = huber_outer
    print '(/A)', '   PROFILE in a_E: weights, readings used, clocks and random-effect spreads of the solution fixed'
    print '(A,F14.3)', '   objective (readings + priors) at the solution as reported: ', objective(xb, v, u, act)
    xs = xb
    call fit_lm(xs, v, act, 4.0_dp, cv, u, rr, .false.)
    call print_conv('fixed-weight polish of the solution', xs)
    call write_profile_groups(xs(7)/1.0d6, xs, v, u0)
    tot0 = last_chi2 + last_prior
    lc0(1:nobs) = lchoice(1:nobs); nf0(1:nobs) = nfchoice(1:nobs); rf0(1:nobs) = rfchoice(1:nobs)
    print '(A)', ' PROFILE     a_E(Mkm)      chi2     prior     objective    d_obj   rms(arcmin)  used pass iter flips branch    GN dec start'
    done = .false.
    ! below the solution, then above, each from its neighbour nearer the solution
    do j = 1, 2
      xp = xs
      do kk = 1, n
        ! the next point outward on this side
        kb = 0
        do k = 1, n
          if (done(k)) cycle
          if ((j == 1 .and. ae(k)*1.0d6 >= xs(7)) .or. (j == 2 .and. ae(k)*1.0d6 < xs(7))) cycle
          if (kb == 0) then
            kb = k
          else if (abs(ae(k)*1.0d6 - xs(7)) < abs(ae(kb)*1.0d6 - xs(7))) then
            kb = k
          end if
        end do
        if (kb == 0) exit
        done(kb) = .true.
        xp(7) = ae(kb)*1.0d6
        actp = act; actp(7) = .false.
        ! two starts from the neighbour: limb choices decided afresh at the
        ! new a_E, and the neighbour's choices held for the first pass (a
        ! choice that switches with the geometry is a cliff in the
        ! objective; the lower of the two is the profile)
        lcn(1:nobs) = lchoice(1:nobs); nfn(1:nobs) = nfchoice(1:nobs); rfn(1:nobs) = rfchoice(1:nobs)
        xq = xp
        u = u0; sigma_g = sgf
        call fit_lm(xp, v, actp, 4.0_dp, cv, u, rr, .false.)
        ta = last_chi2 + last_prior
        sa = [last_chi2, last_prior, rr, real(last_passes, dp), real(last_iters, dp), real(last_nflip, dp), last_gn_dec]
        lca(1:nobs) = lchoice(1:nobs); nfa(1:nobs) = nfchoice(1:nobs); rfa(1:nobs) = rfchoice(1:nobs)
        lchoice(1:nobs) = lcn(1:nobs); nfchoice(1:nobs) = nfn(1:nobs); rfchoice(1:nobs) = rfn(1:nobs)
        u = u0; sigma_g = sgf
        hold_initial_choices = .true.
        call fit_lm(xq, v, actp, 4.0_dp, cv, u, rr, .false.)
        hold_initial_choices = .false.
        if (last_chi2 + last_prior < ta) then
          xp = xq; nst = 2
          sa = [last_chi2, last_prior, rr, real(last_passes, dp), real(last_iters, dp), real(last_nflip, dp), last_gn_dec]
        else
          nst = 1
          lchoice(1:nobs) = lca(1:nobs); nfchoice(1:nobs) = nfa(1:nobs); rfchoice(1:nobs) = rfa(1:nobs)
        end if
        if (abs(last_chi2 + last_prior - ta) > 0.5_dp) print '(A,F10.3,A,F14.3,A,F14.3)', ' PROFILE two starts differ at ', &
            ae(kb), ':  choices afresh ', ta, '   choices held ', last_chi2 + last_prior
        xpt(:, kb) = xp
        tot(kb) = sa(1) + sa(2)
        nbr = count((lchoice(1:nobs) /= lc0(1:nobs) .or. nfchoice(1:nobs) /= nf0(1:nobs) .or. &
                     rfchoice(1:nobs) /= rf0(1:nobs)) .and. u0(1:nobs))
        print '(A,F12.3,F11.3,F10.3,F14.3,F9.3,F10.4,I7,I4,I5,I5,I7,ES11.3,I3)', ' PROFILE ', ae(kb), sa(1), sa(2), &
            tot(kb), tot(kb) - tot0, sa(3), count(u), nint(sa(4)), nint(sa(5)), nint(sa(6)), nbr, sa(7), nst
        sigma_g = sgf
        call write_profile_groups(ae(kb), xp, v, u0)
        if (nbr > 0 .and. nbr <= 8) then
          do j2 = 1, nobs
            if ((lchoice(j2) /= lc0(j2) .or. nfchoice(j2) /= nf0(j2) .or. rfchoice(j2) /= rf0(j2)) .and. u0(j2)) &
                print '(A,F10.3,A,A12,1X,A6,1X,A1,A,3A1,A,3A1)', ' PROFILE branch at ', ae(kb), ': ', obs(j2)%id, &
                obs(j2)%qty, obs(j2)%point, ' solution ', lc0(j2), nf0(j2), rf0(j2), ' here ', lchoice(j2), nfchoice(j2), rfchoice(j2)
          end do
        end if
      end do
    end do
    ! the profile's minimum (a parabola through the lowest point and its
    ! neighbours, the polished solution included) and where it rises by 1 and 4
    aa(1:n) = ae(1:n); tt(1:n) = tot(1:n); aa(n + 1) = xs(7)/1.0d6; tt(n + 1) = tot0
    do k = 2, n + 1
      do j = k, 2, -1
        if (aa(j) < aa(j - 1)) then
          am = aa(j); aa(j) = aa(j - 1); aa(j - 1) = am
          am = tt(j); tt(j) = tt(j - 1); tt(j - 1) = am
        end if
      end do
    end do
    kb = minloc(tt(1:n + 1), 1)
    am = aa(kb)
    if (kb > 1 .and. kb < n + 1) then
      c(1) = (tt(kb + 1) - tt(kb))/(aa(kb + 1) - aa(kb)) - (tt(kb) - tt(kb - 1))/(aa(kb) - aa(kb - 1))
      c(1) = c(1)/(aa(kb + 1) - aa(kb - 1))
      if (c(1) > 0.0_dp) am = 0.5_dp*(aa(kb) + aa(kb + 1)) - (tt(kb + 1) - tt(kb))/(aa(kb + 1) - aa(kb))/(2.0_dp*c(1))
    end if
    print '(A,F10.3,A,F12.3,A)', ' PROFILE minimum near a_E = ', am, ' M km (lowest point ', tt(kb) - tot0, &
        ' against the polished solution)'
    do j = 1, 2
      c(2) = merge(1.0_dp, 4.0_dp, j == 1)
      c(1) = -1.0_dp; c(3) = -1.0_dp
      do k = kb, 2, -1
        if (tt(k - 1) - tt(kb) >= c(2)) then
          c(1) = aa(k - 1) + (aa(k) - aa(k - 1))*(tt(k - 1) - tt(kb) - c(2))/(tt(k - 1) - tt(k)); exit
        end if
      end do
      do k = kb, n
        if (tt(k + 1) - tt(kb) >= c(2)) then
          c(3) = aa(k) + (aa(k + 1) - aa(k))*(c(2) - (tt(k) - tt(kb)))/(tt(k + 1) - tt(k)); exit
        end if
      end do
      print '(A,F4.1,A,F10.3,A,F10.3,A)', ' PROFILE rises by ', c(2), ' at ', c(1), ' and ', c(3), ' M km (-1: not within the grid)'
    end do
    k = minloc(tot(1:n), 1)
    if (tot(k) < tot0 - 1.0_dp) then
      print '(A,F10.3,A)', ' PROFILE WARNING: a point lies lower than the solution; free fit (fixed weights) from ', ae(k), ' M km'
      xf = xpt(:, k)
      u = u0; sigma_g = sgf
      call fit_lm(xf, v, act, 4.0_dp, cv, u, rr, .false.)
      call print_conv('free fixed-weight refit from the lowest profile point', xf)
    end if
    sigma_g = sgf; u = u0
    freeze_sigma = .false.; freeze_use = .false.; freeze_wr = .false.
  end subroutine

  ! Mode alien, environment TYCHO_OUTER = most passes: the outer loop of
  ! the final fit made explicit.  Each pass fits with the weights, readings
  ! used and random-effect spreads held (to convergence, see last_gn_dec),
  ! then renews all three from its residuals as fit_lm and update_tau do
  ! (robust sigmas, 4-sigma rejection, one EM step).  Stopping test: three
  ! passes in a row with no reading in or out and every sigma (relative)
  ! and spread (arcmin) changed by less than 1e-3.  It tests the weights,
  ! not a_E: the a_E of the last 3 and the last 10 passes are reported.  The last pass's fit replaces the solution for
  ! the profile, and each fit of the jackknife is done the same way.
  subroutine alien_outer(xb, v, act, u, cv, verbose)
    real(dp), intent(inout) :: xb(NP), cv(NP,NP)
    real(dp), intent(in) :: v(nobs)
    logical, intent(in) :: act(NP), verbose
    logical, intent(inout) :: u(nobs)
    integer :: k, i, nmask, nok, ntr, gmax
    real(dp) :: p(nobs), r(nobs), sg0(NG), tau0(5), rr, dsig, dtau, hist(200), wr0(nobs), dwr, tol, ohist(200)
    logical :: u0(nobs), trace
    character(len=8) :: tv
    if (outer_max <= 0) return
    ! DIAGNOSTIC TYCHO_OUTER_TRACE=1: every pass printed (also in the jackknife), with the readings
    ! that went in or out and the group whose sigma changed most
    call get_environment_variable('TYCHO_OUTER_TRACE', tv, status=ntr)
    trace = ntr == 0 .and. trim(tv) == '1'
    if (verbose) then
      print '(/A)', '   OUTER: fixed-weight fit, then weights, readings used and spreads renewed from its residuals'
      print '(A)', ' OUTER pass   a_E(Mkm)       chi2     prior     objective   GN dec   mask  dsigma(rel)   dtau'
    end if
    outer_conv = .false.; nok = 0
    if (huber_outer) then
      ! the first pass's weights from the residuals of the solution it starts from
      call predict_all(xb, p)
      do i = 1, nobs
        r(i) = dresid(obs(i), v(i), p(i)); u(i) = obs(i)%body /= 3
      end do
      call update_sigmas(r, u)
      do i = 1, nobs
        wr_fix(i) = min(1.0_dp, 1.5_dp*sigma_g(obs(i)%group)/max(abs(r(i)), 1.0d-12))
      end do
    end if
    do k = 1, outer_max
      freeze_sigma = .true.; freeze_use = .true.; freeze_wr = huber_outer
      call fit_lm(xb, v, act, 4.0_dp, cv, u, rr, .false.)
      freeze_sigma = .false.; freeze_use = .false.; freeze_wr = .false.
      hist(k) = xb(7); ohist(k) = last_chi2 + last_prior
      call predict_all(xb, p)
      do i = 1, nobs
        r(i) = dresid(obs(i), v(i), p(i))
      end do
      sg0 = sigma_g; u0 = u; tau0 = tau_re
      if (huber_outer) then
        ! IRLS for the Huber loss: every reading kept, its group's scale from all of
        ! the group's residuals (1.4826 MAD), weights min(1, 1.5 sigma/|r|)
        do i = 1, nobs
          u(i) = obs(i)%body /= 3
        end do
        call update_sigmas(r, u)
        wr0 = wr_fix(1:nobs)
        do i = 1, nobs
          wr_fix(i) = min(1.0_dp, 1.5_dp*sigma_g(obs(i)%group)/max(abs(r(i)), 1.0d-12))
        end do
        dwr = maxval(abs(wr_fix(1:nobs) - wr0))
      else
        call update_sigmas(r, u)
        do i = 1, nobs
          u(i) = abs(r(i)) <= 4.0_dp*sigma_g(obs(i)%group) .and. obs(i)%body /= 3
        end do
        call update_sigmas(r, u)
        dwr = 0.0_dp
      end if
      if (any(reff)) call update_tau(xb, cv)
      nmask = count(u .neqv. u0)
      dsig = maxval(abs(sigma_g/sg0 - 1.0_dp)); dtau = maxval(abs(tau_re - tau0))
      if (trace) then
        gmax = maxloc(abs(sigma_g/sg0 - 1.0_dp), 1)
        print '(A,I5,F11.4,F11.3,F10.3,F14.3,ES9.1,I6,ES13.3,ES10.2,A,I4,5F8.4)', ' TRACE', k, xb(7)/1.0d6, last_chi2, &
            last_prior, last_chi2 + last_prior, last_gn_dec, nmask, dsig, dtau, '  group', gmax, tau_re
        do i = 1, nobs
          if (u(i) .neqv. u0(i)) print '(A,A12,A,L2,A,F9.3,A,F8.4,A,I4)', '   TRACE flip ', obs(i)%id, ' in', u(i), &
              '  r/sigma', r(i)/sigma_g(obs(i)%group), '  sigma', sigma_g(obs(i)%group), '  group', obs(i)%group
        end do
      end if
      if (verbose) print '(A,I5,F11.4,F11.3,F10.3,F17.6,ES9.1,I6,ES13.3,ES10.2)', ' OUTER', k, xb(7)/1.0d6, last_chi2, &
          last_prior, last_chi2 + last_prior, last_gn_dec, nmask, dsig, dtau
      ! stopping test: hard clipping, no reading in or out and the sigmas (relative) and spreads
      ! (arcmin) changed by < 1e-3; Huber, the weights, sigmas and spreads by < 1e-4 and a_E by
      ! < 1000 km, over three passes in a row
      tol = merge(1.0d-4, 1.0d-3, huber_outer)
      if (huber_outer .and. k > 1) then
        if (abs(hist(k) - hist(k - 1)) > 1.0d3) dwr = max(dwr, 1.0_dp)
      end if
      if (nmask == 0 .and. dsig < tol .and. dtau < tol .and. dwr < tol) then
        nok = nok + 1
      else
        nok = 0
      end if
      if (nok >= 3 .and. obj_window_ok(ohist, k, OBJ_TOL)) then
        outer_conv = .true.; exit
      end if
    end do
    outer_passes = min(k, outer_max)
    outer_lo = minval(hist(max(1, outer_passes - 9):outer_passes))
    outer_hi = maxval(hist(max(1, outer_passes - 9):outer_passes))
    outer_lo3 = minval(hist(max(1, outer_passes - 2):outer_passes))
    outer_hi3 = maxval(hist(max(1, outer_passes - 2):outer_passes))
    outer_orange = -1.0_dp
    if (outer_passes >= 3) outer_orange = maxval(rnd6(ohist(outer_passes - 2:outer_passes))) - &
        minval(rnd6(ohist(outer_passes - 2:outer_passes)))
    ! the last pass's fit with the renewed weights
    freeze_sigma = .true.; freeze_use = .true.; freeze_wr = huber_outer
    probe_now = gn_probe .and. verbose .and. conv_check
    call fit_lm(xb, v, act, 4.0_dp, cv, u, rr, .false.)
    probe_now = .false.
    freeze_sigma = .false.; freeze_use = .false.; freeze_wr = .false.
    if (verbose) then
      outer_conv_main = outer_conv
      if (outer_conv) then
        print '(A,F11.4,A,I4,A,2F10.3,A,2F10.3,A,F12.6,A)', ' OUTER RESULT a_E ', xb(7)/1.0d6, &
            ' M km: stopping test met after', outer_passes, ' passes (a_E over the last 3:', outer_lo3/1.0d6, &
            outer_hi3/1.0d6, '; last 10:', outer_lo/1.0d6, outer_hi/1.0d6, '; objective range over the last 3:', &
            outer_orange, ')'
      else
        print '(A,F11.4,A,I4,A,2F10.3,A,F12.6)', ' OUTER RESULT a_E ', xb(7)/1.0d6, ' M km: NOT converged after', &
            outer_passes, ' passes; last passes between', outer_lo/1.0d6, outer_hi/1.0d6, &
            ' M km; objective range over the last 3:', outer_orange
      end if
      call print_conv('outer, final fixed-weight fit', xb)
      write(*, '(A,*(ES20.11))') ' OUTER_BLIND ', xb(1:np_out())
      if (gn_probe .and. conv_check) call reopt_probe()
    end if
  contains
    ! DIAGNOSTIC (TYCHO_GN_PROBE): the same fixed-weight fit (weights, readings, sigmas and limb
    ! choices held) started again with a_E moved by the Gauss-Newton step and by half of it; does
    ! it find a lower objective, or come back?  The state is restored afterwards.
    subroutine reopt_probe()
      real(dp) :: xs(NP), xt(NP), cvt(NP,NP), f0, dae, fr(3), sg_s(NG), wr_s(MAXOBS), rr2
      real(dp) :: lc2, lp2, lg2, ld2, ll2
      logical :: ut(nobs)
      character(len=1) :: lc_s(MAXOBS), nf_s(MAXOBS), rf_s(MAXOBS)
      integer :: q, li2, lpa2, lf2
      xs = xb; f0 = last_chi2 + last_prior; dae = last_gn_dae
      lc2 = last_chi2; lp2 = last_prior; lg2 = last_gn_dec; ld2 = last_gn_dae; ll2 = last_lam
      li2 = last_iters; lpa2 = last_passes; lf2 = last_nflip
      sg_s = sigma_g; wr_s = wr_fix
      lc_s = lchoice; nf_s = nfchoice; rf_s = rfchoice
      fr = [1.0_dp, 0.5_dp, -0.5_dp]
      ! TYCHO_REOPT_DAE="d1,d2,d3" (M km): absolute displacements of a_E instead of fractions of the
      ! final GN step
      block
        character(len=64) :: ev
        integer :: st, ios
        real(dp) :: dd(3)
        call get_environment_variable('TYCHO_REOPT_DAE', ev, status=st)
        if (st == 0 .and. len_trim(ev) > 0) then
          read(ev, *, iostat=ios) dd
          if (ios /= 0) stop 'TYCHO_REOPT_DAE: three numbers (M km) expected'
          dae = 1.0d6; fr = dd
        end if
      end block
      print '(A,F11.4,A,F14.4)', '   REOPT PROBE from the final fit: a_E', xb(7)/1.0d6, '  objective', f0
      do q = 1, 3
        xt = xs; xt(7) = xs(7) + fr(q)*dae; ut = u
        freeze_sigma = .true.; freeze_use = .true.; freeze_wr = huber_outer; hold_initial_choices = .true.
        lchoice = lc_s; nfchoice = nf_s; rfchoice = rf_s
        call fit_lm(xt, v, act, 4.0_dp, cvt, ut, rr2, .false.)
        freeze_sigma = .false.; freeze_use = .false.; freeze_wr = .false.; hold_initial_choices = .false.
        print '(A,F6.2,A,F11.4,A,F11.4,A,F14.4,A,F12.4,A,I3,A,I2,A,ES10.3,A,F10.4,A,I5)', '   REOPT PROBE start a_E +', &
            fr(q), ' x GN step:', (xs(7) + fr(q)*dae)/1.0d6, ' -> a_E', xt(7)/1.0d6, '  objective', &
            last_chi2 + last_prior, '  (final fit + ', last_chi2 + last_prior - f0, ')  iters', last_iters, &
            '  passes', last_passes, '  GN dec', last_gn_dec, '  GN da_E', last_gn_dae/1.0d6, '  flips', last_nflip
      end do
      sigma_g = sg_s; wr_fix = wr_s; lchoice = lc_s; nfchoice = nf_s; rfchoice = rf_s
      last_chi2 = lc2; last_prior = lp2; last_gn_dec = lg2; last_gn_dae = ld2; last_lam = ll2
      last_iters = li2; last_passes = lpa2; last_nflip = lf2
      call predict_all(xs, p)
    end subroutine
  end subroutine

  ! Focused checks of the distances to a named limb (mode selftest):
  ! the Moon on the meridian, a star 5 deg north or south of it; the north
  ! limb (A) of a star to the north is the near limb, of a star to the south
  ! the far one, and B the other way; the side held with the choices
  ! (nfchoice) is used while they are frozen.  Stops with status 1 on a
  ! failure.
  ! The Moon's seed window (stage 2): the ten days [t, t + 10] holding the most Moon readings, t a
  ! reading's moment; ties go to the earliest t, so the choice does not depend on the order of the file.
  ! tc = t + 5 (not rounded here); nbest = 0 and tc = 0 when there is no Moon reading.
  subroutine moon_seed(jd, tc, nbest)
    real(dp), intent(in) :: jd(:)
    real(dp), intent(out) :: tc
    integer, intent(out) :: nbest
    integer :: k, nw
    real(dp) :: t0
    nbest = 0; tc = 0.0_dp; t0 = huge(1.0_dp)
    do k = 1, size(jd)
      nw = count(jd >= jd(k) .and. jd <= jd(k) + 10.0_dp)
      if (nw > nbest .or. (nw == nbest .and. jd(k) < t0)) then
        nbest = nw; t0 = jd(k)
      end if
    end do
    if (nbest > 0) tc = t0 + 5.0_dp
  end subroutine

  subroutine self_test()
    type(reading) :: o
    real(dp) :: x(NP), rs(3), rm(3), ve(3), pC, p, sd, H, d, dsn, ds2
    integer :: nfail, k
    character(len=1), parameter :: PT(4) = ['A', 'B', 'N', 'F']
    nfail = 0
    x = 0.0_dp; x(18) = 1.0_dp; x(19) = 1.0_dp; x(7) = 1.496d8; call one_scales(x)
    use_phase = .false.; use_dfar = .false.; use_mfar = .false.; use_mdist = .false.; use_aberr = .false.
    o%id = 'selftest'; o%year = 1587; o%body = 2; o%qty = 'DIST'; o%refkind = 'STAR'; o%refpoint = 'C'
    o%M = 0.0_dp; o%M(1,1) = 1.0_dp; o%M(2,2) = 1.0_dp; o%M(3,3) = 1.0_dp; o%last = 0.0_dp
    rm = [384400.0_dp, 0.0_dp, 0.0_dp]; rs = [0.0_dp, -1.496d8, 0.0_dp]; ve = 0.0_dp
    call set_site(x, o%year)
    call topo(rm, ve, o, H, d, sd, MOON_RADIUS)
    cur_i = 0
    do k = 1, 2
      dsn = merge(5.0_dp, -5.0_dp, k == 1)          ! star north, then south of the Moon
      o%sra = 0.0_dp; o%sdec = d + dsn
      o%point = 'C'; pC = predict_pt(o, x, rs, rm, ve)
      ! a north limb with the star north is near: the centre distance less sd
      o%point = 'A'; p = predict_pt(o, x, rs, rm, ve)
      ds2 = merge(-sd, sd, k == 1)
      call chk('north limb', p - pC, ds2)
      o%point = 'B'; p = predict_pt(o, x, rs, rm, ve)
      call chk('south limb', p - pC, -ds2)
    end do
    ! the north limb must not be taken in altitude: the Moon on the meridian
    ! north of the zenith (declination 70), the star 5 deg further north and
    ! so lower: U is the far limb, A the near one
    rm = 384400.0_dp*[cos(70.0_dp*DEG2RAD), 0.0_dp, sin(70.0_dp*DEG2RAD)]
    call topo(rm, ve, o, H, d, sd, MOON_RADIUS)
    o%sra = 0.0_dp; o%sdec = d + 5.0_dp
    o%point = 'C'; pC = predict_pt(o, x, rs, rm, ve)
    o%point = 'A'; p = predict_pt(o, x, rs, rm, ve); call chk('north limb, star north and lower', p - pC, -sd)
    o%point = 'U'; p = predict_pt(o, x, rs, rm, ve); call chk('upper limb, star north and lower', p - pC, sd)
    ! held sides: frozen choice F for reading 1 overrides the geometry
    cur_i = 1; nfchoice(1) = 'F'; choice_frozen = .true.
    o%point = 'A'; p = predict_pt(o, x, rs, rm, ve); call chk('north limb, side held far', p - pC, sd)
    choice_frozen = .false.
    p = predict_pt(o, x, rs, rm, ve); call chk('north limb, side decided again', p - pC, -sd)
    call chk('side recorded', merge(1.0_dp, 0.0_dp, nfchoice(1) == 'N'), 1.0_dp)
    ! a limb not named (n) with the lit-limb rule: the Moon at RA 0, the Sun
    ! 90 deg to the west (RA -90); a star 3 deg west (sunward) is read to the
    ! near limb, one 3 deg east to the far limb; farlimb must follow the
    ! choice whatever the order of the candidates (a choice not yet made)
    use_phase = .true.; lit_rule = .true.; choice_frozen = .false.; fix_choice = .false.
    rm = [384400.0_dp, 0.0_dp, 0.0_dp]; rs = [0.0_dp, -1.496d8, 0.0_dp]
    call topo(rm, ve, o, H, d, sd, MOON_RADIUS)
    do k = 1, 2
      dsn = merge(-3.0_dp, 3.0_dp, k == 1)          ! star RA: west, then east of the Moon
      o%sra = dsn; o%sdec = d
      cur_i = 1; lchoice(1) = '?'; farlimb(1) = (k == 1)
      o%point = 'n'; p = predict_one(o, x, rs, rm, ve, 1)
      if (k == 1) then
        call chk('unnamed limb, star sunward: near chosen', merge(1.0_dp, 0.0_dp, lchoice(1) == 'N'), 1.0_dp)
        call chk('  farlimb false (near)', merge(1.0_dp, 0.0_dp, .not. farlimb(1)), 1.0_dp)
      else
        call chk('unnamed limb, star away: far chosen', merge(1.0_dp, 0.0_dp, lchoice(1) == 'F'), 1.0_dp)
        call chk('  farlimb true (far)', merge(1.0_dp, 0.0_dp, farlimb(1)), 1.0_dp)
      end if
      ! a named west limb: near with the star west, far with it east
      farlimb(1) = (k == 1)
      o%point = 'W'; p = predict_one(o, x, rs, rm, ve, 1)
      call chk('  named west limb: farlimb from the side', merge(1.0_dp, 0.0_dp, farlimb(1) .eqv. (k == 2)), 1.0_dp)
    end do
    use_phase = .false.; lit_rule = .false.
    cur_i = 0
    ! the outer loop's objective window (E10's last passes: a_E fixed, objective 0.023 apart)
    block
      real(dp) :: oh(6)
      oh = [32628.960_dp, 32628.946_dp, 32628.969_dp, 32628.968_dp, 32628.965_dp, 32628.962_dp]
      call chk('objective window: E10 passes 82-84 (0.023) not stable', merge(1.0_dp, 0.0_dp, &
          obj_window_ok(oh, 3, OBJ_TOL)), 0.0_dp)
      call chk('  passes 83-85 (.946 .969 .968) not stable', merge(1.0_dp, 0.0_dp, obj_window_ok(oh(2:4), 3, OBJ_TOL)), &
          0.0_dp)
      call chk('  later passes within 0.007: stable', merge(1.0_dp, 0.0_dp, obj_window_ok(oh, 6, OBJ_TOL)), 1.0_dp)
      call chk('  fewer than three passes: not stable', merge(1.0_dp, 0.0_dp, obj_window_ok(oh, 2, OBJ_TOL)), 0.0_dp)
      call chk('  range at the printed resolution', rnd6(0.0100004_dp) - rnd6(0.0_dp), 0.01_dp)
    end block
    ! the Moon's seed window: densest ten days, ties to the earliest, independent of the order
    block
      real(dp) :: tcs
      integer :: nb
      call moon_seed([100.0_dp, 3.0_dp, 101.0_dp, 1.0_dp, 105.0_dp, 2.0_dp, 50.0_dp], tcs, nb)
      call chk('moon seed: tie of 3 and 3 goes to the earliest', tcs, 6.0_dp)
      call chk('  its count', real(nb, dp), 3.0_dp)
      call moon_seed([1.0_dp, 2.0_dp, 3.0_dp, 50.0_dp, 100.0_dp, 101.0_dp, 105.0_dp], tcs, nb)
      call chk('  same readings in another order', tcs, 6.0_dp)
      call moon_seed([1.0_dp, 30.0_dp, 31.0_dp, 39.0_dp, 41.5_dp], tcs, nb)
      call chk('  densest window wins (30-40: 3)', tcs, 35.0_dp)
      call moon_seed([real(dp) ::], tcs, nb)
      call chk('  no Moon readings: count 0', real(nb, dp), 0.0_dp)
    end block
    if (nfail > 0) then
      print '(A,I3,A)', ' SELFTEST FAILED (', nfail, ')'
      stop 1
    end if
    print '(A)', ' SELFTEST PASSED'
  contains
    subroutine chk(name, got, want)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: got, want
      logical :: ok
      ok = abs(got - want) < 1.0d-9
      print '(A,A,A,2F14.9,A)', '   ', name, ': ', got*60.0_dp, want*60.0_dp, merge(' ok  ', ' FAIL', ok)
      if (.not. ok) nfail = nfail + 1
    end subroutine
  end subroutine

  ! one line on how the last fit_lm ended (see last_prior, last_gn_dec)
  subroutine print_conv(tag, x)
    character(len=*), intent(in) :: tag
    real(dp), intent(in) :: x(NP)
    print '(A,A,A,F11.4,A,F12.3,A,F10.3,A,F12.3,A,I2,A,I3,A,ES8.1,A,I4,A,ES10.3,A,F10.4)', '   CONV ', tag, &
        ':  a_E ', x(7)/1.0d6, ' Mkm  chi2 ', last_chi2, ' + prior ', last_prior, ' = ', last_chi2 + last_prior, &
        '  passes', last_passes, ' iters', last_iters, ' lambda ', last_lam, ' flips', last_nflip, &
        '  GN dec ', last_gn_dec, '  GN da_E ', last_gn_dae/1.0d6
  end subroutine

  ! command argument n, or the procedure's own choice in mode alien
  subroutine get_arg(n, arg)
    integer, intent(in) :: n
    character(len=*), intent(out) :: arg
    if (.not. alien) then
      call get_command_argument(n, arg); return
    end if
    select case (n)
    case (7); arg = 'blind'
    case (9)
      arg = 'scratch'
      block
        integer :: st
        character(len=256) :: mv
        call get_environment_variable('TYCHO_START', mv, status=st)
        if (st /= 0 .or. len_trim(mv) == 0) call get_environment_variable('TYCHO_ALIEN_START', mv, status=st)
        if (st == 0 .and. len_trim(mv) > 0) arg = 'fromfile'
      end block
    case (10); arg = 'clock'
    case (11)
      arg = ALIEN_MODEL
      block
        integer :: st
        character(len=256) :: mv
        call get_environment_variable('TYCHO_MODEL', mv, status=st)
        if (st /= 0 .or. len_trim(mv) == 0) call get_environment_variable('TYCHO_ALIEN_MODEL', mv, status=st)
        if (st == 0 .and. len_trim(mv) > 0) arg = mv
      end block
    case (12)
      arg = ALIEN_SUBSET
      block
        integer :: st
        character(len=256) :: mv
        call get_environment_variable('TYCHO_SUBSET', mv, status=st)
        if (st /= 0 .or. len_trim(mv) == 0) call get_environment_variable('TYCHO_ALIEN_SUBSET', mv, status=st)
        if (st == 0 .and. len_trim(mv) > 0) arg = mv
      end block
    case default; call get_command_argument(n, arg)
    end select
  end subroutine

  ! spread of the prior of parameter k (0: no prior)
  real(dp) function prior_tau(k)
    integer, intent(in) :: k
    integer :: kind
    prior_tau = 0.0_dp
    if (k <= 95) return
    kind = (k - 96)/NMON + 1
    if (k > IST0) kind = 5
    if (k > IDL0) return                      ! the lit/dark offsets: no prior
    if (kind >= 1 .and. kind <= 5) then
      if (reff(kind)) prior_tau = tau_re(kind)
    end if
  end function

  ! the spreads of the random effects from the campaigns' values and their
  ! uncertainties (one EM step): tau^2 = mean(x^2 + var) over campaigns
  ! that have readings of the kind
  subroutine update_tau(x, cv)
    real(dp), intent(in) :: x(NP), cv(NP,NP)
    integer :: kind, w, k, n
    real(dp) :: s
    do kind = 1, 5
      if (.not. reff(kind)) cycle
      s = 0.0_dp; n = 0
      do w = 1, merge(2*NSTAR, NMON, kind == 5)
        k = 95 + (kind - 1)*NMON + w
        if (kind == 5) k = IST0 + w
        if (cv(k, k) <= 0.0_dp) cycle
        s = s + x(k)**2 + cv(k, k); n = n + 1
      end do
      if (n > 0) tau_re(kind) = max(sqrt(s/n), 0.05_dp)
    end do
  end subroutine

  ! switch one per-campaign correction on or off (and with it the year's
  ! own offset of the same kind, the other way)
  subroutine switch_corr(name, on)
    character(len=*), intent(in) :: name
    logical, intent(in) :: on
    integer :: k1
    select case (trim(name))
    case ('mdec')
      use_mdec = on; param_on(96:95 + NMON) = on
      param_on([16, 17, 30]) = .not. on
      do k1 = 4, NY
        if (k1 > 8 .and. .not. year_used(YEARS(k1))) cycle
        param_on(ip_year(YEARS(k1), 1)) = .not. on
      end do
    case ('malt')
      use_malt = on; param_on(96 + NMON:95 + 2*NMON) = on
      param_on(15) = .not. on
      do k1 = 4, NY
        if (k1 > 8 .and. .not. year_used(YEARS(k1))) cycle
        if (peryear) param_on(ip_year(YEARS(k1), 0)) = .not. on
      end do
    case ('mdist')
      use_mdist = on; param_on(96 + 2*NMON:95 + 3*NMON) = on
    case ('mfar')
      use_mfar = on; param_on(96 + 3*NMON:IST0) = on
    end select
  end subroutine

  ! "tgroup": the Moon's readings weighted in three timing classes, each
  ! with its own scatter: timed by stars (S), by local time and the Sun (A),
  ! meridian transits (M)
  subroutine set_time_groups()
    integer :: i, c
    do i = 1, nall
      if (obs_all(i)%body /= 2 .or. obs_all(i)%group > NGB) cycle
      c = index('SAM', obs_all(i)%tkind) - 1
      obs_all(i)%group = obs_all(i)%group + NGB*max(c, 0)
    end do
    do i = 1, nobs
      if (obs(i)%body /= 2 .or. obs(i)%group > NGB) cycle
      c = index('SAM', obs(i)%tkind) - 1
      obs(i)%group = obs(i)%group + NGB*max(c, 0)
    end do
  end subroutine

  ! 30-day window of a moment (1..NMON)
  integer function mon_of(jd)
    real(dp), intent(in) :: jd
    mon_of = max(1, min(NMON, int((jd - 2300000.5_dp)/win_days) + 1))
  end function

  subroutine init_names()
    integer :: k
    PNAME = ' '
    PNAME(1:95) = PNAME0
    do k = 9, NY
      write(PNAME(NP0 + 9*(k - 9) + 1), '(A,I4)') 'ya', YEARS(k)
      write(PNAME(NP0 + 9*(k - 9) + 2), '(A,I4)') 'yd', YEARS(k)
      write(PNAME(NP0 + 9*(k - 9) + 3), '(A,I4)') 'yr', YEARS(k)
      write(PNAME(NP0 + 9*(k - 9) + 4), '(A,I4)') 'yf', YEARS(k)
      write(PNAME(NP0 + 9*(k - 9) + 5), '(A,I4)') 'yl', YEARS(k)
      write(PNAME(NP0 + 9*(k - 9) + 6), '(A,I4)') 'yt', YEARS(k)
      write(PNAME(NP0 + 9*(k - 9) + 7), '(A,I4)') 'yu', YEARS(k)
      write(PNAME(NP0 + 9*(k - 9) + 8), '(A,I4)') 'yq', YEARS(k)
      write(PNAME(NP0 + 9*(k - 9) + 9), '(A,I4)') 'yz', YEARS(k)
    end do
    do k = 1, NMON
      write(PNAME(95 + k), '(A,I3.3)') 'dd', k
      write(PNAME(95 + NMON + k), '(A,I3.3)') 'da', k
      write(PNAME(95 + 2*NMON + k), '(A,I3.3)') 'di', k
      write(PNAME(95 + 3*NMON + k), '(A,I3.3)') 'df', k
    end do
    do k = 1, NSTAR
      write(PNAME(IST0 + 2*k - 1), '(A,I2.2)') 'stE', k
      write(PNAME(IST0 + 2*k), '(A,I2.2)') 'stN', k
    end do
    PNAME(IDL0 + 1) = 'd_lit'; PNAME(IDL0 + 2) = 'd_dark'; PNAME(IDL0 + 3) = 'm_ra'; PNAME(IDL0 + 4) = 'df_ab'
  end subroutine

  ! declination offset of a year
  integer function ip_dec(year)
    integer, intent(in) :: year
    ip_dec = 17
    if (year == 1586) ip_dec = 16
    if (year == 1594) ip_dec = 30
    if (ip_year(year, 1) > 0) ip_dec = ip_year(year, 1)
  end function

  ! quadrant tilt (j = 0) and azimuth zero (j = 1) of a year
  integer function ip_ew(year, j)
    integer, intent(in) :: year, j
    if (yidx(year) >= 4) then
      ip_ew = ip_year(year, 7 + j)
    else
      ip_ew = 37 + 3*j + yidx(year) - 1
    end if
  end function

  integer function qindex(q)
    character(len=*), intent(in) :: q
    integer :: k
    qindex = 0
    do k = 1, NQ
      if (trim(q) == trim(QNAMES(k))) qindex = k
    end do
  end function

  subroutine eq_to_hor(H, d, a, A_az)
    real(dp), intent(in) :: H, d
    real(dp), intent(out) :: a, A_az
    real(dp) :: hr, dr, p, sa
    hr = H*DEG2RAD; dr = d*DEG2RAD; p = lat_deg*DEG2RAD
    sa = sin(p)*sin(dr) + cos(p)*cos(dr)*cos(hr)
    a = asin(max(-1.0_dp, min(1.0_dp, sa)))*RAD2DEG
    A_az = modulo(atan2(-cos(dr)*sin(hr), sin(dr)*cos(p) - cos(dr)*cos(hr)*sin(p))*RAD2DEG, 360.0_dp)
  end subroutine

  subroutine hor_to_eq(a, A_az, H, d)
    real(dp), intent(in) :: a, A_az
    real(dp), intent(out) :: H, d
    real(dp) :: alr, azr, p, sd
    alr = a*DEG2RAD; azr = A_az*DEG2RAD; p = lat_deg*DEG2RAD
    sd = sin(p)*sin(alr) + cos(p)*cos(alr)*cos(azr)
    d = asin(max(-1.0_dp, min(1.0_dp, sd)))*RAD2DEG
    H = atan2(-sin(azr)*cos(alr), cos(p)*sin(alr) - sin(p)*cos(alr)*cos(azr))*RAD2DEG
  end subroutine

  function refraction_deg(alt) result(r)
    real(dp), intent(in) :: alt
    real(dp) :: r
    if (alt < -1.5_dp) then
      r = 0.0_dp; return
    end if
    r = cassini_deg(alt)
  end function

  ! Cassini: a homogeneous shell of height h (Earth radii), index 1 + n1; the
  ! ray at apparent zenith distance z crosses it straight and bends once at
  ! the top.  Input the true altitude; the apparent one is found by iteration.
  function cassini_deg(alt) result(r)
    real(dp), intent(in) :: alt
    real(dp) :: r, n1, h, zt, za, si, so
    integer :: it
    n1 = 2.9d-4*ref_scale; h = 1.3d-3*h_scale
    zt = (90.0_dp - alt)*DEG2RAD; za = zt
    do it = 1, 8
      si = sin(za)/(1.0_dp + h); so = min(1.0_dp, (1.0_dp + n1)*si)
      za = zt - (asin(so) - asin(si))
    end do
    r = (zt - za)*RAD2DEG
  end function

  subroutine refract(H, d, H2, d2)
    real(dp), intent(in) :: H, d
    real(dp), intent(out) :: H2, d2
    real(dp) :: a, A_az
    call eq_to_hor(H, d, a, A_az)
    call hor_to_eq(a + refraction_deg(a), A_az, H2, d2)
  end subroutine

  subroutine limb_point(H, d, sd, pt, H2, d2)
    real(dp), intent(in) :: H, d, sd
    character(len=1), intent(in) :: pt
    real(dp), intent(out) :: H2, d2
    real(dp) :: a, A_az
    H2 = H; d2 = d
    select case (pt)
    case ('U', 'L')
      call eq_to_hor(H, d, a, A_az)
      if (pt == 'U') then
        call hor_to_eq(a + sd, A_az, H2, d2)
      else
        call hor_to_eq(a - sd, A_az, H2, d2)
      end if
    case ('E')
      H2 = H - sd/max(cos(d*DEG2RAD), 1.0d-6)
    case ('W')
      H2 = H + sd/max(cos(d*DEG2RAD), 1.0d-6)
    case ('A')                                ! the limb toward the north pole
      d2 = d + sd
    case ('B')                                ! toward the south pole
      d2 = d - sd
    end select
  end subroutine

  ! Hour angle and declination as read on an armillary sphere whose polar
  ! axis is tilted by am (along the meridian) and ae (east-west), arcmin
  subroutine armil(H, d, x, year, H2, d2)
    real(dp), intent(in) :: H, d, x(NP)
    integer, intent(in) :: year
    real(dp), intent(out) :: H2, d2
    real(dp) :: u(3), v(3), am, ae
    integer :: k
    if (.not. use_armil) then
      H2 = H; d2 = d; return
    end if
    if (yidx(year) >= 4) then
      k = ip_year(year, 5) - 31
    else
      k = 2*(yidx(year) - 1)
    end if
    am = x(31 + k)/60.0_dp*DEG2RAD; ae = x(32 + k)/60.0_dp*DEG2RAD
    u = [cos(d*DEG2RAD)*cos(H*DEG2RAD), cos(d*DEG2RAD)*sin(H*DEG2RAD), sin(d*DEG2RAD)]
    v = [u(1)*cos(am) - u(3)*sin(am), u(2), u(1)*sin(am) + u(3)*cos(am)]
    u = [v(1), v(2)*cos(ae) + v(3)*sin(ae), -v(2)*sin(ae) + v(3)*cos(ae)]
    H2 = atan2(u(2), u(1))*RAD2DEG
    d2 = asin(max(-1.0_dp, min(1.0_dp, u(3))))*RAD2DEG
  end subroutine

  ! Unit direction (east, north) on the sky from (H1, d1) toward (H2, d2)
  subroutine sky_dir(H1, d1, H2, d2, ue, un)
    real(dp), intent(in) :: H1, d1, H2, d2
    real(dp), intent(out) :: ue, un
    real(dp) :: da, n
    da = -(H2 - H1)*DEG2RAD                ! right ascension grows eastward, hour angle westward
    ue = sin(da)*cos(d2*DEG2RAD)
    un = cos(d1*DEG2RAD)*sin(d2*DEG2RAD) - sin(d1*DEG2RAD)*cos(d2*DEG2RAD)*cos(da)
    n = max(sqrt(ue*ue + un*un), 1.0d-12); ue = ue/n; un = un/n
  end subroutine

  ! Apparent semidiameter of the lit Moon in the direction of limb point pt
  ! (U, L in altitude; E, W; N toward, F away from (Hx, dx)); sd for the full
  ! disk.  Sun at (Hs, ds).  On the dark side the lit figure reaches
  ! sd*sqrt(cos^2 phi + max(cos i, 0)^2 sin^2 phi), phi from the line of the
  ! horns, i the phase angle (about 180 deg - elongation).
  function lit_sd(pt, H, d, sd, Hs, ds, Hx, dx) result(sdl)
    character(len=1), intent(in) :: pt
    real(dp), intent(in) :: H, d, sd, Hs, ds, Hx, dx
    real(dp) :: sdl, se, sn, ue, un, a, A_az, H2, d2, ct, cp, ci, n
    sdl = sd
    lsd_dark = .false.
    if (.not. use_phase) return
    select case (pt)
    case ('U', 'L')
      call eq_to_hor(H, d, a, A_az)
      call hor_to_eq(a + 0.05_dp, A_az, H2, d2)
      ue = -wrap180(H2 - H)*cos(d*DEG2RAD); un = d2 - d
      n = max(sqrt(ue*ue + un*un), 1.0d-12); ue = ue/n; un = un/n
      if (pt == 'L') then
        ue = -ue; un = -un
      end if
    case ('E'); ue = 1.0_dp; un = 0.0_dp
    case ('W'); ue = -1.0_dp; un = 0.0_dp
    case ('A'); ue = 0.0_dp; un = 1.0_dp
    case ('B'); ue = 0.0_dp; un = -1.0_dp
    case ('N', 'F')
      call sky_dir(H, d, Hx, dx, ue, un)
      if (pt == 'F') then
        ue = -ue; un = -un
      end if
    case default
      return
    end select
    call sky_dir(H, d, Hs, ds, se, sn)
    ct = ue*se + un*sn
    lsd_ct = ct
    if (ct >= 0.0_dp) then                   ! the lit side: the limb itself
      if (use_ld .and. .not. use_ldns) sdl = sd + ld_lit/60.0_dp
      return
    end if
    lsd_dark = .true.
    cp = abs(-ue*sn + un*se)                 ! cos of the angle to the line of the horns
    ci = max(-cos(sep(H, d, Hs, ds)*DEG2RAD), 0.0_dp)   ! cos(phase angle) on a gibbous Moon
    sdl = sd*sqrt(cp*cp + ci*ci*ct*ct)
    if (use_ld) sdl = max(sdl - ld_dark/60.0_dp, 0.0_dp)
    if (use_ldns .and. pt == 'A') sdl = max(sdl - ld_lit/60.0_dp, 0.0_dp)
    if (use_ldns .and. pt == 'B') sdl = max(sdl - ld_dark/60.0_dp, 0.0_dp)
  end function

  function sep(H1, d1, H2, d2) result(s)
    real(dp), intent(in) :: H1, d1, H2, d2
    real(dp) :: s, c
    c = sin(d1*DEG2RAD)*sin(d2*DEG2RAD) + cos(d1*DEG2RAD)*cos(d2*DEG2RAD)*cos((H1-H2)*DEG2RAD)
    s = acos(max(-1.0_dp, min(1.0_dp, c)))*RAD2DEG
  end function

  function side(H1, d1, H2, d2, pt) result(s)
    ! positive when (H2, d2) lies on the named side of (H1, d1)
    real(dp), intent(in) :: H1, d1, H2, d2
    character(len=1), intent(in) :: pt
    real(dp) :: s, a1, a2, A_az, dx
    s = 0.0_dp
    select case (pt)
    case ('E', 'W')
      dx = wrap180(H2 - H1)*cos(d1*DEG2RAD)
      s = dx
      if (pt == 'E') s = -dx
    case ('U', 'L')
      call eq_to_hor(H1, d1, a1, A_az)
      call eq_to_hor(H2, d2, a2, A_az)
      s = a2 - a1
      if (pt == 'L') s = a1 - a2
    case ('A', 'B')                           ! toward the north / south pole
      s = d2 - d1
      if (pt == 'B') s = d1 - d2
    end select
  end function

  ! ── Kepler ──────────────────────────────────────────────────────────
  function solve_kepler(M_in, ecc) result(E)
    real(dp), intent(in) :: M_in, ecc
    real(dp) :: E, M, dE
    integer :: it
    M = modulo(M_in, TAU); E = M
    if (ecc > 0.8_dp) E = PI
    do it = 1, 50
      dE = (E - ecc*sin(E) - M) / (1.0_dp - ecc*cos(E))
      E = E - dE
      if (abs(dE) < 1.0d-15) exit
    end do
  end function

  subroutine kepler_to_cart(a, ecc, inc, raan, argp, M, mu, r, v)
    real(dp), intent(in) :: a, ecc, inc, raan, argp, M, mu
    real(dp), intent(out) :: r(3), v(3)
    real(dp) :: E, nu, rm, hm, rp(2), vp(2), cO, sO, ci, si, cw, sw
    E = solve_kepler(M, ecc)
    nu = atan2(sqrt(1.0_dp - ecc**2)*sin(E), cos(E) - ecc)
    rm = a*(1.0_dp - ecc*cos(E))
    hm = sqrt(mu*a*(1.0_dp - ecc**2))
    rp = [rm*cos(nu), rm*sin(nu)]
    vp = [-(mu/hm)*sin(nu), (mu/hm)*(ecc + cos(nu))]
    cO = cos(raan); sO = sin(raan); ci = cos(inc); si = sin(inc); cw = cos(argp); sw = sin(argp)
    r(1) = (cO*cw - sO*sw*ci)*rp(1) + (-cO*sw - sO*cw*ci)*rp(2)
    r(2) = (sO*cw + cO*sw*ci)*rp(1) + (-sO*sw + cO*cw*ci)*rp(2)
    r(3) = (sw*si)*rp(1) + (cw*si)*rp(2)
    v(1) = (cO*cw - sO*sw*ci)*vp(1) + (-cO*sw - sO*cw*ci)*vp(2)
    v(2) = (sO*cw + cO*sw*ci)*vp(1) + (-sO*sw + cO*cw*ci)*vp(2)
    v(3) = (sw*si)*vp(1) + (cw*si)*vp(2)
  end subroutine

  subroutine cart_to_kepler(r, v, mu, a, ecc, inc, raan, argp, M0)
    real(dp), intent(in) :: r(3), v(3), mu
    real(dp), intent(out) :: a, ecc, inc, raan, argp, M0
    real(dp) :: h(3), n(3), ev(3), rm, hm, nm, nu, E, cnu
    rm = norm2(r)
    h = [r(2)*v(3) - r(3)*v(2), r(3)*v(1) - r(1)*v(3), r(1)*v(2) - r(2)*v(1)]
    hm = norm2(h)
    n = [-h(2), h(1), 0.0_dp]; nm = norm2(n)
    ev(1) = (v(2)*h(3) - v(3)*h(2))/mu - r(1)/rm
    ev(2) = (v(3)*h(1) - v(1)*h(3))/mu - r(2)/rm
    ev(3) = (v(1)*h(2) - v(2)*h(1))/mu - r(3)/rm
    ecc = norm2(ev)
    a = -mu/(2.0_dp*(0.5_dp*dot_product(v, v) - mu/rm))
    inc = acos(max(-1.0_dp, min(1.0_dp, h(3)/hm)))
    raan = modulo(atan2(n(2), n(1)), TAU)
    cnu = max(-1.0_dp, min(1.0_dp, dot_product(n, ev)/(nm*ecc)))
    argp = acos(cnu); if (ev(3) < 0.0_dp) argp = TAU - argp
    cnu = max(-1.0_dp, min(1.0_dp, dot_product(ev, r)/(ecc*rm)))
    nu = acos(cnu); if (dot_product(r, v) < 0.0_dp) nu = TAU - nu
    E = atan2(sqrt(1.0_dp - ecc**2)*sin(nu), ecc + cos(nu))
    M0 = modulo(E - ecc*sin(E), TAU)
  end subroutine

  ! ── N-body (Sun, Earth, Moon) ───────────────────────────────────────
  subroutine accel(pos, gm, acc)
    real(dp), intent(in) :: pos(3,NBODY), gm(NBODY)
    real(dp), intent(out) :: acc(3,NBODY)
    real(dp) :: rij(3), r2, f
    integer :: i, j
    acc = 0.0_dp
    do i = 1, NBODY
      do j = i+1, NBODY
        rij = pos(:,j) - pos(:,i)
        r2 = dot_product(rij, rij)
        f = 1.0_dp/(r2*sqrt(r2))
        acc(:,i) = acc(:,i) + gm(j)*rij*f
        acc(:,j) = acc(:,j) - gm(i)*rij*f
      end do
    end do
    if (kepler_moon) then
      ! the Sun pulls the Moon exactly as it pulls the Earth: no solar
      ! perturbation of the geocentric orbit
      rij = pos(:,1) - pos(:,2); r2 = dot_product(rij, rij); f = 1.0_dp/(r2*sqrt(r2))
      acc(:,3) = acc(:,3) - gm(1)*(pos(:,1) - pos(:,3))/norm2(pos(:,1) - pos(:,3))**3 + gm(1)*rij*f
    end if
  end subroutine

  subroutine step4(pos, vel, gm, dt)
    real(dp), intent(inout) :: pos(3,NBODY), vel(3,NBODY)
    real(dp), intent(in) :: gm(NBODY), dt
    real(dp), parameter :: CBRT2 = 2.0_dp**(1.0_dp/3.0_dp)
    real(dp), parameter :: W1 = 1.0_dp/(2.0_dp - CBRT2), W0 = -CBRT2/(2.0_dp - CBRT2)
    real(dp), parameter :: C1 = 0.5_dp*W1, C2 = 0.5_dp*(W0 + W1)
    real(dp) :: acc(3,NBODY)
    pos = pos + C1*dt*vel; call accel(pos, gm, acc); vel = vel + W1*dt*acc
    pos = pos + C2*dt*vel; call accel(pos, gm, acc); vel = vel + W0*dt*acc
    pos = pos + C2*dt*vel; call accel(pos, gm, acc); vel = vel + W1*dt*acc
    pos = pos + C1*dt*vel
  end subroutine

  subroutine propagate(pos, vel, gm, dt_total)
    real(dp), intent(inout) :: pos(3,NBODY), vel(3,NBODY)
    real(dp), intent(in) :: gm(NBODY), dt_total
    integer :: n, k
    real(dp) :: dt
    if (dt_total == 0.0_dp) return
    n = max(1, ceiling(abs(dt_total)/STEP_S))
    dt = dt_total/n
    do k = 1, n
      call step4(pos, vel, gm, dt)
    end do
  end subroutine

  subroutine initial_state(x, pos, vel, gm)
    ! columns: 1 Sun (at rest at origin), 2 Earth, 3 Moon (massless).
    real(dp), intent(in) :: x(NP)
    real(dp), intent(out) :: pos(3,NBODY), vel(3,NBODY), gm(NBODY)
    real(dp) :: mu_se, mu_em, gm_e, gm_m, gm_s, rE(3), vE(3), rM(3), vM(3)
    mu_se = (x(6)/DAY_S)**2 * x(7)**3
    mu_em = (x(13)/DAY_S)**2 * x(14)**3
    gm_m = 0.0_dp
    gm_e = mu_em
    gm_s = mu_se - mu_em
    gm(1:3) = [gm_s, gm_e, gm_m]
    call kepler_to_cart(x(7), x(1), x(2), x(3), x(4), x(5), mu_se, rE, vE)
    call kepler_to_cart(x(14), x(8), x(9), x(10), x(11), x(12), mu_em, rM, vM)
    pos(:,1) = 0.0_dp;            vel(:,1) = 0.0_dp
    pos(:,2) = rE;                vel(:,2) = vE
    pos(:,3) = pos(:,2) + rM;     vel(:,3) = vel(:,2) + vM
  end subroutine

  ! ── Topocentric apparent (H, dec, semidiameter) of a body ───────────
  subroutine topo(rb_icrs, v_earth, o, H, d, sd, radius, geo)
    real(dp), intent(in) :: rb_icrs(3), v_earth(3), radius
    logical, intent(in), optional :: geo   ! no diurnal parallax
    type(reading), intent(in) :: o
    real(dp), intent(out) :: H, d, sd
    real(dp) :: r(3), u(3), dn, rd(3), ob(3), lst, ra
    r = rb_icrs
    dn = norm2(r); u = r/dn
    if (use_aberr) r = r + dn*aberr_fac*(v_earth/C_LIGHT_KMS - u*dot_product(u, v_earth/C_LIGHT_KMS))   ! annual aberration
    rd = matmul(o%M, r)
    lst = o%last*DEG2RAD
    ob = [coslat_rho*cos(lst), coslat_rho*sin(lst), sinlat_rho]
    if (present(geo)) then
      if (geo) ob = 0.0_dp
    end if
    rd = rd - ob
    dn = norm2(rd)
    ra = atan2(rd(2), rd(1))*RAD2DEG
    d = asin(rd(3)/dn)*RAD2DEG
    H = wrap180(o%last - ra)
    sd = asin(radius/dn)*RAD2DEG
  end subroutine

  ! ── Prediction of one reading (deg) ─────────────────────────────────
  ! A limb not named in the logbook (point n: nearer or farther, v: upper
  ! or lower) is the one closer to the reading under this model; the
  ! choice is recorded in lchoice(i) and kept while fix_choice is set.
  function predict_one(o, x, rsun, rmoon, vearth, i) result(p)
    type(reading), intent(in) :: o
    real(dp), intent(in) :: x(NP), rsun(3), rmoon(3), vearth(3)
    integer, intent(in) :: i
    real(dp) :: p, p1, p2
    type(reading) :: o2
    character(len=2) :: cand
    logical :: dark1, dark2
    if (o%point /= 'n' .and. o%point /= 'v') then
      p = predict_pt(o, x, rsun, rmoon, vearth); return
    end if
    cand = merge('NF', 'UL', o%point == 'n')
    o2 = o
    if (fix_choice .or. choice_frozen) then
      o2%point = lchoice(i)
      p = predict_pt(o2, x, rsun, rmoon, vearth); return
    end if
    o2%point = cand(1:1); p1 = predict_pt(o2, x, rsun, rmoon, vearth); dark1 = lsd_dark
    if (o%point == 'n' .and. i > 0) hornang(i) = abs(90.0_dp - acos(max(-1.0_dp, min(1.0_dp, lsd_ct)))*RAD2DEG)
    o2%point = cand(2:2); p2 = predict_pt(o2, x, rsun, rmoon, vearth); dark2 = lsd_dark
    if (lit_rule .and. o%point == 'n' .and. dark1 .neqv. dark2) then
      if (.not. dark1) then
        p = p1; lchoice(i) = cand(1:1)
      else
        p = p2; lchoice(i) = cand(2:2)
      end if
    else if (abs(dresid(o, o%value, p1)) <= abs(dresid(o, o%value, p2))) then
      p = p1; lchoice(i) = cand(1:1)
    else
      p = p2; lchoice(i) = cand(2:2)
    end if
    ! the side effects of predict_pt (farlimb, decdark, lsd_dark, star_dp)
    ! are those of the last candidate evaluated: evaluate the one chosen
    ! again if it was the first (before Nov 2026 every unnamed limb was
    ! marked far, and every unnamed declination limb's darkness was the
    ! lower limb's, whichever was chosen; nofar and nodarkdec used them)
    if (lchoice(i) == cand(1:1)) then
      o2%point = cand(1:1); p = predict_pt(o2, x, rsun, rmoon, vearth)
    end if
  end function

  ! Residual of a reading (arcmin): a sign not printed (sgn ?) is the one
  ! that fits the prediction
  function dresid(o, value, p) result(r)
    type(reading), intent(in) :: o
    real(dp), intent(in) :: value, p
    real(dp) :: r, r2
    r = resid_arcmin(o, value, p)
    if (o%sgn == '?') then
      r2 = resid_arcmin(o, -value, p)
      if (abs(r2) < abs(r)) r = r2
    end if
  end function

  function predict_pt(o, x, rsun, rmoon, vearth) result(p)
    type(reading), intent(in) :: o
    real(dp), intent(in) :: x(NP), rsun(3), rmoon(3), vearth(3)
    real(dp) :: p, H, d, sd, Hl, dl, Hr, dr, a, A_az, Hs, ds, sds, Hc, dc, Ho, dov, Hsun, dsun, sdx, h1, h2
    character(len=1) :: ptd
    if (o%body == 3) then
      ! a clock star's hour angle on the armillae
      call refract(wrap180(o%last - o%sra), o%sdec, Hr, dr)
      call armil(Hr, dr, x, o%year, p, dc)
      return
    end if
    if (o%body == 1) then
      call topo(rsun, vearth, o, H, d, sd, x(7)*sin(SUN_SD_RAD), no_sun_par)
    else
      call topo(rmoon, vearth, o, H, d, sd, MOON_RADIUS*x(iy(18, o%year)))
    end if
    Hsun = 0.0_dp; dsun = 0.0_dp
    if ((use_phase .or. use_irr) .and. o%body == 2) call topo(rsun, vearth, o, Hsun, dsun, sdx, x(7)*sin(SUN_SD_RAD), no_sun_par)
    p = 0.0_dp
    select case (trim(o%qty))
    case ('ALT', 'ALTM')
      if (o%point == 'U' .or. o%point == 'L') then
        call limb_point(H, d, msd(o%point), o%point, Hl, dl)
      else
        Hl = H; dl = d
      end if
      call eq_to_hor(Hl, dl, a, A_az)
      p = a + refraction_deg(a) + x(iy(15, o%year))/60.0_dp
      if (use_malt) p = p + x(95 + NMON + o%win)/60.0_dp
      if (use_ew) p = p + x(ip_ew(o%year, 0))/60.0_dp*sin(A_az*DEG2RAD)
    case ('DEC')
      ! on the armillae the upper and lower limbs of a declination are the
      ! limbs toward the north and the south pole (dec_ns), not in altitude
      ptd = o%point
      if (dec_ns .and. ptd == 'U') ptd = 'A'
      if (dec_ns .and. ptd == 'L') ptd = 'B'
      call limb_point(H, d, msd(ptd), ptd, Hl, dl)
      if (cur_i > 0 .and. o%body == 2) decdark(cur_i) = lsd_dark .and. index('AB', ptd) > 0
      call refract(Hl, dl, Hr, dr)
      call armil(Hr, dr, x, o%year, Hc, dr)
      p = dr + x(ip_dec(o%year))/60.0_dp
      if (use_mdec) p = p + x(95 + o%win)/60.0_dp
    case ('HA')
      call limb_point(H, d, msd(o%point), o%point, Hl, dl)
      call refract(Hl, dl, Hr, dr)
      call armil(Hr, dr, x, o%year, p, dc)
      if (use_mra .and. o%body == 2) p = p + x(IDL0 + 3)/60.0_dp/max(cos(dc*DEG2RAD), 1.0d-6)
    case ('AZ')
      call limb_point(H, d, msd(o%point), o%point, Hl, dl)
      call refract(Hl, dl, Hr, dr)
      call eq_to_hor(Hr, dr, a, A_az)
      p = wrap180(A_az - 180.0_dp)
      if (use_ew) p = p + x(ip_ew(o%year, 1))/60.0_dp
    case ('DIAM')
      p = msd('U') + msd('L')
    case ('DIST', 'RADIFF')
      if (trim(o%refkind) == 'STAR') then
        Hs = wrap180(o%last - o%sra); ds = o%sdec; sds = 0.0_dp
        if (star_aberr .and. use_aberr) then
          block
            real(dp) :: us(3), ab(3)
            us = [cos(ds*DEG2RAD)*cos(o%sra*DEG2RAD), cos(ds*DEG2RAD)*sin(o%sra*DEG2RAD), sin(ds*DEG2RAD)]
            us = matmul(transpose(o%M), us)
            ab = aberr_fac*vearth/C_LIGHT_KMS
            us = us + ab - us*dot_product(us, ab)
            us = matmul(o%M, us)/norm2(us)
            Hs = wrap180(o%last - atan2(us(2), us(1))*RAD2DEG); ds = asin(us(3))*RAD2DEG
          end block
        end if
        if (use_rstar .and. o%star > 0) then
          Hs = Hs - x(IST0 + 2*o%star - 1)/60.0_dp/max(cos(ds*DEG2RAD), 1.0d-6)
          ds = ds + x(IST0 + 2*o%star)/60.0_dp
        end if
      else
        call topo(rsun, vearth, o, Hs, ds, sds, x(7)*sin(SUN_SD_RAD), no_sun_par)
      end if
      if (trim(o%qty) == 'RADIFF') then
        call limb_point(H, d, msd(o%point), o%point, Hl, dl)
        call refract(Hl, dl, Hc, dc)
        call armil(Hc, dc, x, o%year, Hr, dr)
        call limb_point(Hs, ds, sds, o%refpoint, Hl, dl)
        call refract(Hl, dl, Hc, dc)
        call armil(Hc, dc, x, o%year, Ho, dov)
        p = wrap180(Ho - Hr)
        if (use_mra .and. o%body == 2) p = p - x(IDL0 + 3)/60.0_dp/max(cos(dr*DEG2RAD), 1.0d-6)
        if (cur_i > 0 .and. o%star > 0) star_dp(:, cur_i) = [-1.0_dp/max(cos(ds*DEG2RAD), 1.0d-6), 0.0_dp]
      else
        call refract(H, d, Hc, dc)
        call refract(Hs, ds, Ho, dov)
        p = sep(Hc, dc, Ho, dov)
        if (cur_i > 0 .and. o%star > 0) then
          ! the separation's change for a star moved 1' east / north
          star_dp(1, cur_i) = (sep(Hc, dc, Ho - 1.0_dp/60.0_dp/max(cos(dov*DEG2RAD), 1.0d-6), dov) - p)*60.0_dp
          star_dp(2, cur_i) = (sep(Hc, dc, Ho, dov + 1.0_dp/60.0_dp) - p)*60.0_dp
        end if
        if (use_mdist .and. o%body == 2) p = p + x(95 + 2*NMON + o%win)/60.0_dp
        select case (o%point)
        case ('N')
          p = p - lit_sd('N', H, d, sd, Hsun, dsun, Hs, ds)
          if (use_dnear) p = p + x(91)/60.0_dp
          if (cur_i > 0) farlimb(cur_i) = .false.
        case ('F')
          ! a distance to a limb not named, taken as the far one: the same
          ! far-limb excess as a named far limb
          p = p + lit_sd('F', H, d, sd, Hsun, dsun, Hs, ds)
          if (use_dfar) p = p + x(90)/60.0_dp
          if (cur_i > 0) farlimb(cur_i) = .true.
          if (use_mfar .and. o%body == 2) p = p + x(95 + 3*NMON + o%win)/60.0_dp
        case ('U', 'L', 'E', 'W', 'A', 'B')
          ! a named limb: U, L in altitude, E, W, and A, B the north and south
          ! limbs (toward the poles); near when the other body lies on that
          ! side of the Moon, else far; the lit figure's extent in the named
          ! direction
          ptd = merge('N', 'F', side(Hc, dc, Ho, dov, o%point) > 0.0_dp)
          if (cur_i > 0 .and. freeze_side) then
            if (choice_frozen .or. fix_choice) then
              if (nfchoice(cur_i) /= '?') ptd = nfchoice(cur_i)
            else
              nfchoice(cur_i) = ptd
            end if
          end if
          if (ptd == 'N') then
            p = p - msd(o%point)
            if (use_dnear) p = p + x(91)/60.0_dp
            if (cur_i > 0) farlimb(cur_i) = .false.
          else
            p = p + msd(o%point)
            if (use_dfar) p = p + x(90)/60.0_dp
            if (cur_i > 0) farlimb(cur_i) = .true.
            if (use_mfar .and. o%body == 2) p = p + x(95 + 3*NMON + o%win)/60.0_dp
          end if
        end select
        if (o%refpoint /= 'C' .and. sds > 0.0_dp) then
          ptd = merge('N', 'F', side(Ho, dov, Hc, dc, o%refpoint) > 0.0_dp)
          if (cur_i > 0 .and. freeze_side) then
            if (choice_frozen .or. fix_choice) then
              if (rfchoice(cur_i) /= '?') ptd = rfchoice(cur_i)
            else
              rfchoice(cur_i) = ptd
            end if
          end if
          if (ptd == 'N') then
            p = p - sds
          else
            p = p + sds
          end if
        end if
      end if
    end select
  contains
    ! the Moon's (lit) semidiameter toward limb point pt; the full sd for the Sun
    function msd(pt) result(sdl)
      character(len=1), intent(in) :: pt
      real(dp) :: sdl
      real(dp) :: sd2
      sdl = sd
      if (o%body /= 2) return
      sd2 = sd
      if (use_kew .and. index('EWNF', pt) > 0) sd2 = sd*x(89)/x(iy(18, o%year))
      if (use_irr) sd2 = sd2 + x(88)/60.0_dp*0.5_dp*(1.0_dp - cos(sep(H, d, Hsun, dsun)*DEG2RAD))
      if (use_limbo) then
        select case (pt)
        case ('W'); sd2 = sd2 + x(92)/60.0_dp
        case ('E'); sd2 = sd2 + x(93)/60.0_dp
        case ('U', 'A'); sd2 = sd2 + x(94)/60.0_dp
        case ('L', 'B'); sd2 = sd2 + x(95)/60.0_dp
        end select
      end if
      sdl = lit_sd(pt, H, d, sd2, Hsun, dsun, 0.0_dp, 0.0_dp)
    end function
  end function

  ! ── Predictions for all readings for a parameter vector ─────────────
  subroutine predict_all(x, pred)
    real(dp), intent(in) :: x(NP)
    real(dp), intent(out) :: pred(nobs)
    real(dp) :: pos0(3,NBODY), vel0(3,NBODY), gm(NBODY), pos(3,NBODY), vel(3,NBODY), t
    real(dp) :: key(KEYN)
    integer :: k, i
    call initial_state(x, pos0, vel0, gm)
    ! x(IDL0+4) ('fitaberr'): the aberration's size fitted, a factor (1 + x) on v_E/c
    aberr_fac = aberr_scale*(1.0_dp + x(IDL0 + 4))
    if (aberr_ae > 0.0_dp) aberr_fac = aberr_fac*aberr_ae*1.0d6/x(7)
    ! the same orbits for the same readings (only instrument parameters
    ! changed, as in most columns of the Jacobian): reuse the integration
    key(1:14) = x(1:14); key(15) = epoch_jd; key(16) = nobs; key(17) = sum(obs(1:nobs)%jd)
    key(18:21) = 0.0_dp
    key(22) = 4*merge(1, 0, kepler_moon) + 8*merge(1, 0, emb_param) + 16*merge(1, 0, tycho_model)
    key(23) = 0.0_dp; key(24) = sum(obs(1:nobs)%jd*order(1:nobs))
    if (allocated(c_pos)) then
      if (size(c_pos, 3) >= nobs .and. all(key == c_key)) then
        do i = 1, nobs
          pred(i) = predict_at(i, x, c_pos(:,:,i), c_vel(:,:,i), gm)
        end do
        return
      end if
    end if
    if (.not. allocated(c_pos)) allocate(c_pos(3, NBODY, MAXOBS), c_vel(3, NBODY, MAXOBS))
    ! forward from the epoch
    pos = pos0; vel = vel0; t = epoch_jd
    do k = 1, nobs
      i = order(k)
      if (obs(i)%jd < epoch_jd) cycle
      call propagate(pos, vel, gm, (obs(i)%jd - t)*DAY_S); t = obs(i)%jd
      c_pos(:,:,i) = pos; c_vel(:,:,i) = vel
      pred(i) = predict_at(i, x, pos, vel, gm)
    end do
    ! backward from the epoch
    pos = pos0; vel = vel0; t = epoch_jd
    do k = nobs, 1, -1
      i = order(k)
      if (obs(i)%jd >= epoch_jd) cycle
      call propagate(pos, vel, gm, (obs(i)%jd - t)*DAY_S); t = obs(i)%jd
      c_pos(:,:,i) = pos; c_vel(:,:,i) = vel
      pred(i) = predict_at(i, x, pos, vel, gm)
    end do
    c_key = key
  end subroutine

  ! Prediction of reading i from the state at its (guessed) moment.  For
  ! tkind A the moment is where the model's own Sun has the hour angle of
  ! the written local apparent time; for tkind M where the body crosses
  ! the meridian.  The Sun and Moon are moved to that moment by a
  ! second-order Taylor step (error < 1 km over an hour).
  function predict_at(i, x, pos, vel, gm) result(p)
    integer, intent(in) :: i
    real(dp), intent(in) :: x(NP), pos(3,NBODY), vel(3,NBODY), gm(NBODY)
    real(dp) :: p, acc(3,NBODY), rs0(3), vs0(3), as0(3), rm0(3), vm0(3), am0(3), rs(3), rm(3)
    real(dp) :: dt, H, d, sd, target, rate
    type(reading) :: o2
    integer :: it
    real(dp), parameter :: SID_DEG_PER_S = 360.98564736629_dp/86400.0_dp
    o2 = obs(i)
    cur_i = i
    call set_site(x, o2%year)
    rs0 = pos(:,1) - pos(:,2); rm0 = pos(:,3) - pos(:,2)
    elong(i) = modulo(atan2(rm0(2), rm0(1)) - atan2(rs0(2), rs0(1)), TAU)*RAD2DEG
    if (o2%tkind == 'S') then
      t_used(i) = o2%jd
      call body_alt(o2, rs0, rm0, vel(:,2), i)
      p = predict_one(o2, x, rs0, rm0, vel(:,2), i); return
    end if
    vs0 = vel(:,1) - vel(:,2); vm0 = vel(:,3) - vel(:,2)
    call accel(pos, gm, acc)
    as0 = acc(:,1) - acc(:,2); am0 = acc(:,3) - acc(:,2)
    dt = 0.0_dp
    do it = 1, 4
      rs = rs0 + vs0*dt + 0.5_dp*as0*dt**2
      rm = rm0 + vm0*dt + 0.5_dp*am0*dt**2
      o2%last = obs(i)%last + SID_DEG_PER_S*dt
      if (o2%tkind == 'A') then
        call topo(rs, vel(:,2), o2, H, d, sd, x(7)*sin(SUN_SD_RAD), no_sun_par)
        target = (o2%lat_h + o2%dclock/60.0_dp - 12.0_dp)*15.0_dp; rate = 360.0_dp
      else if (o2%body == 1) then
        call topo(rs, vel(:,2), o2, H, d, sd, x(7)*sin(SUN_SD_RAD), no_sun_par)
        target = 0.0_dp; rate = 360.0_dp
      else
        call topo(rm, vel(:,2), o2, H, d, sd, MOON_RADIUS)
        target = 0.0_dp; rate = 347.8_dp
      end if
      dt = dt + wrap180(target - H)/rate*86400.0_dp
    end do
    rs = rs0 + vs0*dt + 0.5_dp*as0*dt**2
    rm = rm0 + vm0*dt + 0.5_dp*am0*dt**2
    o2%last = obs(i)%last + SID_DEG_PER_S*dt
    o2%jd = obs(i)%jd + dt/86400.0_dp
    t_used(i) = o2%jd
    call body_alt(o2, rs, rm, vel(:,2), i)
    p = predict_one(o2, x, rs, rm, vel(:,2), i)
  end function

  subroutine body_alt(o, rs, rm, ve, i)
    type(reading), intent(in) :: o
    real(dp), intent(in) :: rs(3), rm(3), ve(3)
    integer, intent(in) :: i
    real(dp) :: H, d, sd, a, A_az
    if (o%body == 3) return
    if (o%body == 1) then
      call topo(rs, ve, o, H, d, sd, 0.0_dp)
    else
      call topo(rm, ve, o, H, d, sd, MOON_RADIUS)
    end if
    call eq_to_hor(H, d, alt_read(i), A_az)
    ha_read(i) = H
    if (trim(o%refkind) == 'SUN') then
      call topo(rs, ve, o, H, d, sd, 0.0_dp)
      call eq_to_hor(H, d, a, A_az)
      alt_read(i) = min(alt_read(i), a)
    end if
  end subroutine

  ! Moon radius and refraction scales of the further years start at 1
  subroutine one_scales(x)
    real(dp), intent(inout) :: x(NP)
    integer :: k
    do k = 4, NY
      if (k > 8 .and. .not. year_used(YEARS(k))) cycle
      x(ip_year(YEARS(k), 2):ip_year(YEARS(k), 3)) = 1.0_dp
    end do
    x(89) = 1.0_dp
  end subroutine

  ! index of a per-year parameter for a reading of the given year
  integer function iy(k, year)
    integer, intent(in) :: k, year
    iy = k
    if (peryear .and. year == 1595) iy = merge(21, k + 4, k == 15)
    if (peryear .and. year == 1594) iy = merge(26, k + 9, k == 15)
    if (peryear .and. ip_year(year, 0) > 0) iy = ip_year(year, merge(0, k - 16, k == 15))
  end function

  subroutine set_site(x, year)
    real(dp), intent(in) :: x(NP)
    integer, intent(in) :: year
    if (lat_deg /= LAT0_DEG + x(iy(20, year))/60.0_dp) then
      lat_deg = LAT0_DEG + x(iy(20, year))/60.0_dp
      call setup_observer()
    end if
    ref_scale = x(iy(19, year))
    h_scale = x(25)
    ld_lit = x(IDL0 + 1); ld_dark = x(IDL0 + 2)
  end subroutine

  function resid_arcmin(o, value, p) result(r)
    type(reading), intent(in) :: o
    real(dp), intent(in) :: value, p
    real(dp) :: r
    r = (value - p)*60.0_dp
    if (trim(o%qty) == 'HA' .or. trim(o%qty) == 'AZ' .or. trim(o%qty) == 'RADIFF') &
      r = wrap180(value - p)*60.0_dp
  end function

  ! ── Input ───────────────────────────────────────────────────────────
  subroutine read_obs(fname)
    character(len=*), intent(in) :: fname
    integer :: u, ios
    character(len=1024) :: line
    character(len=1) :: b
    type(reading) :: o
    real(dp) :: m9(9)
    open(newunit=u, file=fname, status='old', action='read')
    nobs = 0
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
      o%tkind = 'S'; o%lat_h = 0.0_dp; o%sgn = '+'; o%sess = 0; o%clk = '-'; o%dclock = 0.0_dp
      read(line, *, iostat=ios) o%id, o%year, b, o%qty, o%point, o%refkind, o%refpoint, &
          o%jd, o%last, m9, o%sra, o%sdec, o%value, o%tkind, o%lat_h, o%sgn, o%sess, o%clk
      if (ios /= 0) then
        print *, 'cannot parse: ', trim(line(1:80)); cycle
      end if
      o%body = merge(1, 2, b == 'S')
      if (b == 'X') o%body = 3
      o%M = transpose(reshape(m9, [3, 3]))
      o%group = (yidx(o%year) - 1)*2*NQ + (min(o%body, 2) - 1)*NQ + qindex(o%qty)
      nobs = nobs + 1
      obs(nobs) = o
    end do
    close(u)
    nall = nobs
    call set_windows()
    call set_stars()
    obs_all(1:nall) = obs(1:nobs)
    call sort_order()
  end subroutine

  subroutine sort_order()
    ! sort by time (insertion sort on an index)
    integer :: i, j, tmp
    do i = 1, nobs
      order(i) = i
    end do
    do i = 2, nobs
      tmp = order(i); j = i - 1
      do while (j >= 1)
        if (obs(order(j))%jd <= obs(tmp)%jd) exit
        order(j+1) = order(j); j = j - 1
      end do
      order(j+1) = tmp
    end do
  end subroutine

  ! Work on the readings of a time window only (body 0 = both)
  subroutine set_window(t1, t2, body)
    real(dp), intent(in) :: t1, t2
    integer, intent(in) :: body
    integer :: i
    nobs = 0
    do i = 1, nall
      if (obs_all(i)%jd < t1 .or. obs_all(i)%jd > t2) cycle
      if (body /= 0 .and. obs_all(i)%body /= body) cycle
      nobs = nobs + 1
      obs(nobs) = obs_all(i)
    end do
    call sort_order()
  end subroutine

  ! Move the parameter vector to another epoch (osculating elements there)
  subroutine transfer_epoch(x, tnew)
    real(dp), intent(inout) :: x(NP)
    real(dp), intent(in) :: tnew
    real(dp) :: pos(3,NBODY), vel(3,NBODY), gm(NBODY), mu_se, mu_em, a, e, inc, O, w, M
    call initial_state(x, pos, vel, gm)
    call propagate(pos, vel, gm, (tnew - epoch_jd)*DAY_S)
    call state_to_elements(pos, vel, gm, x)
    epoch_jd = tnew
  end subroutine

  ! Osculating elements (in the current parametrization) of a state
  subroutine state_to_elements(pos, vel, gm, x)
    real(dp), intent(in) :: pos(3,NBODY), vel(3,NBODY), gm(NBODY)
    real(dp), intent(inout) :: x(NP)
    real(dp) :: mu_se, mu_em, a, e, inc, O, w, M, rb(3), vb(3)
    mu_se = gm(1) + gm(2); mu_em = gm(2) + gm(3)
    rb = pos(:,2); vb = vel(:,2)
    if (emb_param) then
      mu_se = gm(1) + gm(2) + gm(3)
      rb = (gm(2)*pos(:,2) + gm(3)*pos(:,3))/mu_em
      vb = (gm(2)*vel(:,2) + gm(3)*vel(:,3))/mu_em
    end if
    call cart_to_kepler(rb - pos(:,1), vb - vel(:,1), mu_se, a, e, inc, O, w, M)
    x(1:7) = [e, inc, O, w, M, sqrt(mu_se/a**3)*DAY_S, a]
    call cart_to_kepler(pos(:,3) - pos(:,2), vel(:,3) - vel(:,2), mu_em, a, e, inc, O, w, M)
    x(8:14) = [e, inc, O, w, M, sqrt(mu_em/a**3)*DAY_S, a]
  end subroutine

  subroutine setup_observer()
    ! Spherical Earth of radius R_EARTH_KM (the unit of length)
    real(dp) :: phi
    phi = lat_deg*DEG2RAD
    coslat_rho = R_EARTH_KM*cos(phi); sinlat_rho = R_EARTH_KM*sin(phi)
  end subroutine

  ! ── Robust per-group sigma (arcmin) ─────────────────────────────────
  subroutine update_sigmas(r, use)
    real(dp), intent(in) :: r(nobs)
    logical, intent(in) :: use(nobs)
    real(dp) :: v(MAXOBS)
    integer :: g, i, n
    if (freeze_sigma .or. sigma_fixed) return
    do g = 1, NG
      n = 0
      do i = 1, nobs
        if (obs(i)%group == g .and. use(i) .and. obs(i)%body /= 3) then
          n = n + 1; v(n) = abs(r(i))
        end if
      end do
      if (n >= 5) sigma_g(g) = max(0.2_dp, 1.4826_dp*median(v(1:n)))
    end do
  end subroutine

  function median(v) result(m)
    real(dp), intent(in) :: v(:)
    real(dp) :: m, w(size(v)), t
    integer :: i, j, n
    n = size(v); w = v
    do i = 2, n
      t = w(i); j = i - 1
      do while (j >= 1)
        if (w(j) <= t) exit
        w(j+1) = w(j); j = j - 1
      end do
      w(j+1) = t
    end do
    if (mod(n, 2) == 1) then
      m = w((n+1)/2)
    else
      m = 0.5_dp*(w(n/2) + w(n/2+1))
    end if
  end function

  ! ── Finite-difference steps ─────────────────────────────────────────
  ! Natural scale of each parameter: the Jacobian is formed per unit of
  ! this scale, so the normal equations are well conditioned.
  function pscale(x, k) result(s)
    real(dp), intent(in) :: x(NP)
    integer, intent(in) :: k
    real(dp) :: s
    select case (k)
    case (1, 8);           s = 1.0d-2
    case (2:5, 9:12);      s = 1.0d-2
    case (6, 13);          s = abs(x(k))*1.0d-5
    case (7, 14);          s = abs(x(k))*1.0d-2
    case (18, 19, 22, 23, 25, 27, 28, 45, 46, 54, 55, 63, 64, 72, 73, 81, 82, 89); s = 1.0d-2
    case default;          s = 1.0_dp
    end select
  end function

  ! DIAGNOSTIC: data chi2 (weights and readings as they stand) + priors
  function objective(x, values, use, active) result(c)
    real(dp), intent(in) :: x(NP), values(nobs)
    logical, intent(in) :: use(nobs), active(NP)
    real(dp) :: c, p(nobs), uu
    integer :: i, k
    call predict_all(x, p)
    c = 0.0_dp
    do i = 1, nobs
      if (use(i) .and. obs(i)%body /= 3) c = c + merge(wr_fix(i), 1.0_dp, freeze_wr) &
          *(dresid(obs(i), values(i), p(i))/sigma_g(obs(i)%group))**2
    end do
    do k = 1, NP
      if (.not. (active(k) .and. param_on(k))) cycle
      uu = prior_tau(k)
      if (uu > 0.0_dp) c = c + (x(k)/uu)**2
    end do
  end function

  function fd_step(x, k) result(h)
    real(dp), intent(in) :: x(NP)
    integer, intent(in) :: k
    real(dp) :: h
    select case (k)
    case (1, 8);           h = 1.0d-6
    case (2:5, 9:12);      h = 1.0d-6
    case (6, 13);          h = abs(x(k))*1.0d-7
    case (7);              h = abs(x(k))*FD_AE
    case (14);             h = abs(x(k))*1.0d-5
    case (18, 19, 22, 23, 25, 27, 28, 45, 46, 54, 55, 63, 64, 72, 73, 81, 82, 89); h = 1.0d-4
    case default;          h = 0.05_dp
    end select
  end function

  subroutine jacobian(x, values, J, r0, active)
    real(dp), intent(in) :: x(NP), values(nobs)
    real(dp), intent(out) :: J(nobs, NP), r0(nobs)
    logical, intent(in) :: active(NP)
    real(dp) :: xp(NP), xm(NP), pp(nobs), pm(nobs), p0(nobs), h
    integer :: k, i, kk
    call predict_all(x, p0)
    do i = 1, nobs
      r0(i) = dresid(obs(i), values(i), p0(i))
    end do
    J = 0.0_dp
    fix_choice = .true.          ! the same limbs for the perturbed orbits
    ! the analytic columns (window zeros, star offsets), from the prediction
    ! just made
    do k = 96, IDL0
      if (.not. active(k) .or. .not. param_on(k)) cycle
      if (k > IST0) then
        ! a reference star's offset
        do i = 1, nobs
          if (obs(i)%star == (k - IST0 + 1)/2) J(i, k) = star_dp(2 - mod(k - IST0, 2), i)
        end do
        cycle
      end if
      if (k > 95) then
        ! a window's zero: the prediction moves one-for-one (arcmin)
        do i = 1, nobs
          if (obs(i)%body == 3) cycle
          if (k <= 95 + NMON) then
            if (trim(obs(i)%qty) == 'DEC' .and. obs(i)%win == k - 95) J(i, k) = 1.0_dp
          else if (k <= 95 + 2*NMON) then
            if (obs(i)%qty(1:3) == 'ALT' .and. obs(i)%win == k - 95 - NMON) J(i, k) = 1.0_dp
          else if (k <= 95 + 3*NMON) then
            if (trim(obs(i)%qty) == 'DIST' .and. obs(i)%body == 2 .and. &
                obs(i)%win == k - 95 - 2*NMON) J(i, k) = 1.0_dp
          else
            if (trim(obs(i)%qty) == 'DIST' .and. obs(i)%body == 2 .and. farlimb(i) .and. &
                obs(i)%win == k - 95 - 3*NMON) J(i, k) = 1.0_dp
          end if
        end do
        cycle
      end if
    end do
    ! the numerical columns, in parallel (each column on its own)
    !$omp parallel do schedule(dynamic) default(shared) private(kk, k, i, h, xp, xm, pp, pm) &
    !$omp& copyin(lat_deg, ref_scale, h_scale, ld_lit, ld_dark, coslat_rho, sinlat_rho)
    do kk = 1, 99
      k = merge(kk, IDL0 + kk - 95, kk <= 95)
      if (.not. active(k) .or. .not. param_on(k)) cycle
      h = fd_step(x, k)
      xp = x; xp(k) = x(k) + h
      xm = x; xm(k) = x(k) - h
      call predict_all(xp, pp)
      call predict_all(xm, pm)
      do i = 1, nobs
        ! derivative of the prediction, in arcmin per unit parameter
        J(i, k) = resid_arcmin(obs(i), pp(i), pm(i))/(2.0_dp*h)*pscale(x, k)   ! d(prediction)/d(scaled param), arcmin
      end do
    end do
    !$omp end parallel do
    fix_choice = .false.
  end subroutine

  ! Cholesky factor A = L L^T (as in chol_solve)
  subroutine chol_factor(A, L, ok)
    real(dp), intent(in) :: A(:,:)
    real(dp), intent(out) :: L(size(A,1), size(A,1))
    logical, intent(out) :: ok
    real(dp) :: s
    integer :: n, i, j
    n = size(A,1); L = 0.0_dp; ok = .true.
    do j = 1, n
      s = A(j,j) - sum(L(j,1:j-1)**2)
      if (s <= 0.0_dp) then
        ok = .false.; return
      end if
      L(j,j) = sqrt(s)
      do i = j+1, n
        L(i,j) = (A(i,j) - sum(L(i,1:j-1)*L(j,1:j-1)))/L(j,j)
      end do
    end do
  end subroutine

  ! solve L L^T x = b with the factor of chol_factor (as in chol_solve)
  subroutine chol_subst(L, b, x)
    real(dp), intent(in) :: L(:,:), b(:)
    real(dp), intent(out) :: x(size(b))
    real(dp) :: y(size(b))
    integer :: n, i
    n = size(b)
    do i = 1, n
      y(i) = (b(i) - sum(L(i,1:i-1)*y(1:i-1)))/L(i,i)
    end do
    do i = n, 1, -1
      x(i) = (y(i) - sum(L(i+1:n,i)*x(i+1:n)))/L(i,i)
    end do
  end subroutine

  ! ── Symmetric positive-definite solve (Cholesky) ────────────────────
  subroutine chol_solve(A, b, x, ok)
    real(dp), intent(in) :: A(:,:), b(:)
    real(dp), intent(out) :: x(size(b))
    logical, intent(out) :: ok
    real(dp) :: L(size(b), size(b)), s, y(size(b))
    integer :: n, i, j, k
    n = size(b); L = 0.0_dp; ok = .true.
    do j = 1, n
      s = A(j,j) - sum(L(j,1:j-1)**2)
      if (s <= 0.0_dp) then
        ok = .false.; x = 0.0_dp; return
      end if
      L(j,j) = sqrt(s)
      do i = j+1, n
        L(i,j) = (A(i,j) - sum(L(i,1:j-1)*L(j,1:j-1)))/L(j,j)
      end do
    end do
    do i = 1, n
      y(i) = (b(i) - sum(L(i,1:i-1)*y(1:i-1)))/L(i,i)
    end do
    do i = n, 1, -1
      x(i) = (y(i) - sum(L(i+1:n,i)*x(i+1:n)))/L(i,i)
    end do
    k = 0
  end subroutine

  ! ── Batch least squares (Levenberg–Marquardt, iteratively reweighted,
  !    with optional rejection beyond clip*sigma) ─────────────────────
  subroutine fit_lm(x, values, active, clip, cov, use, rms, verbose)
    real(dp), intent(inout) :: x(NP)
    real(dp), intent(in) :: values(nobs), clip
    logical, intent(in) :: active(NP), verbose
    real(dp), intent(out) :: cov(NP, NP), rms
    logical, intent(inout) :: use(nobs)
    real(dp), allocatable :: J(:,:), r(:)
    real(dp) :: N(NP,NP), g(NP), dx(NP), lam, chi2, chi2n, xn(NP), w, pn(nobs), rn(nobs), Ninv(NP,NP), e(NP)
    real(dp) :: wr(nobs), uu
    integer :: it, k, i, na, idx(NP), m, nstall, pass, nflip
    logical :: ok
    character(len=1) :: lc_prev(MAXOBS), nf_prev(MAXOBS), rf_prev(MAXOBS)
    allocate(J(nobs, NP), r(nobs))
    nstall = 0
    if (.not. freeze_use) use = .true.
    if (.not. (freeze_sigma .or. sigma_fixed)) sigma_g = 1.0_dp
    wr = 1.0_dp
    lam = 1.0d-3
    na = 0
    do k = 1, NP
      if (active(k) .and. param_on(k)) then
        na = na + 1; idx(na) = k
      end if
    end do
    if (.not. hold_initial_choices) then
      choice_frozen = .false.
      call predict_all(x, pn)                ! the limb choices at the start
    end if
    choice_frozen = .true.
    do pass = 1, 6
    nstall = 0; lam = 1.0d-3
    do it = 1, 80
      call jacobian(x, values, J, r, active)
      call update_sigmas(r, use)
      if (robust_kind == 0 .and. clip > 0.0_dp .and. .not. freeze_use) then
        do i = 1, nobs
          use(i) = abs(r(i)) <= clip*sigma_g(obs(i)%group)
        end do
        call update_sigmas(r, use)
      end if
      ! iteratively reweighted: the weights of this iteration from its residuals
      do i = 1, nobs
        uu = abs(r(i))/sigma_g(obs(i)%group)
        if (freeze_wr) then
          wr(i) = wr_fix(i)
          if (obs(i)%body == 3) use(i) = .false.
          cycle
        end if
        select case (robust_kind)
        case (1); wr(i) = merge(1.0_dp, 1.5_dp/max(uu, 1.0d-12), uu <= 1.5_dp)
        case (2); wr(i) = merge((1.0_dp - (uu/4.685_dp)**2)**2, 0.0_dp, uu < 4.685_dp)
        case default; wr(i) = 1.0_dp
        end select
        if (robust_kind == 2 .and. .not. freeze_use) use(i) = wr(i) > 0.0_dp
        if (robust_kind == 2 .and. freeze_use .and. use(i)) wr(i) = max(wr(i), 1.0d-3)
        if (obs(i)%body == 3) use(i) = .false.     ! clock stars are not fitted
      end do
      chi2 = 0.0_dp; N = 0.0_dp; g = 0.0_dp
      do i = 1, nobs
        if (.not. use(i)) cycle
        chi2 = chi2 + wr(i)/sigma_g(obs(i)%group)**2*r(i)**2
      end do
      ! the normal equations, a row per thread (each element summed over the
      ! readings in the same order as serially: identical results)
      !$omp parallel do schedule(dynamic) default(shared) private(k, i, w)
      do k = 1, na
        do i = 1, nobs
          if (.not. use(i)) cycle
          if (J(i, idx(k)) == 0.0_dp) cycle
          w = wr(i)/sigma_g(obs(i)%group)**2
          g(idx(k)) = g(idx(k)) + w*J(i, idx(k))*r(i)
          N(idx(k), idx(1:na)) = N(idx(k), idx(1:na)) + w*J(i, idx(k))*J(i, idx(1:na))
        end do
      end do
      !$omp end parallel do
      ! random effects: a campaign's value is drawn about zero with spread
      ! tau -- for every such parameter, with or without readings now (one
      ! that lost its readings to the clipping goes back to zero), and the
      ! same in the chi2 of the trial steps below
      do k = 1, na
        uu = prior_tau(idx(k))
        if (uu > 0.0_dp) then
          N(idx(k), idx(k)) = N(idx(k), idx(k)) + 1.0_dp/uu**2
          g(idx(k)) = g(idx(k)) - x(idx(k))/uu**2
          chi2 = chi2 + (x(idx(k))/uu)**2
        end if
      end do
      ! a parameter no used reading depends on stays where it is
      do k = 1, na
        if (N(idx(k), idx(k)) <= 0.0_dp) then
          N(idx(k), idx(k)) = 1.0_dp; g(idx(k)) = 0.0_dp
        end if
      end do
      ! Marquardt loop
      do m = 1, 12
        block
          real(dp) :: A(na,na), b(na), s(na)
          A = N(idx(1:na), idx(1:na)); b = g(idx(1:na))
          do k = 1, na
            A(k,k) = A(k,k)*(1.0_dp + lam)
          end do
          call chol_solve(A, b, s, ok)
          if (.not. ok .and. verbose) print '(A,17ES10.2)', '   singular; diag(N) =', (N(idx(k),idx(k)), k = 1, na)
          dx = 0.0_dp
          ! at most 20 natural units per step (0.2 in e, 11 deg, 20 % in a)
          if (ok .and. maxval(abs(s)) > 20.0_dp) s = s*20.0_dp/maxval(abs(s))
          if (ok) dx(idx(1:na)) = s
          do k = 1, NP
            dx(k) = dx(k)*pscale(x, k)
          end do
        end block
        xn = x + dx
        call normalize_elements(xn)
        call predict_all(xn, pn)
        chi2n = 0.0_dp
        do i = 1, nobs
          if (.not. use(i)) cycle
          rn(i) = dresid(obs(i), values(i), pn(i))
          chi2n = chi2n + wr(i)*rn(i)**2/sigma_g(obs(i)%group)**2
        end do
        do k = 1, na
          uu = prior_tau(idx(k))
          if (uu > 0.0_dp) chi2n = chi2n + (xn(idx(k))/uu)**2
        end do
        if (ok .and. chi2n < chi2) then
          lam = max(lam/5.0_dp, 1.0d-9); exit
        end if
        lam = lam*10.0_dp
      end do
      if (verbose .or. probe_now) print '(A,I3,A,ES16.9,A,ES16.9,A,ES9.2,A,I6,A,I2)', '   iter', it, '  chi2', chi2, &
          ' -> ', chi2n, '  lambda', lam, '  used', count(use), '  nstall', nstall
      if (chi2n < chi2) then
        x = xn
        nstall = 0
      else
        nstall = nstall + 1
      end if
      if (abs(chi2 - chi2n) < 1.0d-7*chi2) nstall = nstall + 1
      if (nstall >= 3 .and. it > 5) exit
    end do
      ! the limb choices again at the solution; another run if any changed
      lc_prev(1:nobs) = lchoice(1:nobs)
      nf_prev(1:nobs) = nfchoice(1:nobs); rf_prev(1:nobs) = rfchoice(1:nobs)
      choice_frozen = .false.
      call predict_all(x, pn)
      choice_frozen = .true.
      nflip = count((lchoice(1:nobs) /= lc_prev(1:nobs) .or. nfchoice(1:nobs) /= nf_prev(1:nobs) .or. &
                     rfchoice(1:nobs) /= rf_prev(1:nobs)) .and. use(1:nobs))
      last_passes = pass; last_iters = it; last_nflip = nflip; last_lam = lam
      if (nflip == 0) exit
      if (verbose .or. trace_choices) print '(A,I2,A,I5,A)', '   limb choices: pass', pass, ',', nflip, ' changed; refitted'
      if (pass == 6) then                     ! (cycling) the last run's
        lchoice(1:nobs) = lc_prev(1:nobs); nfchoice(1:nobs) = nf_prev(1:nobs); rfchoice(1:nobs) = rf_prev(1:nobs)
      end if
    end do
    ! covariance of the active parameters: one factorization, a solve per
    ! column (the same arithmetic as factoring for every column)
    cov = 0.0_dp
    block
      real(dp), allocatable :: A(:,:), L(:,:), s(:)
      allocate(A(na,na), L(na,na), s(na))
      A = N(idx(1:na), idx(1:na))
      call chol_factor(A, L, ok)
      if (ok) then
        do k = 1, na
          e = 0.0_dp; e(k) = 1.0_dp
          call chol_subst(L, e(1:na), s)
          cov(idx(1:na), idx(k)) = s
        end do
      end if
    end block
    do k = 1, NP
      do i = 1, NP
        cov(i, k) = cov(i, k)*pscale(x, i)*pscale(x, k)
      end do
    end do
    call predict_all(x, pn)
    rms = 0.0_dp; k = 0
    do i = 1, nobs
      if (.not. use(i)) cycle
      rms = rms + dresid(obs(i), values(i), pn(i))**2; k = k + 1
    end do
    rms = sqrt(rms/max(k, 1))
    last_chi2 = 0.0_dp
    do i = 1, nobs
      if (use(i)) last_chi2 = last_chi2 + wr(i)*(dresid(obs(i), values(i), pn(i))/sigma_g(obs(i)%group))**2
    end do
    last_prior = 0.0_dp
    do k = 1, na
      uu = prior_tau(idx(k))
      if (uu > 0.0_dp) last_prior = last_prior + (x(idx(k))/uu)**2
    end do
    ! the decrease of the objective (readings + priors, these weights and
    ! readings, the limb choices held) a Gauss-Newton step from here predicts
    ! (g' N^-1 g); much more than 1 means the fit stopped short
    last_gn_dec = -1.0_dp; last_gn_dae = 0.0_dp
    if (conv_check) then
      call jacobian(x, values, J, r, active)
      N = 0.0_dp; g = 0.0_dp
      !$omp parallel do schedule(dynamic) default(shared) private(k, i, w)
      do k = 1, na
        do i = 1, nobs
          if (.not. use(i)) cycle
          if (J(i, idx(k)) == 0.0_dp) cycle
          w = wr(i)/sigma_g(obs(i)%group)**2
          g(idx(k)) = g(idx(k)) + w*J(i, idx(k))*r(i)
          N(idx(k), idx(1:na)) = N(idx(k), idx(1:na)) + w*J(i, idx(k))*J(i, idx(1:na))
        end do
      end do
      !$omp end parallel do
      do k = 1, na
        uu = prior_tau(idx(k))
        if (uu > 0.0_dp) then
          N(idx(k), idx(k)) = N(idx(k), idx(k)) + 1.0_dp/uu**2
          g(idx(k)) = g(idx(k)) - x(idx(k))/uu**2
        end if
        if (N(idx(k), idx(k)) <= 0.0_dp) then
          N(idx(k), idx(k)) = 1.0_dp; g(idx(k)) = 0.0_dp
        end if
      end do
      block
        real(dp) :: A(na,na), b(na), s(na)
        A = N(idx(1:na), idx(1:na)); b = g(idx(1:na))
        call chol_solve(A, b, s, ok)
        if (ok) then
          last_gn_dec = dot_product(b, s)
          do k = 1, na
            if (idx(k) == 7) last_gn_dae = s(k)*pscale(x, 7)
          end do
        end if
        if (ok .and. probe_now) call gn_line_probe(s, b)
      end block
    end if
    Ninv = 0.0_dp
    choice_frozen = .false.
    deallocate(J, r)
  contains
    ! the objective (readings + priors, as the Marquardt trials compute it) at x + alpha*GN step
    function f_at(alpha, s) result(f)
      real(dp), intent(in) :: alpha, s(:)
      real(dp) :: f, xt(NP), pt(nobs)
      integer :: kq, iq
      xt = x
      do kq = 1, na
        xt(idx(kq)) = x(idx(kq)) + alpha*s(kq)*pscale(x, idx(kq))
      end do
      call normalize_elements(xt)
      call predict_all(xt, pt)
      f = 0.0_dp
      do iq = 1, nobs
        if (.not. use(iq)) cycle
        f = f + wr(iq)*dresid(obs(iq), values(iq), pt(iq))**2/sigma_g(obs(iq)%group)**2
      end do
      do kq = 1, na
        if (prior_tau(idx(kq)) > 0.0_dp) f = f + (xt(idx(kq))/prior_tau(idx(kq)))**2
      end do
    end function
    subroutine gn_line_probe(s, b)
      real(dp), intent(in) :: s(:), b(:)
      real(dp) :: f0, fj, fa, al(17), sn
      integer :: q, i7
      al = [-1.0d-2, -1.0d-4, 1.0d-5, 1.0d-4, 1.0d-3, 3.0d-3, 1.0d-2, 3.0d-2, 0.1_dp, 0.25_dp, 0.5_dp, &
            0.75_dp, 1.0_dp, 1.25_dp, 1.5_dp, 2.0_dp, 3.0_dp]
      f0 = f_at(0.0_dp, s)
      fj = 0.0_dp
      do q = 1, nobs
        if (use(q)) fj = fj + wr(q)*r(q)**2/sigma_g(obs(q)%group)**2
      end do
      do q = 1, na
        if (prior_tau(idx(q)) > 0.0_dp) fj = fj + (x(idx(q))/prior_tau(idx(q)))**2
      end do
      sn = 0.0_dp; i7 = 0
      do q = 1, na
        if (idx(q) == 7) i7 = q
      end do
      print '(A)', '   GN PROBE (DIAGNOSTIC TYCHO_GN_PROBE): objective along the Gauss-Newton step, weights held'
      print '(A,I4,A,ES16.9,A,ES16.9,A,ES10.3)', '   GN PROBE active', na, '  f(x) by prediction', f0, &
          '  by the Jacobian residuals', fj, '  difference', f0 - fj
      print '(A,ES12.4,A,ES12.4,A,ES12.4,A,ES12.4)', '   GN PROBE |g|', norm2(b), '  g(a_E)', b(max(i7, 1)), &
          '  max|step| (scaled)', maxval(abs(s)), '  step(a_E) scaled', s(max(i7, 1))
      ! continuity at x: tiny steps (orbit elements only / everything else only / all), and f(x)
      ! again with the integration cache cleared
      block
        real(dp) :: so(na), sn(na), tiny(5), fc
        integer :: kq, q3
        so = 0.0_dp; sn = 0.0_dp
        do kq = 1, na
          if (idx(kq) <= 14) then
            so(kq) = s(kq)
          else
            sn(kq) = s(kq)
          end if
        end do
        c_key = -1.0d300
        fc = f_at(0.0_dp, s)
        print '(A,ES12.4)', '   GN PROBE f(x) recomputed with the cache cleared minus f(x):', fc - f0
        tiny = [1.0d-15, 1.0d-12, 1.0d-9, 1.0d-7, 1.0d-6]
        do q3 = 1, 5
          print '(A,ES9.1,A,3ES13.4)', '   GN PROBE tiny alpha', tiny(q3), '  f-f(x): orbit only, rest only, all', &
              f_at(tiny(q3), so) - f0, f_at(tiny(q3), sn) - f0, f_at(tiny(q3), s) - f0
        end do
        ! the objective's derivative along single elements with steps 1, 10, 100, 1000 x the
        ! Jacobian's (fd_step): a plateau means a resolved derivative, scatter means noise
        block
          real(dp) :: ek(na), h0, dd(4)
          integer :: q4, kk2, el(5)
          el = [7, 13, 12, 11, 14]
          do kk2 = 1, 5
            kq = 0
            do q4 = 1, na
              if (idx(q4) == el(kk2)) kq = q4
            end do
            if (kq == 0) cycle
            ek = 0.0_dp; ek(kq) = 1.0_dp
            h0 = fd_step(x, idx(kq))/pscale(x, idx(kq))
            do q4 = 1, 4
              dd(q4) = (f_at(h0*10.0_dp**(q4 - 1), ek) - f_at(-h0*10.0_dp**(q4 - 1), ek))/(2.0_dp*h0*10.0_dp**(q4 - 1))
            end do
            print '(A,A8,A,ES10.2,A,4ES14.5,A,ES14.5)', '   GN PROBE df/d', PNAME(idx(kq)), ' (scaled; h0', h0, &
                ') at h0 x 1, 10, 100, 1000:', dd, '   -2 g model', -2.0_dp*b(kq)
          end do
        end block
        ! which readings move for a last-bit change of the orbit elements (alpha 1e-15, orbit only)
        block
          real(dp) :: xt(NP), p0(nobs), pa(nobs), dp_(nobs)
          integer :: iq, m1, m2, tmp, ordq(nobs), nbig(3)
          character(len=1) :: tk
          call predict_all(x, p0)
          xt = x
          do kq = 1, na
            xt(idx(kq)) = x(idx(kq)) + 1.0d-15*so(kq)*pscale(x, idx(kq))
          end do
          call normalize_elements(xt)
          print '(A,14ES10.2)', '   GN PROBE orbit elements changed by (relative):', &
              ((xt(kq) - x(kq))/max(abs(x(kq)), 1.0d-300), kq = 1, 14)
          call predict_all(xt, pa)
          nbig = 0
          do iq = 1, nobs
            dp_(iq) = abs(resid_arcmin(obs(iq), pa(iq), p0(iq)))
            if (dp_(iq) > 1.0d-9) nbig(1) = nbig(1) + 1
            if (dp_(iq) > 1.0d-6) nbig(2) = nbig(2) + 1
            if (dp_(iq) > 1.0d-3) nbig(3) = nbig(3) + 1
          end do
          print '(A,3I7)', '   GN PROBE readings whose prediction moved > 1e-9, 1e-6, 1e-3 arcmin:', nbig
          ordq = [(iq, iq = 1, nobs)]
          do m1 = 1, min(nobs, 15)
            do m2 = m1 + 1, nobs
              if (dp_(ordq(m2)) > dp_(ordq(m1))) then
                tmp = ordq(m1); ordq(m1) = ordq(m2); ordq(m2) = tmp
              end if
            end do
          end do
          do m1 = 1, min(nobs, 15)
            iq = ordq(m1)
            print '(A,A12,1X,A6,1X,A1,1X,A1,1X,A1,L2,F18.8,2ES14.5)', '   GN PROBE moved ', obs(iq)%id, obs(iq)%qty, &
                obs(iq)%tkind, obs(iq)%point, merge('S', 'M', obs(iq)%body == 1), use(iq), obs(iq)%jd, &
                resid_arcmin(obs(iq), pa(iq), p0(iq)), dresid(obs(iq), values(iq), p0(iq))
          end do
        end block
      end block
      print '(A)', '   GN PROBE    alpha     a_E(Mkm)     f(alpha)-f(0)    quadratic model -(2a-a^2) g''N^-1g'
      do q = 1, size(al)
        fa = f_at(al(q), s)
        print '(A,ES10.2,F12.4,2ES18.8)', '   GN PROBE ', al(q), (x(7) + al(q)*s(max(i7, 1))*pscale(x, 7))/1.0d6, &
            fa - f0, -(2.0_dp*al(q) - al(q)**2)*dot_product(b, s)
      end do
      ! the gradient: central differences of this objective along each active parameter (the
      ! Jacobian's own steps) against the Gauss-Newton model's -2 g; the parameters whose
      ! disagreement contributes most to the slope along the step are listed
      block
        real(dp) :: ek(na), h, dact(na), dmod(na), contrib(na)
        integer :: kq, ord(na), m1, m2, tmp
        do kq = 1, na
          ek = 0.0_dp; ek(kq) = 1.0_dp
          h = fd_step(x, idx(kq))/pscale(x, idx(kq))
          dact(kq) = (f_at(h, ek) - f_at(-h, ek))/(2.0_dp*h)
          dmod(kq) = -2.0_dp*b(kq)
          contrib(kq) = (dact(kq) - dmod(kq))*s(kq)
        end do
        print '(A,ES14.6,A,ES14.6)', '   GN PROBE slope along the step: from the differences', dot_product(dact, s), &
            '   model -2 g''s', dot_product(dmod, s)
        ord = [(kq, kq = 1, na)]
        do m1 = 1, min(na, 25)
          do m2 = m1 + 1, na
            if (abs(contrib(ord(m2))) > abs(contrib(ord(m1)))) then
              tmp = ord(m1); ord(m1) = ord(m2); ord(m2) = tmp
            end if
          end do
        end do
        print '(A)', '   GN PROBE  param      index   step s(k)     df/dk differences   -2 g(k) model    contribution'
        do m1 = 1, min(na, 25)
          kq = ord(m1)
          print '(A,A8,I8,4ES17.6)', '   GN PROBE  ', PNAME(idx(kq)), idx(kq), s(kq), dact(kq), dmod(kq), contrib(kq)
        end do
      end block
      ! the readings whose change along the step departs most from the linear (Jacobian) change
      block
        real(dp) :: xt(NP), p0(nobs), pa(nobs), dl(nobs), da(nobs), lin(nobs), r0q, raq, al2(2), dsum, lsum
        integer :: kq, iq, q2, m1, m2, tmp, ordq(nobs)
        al2 = [1.0d-4, 1.0d-2]
        call predict_all(x, p0)
        do q2 = 1, 2
          xt = x
          do kq = 1, na
            xt(idx(kq)) = x(idx(kq)) + al2(q2)*s(kq)*pscale(x, idx(kq))
          end do
          call normalize_elements(xt)
          call predict_all(xt, pa)
          dsum = 0.0_dp; lsum = 0.0_dp
          do iq = 1, nobs
            da(iq) = 0.0_dp; dl(iq) = 0.0_dp; lin(iq) = 0.0_dp
            if (.not. use(iq)) cycle
            r0q = dresid(obs(iq), values(iq), p0(iq)); raq = dresid(obs(iq), values(iq), pa(iq))
            lin(iq) = al2(q2)*dot_product(J(iq, idx(1:na)), s)        ! predicted change of the prediction (arcmin)
            da(iq) = wr(iq)*(raq**2 - r0q**2)/sigma_g(obs(iq)%group)**2
            dl(iq) = wr(iq)*((r0q - lin(iq))**2 - r0q**2)/sigma_g(obs(iq)%group)**2
            dsum = dsum + da(iq); lsum = lsum + dl(iq)
          end do
          print '(A,ES9.2,A,ES14.6,A,ES14.6)', '   GN PROBE readings at alpha', al2(q2), ': data change', dsum, &
              '   linearised', lsum
          ordq = [(iq, iq = 1, nobs)]
          do m1 = 1, min(nobs, 12)
            do m2 = m1 + 1, nobs
              if (abs(da(ordq(m2)) - dl(ordq(m2))) > abs(da(ordq(m1)) - dl(ordq(m1)))) then
                tmp = ordq(m1); ordq(m1) = ordq(m2); ordq(m2) = tmp
              end if
            end do
          end do
          print '(A)', '   GN PROBE   id           qty    tk  resid0(arcmin)  dpred actual   dpred linear   dchi2 act   dchi2 lin'
          do m1 = 1, min(nobs, 12)
            iq = ordq(m1)
            print '(A,A12,1X,A6,1X,A1,5ES14.5)', '   GN PROBE   ', obs(iq)%id, obs(iq)%qty, obs(iq)%tkind, &
                dresid(obs(iq), values(iq), p0(iq)), resid_arcmin(obs(iq), pa(iq), p0(iq)), lin(iq), da(iq), dl(iq)
          end do
        end do
      end block
      fa = f_at(0.0_dp, s)                  ! the predictions' side effects back at x
    end subroutine
  end subroutine

  ! ── Clock of each daytime session from the model's own Sun ──────────
  ! Tycho's local apparent time comes from his clock.  Where no star fixes
  ! the true time, the Sun's hour angles, altitudes and azimuths read in
  ! the same session do (as Tycho himself corrected his clocks): the clock
  ! error that cancels each one is residual / (rate of change with time);
  ! a reading takes the median of those within 45 minutes (at least
  ! three), else of its session's within 1.5 hours.  The correction is
  ! added to what is already applied, so calling this repeatedly between
  ! fits converges.
  subroutine update_clocks(x, nsess, medcorr)
    real(dp), intent(in) :: x(NP)
    integer, intent(out) :: nsess
    real(dp), intent(out) :: medcorr
    real(dp) :: p0(nobs), p1(nobs), rate, off(nobs), corr(nobs), tmp(nobs), cand(nobs), cj(nobs)
    logical :: isclk(nobs)
    integer :: i, j, nc, ncand, ns
    call predict_all(x, p0)
    do i = 1, nobs
      if (obs(i)%tkind == 'A') obs(i)%dclock = obs(i)%dclock + 1.0_dp
    end do
    call predict_all(x, p1)
    do i = 1, nobs
      if (obs(i)%tkind == 'A') obs(i)%dclock = obs(i)%dclock - 1.0_dp
    end do
    isclk = .false.
    do i = 1, nobs
      if (obs(i)%tkind /= 'A' .or. obs(i)%sess == 0 .or. obs(i)%body == 2 .or. obs(i)%clk == 'x') cycle
      if (trim(obs(i)%qty) /= 'HA' .and. trim(obs(i)%qty) /= 'ALT' .and. trim(obs(i)%qty) /= 'AZ') cycle
      if (trim(obs(i)%qty) == 'ALT' .and. obs(i)%value < 5.0_dp) cycle
      rate = resid_arcmin(obs(i), p1(i), p0(i))          ! arcmin per minute of time
      if (abs(rate) < 3.0_dp) cycle
      off(i) = dresid(obs(i), obs(i)%value, p0(i))/rate
      if (abs(off(i)) < 90.0_dp) isclk(i) = .true.
    end do
    ! in a session with hour angles (read on the
    ! armillae, a direct measure of time) only those set the clock;
    ! altitudes and azimuths depend on the quadrant's zero point and on
    ! refraction
    do i = 1, nobs
      if (.not. isclk(i) .or. trim(obs(i)%qty) == 'HA') cycle
      do j = 1, nobs
        if (isclk(j) .and. obs(j)%sess == obs(i)%sess .and. trim(obs(j)%qty) == 'HA') then
          isclk(i) = .false.; exit
        end if
      end do
    end do
    corr = 0.0_dp; nc = 0
    do j = 1, nobs
      if (obs(j)%tkind /= 'A' .or. obs(j)%sess == 0) cycle
      ncand = 0
      do i = 1, nobs
        if (isclk(i) .and. obs(i)%sess == obs(j)%sess .and. abs(obs(i)%jd - obs(j)%jd)*24.0_dp <= 0.75_dp) then
          ncand = ncand + 1; cand(ncand) = off(i)
        end if
      end do
      if (ncand < 3) then
        ncand = 0
        do i = 1, nobs
          if (isclk(i) .and. obs(i)%sess == obs(j)%sess .and. abs(obs(i)%jd - obs(j)%jd)*24.0_dp <= 1.5_dp) then
            ncand = ncand + 1; cand(ncand) = off(i)
          end if
        end do
      end if
      if (ncand == 0) cycle
      corr(j) = median(cand(1:ncand))
      nc = nc + 1; cj(nc) = abs(corr(j))
    end do
    do j = 1, nobs
      obs(j)%dclock = obs(j)%dclock + corr(j)
    end do
    ns = 0
    do i = 1, nobs
      if (obs(i)%sess > ns) ns = obs(i)%sess
    end do
    nsess = nc
    medcorr = 0.0_dp
    if (nc > 0) medcorr = median(cj(1:nc))
    tmp = 0.0_dp
  end subroutine

  ! A step through e = 0 is the same orbit with the perihelion on the other
  ! side: (-e, w, M) = (e, w + pi, M + pi).  A negative inclination likewise
  ! is (|i|, Omega + pi, w + pi).
  subroutine normalize_elements(x)
    real(dp), intent(inout) :: x(NP)
    integer :: b
    do b = 0, 7, 7
      if (x(1+b) < 0.0_dp) then
        x(1+b) = -x(1+b); x(4+b) = x(4+b) + PI; x(5+b) = x(5+b) + PI
      end if
      x(1+b) = max(1.0d-7, min(0.5_dp, x(1+b)))
      if (x(2+b) < 0.0_dp) then
        x(2+b) = -x(2+b); x(3+b) = x(3+b) + PI; x(4+b) = x(4+b) + PI
      end if
      x(3+b) = modulo(x(3+b), TAU); x(4+b) = modulo(x(4+b), TAU); x(5+b) = modulo(x(5+b), TAU)
    end do
  end subroutine


end module tycho_fit_mod

! ═══════════════════════════════════════════════════════════════════════
program tycho_fit
  use constants_mod
  use tycho_fit_mod
  implicit none
  character(len=512) :: obs_file, arg
  real(dp), allocatable :: values(:)
  real(dp) :: rms
  integer :: i, st
  character(len=64) :: ev

  call get_command_argument(1, obs_file)
  if (len_trim(obs_file) == 0 .or. trim(obs_file) == '-h' .or. trim(obs_file) == '--help') then
    print '(A)', 'Usage:'
    print '(A)', '  tycho_fit selftest'
    print '(A)', '  tycho_fit <obs.dat> [epoch_jd]'
    stop
  end if

  call init_names()
  call setup_observer()

  if (trim(obs_file) == 'selftest') then
    call self_test()
    stop
  end if

  epoch_jd = 2301976.5_dp
  call get_command_argument(2, arg)
  if (len_trim(arg) > 0) then
    if (trim(arg) == 'selftest') then
      call self_test()
      stop
    end if
    read(arg, *) epoch_jd
  end if

  alien = .true.
  camp_gap = ALIEN_GAP
  tycho_model = .true.
  use_aberr = .true.
  no_sun_par = .true.
  sun_sd_fixed = .true.
  conv_check = .true.
  outer_max = ALIEN_OUTER_MAX

  call get_environment_variable('TYCHO_CONV', ev, status=st)
  if (st == 0 .and. trim(ev) == '0') conv_check = .false.
  call get_environment_variable('TYCHO_GN_PROBE', ev, status=st)
  gn_probe = st == 0 .and. trim(ev) == '1'
  call get_environment_variable('TYCHO_OUTER', ev, status=st)
  if (st == 0 .and. len_trim(ev) > 0) read(ev, *) outer_max
  outer_max = max(0, min(outer_max, 200))
  call get_environment_variable('TYCHO_SIDEFREEZE', ev, status=st)
  if (st == 0 .and. trim(ev) == '0') freeze_side = .false.
  call get_environment_variable('TYCHO_FD_AE', ev, status=st)
  if (st == 0 .and. len_trim(ev) > 0) read(ev, *) FD_AE
  call get_environment_variable('TYCHO_INIT_ROT', ev, status=st)
  if (st == 0 .and. len_trim(ev) > 0) read(ev, *) init_rot
  call get_environment_variable('TYCHO_STEP_S', ev, status=st)
  if (st == 0 .and. len_trim(ev) > 0) read(ev, *) STEP_S
  call get_environment_variable('TYCHO_GAP', ev, status=st)
  if (st == 0 .and. len_trim(ev) > 0) read(ev, *) camp_gap

  block
    character(len=256) :: am, asub
    call get_arg(11, am); call get_arg(12, asub)
    print '(A)', ' METHOD A: Earth-Sun distance from Tycho Brahe''s notebooks alone'
    print '(A)', '   model:  ' // trim(am)
    print '(A)', '   subset: ' // trim(asub)
  end block

  call read_obs(trim(obs_file))
  allocate(values(nobs))
  print '(A,I6,A,A)', ' Readings: ', nobs, '  from ', trim(obs_file)
  print '(A,F12.3)', ' Epoch (local uniform JD): ', epoch_jd
  values = [(obs(i)%value, i = 1, nobs)]

  call blind_fit()

contains

  subroutine blind_fit()
    real(dp) :: xb(NP), xbest(NP), xk(NP), score, best, tc, epoch0, half, inc, Om, ob
    real(dp) :: nE(3), Xv(3), Yv(3), nm(3), sc_scan(40), cv(NP,NP), rr, sgv(NP)
    real(dp) :: xcirc(NP,12), sccirc(12), xell(NP,12), scell(12), bc
    real(dp), allocatable :: dec(:)
    logical :: act(NP)
    integer :: k1, k2, nd, nw, nbest, kk, kc, kbest, nwc
    real(dp), parameter :: RE = 6378.137_dp
    real(dp), parameter :: HALVES(7) = [5.0_dp, 10.0_dp, 20.0_dp, 40.0_dp, 80.0_dp, 160.0_dp, 400.0_dp]
    real(dp), parameter :: AE_RE(14) = [1150.0_dp, 2000.0_dp, 4000.0_dp, 7000.0_dp, 10000.0_dp, 13000.0_dp, &
        16000.0_dp, 19000.0_dp, 22000.0_dp, 25000.0_dp, 30000.0_dp, 40000.0_dp, 60000.0_dp, 100000.0_dp]

    epoch0 = epoch_jd
    print '(/A)', ' BLIND FIT: Tycho Brahe''s notebooks and star catalogue alone.'
    print '(A)',  ' Elements 1-7: Earth about Sun; 8-14: Moon about Earth (massless Moon).'
    call get_arg(9, arg)
    ! argument 9 = fromfile: start the final fit from the vector in
    ! blind_start.dat (a BLIND line of an earlier blind fit, all of Tycho's
    ! own making), to refit subsets or with more parameters free
    if (trim(arg) == 'fromfile') then
      block
        integer :: un, ios
        character(len=20000) :: ln   ! a BLIND line is ~15,200 characters (759 numbers)
        character(len=16) :: tag
        character(len=256) :: sfile
        sfile = 'blind_start.dat'
        if (alien) then
          call get_environment_variable('TYCHO_START', sfile); if (len_trim(sfile) == 0) call get_environment_variable('TYCHO_ALIEN_START', sfile)
          print '(A,A)', '   DIAGNOSTIC: the procedure''s final fit started from ', trim(sfile)
        end if
        open(newunit=un, file=trim(sfile), status='old', action='read')
        read(un, '(A)') ln
        close(un)
        ! (before Nov 2026 the buffer held 4096 characters: a full BLIND line was
        ! cut and only xb(1:95) read, the campaign and star corrections left at 0)
        if (len_trim(ln) >= len(ln) - 1) stop 'start line longer than the buffer'
        xb = 0.0_dp; xb(18:19) = 1.0_dp; xb(22:23) = 1.0_dp; xb(25) = 1.0_dp; xb(27:28) = 1.0_dp; call one_scales(xb)
        read(ln, *, iostat=ios) tag, xb
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:758)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:757)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:755)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:595)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:345)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:95)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:91)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:89)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:87)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:42)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:36)
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:30)
        if (ios /= 0) then
          read(ln, *, iostat=ios) tag, xb(1:25)
          ! a file without 1594: start 1594 from 1595's constants
          xb(26:29) = [xb(21), xb(22), xb(23), xb(24)]; xb(30) = xb(17)
        end if
        if (ios /= 0) read(ln, *, iostat=ios) tag, xb(1:24)
        if (ios /= 0) then
          xb(21:24) = [xb(15), xb(18), xb(19), xb(20)]
          read(ln, *, iostat=ios) tag, xb(1:20)
          if (ios /= 0) then
            xb(18:20) = [1.0_dp, 1.0_dp, 0.0_dp]
            read(ln, *) tag, xb(1:17)
          end if
          xb(21:24) = [xb(15), xb(18), xb(19), xb(20)]
        end if
      end block
      print '(A)', ' Final fit started from blind_start.dat (an earlier blind solution)'
      xk = xb
      go to 500
    end if

    ! ── 1. the Sun ──
    allocate(dec(nall)); nd = 0
    do k1 = 1, nall
      ! the Sun's meridian altitudes: half their yearly range is the obliquity
      if (obs_all(k1)%body == 1 .and. trim(obs_all(k1)%qty) == 'ALTM') then
        nd = nd + 1; dec(nd) = obs_all(k1)%value
      end if
    end do
    call sort_vals(dec(1:nd))
    ob = 0.5_dp*(dec(max(1, nint(0.98_dp*nd))) - dec(max(1, nint(0.02_dp*nd))))
    print '(A,I5,A,F8.3,A)', '   Sun meridian altitudes:', nd, ';  half their range (2-98 %):', ob, ' deg'
    xb = 0.0_dp; xb(18:19) = 1.0_dp; xb(22:23) = 1.0_dp; xb(25) = 1.0_dp; xb(27:28) = 1.0_dp; call one_scales(xb)
    xb(1:7) = [0.02_dp, ob*DEG2RAD, 0.0_dp, 0.0_dp, 0.0_dp, TAU/365.25_dp, 1150.0_dp*RE]
    xb(8:14) = [0.05_dp, ob*DEG2RAD, 0.0_dp, 0.0_dp, 0.0_dp, TAU/27.3217_dp, 60.0_dp*RE]
    call set_window(-1.0d30, 1.0d30, 1)
    print '(A,I6,A)', '   1. Sun:', nobs, ' Sun readings.  (a) a circle from 12 starting longitudes'
    act = .false.; act(2:3) = .true.; act(5:6) = .true.; act(15:17) = .true.
    do kk = 0, 11
      xk = xb; xk(1) = 1.0d-7; xk(5) = (kk*30.0_dp + init_rot)*DEG2RAD
      call run_fit(xk, act, 5.0_dp, score, nw)
      print '(A,F6.1,A,F10.3,A,I6,A,F9.4,A,F9.3)', '      start M0 =', kk*30 + init_rot, ' deg:  median |resid| ', &
          score, "'  used", nw, '   i', xk(2)*RAD2DEG, '   longitude', modulo(xk(3) + xk(4) + xk(5), TAU)*RAD2DEG
      xcirc(:, kk + 1) = xk; sccirc(kk + 1) = score
    end do
    ! (b) the ellipse from EVERY circle of (a), not only the best one (22 Nov 2026): two circles of
    ! nearly equal median (G1: 14.889' and 14.888') can lead to different ellipses, and which circle
    ! won flipped between datasets (E5: 16.472' at longitude 185 beat 16.924' at 279, its ellipse
    ! year 365.239 d, i 23.565 deg, where E5 without 1585 got 365.256 d, 23.497 deg); the Moon of
    ! stages 2-3 then failed from that Sun.  Every ellipse is scored on the same Sun readings with
    ! the same measure (median |resid|, as before), and the lowest decides.
    print '(A)', '      (b) the ellipse: eccentricity released from 4 perihelion directions, from each circle'
    act(1) = .true.; act(4) = .true.
    best = huge(1.0_dp); kbest = 0
    do kc = 1, 12
      bc = huge(1.0_dp)
      do kk = 0, 3
        xk = xcirc(:, kc); xk(1) = 0.02_dp; xk(4) = (kk*90.0_dp + init_rot)*DEG2RAD
        xk(5) = xcirc(4, kc) + xcirc(5, kc) - xk(4)
        call run_fit(xk, act, 5.0_dp, score, nw)
        if (score < bc) then
          bc = score; xell(:, kc) = xk; nwc = nw
        end if
      end do
      scell(kc) = bc
      print '(A,I3,A,F10.3,A,F9.3,A,I6,A,F8.5,A,F9.4,A,F10.4,A,F9.3)', '      circle', kc, ' (', sccirc(kc), &
          "'): ellipse median |resid| ", bc, "'  used", nwc, '   e', xell(1, kc), '   i', xell(2, kc)*RAD2DEG, &
          '   year', TAU/xell(6, kc), '   longitude', modulo(xell(3, kc) + xell(4, kc) + xell(5, kc), TAU)*RAD2DEG
      if (bc < best) then
        best = bc; kbest = kc
      end if
    end do
    xb = xell(:, kbest)
    ! the best ellipse of each other kind (year or tilt apart), on the same readings and measure
    do kc = 1, 12
      if (abs(TAU/xell(6, kc) - TAU/xb(6)) < 1.0d-3 .and. abs(xell(2, kc) - xb(2))*RAD2DEG < 1.0d-3) cycle
      if (any([(abs(TAU/xell(6, kk) - TAU/xell(6, kc)) < 1.0d-3 .and. abs(xell(2, kk) - xell(2, kc))*RAD2DEG &
                < 1.0d-3 .and. scell(kk) < scell(kc), kk = 1, 12)])) cycle
      print '(A,I3,A,F9.3,A,F9.3,A)', '      INIT Sun: another ellipse (circle', kc, '): median |resid| ', &
          scell(kc), "'  (best ", best, "')"
    end do
    print '(A,I3,A,F9.3,A)', '      INIT Sun: ellipse from circle', kbest, ', median |resid| ', best, "'"
    print '(A,F8.3,A,F10.5,A,F9.5,A,F9.4,A)', '   Sun fitted: median |resid| ', best, "'   e ", xb(1), &
        '   i ', xb(2)*RAD2DEG, ' deg   year ', TAU/xb(6), ' d'

    ! ── 2. the Moon: Kepler ellipse to the densest ten days of Moon readings ──
    ! (22 Nov 2026: of every year; before, of 1586 only, which left the seed undefined without 1586)
    call moon_seed(pack(obs_all(1:nall)%jd, obs_all(1:nall)%body == 2), tc, nbest)
    print '(/A,I5,A,F12.2)', '   2. Moon seed: the densest ten days of all Moon readings,', nbest, &
        ' readings from JD', tc - 5.0_dp
    ! the ellipse of (b) has 5 free elements
    if (nbest <= 5) then
      print '(A,I5,A)', ' ERROR: no adequate Moon seed window (', nbest, ' readings in the densest ten days)'
      stop 3
    end if
    tc = anint(tc)
    call transfer_epoch(xb, tc)
    inc = xb(2); Om = xb(3)
    nE = [sin(inc)*sin(Om), -sin(inc)*cos(Om), cos(inc)]
    Xv = [cos(Om), sin(Om), 0.0_dp]
    Yv = [nE(2)*Xv(3) - nE(3)*Xv(2), nE(3)*Xv(1) - nE(1)*Xv(3), nE(1)*Xv(2) - nE(2)*Xv(1)]
    kepler_moon = .true.
    call set_window(tc - 5.0_dp, tc + 5.0_dp, 2)
    print '(/A,F12.2,A,I5,A)', '   2. Moon: Kepler ellipse, 10 days around JD', tc, ' (', nobs, &
        ' Moon readings): (a) a circle from 72 starts'
    act = .false.; act(9:10) = .true.; act(12) = .true.
    best = huge(1.0_dp)
    do k1 = 0, 5
      do k2 = 0, 11
        nm = cos(5.0_dp*DEG2RAD)*nE + sin(5.0_dp*DEG2RAD)*(sin((k1*60.0_dp + init_rot)*DEG2RAD)*Xv - &
             cos((k1*60.0_dp + init_rot)*DEG2RAD)*Yv)
        xk = xb
        xk(8:14) = [1.0d-7, acos(nm(3)), modulo(atan2(nm(1), -nm(2)), TAU), 0.0_dp, (k2*30.0_dp + init_rot)*DEG2RAD, &
                    TAU/27.3217_dp, 60.0_dp*RE]
        call run_fit(xk, act, 5.0_dp, score, nw)
        if (score < best) then
          best = score; xbest = xk
        end if
      end do
    end do
    xb = xbest
    print '(A,F9.3,A)', '      best circle: median |resid| ', best, "'"
    print '(A)', '      (b) the ellipse from 4 perigee directions'
    act(8) = .true.; act(11) = .true.
    best = huge(1.0_dp)
    do kk = 0, 3
      xk = xb; xk(8) = 0.05_dp; xk(11) = (kk*90.0_dp + init_rot)*DEG2RAD; xk(12) = xb(11) + xb(12) - xk(11)
      call run_fit(xk, act, 5.0_dp, score, nw)
      if (score < best) then
        best = score; xbest = xk
      end if
    end do
    xb = xbest
    print '(A,F9.3,A,F8.4,A,F8.3,A)', '      best start: median |resid| ', best, "'   e ", xb(8), &
        '   i(equator) ', xb(9)*RAD2DEG, ' deg'

    ! ── 3. the Moon with the Sun's pull, widening the window about the seed ──
    kepler_moon = .false.
    print '(/A)', '   3. Moon, N-body, window widened about the seed'
    do kk = 1, size(HALVES)
      half = HALVES(kk)
      act = .false.; act(8:12) = .true.
      if (half >= 20.0_dp) act(13) = .true.
      if (half >= 40.0_dp) act(14) = .true.
      call set_window(tc - half, tc + half, 2)
      call run_fit(xb, act, 5.0_dp, score, nw)
      print '(A,F6.0,A,I5,A,F9.3,A,I5,A,F9.5,A,F10.0,A)', '      +-', half, ' d:', nobs, &
          ' readings  median |resid| ', score, "'  used", nw, '  month ', TAU/xb(13), ' d  a_M ', xb(14), ' km'
    end do

    ! ── 4. the Earth-Sun distance, from all of 1586 ──
    call set_window(-1.0d30, epoch0, 0)
    act = .true.; act(7) = .false.
    print '(/A,I5,A)', '   4. Earth-Sun distance scanned on all readings before the epoch (', nobs, &
        ' readings; everything else refitted)'
    best = huge(1.0_dp)
    do kk = 1, size(AE_RE)
      xb(7) = AE_RE(kk)*RE
      call run_fit(xb, act, 5.0_dp, score, nw)
      sc_scan(kk) = score
      print '(A,F9.0,A,F7.2,A,F9.4,A,I6)', '      a_E =', AE_RE(kk), ' Earth radii (', xb(7)/1.0d6, &
          ' M km):  median |resid| ', score, "'  used", nw
      if (score < best) then
        best = score; xbest = xb
      end if
    end do
    xb = xbest
    act = .true.
    call run_fit(xb, act, 5.0_dp, score, nw)
    print '(A,F8.2,A,F9.4,A)', '      free: a_E = ', xb(7)/1.0d6, ' M km   median |resid| ', score, "'"
    xk = xb                                   ! the 1586 solution (start of the Kalman filter below)

    ! ── 5. 1586 and 1595 together, epoch 1590-07-01 ──
500 continue
    if (sigma_deferred) then
      sigma_g = sigma_file; sigma_fixed = .true.
    end if
    call transfer_epoch(xb, epoch0)
    call transfer_epoch(xk, epoch0)
    block
      character(len=32) :: ev
      integer :: st
      real(dp) :: ae0
      call get_environment_variable('TYCHO_ALIEN_AE0', ev, status=st)
      if (alien .and. st == 0 .and. len_trim(ev) > 0) then
        read(ev, *) ae0; xb(7) = ae0*1.0d6
        print '(A,F10.3,A)', '   DIAGNOSTIC: the final fit started at a_E = ', ae0, ' M km (TYCHO_ALIEN_AE0)'
      end if
    end block
    call set_window(-1.0d30, 1.0d30, 0)
    ! argument 11: what else is fitted here (comma list):
    !   moonr  the Moon's radius (otherwise 1737.4 km)
    !   refr   Cassini refraction (refractive excess and atmospheric height)
    !   lat    Uraniborg's latitude (otherwise 55 54' 27")
    call get_arg(11, arg)
    param_on(18) = index(arg, 'moonr') > 0
    param_on(19) = index(arg, 'refr') > 0
    param_on(20) = index(arg, 'lat') > 0
    param_on(25) = param_on(19) .and. tycho_model   ! Cassini's height with the refraction
    !   armil    the tilts of the armillary sphere's axis, each year
    !   ewinst   quadrant tilt (east-west) and azimuth zero, each year
    if (index(arg, 'ewinst') > 0) then
      use_ew = .true.; param_on(37:42) = .true.
      do k1 = 4, NY
        if (k1 > 8 .and. .not. year_used(YEARS(k1))) cycle
        param_on(ip_year(YEARS(k1), 7):ip_year(YEARS(k1), 8)) = .true.
      end do
    end if
    if (index(arg, 'phase') > 0) use_phase = .true.
    if (index(arg, 'irr') > 0) then
      use_irr = .true.; param_on(88) = .true.
    end if
    if (index(arg, 'kew') > 0) then
      use_kew = .true.; param_on(89) = .true.
    end if
    if (index(arg, 'dfar') > 0) then
      use_dfar = .true.; param_on(90) = .true.
    end if
    if (index(arg, 'decns') > 0) dec_ns = .true.
    if (index(arg, 'litrule') > 0) lit_rule = .true.
    if (index(arg, 'staraberr') > 0) star_aberr = .true.
    if (index(arg, 'limbld') > 0) then
      use_ld = .true.; param_on(IDL0 + 1:IDL0 + 2) = .true.
    end if
    ! "limbdark": only the shortfall on the dark side (the lit limbs keep the
    ! Moon's fitted radius, irradiation included)
    if (index(arg, 'limbdark') > 0 .and. index(arg, 'limbdarkns') == 0) then
      use_ld = .true.; param_on(IDL0 + 2) = .true.
    end if
    if (index(arg, 'mra') > 0) then
      use_mra = .true.; param_on(IDL0 + 3) = .true.
    end if
    if (index(arg, 'limbdarkns') > 0) then
      use_ldns = .true.; param_on(IDL0 + 1:IDL0 + 2) = .true.
    end if
    if (index(arg, 'tgroup') > 0) call set_time_groups()
    auto_sel = index(arg, 'auto') > 0
    if (index(arg, 'rdec') > 0) then
      reff(1) = .true.; use_mdec = .true.; param_on(96:95 + NMON) = .true.
    end if
    if (index(arg, 'ralt') > 0) then
      reff(2) = .true.; use_malt = .true.; param_on(96 + NMON:95 + 2*NMON) = .true.
    end if
    if (index(arg, 'rdist') > 0) then
      reff(3) = .true.; use_mdist = .true.; param_on(96 + 2*NMON:95 + 3*NMON) = .true.
    end if
    if (index(arg, 'rfar') > 0) then
      reff(4) = .true.; use_mfar = .true.; param_on(96 + 3*NMON:IST0) = .true.
      use_dfar = .true.; param_on(90) = .true.
    end if
    if (index(arg, 'rstar') > 0) then
      reff(5) = .true.; use_rstar = .true.   ! which stars: after the subset (select_stars)
    end if
    if (index(arg, 'mdec') > 0) then
      use_mdec = .true.; param_on(96:95 + NMON) = .true.
      param_on([16, 17, 30]) = .false.
      do k1 = 4, NY
        if (k1 > 8 .and. .not. year_used(YEARS(k1))) cycle
        param_on(ip_year(YEARS(k1), 1)) = .false.
      end do
    end if
    if (index(arg, 'mdist') > 0) then
      use_mdist = .true.; param_on(96 + 2*NMON:95 + 3*NMON) = .true.
    end if
    if (index(arg, 'mfar') > 0) then
      use_mfar = .true.; param_on(96 + 3*NMON:IST0) = .true.
    end if
    if (index(arg, 'malt') > 0) then
      use_malt = .true.; param_on(96 + NMON:95 + 2*NMON) = .true.
      param_on([15, 21, 26]) = .false.
      do k1 = 4, NY
        if (k1 > 8 .and. .not. year_used(YEARS(k1))) cycle
        param_on(ip_year(YEARS(k1), 0)) = .false.
      end do
    end if
    if (index(arg, 'limbew') > 0) then
      use_limbo = .true.; param_on(92:93) = .true.
    end if
    if (index(arg, 'limbo') > 0) then
      use_limbo = .true.; param_on(92:95) = .true.
    end if
    if (index(arg, 'dnear') > 0) then
      use_dnear = .true.; param_on(91) = .true.
    end if
    if (index(arg, 'armil') > 0) then
      use_armil = .true.; param_on(31:36) = .true.
      do k1 = 4, NY
        if (k1 > 8 .and. .not. year_used(YEARS(k1))) cycle
        param_on(ip_year(YEARS(k1), 5):ip_year(YEARS(k1), 6)) = .true.
      end do
    end if
    !   huber / tukey / noclip  weighting of the final fit (default: reject
    !            beyond 4 sigma)
    if (index(arg, 'huber') > 0) robust_kind = 1
    ! fitaberr: the size of the annual aberration a free factor (no prior), so that a_E is not
    ! informed by the speed of light in Earth radii (c in km/s and R_E in km only for printing)
    if (index(arg, 'fitaberr') > 0) then
      param_on(IDL0 + 4) = .true.
      print '(A)', '   the size of the annual aberration fitted (factor on v_E/c, no prior)'
    end if
    if (alien .and. robust_kind == 1) then
      huber_outer = .true.
      if (outer_max == ALIEN_OUTER_MAX) outer_max = 200
    end if
    if (index(arg, 'tukey') > 0) robust_kind = 2
    if (index(arg, 'noclip') > 0) robust_kind = 3
    if (tycho_model) print '(A)', '   TYCHO MODEL: Tycho''s frame and stars, massless Moon, sphere, Cassini, fitted aberration'
    if (robust_kind > 0) print '(A,I2)', '   weighting of the final fit (1 Huber, 2 Tukey, 3 none):', robust_kind
    !   peryear  the 1595 readings get their own altitude offset and their
    !            own values of whichever of the three above are fitted
    peryear = index(arg, 'peryear') > 0
    if (peryear) then
      param_on(21) = .true.; param_on(22:24) = param_on(18:20)
      param_on(26) = .true.; param_on(27:29) = param_on(18:20)
      do k1 = 4, NY
        if (k1 > 8 .and. .not. year_used(YEARS(k1))) cycle
        param_on(ip_year(YEARS(k1), 0)) = .true.
        param_on(ip_year(YEARS(k1), 2):ip_year(YEARS(k1), 4)) = param_on(18:20)
      end do
      print '(A)', '   per-year instrument parameters for every year'
    end if
    if (any(param_on(18:20))) print '(A,3L2)', '   also fitted (Moon radius, refraction, latitude):', param_on(18:20)
    ! argument 12: subset of the readings for the final fit
    !   y1586 / y1595  one year;  moonstar  the Moon only where the stars
    !   give the time (all Sun readings kept)
    call get_arg(12, arg)
    call quarter_table(xb)
    ! DIAGNOSTIC (TYCHO_SYNTH_X=<file with a BLIND line>, TYCHO_SYNTH_AE=<M km>[,...]):
    ! the model's own readings for every reading of the file (before any
    ! subset), from that solution with a_E replaced (the year and month kept,
    ! so GM follows from Kepler's third law), written to synth_<k>.dat (k-th value); then stop
    block
      character(len=256) :: sxf, sae
      character(len=20000) :: ln
      character(len=16) :: tag
      integer :: st1, st2, un, ios, k3, i3, na
      real(dp) :: xs(NP), aes(16)
      real(dp), allocatable :: ps(:)
      character(len=32) :: fn
      call get_environment_variable('TYCHO_SYNTH_X', sxf, status=st1)
      call get_environment_variable('TYCHO_SYNTH_AE', sae, status=st2)
      if (st1 == 0 .and. st2 == 0 .and. len_trim(sxf) > 0 .and. len_trim(sae) > 0) then
        open(newunit=un, file=trim(sxf), status='old', action='read')
        read(un, '(A)') ln
        close(un)
        xs = 0.0_dp
        read(ln, *, iostat=ios) tag, xs
        if (ios /= 0 .or. trim(tag) /= 'BLIND') stop 'TYCHO_SYNTH_X: not a full BLIND line'
        aes = -1.0_dp
        read(sae, *, iostat=ios) aes
        na = count(aes > 0.0_dp)
        allocate(ps(nobs))
        do k3 = 1, na
          xs(7) = aes(k3)*1.0d6
          call predict_all(xs, ps)
          write(fn, '(A,I0,A)') 'synth_', k3, '.dat'
          open(newunit=un, file=trim(fn), status='replace', action='write')
          write(un, '(A,F18.9,A)') '# model readings at a_E ', aes(k3), &
              ' M km: id value_deg farlimb elongation_deg hornang_deg darkdec'
          do i3 = 1, nobs
            write(un, '(A,1X,F20.12,L2,2F10.3,L2)') trim(obs(i3)%id), ps(i3), farlimb(i3), elong(i3), hornang(i3), &
                decdark(i3)
          end do
          close(un)
          print '(A,A)', '   SYNTH written: ', trim(fn)
          ! the geometry at each reading (topocentric, unrefracted, deg): the
          ! Moon's hour angle, declination, semidiameter, the Sun's, and the
          ! limb chosen, for independent checks of the limb classification
          write(fn, '(A,I0,A)') 'geom_', k3, '.dat'
          open(newunit=un, file=trim(fn), status='replace', action='write')
          write(un, '(A)') '# id H_moon d_moon sd_moon H_sun d_sun lchoice farlimb (state at the reading''s jd)'
          do i3 = 1, nobs
            block
              real(dp) :: rsg(3), rmg(3), Hm, dm, sdm, Hsn, dsn2, sdsn
              rsg = c_pos(:,1,i3) - c_pos(:,2,i3); rmg = c_pos(:,3,i3) - c_pos(:,2,i3)
              call set_site(xs, obs(i3)%year)
              call topo(rmg, c_vel(:,2,i3), obs(i3), Hm, dm, sdm, MOON_RADIUS*xs(iy(18, obs(i3)%year)))
              call topo(rsg, c_vel(:,2,i3), obs(i3), Hsn, dsn2, sdsn, xs(7)*sin(SUN_SD_RAD), no_sun_par)
              write(un, '(A,1X,5F14.8,1X,A1,L2)') trim(obs(i3)%id), Hm, dm, sdm, Hsn, dsn2, lchoice(i3), farlimb(i3)
            end block
          end do
          close(un)
        end do
        stop
      end if
    end block
    if (index(arg, 'nodarkdec') > 0 .or. index(arg, 'nohorns') > 0 .or. index(arg, 'nofar') > 0) then
      ! which limbs are on the dark side, from the model's own Sun
      block
        real(dp), allocatable :: ptmp(:)
        allocate(ptmp(nobs)); call predict_all(xb, ptmp)
      end block
    end if
    if (len_trim(arg) > 0 .and. trim(arg) /= 'all') call apply_subset(trim(arg))
    if (use_rstar) then
      ! only stars read against the Moon on at least star_min_nights
      ! different nights with the Moon waxing AND as many with it waning
      ! (seen from both sides of the Sun-Moon line, so that an offset of
      ! the star cannot stand in for the parallactic inequality) get an
      ! offset; the phase from the model's own orbits
      block
        integer :: st2, kk2, nn(2), ns_on, ph
        real(dp) :: nights(MAXOBS, 2)
        real(dp), allocatable :: ptmp(:)
        character(len=32) :: sv
        integer :: star_min_nights
        star_min_nights = 5
        call get_environment_variable('TYCHO_STAR_NIGHTS', sv, status=st2)
        if (st2 == 0 .and. len_trim(sv) > 0) read(sv, *) star_min_nights
        allocate(ptmp(nobs)); call predict_all(xb, ptmp)
        ns_on = 0
        do kk2 = 1, NSTAR
          nn = 0
          do k1 = 1, nobs
            if (obs(k1)%star /= kk2 .or. obs(k1)%body /= 2) cycle
            ph = merge(1, 2, elong(k1) < 180.0_dp)
            if (nn(ph) > 0) then
              if (any(abs(nights(1:nn(ph), ph) - anint(obs(k1)%jd)) < 0.5_dp)) cycle
            end if
            nn(ph) = nn(ph) + 1; nights(nn(ph), ph) = anint(obs(k1)%jd)
          end do
          param_on(IST0 + 2*kk2 - 1:IST0 + 2*kk2) = minval(nn) >= star_min_nights
          if (minval(nn) >= star_min_nights) then
            ns_on = ns_on + 1
            print '(A,I3,A,I4,A,I4,A)', '      star', kk2, ':', nn(1), ' nights waxing,', nn(2), ' waning'
          end if
        end do
        print '(A,I3,A,I3,A)', '   star offsets for ', ns_on, ' stars read on at least ', star_min_nights, &
            ' nights both waxing and waning'
      end block
    end if
    print '(/A,I6,A)', '   5. All readings (', nobs, '), all years together'
    block
      real(dp), allocatable :: v(:), pr(:)
      logical, allocatable :: u(:)
      real(dp) :: r1586, r1595
      allocate(v(nobs), pr(nobs), u(nobs))
      v = obs(1:nobs)%value
      call predict_all(xb, pr)
      call med_resid_year(v, pr, r1586, r1595)
      print '(A,F9.3,A,F9.3,A)', '      1586 solution predicts 1586 to ', r1586, "' and 1595 to ", r1595, &
          "' (median |resid|)"
      act = .true.; act(7) = .false.
      call run_fit(xb, act, 5.0_dp, score, nw)
      print '(A,F9.4,A,I6)', '      a_E fixed:  median |resid| ', score, "'  used", nw
      act = .true.
      call fit_lm(xb, v, act, 4.0_dp, cv, u, rms, .true.)
      print '(A,F14.1,A,F8.3,A,F12.2)', '      without clock correction of the daytime sessions: a_E ', xb(7), &
          ' km   rms ', rms, "'   chi2 ", last_chi2
      if (conv_check) call print_conv('stage 5, before clocks', xb)
      ! the clocks of the daytime sessions from the model's own Sun
      ! (argument 10 = noclock leaves Tycho's clock times as written)
      call get_arg(10, arg)
      if (trim(arg) /= 'noclock') then
        do kk = 1, 4
          call update_clocks(xb, nw, score)
          call fit_lm(xb, v, act, 4.0_dp, cv, u, rms, .false.)
          print '(A,I2,A,I5,A,F8.2,A,F14.1,A,F8.3,A,F12.2)', '      session clocks, pass', kk, ':', nw, &
              ' readings corrected, median |correction| ', score, ' min;  a_E ', xb(7), ' km  rms ', rms, &
              "'  chi2 ", last_chi2
          if (conv_check) call print_conv('clocks pass', xb)
        end do
      end if
      ! "auto": the corrections of the instruments per campaign, each taken
      ! only if the readings ask for it (Bayesian information criterion,
      ! with the weights and readings of the fit so far held fixed)
      if (auto_sel) call select_corrections(xb, v, act, cv, u, rms)
      if (any(reff)) then
        ! (diagnostic: environment TYCHO_RE_PASSES, the number of these
        ! expectation-maximisation passes; the procedure takes 6)
        nw = 6
        block
          character(len=16) :: ev
          integer :: st
          call get_environment_variable('TYCHO_RE_PASSES', ev, status=st)
          if (st == 0 .and. len_trim(ev) > 0) read(ev, *) nw
        end block
        do kk = 1, nw
          call update_tau(xb, cv)
          call fit_lm(xb, v, act, 4.0_dp, cv, u, rms, .false.)
          print '(A,I2,A,5F7.3,A,F14.1)', '      random effects, pass', kk, ':  tau (dec, alt, dist, far, star) ', tau_re, &
              "'   a_E ", xb(7)
          if (conv_check) call print_conv('random effects pass', xb)
        end do
      end if
      do kk = 1, NP
        sgv(kk) = sqrt(max(cv(kk,kk), 0.0_dp))
      end do
      print '(A,F8.3,A,I6,A,I6,A,F12.2)', '   rms residual ', rms, "'   readings used ", count(u), ' of ', nobs, &
          '   chi2 ', last_chi2
      call report(" METHOD A FIT (before outer fixed-point loop)", xb, sgv)
      call print_sigmas()
      call write_blind_residuals(xb, u, v)
      write(*, '(A,*(ES20.11))') ' BLIND ', xb(1:np_out())
      if (param_on(IDL0 + 4)) print '(A,F10.4,A,F8.4)', '   aberration factor (fitted) ', &
          1.0_dp + xb(IDL0 + 4), ' +- ', sgv(IDL0 + 4)
      write(*, '(A,*(ES20.11))') ' BLINDSIG ', sgv(1:np_out())
      block
        integer :: un, g
        open(newunit=un, file='sigmas_out.dat', status='replace', action='write')
        do g = 1, NG
          write(un, '(ES16.8,2X,A)') sigma_g(g), group_name(g)
        end do
        close(un)
      end block

      ! the procedure's uncertainty: leave out one year at a time and refit
      ! (jackknife over the years); then stop
      if (alien .and. outer_max > 0) then
        call alien_outer(xb, v, act, u, cv, .true.)
        ! the formal errors and the sigmas of the outer fixed point (those
        ! printed above belong to the procedure's fit before it)
        do kk = 1, NP
          sgv(kk) = sqrt(max(cv(kk,kk), 0.0_dp))
        end do
        call report(" METHOD A FINAL FIT (outer loop fixed point, formal 1-sigma)", xb, sgv)
        write(*, '(A,*(ES20.11))') ' OUTER_BLINDSIG ', sgv(1:np_out())
        block
          integer :: un, g
          open(newunit=un, file='sigmas_out.dat', status='replace', action='write')
          do g = 1, NG
            write(un, '(ES16.8,2X,A)') sigma_g(g), group_name(g)
          end do
          close(un)
          open(newunit=un, file='sigmas_outer.dat', status='replace', action='write')
          do g = 1, NG
            write(un, '(ES16.8,2X,A)') sigma_g(g), group_name(g)
          end do
          close(un)
        end block
      end if
      if (alien) call alien_profile(xb, v, act, u)
      if (alien) then
        block
          type(reading), allocatable :: keep_obs(:)
          real(dp), allocatable :: vj(:)
          logical, allocatable :: uj(:)
          real(dp) :: aj(NY), xj(NP), rj, mean, var, tau_full(5)
          logical :: jack_carry
          integer :: nnc
          real(dp), allocatable :: cvj(:,:)
          integer :: nkeep, y, nj, j2, m2
          allocate(cvj(NP, NP))
          nkeep = nobs; allocate(keep_obs(nkeep)); keep_obs = obs(1:nkeep)
          nj = 0; nnc = 0
          tau_full = tau_re
          block
            character(len=8) :: cv8
            integer :: st
            call get_environment_variable('TYCHO_JACK_CARRYTAU', cv8, status=st)
            jack_carry = st == 0 .and. trim(cv8) == '1'
          end block
          print '(/A)', '   jackknife: each year left out in turn'
          do y = 1, NY
            if (count(keep_obs%year == YEARS(y)) == 0) cycle
            block
              character(len=64) :: jv
              character(len=4) :: ytk
              integer :: st
              call get_environment_variable('TYCHO_JACK', jv, status=st)
              if (st == 0 .and. trim(jv) == '0') exit
              call get_environment_variable('TYCHO_ALIEN_JACK', jv, status=st)
              if (st == 0 .and. trim(jv) == '0') exit
              ! DIAGNOSTIC TYCHO_JACK_YEARS=1595,1590: only these left-out years
              call get_environment_variable('TYCHO_JACK_YEARS', jv, status=st)
              write(ytk, '(I4)') YEARS(y)
              if (st == 0 .and. len_trim(jv) > 0 .and. index(jv, ytk) == 0) cycle
            end block
            m2 = 0
            do j2 = 1, nkeep
              if (keep_obs(j2)%year /= YEARS(y)) then
                m2 = m2 + 1; obs(m2) = keep_obs(j2)
              end if
            end do
            nobs = m2
            call sort_order()
            allocate(vj(nobs), uj(nobs)); vj = obs(1:nobs)%value
            xj = xb
            ! every year's fit starts from the full fit's spreads (they were
            ! carried from one left-out year to the next before Nov 2026;
            ! TYCHO_JACK_CARRYTAU=1 for that)
            if (.not. jack_carry) tau_re = tau_full
            call fit_lm(xj, vj, act, 4.0_dp, cvj, uj, rj, .false.)
            if (any(reff)) then
              do kk = 1, 3
                call update_tau(xj, cvj)
                call fit_lm(xj, vj, act, 4.0_dp, cvj, uj, rj, .false.)
              end do
            end if
            if (outer_max > 0) call alien_outer(xj, vj, act, uj, cvj, .false.)
            nj = nj + 1; aj(nj) = xj(7)
            print '(A,I5,A,F14.1,A)', '      without ', YEARS(y), ':  a_E ', xj(7), ' km'
            if (outer_max > 0) print '(A,L2,A,I4,A,2F10.3,A,2F10.3,A,F12.6)', '      outer loop stopping test met', &
                outer_conv, ' after', outer_passes, ' passes; a_E over the last 3', outer_lo3/1.0d6, outer_hi3/1.0d6, &
                ', last 10', outer_lo/1.0d6, outer_hi/1.0d6, ', objective range over the last 3', outer_orange
            if (outer_max > 0 .and. .not. outer_conv) nnc = nnc + 1
            if (conv_check) call print_conv('jackknife', xj)
            deallocate(vj, uj)
          end do
          obs(1:nkeep) = keep_obs; nobs = nkeep
          call sort_order()
          tau_re = tau_full
          mean = 0.0_dp; var = 0.0_dp
          if (nj > 0) then
            mean = sum(aj(1:nj))/nj
            var = (nj - 1.0_dp)/nj*sum((aj(1:nj) - mean)**2)
          end if
          print '(/A,F14.1,A,F12.1,A,F12.1,A)', ' RESULT  Earth-Sun distance ', xb(7), ' km  +- ', sqrt(var), &
              ' (jackknife over years; formal ', sgv(7), ')'
          if (outer_max > 0) then
            if (outer_conv_main) then
              print '(A)', '         outer loop of the fit: stopping test met (3 passes with no reading in or out and sigmas and'
              print '(A)', '         spreads changed by < 1e-3; a_E itself is not tested; not shown to be a global minimum)'
            else
              print '(A)', '         outer loop of the fit: stopping test NOT met'
            end if
            print '(A,I2,A,I2,A)', '         jackknife: the stopping test not met in ', nnc, ' of ', nj, ' left-out-year fits'
          end if
          print '(A,F14.4,A,F10.4,A)', '         in Earth radii ', xb(7)/RE_KM, '   Earth-Moon ', xb(14)/RE_KM, ' Earth radii'
        end block
        ! DIAGNOSTIC TYCHO_PULL is below this return. Alien mode used to
        ! return here, so the pull never ran. Fall through only when it is set.
        block
          character(len=32) :: pv
          integer :: stp
          call get_environment_variable('TYCHO_PULL', pv, status=stp)
          if (stp /= 0) return
        end block
      end if

      ! DIAGNOSTIC (environment TYCHO_PULL): each reading's share of the
      ! pull on a_E -- w J r / sum(w J^2), with J the derivative in a_E
      ! after the other fitted parameters are projected out -- written to
      ! pull.dat.  TYCHO_PULL=<km> first moves a_E there and refits the
      ! rest (weights and readings of the blind fit kept); then the shares
      ! add up to the step from there toward the blind solution.
      block
        character(len=32) :: pv
        integer :: st, i2, k3, na2, idx2(NP), un2
        real(dp), allocatable :: Jm(:,:), rr0(:), jp(:)
        real(dp), allocatable :: Noo(:,:), bo(:), so(:)
        real(dp) :: den, w2, aeval, sgf2(NG)
        logical :: ok2
        call get_environment_variable('TYCHO_PULL', pv, status=st)
        if (st == 0) then
          allocate(Jm(nobs, NP), rr0(nobs), jp(nobs))
          aeval = 0.0_dp
          if (len_trim(pv) > 0) read(pv, *) aeval
          if (aeval > 0.0_dp) then
            sgf2 = sigma_g
            freeze_sigma = .true.; freeze_use = .true.; freeze_wr = huber_outer
            xb(7) = aeval; act(7) = .false.
            call fit_lm(xb, v, act, 4.0_dp, cv, u, rr, .false.)
            act(7) = .true.; sigma_g = sgf2
            freeze_sigma = .false.; freeze_use = .false.; freeze_wr = .false.
            call write_blind_residuals(xb, u, v)     ! the residuals at the given a_E
          end if
          call jacobian(xb, v, Jm, rr0, act)
          na2 = 0
          do k3 = 1, NP
            if (k3 /= 7 .and. act(k3) .and. param_on(k3)) then
              na2 = na2 + 1; idx2(na2) = k3
            end if
          end do
          allocate(Noo(na2, na2), bo(na2), so(na2))
          Noo = 0.0_dp; bo = 0.0_dp
          do i2 = 1, nobs
            if (.not. u(i2)) cycle
            w2 = 1.0_dp/sigma_g(obs(i2)%group)**2
            do k3 = 1, na2
              Noo(k3, :) = Noo(k3, :) + w2*Jm(i2, idx2(k3))*Jm(i2, idx2(1:na2))
            end do
            bo = bo + w2*Jm(i2, idx2(1:na2))*Jm(i2, 7)
          end do
          do k3 = 1, na2
            ! the random effects' priors, as in the fit
            if (prior_tau(idx2(k3)) > 0.0_dp .and. Noo(k3, k3) > 0.0_dp) &
                Noo(k3, k3) = Noo(k3, k3) + 1.0_dp/prior_tau(idx2(k3))**2
            if (Noo(k3, k3) <= 0.0_dp) then
              Noo(k3, k3) = 1.0_dp; bo(k3) = 0.0_dp
            end if
          end do
          call chol_solve(Noo, bo, so, ok2)
          if (.not. ok2) print '(A)', '   PULL: projection singular'
          jp = Jm(:, 7) - matmul(Jm(:, idx2(1:na2)), so)
          den = 0.0_dp
          do i2 = 1, nobs
            if (u(i2)) den = den + jp(i2)**2/sigma_g(obs(i2)%group)**2
          end do
          open(newunit=un2, file='pull.dat', status='replace', action='write')
          write(un2, '(A)') '# id year body qty point refkind tkind used elong alt ha resid_arcmin sigma jperp share_km'
          do i2 = 1, nobs
            w2 = merge(1.0_dp/sigma_g(obs(i2)%group)**2, 0.0_dp, u(i2))
            write(un2, '(A12,I5,I2,1X,A6,1X,A1,1X,A4,1X,A1,L2,3F9.3,F10.3,F9.3,ES12.4,ES13.5)') obs(i2)%id, &
                obs(i2)%year, obs(i2)%body, obs(i2)%qty, obs(i2)%point, obs(i2)%refkind, obs(i2)%tkind, u(i2), &
                elong(i2), alt_read(i2), ha_read(i2), rr0(i2), sigma_g(obs(i2)%group), jp(i2), &
                w2*jp(i2)*rr0(i2)/den*pscale(xb, 7)
          end do
          close(un2)
          print '(A,F14.1,A,F14.1,A,ES10.3)', '   PULL at a_E ', xb(7), ' km: sum of shares ', &
              sum(merge(jp*rr0/sigma_g(obs(1:nobs)%group)**2, 0.0_dp, u))/den*pscale(xb, 7), &
              ' km;  1-sigma ', pscale(xb, 7)/sqrt(den)
          return
        end if
      end block
    end block
  end subroutine

  ! How many Moon readings fall near the quarters, and how each is timed
  subroutine quarter_table(xr)
    real(dp), intent(in) :: xr(NP)
    real(dp) :: pr(nobs)
    integer :: cnt(NY, 3, 3), y, ph, tk, j
    call predict_all(xr, pr)
    cnt = 0
    do j = 1, nobs
      if (obs(j)%body /= 2) cycle
      y = yidx(obs(j)%year)
      if (elong(j) >= 45.0_dp .and. elong(j) <= 135.0_dp) then
        ph = 1
      else if (elong(j) >= 225.0_dp .and. elong(j) <= 315.0_dp) then
        ph = 2
      else
        ph = 3
      end if
      tk = index('SAM', obs(j)%tkind)
      if (tk == 0) tk = 1
      cnt(y, ph, tk) = cnt(y, ph, tk) + 1
    end do
    print '(/A)', '   Moon readings by phase (elongation 45-135 deg: first quarter, 225-315: last) and timing'
    print '(A)',  '     year  phase           star clock  local time  transit'
    do y = 1, NY
      if (sum(cnt(y, :, :)) == 0) cycle
      print '(5X,I4,2X,A,3I12)', YEARS(y), 'first quarter', cnt(y, 1, :)
      print '(5X,I4,2X,A,3I12)', YEARS(y), 'last quarter ', cnt(y, 2, :)
      print '(5X,I4,2X,A,3I12)', YEARS(y), 'other        ', cnt(y, 3, :)
    end do
  end subroutine

  subroutine apply_subset(name)
    ! name: tokens joined by '+': y1586 / y1594 / y1595 (keep that year),
    ! no1594, moonstar (the Moon only where the stars give the time),
    ! old1586 (1586 without the readings of printed pp. 30-47)
    character(len=*), intent(in) :: name
    logical :: keep(nobs)
    integer :: j, m
    character(len=6) :: ytok
    do j = 1, nobs
      keep(j) = .true.
      ! yYYYY (one or more: keep those years), noYYYY (drop that year)
      if (index(name, 'y15') > 0) then
        write(ytok, '(A,I4)') 'y', obs(j)%year
        keep(j) = keep(j) .and. index(name, trim(ytok)) > 0
      end if
      write(ytok, '(A,I4)') 'no', obs(j)%year
      if (index(name, trim(ytok)) > 0) keep(j) = .false.
      if (index(name, 'moonstar') > 0) keep(j) = keep(j) .and. (obs(j)%body == 1 .or. obs(j)%tkind == 'S')
      ! moonsm: the Moon timed by stars or read at the meridian (no clock needed)
      if (index(name, 'moonsm') > 0) keep(j) = keep(j) .and. (obs(j)%body == 1 .or. obs(j)%tkind == 'S' .or. &
          obs(j)%tkind == 'M')
      if (index(name, 'starsess') > 0 .and. obs(j)%body == 2) keep(j) = keep(j) .and. obs(j)%tkind == 'A' .and. &
          obs(j)%sess > 0 .and. any(obs(1:nobs)%body == 3 .and. obs(1:nobs)%sess == obs(j)%sess)
      ! notime: the Moon only by readings that hardly depend on the clock
      ! (meridian altitudes, declinations, diameters; +dist: and distances)
      if (index(name, 'notime') > 0 .and. obs(j)%body == 2) keep(j) = keep(j) .and. &
          (trim(obs(j)%qty) == 'ALTM' .or. trim(obs(j)%qty) == 'DEC' .or. trim(obs(j)%qty) == 'DIAM' .or. &
           (index(name, 'dist') > 0 .and. trim(obs(j)%qty) == 'DIST'))
      ! alt15: the body read (and the Sun, for readings against it) at least
      ! 15 deg high; nosunref: no Moon readings against the Sun
      if (index(name, 'alt15') > 0) keep(j) = keep(j) .and. (alt_read(j) >= 15.0_dp .or. obs(j)%body == 3)
      if (index(name, 'nosunref') > 0) keep(j) = keep(j) .and. trim(obs(j)%refkind) /= 'SUN'
      ! xDEC, xDIST, xRADIFF, xHA, xALT (with ALTM), xAZ: leave that kind of
      ! Moon reading out
      if (obs(j)%body == 2) then
        if (index(name, 'xDEC') > 0 .and. trim(obs(j)%qty) == 'DEC') keep(j) = .false.
        if (index(name, 'xDIST') > 0 .and. trim(obs(j)%qty) == 'DIST') keep(j) = .false.
        if (index(name, 'xRADIFF') > 0 .and. trim(obs(j)%qty) == 'RADIFF') keep(j) = .false.
        if (index(name, 'xHA') > 0 .and. trim(obs(j)%qty) == 'HA') keep(j) = .false.
        if (index(name, 'xALT') > 0 .and. obs(j)%qty(1:3) == 'ALT') keep(j) = .false.
        if (index(name, 'xAZ') > 0 .and. trim(obs(j)%qty) == 'AZ') keep(j) = .false.
      end if
      ! noupdec: no declinations of the Moon's upper limb; nowdist: no
      ! distances from its west limb
      if (obs(j)%body == 2 .and. index(name, 'noupdec') > 0 .and. trim(obs(j)%qty) == 'DEC' .and. &
          obs(j)%point == 'U') keep(j) = .false.
      if (obs(j)%body == 2 .and. index(name, 'nowdist') > 0 .and. trim(obs(j)%qty) == 'DIST' .and. &
          obs(j)%point == 'W') keep(j) = .false.
      if (obs(j)%body == 2 .and. index(name, 'noedist') > 0 .and. trim(obs(j)%qty) == 'DIST' .and. &
          obs(j)%point == 'E') keep(j) = .false.
      ! nocres: no Moon readings at a crescent (within 70 deg of the Sun)
      if (index(name, 'nocres') > 0 .and. obs(j)%body == 2) keep(j) = keep(j) .and. &
          elong(j) > 70.0_dp .and. elong(j) < 290.0_dp
      if (index(name, 'nodarkdec') > 0 .and. obs(j)%body == 2 .and. trim(obs(j)%qty) == 'DEC') &
          keep(j) = keep(j) .and. .not. decdark(j)
      ! nofar: no Moon-star distances to the far limb (the star on the dark
      ! side, the distance read across the disk to the lit limb), from the
      ! model's own geometry: their excess goes with waxing and waning as the
      ! parallactic inequality does, and cannot be told from it
      if (index(name, 'nofar') > 0 .and. obs(j)%body == 2 .and. trim(obs(j)%qty) == 'DIST' .and. &
          trim(obs(j)%refkind) == 'STAR' .and. farlimb(j)) keep(j) = .false.
      if (index(name, 'nohorns') > 0 .and. obs(j)%body == 2 .and. trim(obs(j)%qty) == 'DIST' .and. &
          obs(j)%point == 'n' .and. trim(obs(j)%refkind) == 'STAR') then
        if (hornang(j) < 45.0_dp) print '(A,A,F7.2)', '   nohorns (check): ', trim(obs(j)%id), hornang(j)
        if (hornang(j) < 20.0_dp) then
          keep(j) = .false.
          print '(A,A,A,F6.1,A)', '   nohorns: ', trim(obs(j)%id), ' left out (star ', hornang(j), ' deg from the horns)'
        end if
      end if
      if (index(name, 'old1586') > 0) keep(j) = keep(j) .and. &
          .not. (obs(j)%id(1:5) == 'm86c:' .or. obs(j)%id(1:5) == 'm86d:')
    end do
    m = 0
    do j = 1, nobs
      if (keep(j)) then
        m = m + 1; obs(m) = obs(j)
      end if
    end do
    nobs = m
    call sort_order()
    print '(A,A,A,I6,A)', '   subset ', name, ': ', nobs, ' readings'
    ! the readings kept (to check that runs compared use the same ones)
    block
      integer :: un
      open(newunit=un, file='subset_ids.dat', status='replace', action='write')
      do j = 1, nobs
        write(un, '(A)') trim(obs(j)%id)
      end do
      close(un)
    end block
  end subroutine

  subroutine run_fit(xr, act, clp, score, nused)
    ! fit on the current window; score = median |residual| over all its readings
    real(dp), intent(inout) :: xr(NP)
    logical, intent(in) :: act(NP)
    real(dp), intent(in) :: clp
    real(dp), intent(out) :: score
    integer, intent(out) :: nused
    real(dp), allocatable :: v(:), pr(:), ar(:)
    logical, allocatable :: u(:)
    real(dp) :: cv(NP,NP), rr
    integer :: j
    allocate(v(nobs), pr(nobs), u(nobs), ar(nobs))
    v = obs(1:nobs)%value
    call fit_lm(xr, v, act, clp, cv, u, rr, .false.)
    call predict_all(xr, pr)
    nused = 0
    do j = 1, nobs
      if (obs(j)%body == 3) cycle
      nused = nused + 1
      ar(nused) = abs(dresid(obs(j), v(j), pr(j)))
    end do
    score = median(ar(1:nused))
    nused = count(u)
  end subroutine

  subroutine med_resid_year(v, pr, r86, r95)
    real(dp), intent(in) :: v(nobs), pr(nobs)
    real(dp), intent(out) :: r86, r95
    real(dp) :: a(nobs), b(nobs)
    integer :: j, na, nb
    na = 0; nb = 0
    do j = 1, nobs
      if (obs(j)%body == 3) cycle
      if (obs(j)%year == 1586) then
        na = na + 1; a(na) = abs(dresid(obs(j), v(j), pr(j)))
      else
        nb = nb + 1; b(nb) = abs(dresid(obs(j), v(j), pr(j)))
      end if
    end do
    r86 = median(a(1:na)); r95 = median(b(1:nb))
  end subroutine

  subroutine sort_vals(a)
    real(dp), intent(inout) :: a(:)
    real(dp) :: t
    integer :: i2, j2
    do i2 = 2, size(a)
      t = a(i2); j2 = i2 - 1
      do while (j2 >= 1)
        if (a(j2) <= t) exit
        a(j2+1) = a(j2); j2 = j2 - 1
      end do
      a(j2+1) = t
    end do
  end subroutine

  subroutine write_blind_residuals(xf, u, v)
    real(dp), intent(in) :: xf(NP), v(nobs)
    logical, intent(in) :: u(nobs)
    real(dp) :: pr(nobs)
    integer :: un, j
    call predict_all(xf, pr)
    open(newunit=un, file='residuals.dat', status='replace')
    write(un, '(A)') '# id year body qty tkind jd_tt used value_deg fit_deg resid_fit_arcmin ' // &
        'jd_used dclock_min sess'
    do j = 1, nobs
      write(un, '(A12,I5,1X,A1,1X,A6,1X,A1,F18.8,L3,2F14.7,F10.3,F18.8,F10.3,I6)') obs(j)%id, obs(j)%year, &
          merge('S', 'M', obs(j)%body == 1), obs(j)%qty, obs(j)%tkind, obs(j)%jd, u(j), v(j), pr(j), &
          dresid(obs(j), v(j), pr(j)), t_used(j), obs(j)%dclock, obs(j)%sess
    end do
    close(un)
    print '(A)', '   residuals written to residuals.dat'
  end subroutine

  function group_name(g) result(s)
    integer, intent(in) :: g
    character(len=18) :: s
    integer :: y, b, q, c
    c = (g - 1)/NGB
    y = mod(g - 1, NGB)/(2*NQ); b = mod((g - 1)/NQ, 2); q = mod(g - 1, NQ) + 1
    write(s, '(I4,1X,A4,1X,A6,1X,A1)') YEARS(y + 1), merge('Sun ', 'Moon', b == 0), QNAMES(q), 'SAM'(c+1:c+1)
  end function

  subroutine report(title, xf, sg)
    character(len=*), intent(in) :: title
    real(dp), intent(in) :: xf(NP), sg(NP)
    real(dp) :: f
    integer :: k2
    character(len=12) :: unit
    print '(/A)', trim(title)
    print '(A)', '   param        fitted            1-sigma'
    do k2 = 1, NP
      if (k2 > 30 .and. .not. param_on(k2)) cycle
      if (.not. param_on(k2) .and. k2 > 17) cycle
      if (k2 >= 96 .and. k2 <= IST0) cycle
      select case (k2)
      case (2:5, 9:12); f = RAD2DEG; unit = 'deg'
      case (6, 13);     f = RAD2DEG; unit = 'deg/day'
      case (7, 14);     f = 1.0_dp;  unit = 'km'
      case (IDL0 + 4);  f = 1.0_dp;  unit = ''
      case (15:17, 20, 21, 24, 26, 29:44, 47:53, 56:62, 65:71, 74:80, 83:88, 90:IDL0+3, IDL0+5:NP); f = 1.0_dp;  unit = 'arcmin'
      case default;     f = 1.0_dp;  unit = ''
      end select
      print '(3X,A6,ES17.9,ES14.4,2X,A)', PNAME(k2), xf(k2)*f, sg(k2)*f, trim(unit)
    end do
    print '(A,F14.1,A,F10.1,A)', '   a_E  = ', xf(7), ' km  +-', sg(7), ' km'
    print '(A,F14.1,A,F10.1,A)', '        = ', xf(7)/R_EARTH_KM, ' Earth radii  +-', sg(7)/R_EARTH_KM, &
        '   (Tycho assumed ~1150)'
    print '(A,F14.3,A,F10.3,A)', '   a_M  = ', xf(14), ' km  +-', sg(14), ' km'
    print '(A,F12.4,A,F8.4,A)', '   a_M  = ', xf(14)/R_EARTH_KM, ' Earth radii  +-', sg(14)/R_EARTH_KM, ''
    print '(A,F10.2,A,F8.2,A,F7.4,A)', '   Moon radius = ', MOON_RADIUS*xf(18), ' km  +-', MOON_RADIUS*sg(18), &
        '  (', MOON_RADIUS*xf(18)/R_EARTH_KM, ' Earth radii)'
    print '(A,F8.4,A,F7.4,A,F8.3,A,F7.3,A)', '   refraction scale = ', xf(19), ' +-', sg(19), &
        '    latitude offset = ', xf(20), ' +-', sg(20), "'"
    print '(A,ES11.4,A,ES9.2,A,ES11.4,A,ES9.2,A,F7.2,A)', '   Cassini: refractive excess ', &
        2.9d-4*xf(19), ' +-', 2.9d-4*sg(19), '   height ', 1.3d-3*xf(25), ' +-', 1.3d-3*sg(25), &
        ' Earth radii (', 1.3d-3*xf(25)*R_EARTH_KM, ' km)'
    if (param_on(IDL0 + 4)) print '(A,F10.4,A,F8.4)', '   aberration factor (fitted) ', &
        1.0_dp + xf(IDL0 + 4), ' +- ', sg(IDL0 + 4)
    print '(A,F8.3,A,F8.3)', '   a_E/a_M = ', xf(7)/xf(14), ' +-', xf(7)/xf(14)*sg(7)/xf(7)
    print '(A,F14.4,A)', '   sidereal year  = ', TAU/xf(6), ' d'
    print '(A,F14.5,A)', '   sidereal month = ', TAU/xf(13), ' d'
    print '(A,ES14.6)', '   GM_sun+GM_earth  = ', (xf(6)/DAY_S)**2*xf(7)**3
    print '(A,ES14.6)', '   GM_earth+GM_moon = ', (xf(13)/DAY_S)**2*xf(14)**3
  end subroutine

  subroutine print_sigmas()
    integer :: g, n
    print '(/A)', '   Robust scatter of the residuals per group (arcmin):'
    do g = 1, NG
      n = count([(obs(i)%group == g, i = 1, nobs)])
      if (n > 0) print '(5X,A,I6,F8.2)', group_name(g), n, sigma_g(g)
    end do
  end subroutine

end program tycho_fit

