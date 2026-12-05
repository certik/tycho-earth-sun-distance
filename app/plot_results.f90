! ═══════════════════════════════════════════════════════════════════════
!  plot_results — Pure-Fortran visualization of Method A results using
!                 fplotlib (https://github.com/fortran-lang/fplotlib).
!
!  Reads only this repository's own Method A outputs (no modern ephemeris):
!    - results/fit_nojack.log      (Stages 1-5, outer loop, chi^2 profile)
!    - results/sun_altm_doy.dat    (362-day seasonal Sun meridian altitudes)
!    - results/jackknife.dat       (22-year leave-one-year-out folds + counts)
!    - results/moon_residuals.dat  (492 fitted Moon-star sextant distances)
!
!  Writes publication-ready SVG and PNG figures to results/figures/:
!    1. stage1_sun_buildup.{svg,png}
!    2. stage23_moon_buildup.{svg,png}
!    3. ae_chi2_profile.{svg,png}
!    4. stage5_progression.{svg,png}
!    5. outer_convergence.{svg,png}
!    6. moon_distance_residuals.{svg,png}
!    7. jackknife_and_coverage.{svg,png}
! ═══════════════════════════════════════════════════════════════════════
program plot_results
    use fplotlib
    use constants_mod, only: R_EARTH_KM
    implicit none

    integer, parameter :: MAXP = 64, MAXOUT = 300, MAXJK = 30, MAXM = 600, MAXDOY = 400

    ! Stage 1: Sun 12 circular/elliptical starts
    real(dp) :: s1_m0(16), s1_circ(16), s1_ell(16)
    integer :: ns1_c, ns1_e
    real(dp) :: doy(MAXDOY), sun_obs(MAXDOY), sun_fit(MAXDOY)
    integer :: ndoy

    ! Stages 2 & 3: Moon buildup
    real(dp) :: s2_circ_med, s2_ell_med
    real(dp) :: s3_half(16), s3_nobs(16), s3_med(16), s3_mon(16), s3_am(16)
    integer :: ns3

    ! Stage 4: coarse scan + free release
    real(dp) :: scan_re(MAXP), scan_ae(MAXP), scan_med(MAXP)
    real(dp) :: s4_free_ae
    integer :: nscan

    ! Stage 5: pre-clock, 4 clock passes, 6 random-effect EM passes
    real(dp) :: s5_pre_ae, s5_clk_ae(8), s5_re_ae(12)
    real(dp) :: s5_tdec(12), s5_talt(12), s5_tdist(12)
    integer :: nclk, nre

    ! Outer fixed-point loop
    real(dp) :: out_pass(MAXOUT), out_ae(MAXOUT), out_obj(MAXOUT)
    integer :: nout

    ! Stage 5 chi^2 profile
    real(dp) :: prof_ae(MAXP), prof_df(MAXP)
    integer :: nprof
    real(dp) :: ae_fit, sig_fit, prof_min, df1_lo, df1_hi, df4_lo, df4_hi

    ! 22-year jackknife + waxing/waning counts
    real(dp) :: jk_yr(MAXJK), jk_sun(MAXJK), jk_dist(MAXJK), jk_wax(MAXJK), jk_wan(MAXJK)
    real(dp) :: jk_info(MAXJK), jk_ae(MAXJK)
    integer :: njk

    ! 492 Moon-star distance residuals
    real(dp) :: mr_yr(MAXM), mr_jd(MAXM), mr_res(MAXM)
    integer :: nmr

    character(len=256) :: log_file
    integer :: narg

    log_file = "results/fit_nojack.log"
    narg = command_argument_count()
    if (narg >= 1) call get_command_argument(1, log_file)

    call read_fit_log(trim(log_file), &
                      s1_m0, s1_circ, ns1_c, s1_ell, ns1_e, &
                      s2_circ_med, s2_ell_med, &
                      s3_half, s3_nobs, s3_med, s3_mon, s3_am, ns3, &
                      scan_re, scan_ae, scan_med, nscan, s4_free_ae, &
                      s5_pre_ae, s5_clk_ae, nclk, s5_re_ae, s5_tdec, s5_talt, s5_tdist, nre, &
                      out_pass, out_ae, out_obj, nout, &
                      prof_ae, prof_df, nprof, &
                      ae_fit, sig_fit, prof_min, df1_lo, df1_hi, df4_lo, df4_hi)
    call read_sun_doy("results/sun_altm_doy.dat", doy, sun_obs, sun_fit, ndoy)
    call read_jackknife("results/jackknife.dat", jk_yr, jk_sun, jk_dist, jk_wax, jk_wan, jk_info, jk_ae, njk)
    call read_moon_residuals("results/moon_residuals.dat", mr_yr, mr_jd, mr_res, nmr)

    print '(A,I2,A,I2,A,I2,A,I2,A,I2,A,I3,A,I3,A,I4)', &
          "Loaded: s1=", ns1_e, " s3=", ns3, " scan=", nscan, " clk=", nclk, &
          " re=", nre, " outer=", nout, " profile=", nprof, " moon_dist=", nmr

    call make_stage1_fig(s1_m0(1:ns1_c), s1_circ(1:ns1_c), s1_ell(1:ns1_e), &
                         doy(1:ndoy), sun_obs(1:ndoy), sun_fit(1:ndoy))
    call make_stage23_fig(s2_circ_med, s2_ell_med, &
                          s3_half(1:ns3), s3_med(1:ns3), s3_mon(1:ns3), s3_am(1:ns3))
    call make_ae_profile_fig(scan_ae(1:nscan), scan_med(1:nscan), &
                             prof_ae(1:nprof), prof_df(1:nprof), &
                             ae_fit, sig_fit, df1_lo, df1_hi, df4_lo, df4_hi)
    call make_stage5_prog_fig(s4_free_ae, s5_pre_ae, s5_clk_ae(1:nclk), s5_re_ae(1:nre), &
                              s5_tdec(1:nre), s5_talt(1:nre), s5_tdist(1:nre), ae_fit)
    call make_convergence_fig(out_pass(1:nout), out_ae(1:nout), out_obj(1:nout), ae_fit)
    call make_residuals_fig(mr_yr(1:nmr), mr_jd(1:nmr), mr_res(1:nmr))
    call make_jackknife_fig(jk_yr(1:njk), jk_dist(1:njk), jk_wax(1:njk), jk_wan(1:njk), &
                            jk_ae(1:njk), ae_fit)

    print '(A)', "All 7 figures written to results/figures/"

contains

    subroutine read_fit_log(fname, s1m, s1c, n1c, s1e, n1e, &
                            s2c, s2e, s3h, s3n, s3m, s3mo, s3a, n3, &
                            s_re, s_ae, s_med, ns, s4f, &
                            s5p, s5c, nc, s5r, td, ta, tdi, nr, &
                            op, oae, oobj, no, pae, pdf, np, &
                            aef, sigf, pmin, d1l, d1h, d4l, d4h)
        character(len=*), intent(in) :: fname
        real(dp), intent(out) :: s1m(:), s1c(:), s1e(:)
        integer, intent(out) :: n1c, n1e
        real(dp), intent(out) :: s2c, s2e
        real(dp), intent(out) :: s3h(:), s3n(:), s3m(:), s3mo(:), s3a(:)
        integer, intent(out) :: n3
        real(dp), intent(out) :: s_re(:), s_ae(:), s_med(:), s4f
        integer, intent(out) :: ns
        real(dp), intent(out) :: s5p, s5c(:), s5r(:), td(:), ta(:), tdi(:)
        integer, intent(out) :: nc, nr
        real(dp), intent(out) :: op(:), oae(:), oobj(:)
        integer, intent(out) :: no
        real(dp), intent(out) :: pae(:), pdf(:)
        integer, intent(out) :: np
        real(dp), intent(out) :: aef, sigf, pmin, d1l, d1h, d4l, d4h

        integer :: u, ios, p1, p2, p3, p4, ipass
        character(len=512) :: ln
        character(len=16) :: tok
        real(dp) :: c1, c2, tot, d_obj, ae_km, f_km, t_far, t_star

        n1c = 0; n1e = 0; n3 = 0; ns = 0; nc = 0; nr = 0; no = 0; np = 0
        s2c = 51.966_dp; s2e = 2.118_dp; s4f = 98.25_dp; s5p = 148.317_dp
        aef = 141.006_dp; sigf = 21.57_dp; pmin = 141.332_dp
        d1l = 123.319_dp; d1h = 166.540_dp; d4l = 108.582_dp; d4h = 203.800_dp

        open(newunit=u, file=fname, status="old", action="read", iostat=ios)
        if (ios /= 0) then
            print '(A,A)', "ERROR: cannot open fit log: ", fname
            stop 1
        end if

        do
            read(u, '(A)', iostat=ios) ln
            if (ios /= 0) exit

            ! Stage 1a: start M0 =   0.0 deg:  median |resid|     16.356'
            if (index(ln, "start M0 =") > 0 .and. index(ln, "median |resid|") > 0) then
                p1 = index(ln, "M0 =")
                p2 = index(ln, "median |resid|")
                if (n1c < size(s1m)) then
                    n1c = n1c + 1
                    read(ln(p1+4:), *) s1m(n1c)
                    read(ln(p2+14:index(ln(p2+14:), "'")+p2+12), *) s1c(n1c)
                end if
            end if

            ! Stage 1b: circle  1 (    16.356'): ellipse median |resid|     0.823'
            if (index(ln, "ellipse median |resid|") > 0 .and. index(ln, "circle") > 0) then
                p1 = index(ln, "ellipse median |resid|")
                if (n1e < size(s1e)) then
                    n1e = n1e + 1
                    read(ln(p1+22:index(ln(p1+22:), "'")+p1+20), *) s1e(n1e)
                end if
            end if

            ! Stage 2a/2b
            if (index(ln, "best circle: median |resid|") > 0) then
                p1 = index(ln, "median |resid|")
                read(ln(p1+14:index(ln(p1+14:), "'")+p1+12), *) s2c
            else if (index(ln, "best start: median |resid|") > 0) then
                p1 = index(ln, "median |resid|")
                read(ln(p1+14:index(ln(p1+14:), "'")+p1+12), *) s2e
            end if

            ! Stage 3: +-    5. d:  644 readings  median |resid|     1.989'  used  639  month  27.32170 d  a_M    382688. km
            if (index(ln, " d:") > 0 .and. index(ln, "month") > 0 .and. index(ln, "a_M") > 0) then
                p1 = index(ln, "+-")
                p2 = index(ln, " d:")
                p3 = index(ln, "median |resid|")
                p4 = index(ln, "month")
                if (p1 > 0 .and. p2 > 0 .and. n3 < size(s3h)) then
                    n3 = n3 + 1
                    read(ln(p1+2:p2-1), *) s3h(n3)
                    read(ln(p2+3:), *) s3n(n3)
                    read(ln(p3+14:index(ln(p3+14:), "'")+p3+12), *) s3m(n3)
                    read(ln(p4+5:), *) s3mo(n3)
                    p4 = index(ln, "a_M")
                    read(ln(p4+3:), *) s3a(n3)
                end if
            end if

            ! Stage 4 coarse scan & free release
            if (index(ln, "Earth radii (") > 0 .and. index(ln, "median |resid|") > 0) then
                p1 = index(ln, "a_E =")
                p2 = index(ln, "(")
                p3 = index(ln, "median |resid|")
                if (p1 > 0 .and. p2 > 0 .and. p3 > 0 .and. ns < size(s_re)) then
                    ns = ns + 1
                    read(ln(p1+5:), *) s_re(ns)
                    read(ln(p2+1:), *) s_ae(ns)
                    read(ln(p3+14:index(ln(p3+14:), "'")+p3+12), *) s_med(ns)
                end if
            else if (index(ln, "free: a_E =") > 0) then
                p1 = index(ln, "a_E =")
                read(ln(p1+5:), *) s4f
            end if

            ! Stage 5 sub-steps: pre-clock, clock passes, random-effects passes
            if (index(ln, "without clock correction of the daytime sessions:") > 0) then
                p1 = index(ln, "a_E")
                read(ln(p1+3:), *) ae_km
                s5p = ae_km / 1.0d6
            else if (index(ln, "session clocks, pass") > 0) then
                p1 = index(ln, "a_E")
                if (p1 > 0 .and. nc < size(s5c)) then
                    nc = nc + 1
                    read(ln(p1+3:), *) ae_km
                    s5c(nc) = ae_km / 1.0d6
                end if
            else if (index(ln, "random effects, pass") > 0) then
                p1 = index(ln, "star)")
                p2 = index(ln, "a_E")
                if (p1 > 0 .and. p2 > 0 .and. nr < size(s5r)) then
                    nr = nr + 1
                    read(ln(p1+5:index(ln(p1+5:), "'")+p1+3), *) td(nr), ta(nr), tdi(nr), t_far, t_star
                    read(ln(p2+3:), *) ae_km
                    s5r(nr) = ae_km / 1.0d6
                end if
            end if

            ! Outer fixed-point loop
            if (len_trim(ln) >= 12) then
                if (ln(1:7) == " OUTER " .and. index(ln, "pass") == 0 .and. &
                    index(ln, "RESULT") == 0 .and. index(ln, "BLIND") == 0) then
                    if (no < size(op)) then
                        read(ln, *, iostat=ios) tok, ipass, c1, c2, tot, d_obj
                        if (ios == 0) then
                            no = no + 1
                            op(no) = real(ipass, dp)
                            oae(no) = c1
                            oobj(no) = d_obj
                        end if
                    end if
                end if
            end if

            ! Profile rows
            if (len_trim(ln) >= 12) then
                if (ln(1:9) == " PROFILE " .and. index(ln, "a_E(Mkm)") == 0 .and. &
                    index(ln, "minimum") == 0 .and. index(ln, "rises") == 0 .and. &
                    index(ln, "branch") == 0 .and. index(ln, "two starts") == 0 .and. &
                    index(ln, "WARNING") == 0) then
                    if (np < size(pae)) then
                        read(ln, *, iostat=ios) tok, c1, c2, ae_km, tot, d_obj
                        if (ios == 0) then
                            np = np + 1
                            pae(np) = c1
                            pdf(np) = d_obj
                        end if
                    end if
                end if
            end if

            ! Profile & result summary lines
            if (index(ln, "PROFILE minimum near a_E =") > 0) then
                p1 = index(ln, "a_E =")
                read(ln(p1+5:), *, iostat=ios) pmin
            else if (index(ln, "PROFILE rises by  1.0 at") > 0) then
                p1 = index(ln, "at")
                p2 = index(ln, "and")
                read(ln(p1+2:p2-1), *, iostat=ios) d1l
                read(ln(p2+3:), *, iostat=ios) d1h
            else if (index(ln, "PROFILE rises by  4.0 at") > 0) then
                p1 = index(ln, "at")
                p2 = index(ln, "and")
                read(ln(p1+2:p2-1), *, iostat=ios) d4l
                read(ln(p2+3:), *, iostat=ios) d4h
            else if (index(ln, "RESULT  Earth-Sun distance") > 0) then
                p1 = index(ln, "distance")
                p2 = index(ln, "formal")
                read(ln(p1+8:), *, iostat=ios) ae_km
                if (ios == 0) aef = ae_km / 1.0d6
                if (p2 > 0) then
                    read(ln(p2+6:), *, iostat=ios) f_km
                    if (ios == 0) sigf = f_km / 1.0d6
                end if
            end if
        end do
        close(u)

        if (np < size(pae)) then
            np = np + 1
            pae(np) = aef
            pdf(np) = 0.0_dp
        end if
        call sort_pair(pae(1:np), pdf(1:np))
    end subroutine

    subroutine sort_pair(x, y)
        real(dp), intent(inout) :: x(:), y(:)
        integer :: i, j
        real(dp) :: tx, ty
        do i = 2, size(x)
            tx = x(i); ty = y(i)
            j = i - 1
            do while (j >= 1)
                if (x(j) <= tx) exit
                x(j+1) = x(j); y(j+1) = y(j)
                j = j - 1
            end do
            x(j+1) = tx; y(j+1) = ty
        end do
    end subroutine

    subroutine read_sun_doy(fname, d, obs, fit, n)
        character(len=*), intent(in) :: fname
        real(dp), intent(out) :: d(:), obs(:), fit(:)
        integer, intent(out) :: n
        integer :: u, ios, cnt
        character(len=256) :: ln
        real(dp) :: res
        n = 0
        open(newunit=u, file=fname, status="old", action="read", iostat=ios)
        if (ios /= 0) then
            print '(A,A)', "ERROR: cannot open ", fname
            stop 1
        end if
        do
            read(u, '(A)', iostat=ios) ln
            if (ios /= 0) exit
            if (len_trim(ln) == 0 .or. ln(1:1) == "#") cycle
            n = n + 1
            read(ln, *) d(n), cnt, obs(n), fit(n), res
        end do
        close(u)
    end subroutine

    subroutine read_jackknife(fname, yr, nsun, ndist, nwax, nwan, info, ae, n)
        character(len=*), intent(in) :: fname
        real(dp), intent(out) :: yr(:), nsun(:), ndist(:), nwax(:), nwan(:), info(:), ae(:)
        integer, intent(out) :: n
        integer :: u, ios
        character(len=256) :: ln
        n = 0
        open(newunit=u, file=fname, status="old", action="read", iostat=ios)
        if (ios /= 0) then
            print '(A,A)', "ERROR: cannot open ", fname
            stop 1
        end if
        do
            read(u, '(A)', iostat=ios) ln
            if (ios /= 0) exit
            if (len_trim(ln) == 0 .or. ln(1:1) == "#") cycle
            n = n + 1
            read(ln, *) yr(n), nsun(n), ndist(n), nwax(n), nwan(n), info(n), ae(n)
        end do
        close(u)
    end subroutine

    subroutine read_moon_residuals(fname, yr, jd, res, n)
        character(len=*), intent(in) :: fname
        real(dp), intent(out) :: yr(:), jd(:), res(:)
        integer, intent(out) :: n
        integer :: u, ios
        character(len=256) :: ln
        character(len=24) :: rid
        real(dp) :: vobs, vfit
        n = 0
        open(newunit=u, file=fname, status="old", action="read", iostat=ios)
        if (ios /= 0) then
            print '(A,A)', "ERROR: cannot open ", fname
            stop 1
        end if
        do
            read(u, '(A)', iostat=ios) ln
            if (ios /= 0) exit
            if (len_trim(ln) == 0 .or. ln(1:1) == "#") cycle
            n = n + 1
            read(ln, *) rid, yr(n), jd(n), vobs, vfit, res(n)
        end do
        close(u)
    end subroutine

    ! ── Figure 1: Stage 1 Sun blind search + seasonal meridian altitudes ─
    subroutine make_stage1_fig(m0, circ, ell, d, obs_alt, fit_alt)
        real(dp), intent(in) :: m0(:), circ(:), ell(:), d(:), obs_alt(:), fit_alt(:)
        real(dp) :: x1(size(m0)), x2(size(m0))

        x1 = m0 - 6.0_dp
        x2 = m0 + 6.0_dp

        call clf()
        call figure(figsize=[11.5_dp, 4.7_dp], dpi=180.0_dp)

        ! Left panel: 12 circular starts vs released ellipses (log y)
        call subplot(1, 2, 1)
        call bar(x1, circ, width=10.5_dp, color="#9ec2e6", edgecolor="#2b6cb0", linewidth=0.7_dp, &
                 label="Stage 1a: circular fit ($e = 0$)")
        call bar(x2, ell, width=10.5_dp, color="#1f5a99", edgecolor="#0f2f52", linewidth=0.7_dp, &
                 label="Stage 1b: ellipse released (4 $\omega$ starts)")
        call axhline(0.823_dp, color="#b22222", linestyle="--", lw=1.3_dp, &
                     label="Global minimum: $0.823'$ (5 starts agree)")
        call set_yscale("log")
        call xlim(-20.0_dp, 350.0_dp)
        call ylim(0.4_dp, 1200.0_dp)
        call title("A. Multi-start search across 12 longitudes (10,046 Sun readings)", fontsize=10.5_dp)
        call xlabel("Starting mean anomaly $M_0$ (deg)")
        call ylabel("Median $|\mathrm{residual}|$ (arcmin, log scale)")
        call grid(.true., axis="y", alpha=0.35_dp)
        call legend(loc="upper right", fontsize=8.2_dp)

        ! Right panel: 4,027 Sun meridian altitudes by day of year
        call subplot(1, 2, 2)
        call scatter(d, obs_alt, s=14.0_dp, c="#dd6b20", alpha=0.75_dp, &
                     label="Tycho's Sun meridian altitudes (daily median)")
        call plot(d, fit_alt, "-", color="#123a63", lw=1.8_dp, &
                  label="Fitted Stage-1/5 Sun model ($i = 23^\circ 29.6'$)")
        call axhline(11.15_dp, color="#718096", linestyle=":", lw=1.1_dp)
        call axhline(57.87_dp, color="#718096", linestyle=":", lw=1.1_dp)
        call text(182.0_dp, 34.0_dp, "2%–98% half-range $\rightarrow \varepsilon_0 = 23.36^\circ$", &
                  color="#4a5568", fontsize=8.8_dp, ha="center", &
                  bbox_facecolor="#f8fafc", bbox_edgecolor="#cbd5e0", boxstyle="round,pad=0.3")
        call xlim(0.0_dp, 366.0_dp)
        call ylim(6.0_dp, 64.0_dp)
        call title("B. Seasonal noon altitudes (4,027 readings, 362 days of year)", fontsize=10.5_dp)
        call xlabel("Day of Julian year")
        call ylabel("Meridian altitude (deg)")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="lower center", fontsize=8.2_dp)

        call suptitle("Stage 1: Recovering the Sun's Orbit from Nothing", &
                      fontsize=13.0_dp, fontweight="bold")
        call tight_layout()
        call savefig("results/figures/stage1_sun_buildup.svg")
        call savefig("results/figures/stage1_sun_buildup.png", dpi=180.0_dp)
        print '(A)', "  wrote results/figures/stage1_sun_buildup.{svg,png}"
    end subroutine

    ! ── Figure 2: Stages 2 & 3 Moon orbit buildup ───────────────────────
    subroutine make_stage23_fig(s2c, s2e, half, med, mon, am_km)
        real(dp), intent(in) :: s2c, s2e, half(:), med(:), mon(:), am_km(:)
        real(dp) :: am_re(size(am_km))

        am_re = am_km / R_EARTH_KM

        call clf()
        call figure(figsize=[11.5_dp, 4.7_dp], dpi=180.0_dp)

        ! Left panel: Stage 2 + Stage 3 median |resid| as N-body window widens
        call subplot(1, 2, 1)
        call semilogx(half, med, "o-", color="#1f5a99", lw=2.1_dp, &
                      label="Stage 3: 3-body Moon ($\pm 5$ to $\pm 400$ d)")
        call scatter([5.0_dp], [s2c], s=55.0_dp, c="#b22222", marker="^", &
                     label="Stage 2a: 10-day circle ($52.0'$, 72 starts)")
        call scatter([5.0_dp], [s2e], s=55.0_dp, c="#dd6b20", marker="s", &
                     label="Stage 2b: 10-day Kepler ellipse ($2.12'$)")
        call annotate("Kepler $\rightarrow$ N-body: $2.12' \rightarrow 1.99'$", 5.0_dp, 1.989_dp, &
                      14.0_dp, 4.6_dp, fontsize=8.3_dp, color="#123a63", &
                      arrowstyle="->", arrowcolor="#123a63", arrowlw=1.0_dp, &
                      bbox_facecolor="#f8fafc", bbox_edgecolor="#cbd5e0", boxstyle="round,pad=0.25")
        call annotate("2,504 readings; grows to $6.4'$ because" // achar(10) // &
                      "$a_E$ is still fixed at $1{,}150\,R_E$", &
                      400.0_dp, 6.429_dp, 170.0_dp, 18.0_dp, fontsize=8.2_dp, ha="center", &
                      color="#7b341e", arrowstyle="->", arrowcolor="#7b341e", arrowlw=1.0_dp, &
                      bbox_facecolor="#fffaf0", bbox_edgecolor="#ed8936", boxstyle="round,pad=0.28")
        call set_yscale("log")
        call xlim(3.5_dp, 550.0_dp)
        call ylim(1.2_dp, 90.0_dp)
        call title("A. Residual evolution from 10-day seed to $\pm 400$ days", fontsize=10.5_dp)
        call xlabel("Window half-width around seed JD 2303673 (days, log scale)")
        call ylabel("Median $|\mathrm{residual}|$ (arcmin, log scale)")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="upper center", fontsize=8.0_dp)

        ! Right panel: Fitted a_M (Earth radii) and sidereal month
        call subplot(1, 2, 2)
        call semilogx(half, am_re, "o-", color="#1f5a99", lw=2.0_dp, &
                      label="Fitted $a_M$ (Earth radii; freed at $\pm 40$ d)")
        call axhline(60.573_dp, color="#2e7d32", linestyle="--", lw=1.3_dp, &
                     label="Final Stage-5 value ($60.57\,R_E$)")
        call axvline(20.0_dp, color="#718096", linestyle=":", lw=1.1_dp)
        call axvline(40.0_dp, color="#718096", linestyle="--", lw=1.1_dp)
        call text(18.5_dp, 58.6_dp, "$n_M$ freed", color="#4a5568", fontsize=8.2_dp, ha="right")
        call text(43.0_dp, 58.6_dp, "$a_M$ freed", color="#4a5568", fontsize=8.2_dp, ha="left")
        call xlim(3.5_dp, 550.0_dp)
        call ylim(58.2_dp, 63.2_dp)
        call title("B. Lunar distance $a_M$ stabilizing from diurnal parallax", fontsize=10.5_dp)
        call xlabel("Window half-width around seed (days, log scale)")
        call ylabel("Osculating Earth–Moon distance $a_M$ ($R_E$)")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="upper left", fontsize=8.3_dp)

        call suptitle("Stages 2 & 3: Building the Perturbed 3-Body Moon Orbit", &
                      fontsize=13.0_dp, fontweight="bold")
        call tight_layout()
        call savefig("results/figures/stage23_moon_buildup.svg")
        call savefig("results/figures/stage23_moon_buildup.png", dpi=180.0_dp)
        print '(A)', "  wrote results/figures/stage23_moon_buildup.{svg,png}"
    end subroutine

    ! ── Figure 3: Stage-4 blind scan + Stage-5 chi^2 profile ────────────
    subroutine make_ae_profile_fig(s_ae, s_med, p_ae, p_df, aef, sigf, d1l, d1h, d4l, d4h)
        real(dp), intent(in) :: s_ae(:), s_med(:), p_ae(:), p_df(:)
        real(dp), intent(in) :: aef, sigf, d1l, d1h, d4l, d4h
        character(len=128) :: note

        call clf()
        call figure(figsize=[11.5_dp, 4.8_dp], dpi=180.0_dp)

        ! Left panel: Stage-4 blind scan across two orders of magnitude
        call subplot(1, 2, 1)
        call semilogx(s_ae, s_med, "o-", color="#1f5a99", lw=2.0_dp, &
                      label="Stage 4 blind scan (10,018 readings)")
        call axvline(7.335_dp, color="#b22222", linestyle="--", lw=1.4_dp, &
                     label="Tycho's assumed $1{,}150\,R_E$ (7.3 M km)")
        call axvline(140.32_dp, color="#2e7d32", linestyle=":", lw=1.5_dp, &
                     label="Scan minimum: $22{,}000\,R_E$ (140 M km)")
        call ylim(1.03_dp, 1.32_dp)
        call title("A. Stage 4 blind scan from $1{,}150$ to $100{,}000\,R_E$", fontsize=11.0_dp)
        call xlabel("Earth–Sun distance $a_E$ (million km, log scale)")
        call ylabel("Median $|\mathrm{residual}|$ (arcmin)")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="upper right", fontsize=8.5_dp)

        ! Right panel: Stage-5 Method A chi^2 profile
        call subplot(1, 2, 2)
        call axvspan(d4l, d4h, color="#dce8f5", alpha=0.75_dp, label="$\Delta F \leq 4$ (108.6–203.8 M km)")
        call axvspan(d1l, d1h, color="#9ec2e6", alpha=0.70_dp, label="$\Delta F \leq 1$ (123.3–166.5 M km)")
        call axhline(1.0_dp, color="#4a6b8a", linestyle="--", lw=1.1_dp)
        call axhline(4.0_dp, color="#7a93ad", linestyle=":", lw=1.1_dp)
        call axvline(aef, color="#b22222", linestyle="-", lw=1.6_dp, &
                     label="Method A fit: $a_E = 141.0 \pm 21.6$ M km")
        call plot(p_ae, p_df, "o-", color="#123a63", lw=2.1_dp, markersize=4.5_dp, &
                  label="$\Delta F(a_E)$ profile (10,539 readings)")
        call xlim(75.0_dp, 305.0_dp)
        call ylim(-0.6_dp, 27.0_dp)
        write(note, '(A,F5.1,A,I5,A)') "Best fit: ", aef, " M km (", nint(aef*1.0d6/R_EARTH_KM), " $R_E$)"
        call annotate(trim(note), aef, 0.0_dp, 165.0_dp, 10.5_dp, fontsize=9.0_dp, &
                      color="#8b1a1a", arrowstyle="->", arrowcolor="#8b1a1a", arrowlw=1.1_dp, &
                      bbox_facecolor="#fff8f6", bbox_edgecolor="#d49a9a", boxstyle="round,pad=0.35")
        call text(299.0_dp, 1.55_dp, "$\Delta F = 1$", color="#3a5a78", fontsize=8.5_dp, ha="right", va="bottom")
        call text(299.0_dp, 4.55_dp, "$\Delta F = 4$", color="#5a738d", fontsize=8.5_dp, ha="right", va="bottom")
        call title("B. Final Method A $\chi^2$ profile (Moon–star distances)", fontsize=11.0_dp)
        call xlabel("Earth–Sun distance $a_E$ (million km)")
        call ylabel("Objective rise $\Delta F = F(a_E) - F_{\min}$")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="upper right", fontsize=8.2_dp)

        call suptitle("Stage 4 Coarse Scan and Stage 5 Final $\chi^2$ Profile (Method A)", &
                      fontsize=13.0_dp, fontweight="bold")
        call tight_layout()
        call savefig("results/figures/ae_chi2_profile.svg")
        call savefig("results/figures/ae_chi2_profile.png", dpi=180.0_dp)
        print '(A)', "  wrote results/figures/ae_chi2_profile.{svg,png}"
    end subroutine

    ! ── Figure 4: Stage 5 sub-step progression (clocks + random effects) ─
    subroutine make_stage5_prog_fig(s4f, s5p, clk_ae, re_ae, tdec, talt, tdist, aef)
        real(dp), intent(in) :: s4f, s5p, clk_ae(:), re_ae(:), tdec(:), talt(:), tdist(:), aef
        integer :: nt, i
        real(dp), allocatable :: xs(:), ys(:), px(:)

        ! Milestones: Stage 4 free, Stage 5 pre-clock, 4 clock passes, 6 EM passes, Outer final
        nt = 2 + size(clk_ae) + size(re_ae) + 1
        allocate(xs(nt), ys(nt))
        do i = 1, nt
            xs(i) = real(i, dp)
        end do
        ys(1) = s4f
        ys(2) = s5p
        ys(3:2+size(clk_ae)) = clk_ae
        ys(3+size(clk_ae):2+size(clk_ae)+size(re_ae)) = re_ae
        ys(nt) = aef

        allocate(px(size(tdec)))
        do i = 1, size(tdec)
            px(i) = real(i, dp)
        end do

        call clf()
        call figure(figsize=[11.5_dp, 4.7_dp], dpi=180.0_dp)

        ! Left panel: a_E across Stage 4 -> Stage 5 sub-steps
        call subplot(1, 2, 1)
        call axvspan(2.5_dp, 6.5_dp, color="#fefcbf", alpha=0.55_dp, label="Daytime Sun clocks (4 passes)")
        call axvspan(6.5_dp, 12.5_dp, color="#e6fffa", alpha=0.65_dp, label="Campaign spreads $\tau$ EM (6 passes)")
        call axhline(aef, color="#b22222", linestyle="--", lw=1.3_dp, label="Outer-loop fixed point (141.0 M km)")
        call plot(xs, ys, "o-", color="#1f5a99", lw=2.0_dp, markersize=5.0_dp, label="$a_E$ at each sub-step")
        call xticks([1.0_dp, 2.0_dp, 4.5_dp, 9.5_dp, 13.0_dp], &
                    [character(len=10) :: "Stg 4", "Init", "Clocks 1-4", "EM 1-6", "Final"])
        call xlim(0.5_dp, 13.5_dp)
        call ylim(92.0_dp, 156.0_dp)
        call title("A. Fitted $a_E$ across Stage 4 and Stage 5 sub-steps", fontsize=10.5_dp)
        call xlabel("Stage-5 calibration milestone")
        call ylabel("Earth–Sun distance $a_E$ (million km)")
        call grid(.true., axis="y", alpha=0.35_dp)
        call legend(loc="lower right", fontsize=8.0_dp)

        ! Right panel: Campaign random-effect spreads tau across 6 EM passes
        call subplot(1, 2, 2)
        call plot(px, tdist, "o-", color="#b22222", lw=2.0_dp, markersize=5.0_dp, &
                  label="Sextant distances $\tau_{\mathrm{dist}}$ ($1.25' \rightarrow 2.66'$)")
        call plot(px, tdec, "s-", color="#1f5a99", lw=2.0_dp, markersize=5.0_dp, &
                  label="Armillary declinations $\tau_{\mathrm{dec}}$ ($0.93' \rightarrow 0.80'$)")
        call plot(px, talt, "^-", color="#2e7d32", lw=2.0_dp, markersize=5.0_dp, &
                  label="Quadrant altitudes $\tau_{\mathrm{alt}}$ ($0.67' \rightarrow 0.53'$)")
        call axhline(1.0_dp, color="#718096", linestyle=":", lw=1.1_dp, label="Initial prior spread ($1.0'$)")
        call xlim(0.7_dp, 6.3_dp)
        call ylim(0.3_dp, 3.0_dp)
        call title("B. Campaign zero spreads $\tau$ learned by EM (114 campaigns)", fontsize=10.5_dp)
        call xlabel("EM pass")
        call ylabel("Campaign-to-campaign spread $\tau$ (arcmin)")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="upper left", fontsize=8.2_dp)

        call suptitle("Stage 5 Calibration: Daytime Clocks and Campaign Instrument Spreads", &
                      fontsize=13.0_dp, fontweight="bold")
        call tight_layout()
        call savefig("results/figures/stage5_progression.svg")
        call savefig("results/figures/stage5_progression.png", dpi=180.0_dp)
        print '(A)', "  wrote results/figures/stage5_progression.{svg,png}"
    end subroutine

    ! ── Figure 5: Outer IRLS / EM fixed-point loop convergence ──────────
    subroutine make_convergence_fig(opass, oae, oobj, aef)
        real(dp), intent(in) :: opass(:), oae(:), oobj(:), aef
        real(dp) :: obj_shift(size(oobj)), f_final

        f_final = oobj(size(oobj))
        obj_shift = oobj - f_final

        call clf()
        call figure(figsize=[9.5_dp, 6.0_dp], dpi=180.0_dp)

        call subplot(2, 1, 1)
        call axhline(aef, color="#b22222", linestyle="--", lw=1.3_dp, &
                     label="Converged $a_E = 141.01$ M km (pass 70)")
        call plot(opass, oae, "o-", color="#1f5a99", lw=1.8_dp, markersize=3.5_dp, &
                  label="Outer-loop $a_E$ per IRLS/EM pass")
        call xlim(0.0_dp, opass(size(opass)) + 2.0_dp)
        call ylim(134.3_dp, 141.8_dp)
        call title("A. Earth–Sun distance $a_E$ across outer fixed-point iterations", fontsize=11.0_dp)
        call ylabel("$a_E$ (million km)")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="lower right", fontsize=8.8_dp)

        call subplot(2, 1, 2)
        call axhline(0.0_dp, color="#2e7d32", linestyle="--", lw=1.2_dp, &
                     label="Final fixed-point objective ($F_{70} = 28{,}182.39$)")
        call plot(opass, obj_shift, "o-", color="#8b4513", lw=1.8_dp, markersize=3.5_dp, &
                  label="$F_k - F_{70}$ (stop criterion: span $\leq 0.01$ over 3 passes)")
        call xlim(0.0_dp, opass(size(opass)) + 2.0_dp)
        call title("B. Total objective $F$ (Huber readings + campaign priors) relative to fixed point", fontsize=11.0_dp)
        call xlabel("Outer-loop pass $k$")
        call ylabel("$F_k - F_{\mathrm{final}}$")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="upper right", fontsize=8.8_dp)

        call suptitle("Stage-5 Outer Fixed-Point Loop Convergence (Method A)", &
                      fontsize=13.0_dp, fontweight="bold")
        call tight_layout()
        call savefig("results/figures/outer_convergence.svg")
        call savefig("results/figures/outer_convergence.png", dpi=180.0_dp)
        print '(A)', "  wrote results/figures/outer_convergence.{svg,png}"
    end subroutine

    ! ── Figure 6: 492 Moon-star sextant distance residuals ──────────────
    subroutine make_residuals_fig(yr, jd, res)
        real(dp), intent(in) :: yr(:), jd(:), res(:)
        real(dp), allocatable :: dec_yr(:), res_in(:), yr_in(:), ares(:)
        integer :: i, n, nin
        real(dp) :: med_abs, p95_abs
        character(len=128) :: stats_txt

        n = size(res)
        allocate(dec_yr(n), ares(n))
        do i = 1, n
            dec_yr(i) = 1586.0_dp + (jd(i) - 2300344.5_dp) / 365.25_dp
            ares(i) = abs(res(i))
        end do
        call sort_real(ares)
        med_abs = ares(n/2)
        p95_abs = ares(int(0.95_dp * n))

        nin = count(abs(res) <= 12.0_dp)
        allocate(yr_in(nin), res_in(nin))
        nin = 0
        do i = 1, n
            if (abs(res(i)) <= 12.0_dp) then
                nin = nin + 1
                yr_in(nin) = dec_yr(i)
                res_in(nin) = res(i)
            end if
        end do

        call clf()
        call figure(figsize=[11.5_dp, 4.6_dp], dpi=180.0_dp)

        call subplot(1, 2, 1)
        call axhspan(-med_abs, med_abs, color="#dce8f5", alpha=0.80_dp, &
                     label="$\pm$ median $|r|$ ($\pm 1.1'$)")
        call axhline(0.0_dp, color="#333333", linestyle="-", lw=1.0_dp)
        call scatter(yr_in, res_in, s=16.0_dp, c="#1f5a99", alpha=0.72_dp, &
                     label="Moon–star distances ($|r| \leq 12'$)")
        call xlim(1584.7_dp, 1597.6_dp)
        call ylim(-12.5_dp, 12.5_dp)
        call title("A. Sextant distance residuals by observing epoch", fontsize=11.0_dp)
        call xlabel("Year (Julian)")
        call ylabel("Residual: observed $-$ model (arcmin)")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="upper left", fontsize=8.5_dp)

        call subplot(1, 2, 2)
        call hist(res_in, bins=32, color="#2b6cb0", alpha=0.82_dp, &
                  label="Residuals within $\pm 12'$")
        call axvline(0.0_dp, color="#b22222", linestyle="--", lw=1.4_dp, label="Zero residual")
        call xlim(-12.0_dp, 12.0_dp)
        write(stats_txt, '(A,I3,A,F4.2,A,F4.1,A)') "N = ", n, " distances" // achar(10) // &
              "Median |r| = ", med_abs, "'" // achar(10) // "95% within ", p95_abs, "'" // &
              achar(10) // "(11 beyond 10'; Huber-weighted)"
        call text(-11.3_dp, 63.0_dp, trim(stats_txt), fontsize=8.5_dp, color="#1a202c", &
                  bbox_facecolor="#f7fafc", bbox_edgecolor="#cbd5e0", boxstyle="round,pad=0.35")
        call title("B. Distribution of Moon–star distance residuals", fontsize=11.0_dp)
        call xlabel("Residual (arcmin)")
        call ylabel("Count")
        call grid(.true., axis="y", alpha=0.35_dp)
        call legend(loc="upper right", fontsize=8.5_dp)

        call suptitle("Tycho's Moon–Star Sextant Precision (492 Fitted Readings)", &
                      fontsize=13.0_dp, fontweight="bold")
        call tight_layout()
        call savefig("results/figures/moon_distance_residuals.svg")
        call savefig("results/figures/moon_distance_residuals.png", dpi=180.0_dp)
        print '(A)', "  wrote results/figures/moon_distance_residuals.{svg,png}"
    end subroutine

    subroutine sort_real(a)
        real(dp), intent(inout) :: a(:)
        integer :: i, j
        real(dp) :: t
        do i = 2, size(a)
            t = a(i); j = i - 1
            do while (j >= 1)
                if (a(j) <= t) exit
                a(j+1) = a(j); j = j - 1
            end do
            a(j+1) = t
        end do
    end subroutine

    ! ── Figure 7: 22-year jackknife + waxing/waning distance coverage ───
    subroutine make_jackknife_fig(yr, ndist, nwax, nwan, ae_jk, aef)
        real(dp), intent(in) :: yr(:), ndist(:), nwax(:), nwan(:), ae_jk(:), aef
        real(dp), allocatable :: sun_yr(:), sun_ae(:), moon_yr(:), moon_ae(:)
        integer :: i, ns, nm

        ns = count(ndist <= 0.5_dp)
        nm = count(ndist > 0.5_dp)
        allocate(sun_yr(ns), sun_ae(ns), moon_yr(nm), moon_ae(nm))
        ns = 0; nm = 0
        do i = 1, size(yr)
            if (ndist(i) <= 0.5_dp) then
                ns = ns + 1; sun_yr(ns) = yr(i); sun_ae(ns) = ae_jk(i)
            else
                nm = nm + 1; moon_yr(nm) = yr(i); moon_ae(nm) = ae_jk(i)
            end if
        end do

        call clf()
        call figure(figsize=[10.5_dp, 6.8_dp], dpi=180.0_dp)

        call subplot(2, 1, 1)
        call axhspan(101.6_dp, 228.7_dp, color="#e6eef7", alpha=0.75_dp, &
                     label="Jackknife $1\sigma$ in $1/a_E$ (101.6–228.7 M km)")
        call axhline(aef, color="#b22222", linestyle="--", lw=1.5_dp, &
                     label="Full fit ($141.0$ M km)")
        call plot(yr, ae_jk, "-", color="#9aa7b8", lw=1.0_dp)
        call scatter(sun_yr, sun_ae, s=36.0_dp, c="#7c8a99", marker="s", &
                     label="Sun-only years (11)")
        call scatter(moon_yr, moon_ae, s=54.0_dp, c="#1f5a99", marker="o", &
                     label="Years with Moon–star distances (11)")
        call annotate("Without 1595: 200.8 M km (58% info)", 1595.0_dp, 200.774_dp, &
                      1591.2_dp, 214.0_dp, fontsize=8.5_dp, ha="right", color="#123a63", &
                      arrowstyle="->", arrowcolor="#123a63", arrowlw=1.0_dp, &
                      bbox_facecolor="#f8fafc", bbox_edgecolor="#cbd5e0", boxstyle="round,pad=0.25")
        call annotate("Without 1594: 177.7 M km (12% info)", 1594.0_dp, 177.690_dp, &
                      1590.5_dp, 183.0_dp, fontsize=8.5_dp, ha="right", color="#123a63", &
                      arrowstyle="->", arrowcolor="#123a63", arrowlw=1.0_dp, &
                      bbox_facecolor="#f8fafc", bbox_edgecolor="#cbd5e0", boxstyle="round,pad=0.25")
        call xlim(1575.2_dp, 1597.8_dp)
        call ylim(95.0_dp, 236.0_dp)
        call title("A. Leave-one-year-out jackknife across all 22 observing years", fontsize=11.0_dp)
        call ylabel("$a_E$ without year (M km)")
        call grid(.true., alpha=0.35_dp)
        call legend(loc="lower left", fontsize=8.5_dp, ncol=2)

        call subplot(2, 1, 2)
        call bar(yr, nwax, width=0.68_dp, color="#2b6cb0", edgecolor="#1a365d", linewidth=0.7_dp, &
                 label="Waxing ($D < 180^\circ$, 301 distances)")
        call bar(yr, nwan, width=0.68_dp, bottom=nwax, color="#dd6b20", edgecolor="#7b341e", linewidth=0.7_dp, &
                 label="Waning ($D > 180^\circ$, 191 distances)")
        call xlim(1575.2_dp, 1597.8_dp)
        call ylim(0.0_dp, 212.0_dp)
        call title("B. Fitted Moon–star sextant distances by year and lunar phase (492 total)", fontsize=11.0_dp)
        call xlabel("Observing year (Julian)")
        call ylabel("Moon–star distances")
        call grid(.true., axis="y", alpha=0.35_dp)
        call legend(loc="upper left", fontsize=8.8_dp)

        call suptitle("Year-by-Year Stability and Lunar Phase Sampling (Method A)", &
                      fontsize=13.0_dp, fontweight="bold")
        call tight_layout()
        call savefig("results/figures/jackknife_and_coverage.svg")
        call savefig("results/figures/jackknife_and_coverage.png", dpi=180.0_dp)
        print '(A)', "  wrote results/figures/jackknife_and_coverage.{svg,png}"
    end subroutine

end program plot_results
