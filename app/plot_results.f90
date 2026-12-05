! ═══════════════════════════════════════════════════════════════════════
!  plot_results — Pure-Fortran visualization of Method A results using
!                 fplotlib (https://github.com/fortran-lang/fplotlib).
!
!  Reads only this repository's own Method A outputs (no modern ephemeris):
!    - results/fit_nojack.log      (Stage-4 scan, outer loop, chi^2 profile)
!    - results/jackknife.dat       (22-year leave-one-year-out folds + counts)
!    - results/moon_residuals.dat  (492 fitted Moon-star sextant distances)
!
!  Writes publication-ready SVG and PNG figures to results/figures/:
!    1. ae_chi2_profile.{svg,png}
!    2. jackknife_and_coverage.{svg,png}
!    3. moon_distance_residuals.{svg,png}
!    4. outer_convergence.{svg,png}
! ═══════════════════════════════════════════════════════════════════════
program plot_results
    use fplotlib
    use constants_mod, only: R_EARTH_KM
    implicit none

    integer, parameter :: MAXP = 64, MAXOUT = 300, MAXJK = 30, MAXM = 600
    real(dp) :: scan_re(MAXP), scan_ae(MAXP), scan_med(MAXP)
    integer :: nscan

    real(dp) :: out_pass(MAXOUT), out_ae(MAXOUT), out_obj(MAXOUT)
    integer :: nout

    real(dp) :: prof_ae(MAXP), prof_df(MAXP)
    integer :: nprof
    real(dp) :: ae_fit, sig_fit, prof_min, df1_lo, df1_hi, df4_lo, df4_hi

    real(dp) :: jk_yr(MAXJK), jk_sun(MAXJK), jk_dist(MAXJK), jk_wax(MAXJK), jk_wan(MAXJK)
    real(dp) :: jk_info(MAXJK), jk_ae(MAXJK)
    integer :: njk

    real(dp) :: mr_yr(MAXM), mr_jd(MAXM), mr_res(MAXM)
    integer :: nmr

    character(len=256) :: log_file
    integer :: narg

    log_file = "results/fit_nojack.log"
    narg = command_argument_count()
    if (narg >= 1) call get_command_argument(1, log_file)

    call read_fit_log(trim(log_file), scan_re, scan_ae, scan_med, nscan, &
                      out_pass, out_ae, out_obj, nout, &
                      prof_ae, prof_df, nprof, &
                      ae_fit, sig_fit, prof_min, df1_lo, df1_hi, df4_lo, df4_hi)
    call read_jackknife("results/jackknife.dat", jk_yr, jk_sun, jk_dist, jk_wax, jk_wan, jk_info, jk_ae, njk)
    call read_moon_residuals("results/moon_residuals.dat", mr_yr, mr_jd, mr_res, nmr)

    print '(A,I3,A,I3,A,I3,A,I4)', "Loaded: scan=", nscan, " outer=", nout, &
          " profile=", nprof, " moon_dist=", nmr

    call make_ae_profile_fig(scan_ae(1:nscan), scan_med(1:nscan), &
                             prof_ae(1:nprof), prof_df(1:nprof), &
                             ae_fit, sig_fit, df1_lo, df1_hi, df4_lo, df4_hi)
    call make_jackknife_fig(jk_yr(1:njk), jk_dist(1:njk), jk_wax(1:njk), jk_wan(1:njk), &
                            jk_ae(1:njk), ae_fit)
    call make_residuals_fig(mr_yr(1:nmr), mr_jd(1:nmr), mr_res(1:nmr))
    call make_convergence_fig(out_pass(1:nout), out_ae(1:nout), out_obj(1:nout), ae_fit)

    print '(A)', "All figures written to results/figures/"

contains

    subroutine read_fit_log(fname, s_re, s_ae, s_med, ns, op, oae, oobj, no, &
                            pae, pdf, np, aef, sigf, pmin, d1l, d1h, d4l, d4h)
        character(len=*), intent(in) :: fname
        real(dp), intent(out) :: s_re(:), s_ae(:), s_med(:)
        real(dp), intent(out) :: op(:), oae(:), oobj(:)
        real(dp), intent(out) :: pae(:), pdf(:)
        real(dp), intent(out) :: aef, sigf, pmin, d1l, d1h, d4l, d4h
        integer, intent(out) :: ns, no, np

        integer :: u, ios, p1, p2, p3, ipass
        character(len=512) :: ln
        character(len=16) :: tok
        real(dp) :: c1, c2, tot, d_obj, ae_km, jk_km, f_km

        ns = 0; no = 0; np = 0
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

            ! Stage-4 coarse scan:
            !   a_E =    1150. Earth radii (   7.33 M km):  median |resid|    1.2876'  used  9708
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
            end if

            ! Outer fixed-point loop:
            !   OUTER    1   134.9878  27988.277   234.374     28222.650862 ...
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

            ! Profile rows:
            !   PROFILE      140.000  27964.689   217.701     28182.390    0.003 ...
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

            ! Profile summary lines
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

        ! Include the polished solution (dF = 0) and sort profile by ascending a_E
        if (np < size(pae)) then
            np = np + 1
            pae(np) = aef
            pdf(np) = 0.0_dp
        end if
        call sort_pair(pae(1:np), pdf(1:np))
        jk_km = 0.0_dp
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

    ! ── Figure 1: Stage-4 blind scan + Stage-5 chi^2 profile ────────────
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
        call title("A. Blind scan from $1{,}150$ to $100{,}000\,R_E$", fontsize=11.0_dp)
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

        call suptitle("Earth–Sun Distance from Tycho Brahe's Notebooks Alone (Method A)", &
                      fontsize=13.0_dp, fontweight="bold")
        call tight_layout()
        call savefig("results/figures/ae_chi2_profile.svg")
        call savefig("results/figures/ae_chi2_profile.png", dpi=180.0_dp)
        print '(A)', "  wrote results/figures/ae_chi2_profile.{svg,png}"
    end subroutine

    ! ── Figure 2: 22-year jackknife + waxing/waning distance coverage ───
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

        ! Top panel: Leave-one-year-out jackknife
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

        ! Bottom panel: Stacked waxing/waning Moon-star distances per year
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

    ! ── Figure 3: 492 Moon-star sextant distance residuals ──────────────
    subroutine make_residuals_fig(yr, jd, res)
        real(dp), intent(in) :: yr(:), jd(:), res(:)
        real(dp), allocatable :: dec_yr(:), res_in(:), yr_in(:), ares(:)
        integer :: i, n, nin
        real(dp) :: med_abs, p95_abs
        character(len=128) :: stats_txt

        n = size(res)
        allocate(dec_yr(n), ares(n))
        ! Approximate decimal year from Julian date (1586-01-01 = JD 2300344.5)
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

        ! Left panel: Residuals vs time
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

        ! Right panel: Residual distribution histogram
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

    ! ── Figure 4: Outer IRLS / EM fixed-point loop convergence ──────────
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

end program plot_results
