# The Earth–Sun Distance from Tycho Brahe's Notebooks Alone (Method A)

*A procedure that someone who knows physics, but nothing about our Solar System,
could follow — an "alien" handed only Tycho Brahe's observing notebooks and his
own star catalogue.*

This document is a complete, standalone specification of **Method A**: measuring
the Earth–Sun distance $a_E$ from Tycho Brahe's sextant distances between the
Moon and his catalogue stars, together with all of his Sun readings (Hven,
1576–1597). No modern ephemeris, no modern star catalogue, no planetary masses,
no modern Solar System constants, no $\Delta T$, and no Uraniborg longitude are
used anywhere in the extraction or the fit.

---

## Motivation: the "alien" test

Suppose an alien physicist is given:

1. **The notebooks**: Latin transcriptions of Tycho Brahe's raw observation logs
   (*Thesaurus observationum*, J. L. E. Dreyer, *Opera Omnia*, vols. X–XIII,
   1576–1597), in [`tycho-notebooks`](https://github.com/certik/tycho-notebooks).
   Every printed reading carries its date, written clock time, kind of reading
   (altitude, declination, distance from a named star, hour angle, azimuth,
   diameter), named limb, instrument, and Latin remarks.
2. **Tycho's own star catalogue**: ecliptic longitudes and latitudes for the end
   of 1600 (`data/tycho_catalogue.tsv`), with his own precession ($51''$/year in
   longitude), his own obliquity ($23^\circ 31' 30''$), and his own tropical year
   ($365^{\mathrm{d}}\,5^{\mathrm{h}}\,48^{\mathrm{m}}\,45^{\mathrm{s}}$).
3. **Physics**: Newtonian gravity, the geometry of an illuminated sphere,
   refraction by a homogeneous atmosphere (Cassini's model), first-order annual
   aberration (with a freely fitted scale factor), and the Earth's radius as the
   unit of length.

Nothing else is allowed: no modern masses, distances, ephemerides, Hipparcos star
positions, Earth-rotation tables, or time scales. Every distance is determined in
Earth radii; kilometres are printed only by multiplying by $R_E = 6378.137\text{ km}$.

---

## Summary of results

| Quantity | Value |
|---|---|
| Moon readings fitted | 492 sextant distances to 28 stars + 1 independent diameter |
| Sun readings fitted | 10,046 (1576–1597) |
| Total readings fitted | 10,539 |
| **Earth–Sun distance $a_E$** | **141.01 million km** (22,108 Earth radii) |
| Formal 1σ error | ± 21.57 million km |
| χ² profile, $\Delta F = 1$ interval | **123.3 – 166.5 million km** |
| χ² profile, $\Delta F = 4$ interval | **108.6 – 203.8 million km** |
| Year jackknife (22 years) | ± 70.4 million km |
| One jackknife s.e. in $1/a_E$ | 101.6 – 228.7 million km |
| Self-consistency control (model's own sky at 149.6 M km) | 150.9 ± 3.4 million km |

*(For comparison outside the procedure, the modern astronomical unit is 149.6
million km, which lies inside the $\Delta F = 1$ interval.)*

The model treats the Moon as massless because Tycho's readings cannot weigh it.
With the real Earth–Moon mass ratio ($1/81$), the parallactic inequality is 2.4%
weaker at the same $a_E$, so the fitted $a_E$ would shift 2.5% lower, to 137.3
million km (Section 7, item 5).

---

## 1. What is measured

The Sun pulls harder on the Moon when the Moon is on the Sun's side of the Earth
than when it is on the far side. Over a synodic month this causes the Moon to lag
behind its mean place near first quarter and run ahead near last quarter. In
ecliptic longitude the term is roughly $-125'' \sin D$, where $D$ is the Moon's
elongation from the Sun. This is the **parallactic inequality**. Its amplitude is
proportional to $a_M / a_E$, the ratio of the Moon's distance to the Sun's: half
the Sun's distance gives twice the inequality.

Tycho's best naked-eye readings have a scatter of about $1'$. The signal is $2'$,
so it can only be extracted statistically across hundreds of readings covering
both waxing and waning phases. Nobody writes the analytical term down: Sun, Earth,
and Moon move under their mutual Newtonian gravity in a 3-body N-body integration,
and the inequality emerges directly from the dynamics with $a_E$ as a fitted
parameter. Three ingredients are required:

1. **The Sun's orbit** (period, eccentricity, perihelion, obliquity), determined
   by 10,046 Sun readings. The Sun's diurnal parallax ($\approx 9''$) is omitted
   on purpose: Tycho's Sun readings have ~1′ systematics that would otherwise bias
   $a_E$. Thus the Sun's readings fix only the Sun's direction and orbital motion,
   not its distance.
2. **The Moon's orbit and $a_E$**, determined from the Moon's sextant distances to
   catalogue stars. The Moon's diurnal parallax (up to $57'$) gives $a_M$ in Earth
   radii; the parallactic inequality gives $a_M / a_E$; together they yield $a_E$
   in Earth radii.
3. **Night clocks.** A $2'$ shift along the Moon's orbit corresponds to ~4 minutes
   of lunar motion. Each night's clock is calibrated solely from Tycho's own
   armillary hour-angle readings of his catalogue stars taken on the same nights.

---

## 2. Why Moon–star sextant distances

With a sextant, Tycho measured the angular distance between a limb of the Moon and
a bright catalogue star. Such a distance is a **differential measurement**: one
angle, on one instrument, between two objects observed at the same instant.

- It is insensitive to how the instrument is pointed, to alignment with the pole
  or meridian, and to rapid clock drift: the Moon moves among the stars at about
  $0.55'/\text{min}$ (at most $0.9'/\text{min}$ with diurnal parallax), whereas
  hour angles, altitudes, and azimuths turn with the sky at up to $15'/\text{min}$.
- The sextant has a single zero offset, which the fit absorbs per observing
  campaign as a random effect.
- The geometry is optimal: the parallactic inequality shifts the Moon along its
  orbital path, and a distance to a zodiacal star sees that shift nearly at full
  strength.

The Sun's readings remain necessary: without them, the Moon–star distances alone
cannot pin down the Sun's orbit tightly enough (fits from perturbed starting Suns
drift by $\sim 0.4^\circ$ in solar mean longitude).

---

## 3. From the notebooks to readings

### 3.1 Sources

The observation logs come from [`tycho-notebooks`](https://github.com/certik/tycho-notebooks)
(commit `dd9582d`, 64 transcription files pinned by SHA-256 in
`data/notebooks_manifest.json`), transcribed page by page from J. L. E. Dreyer's
*Opera Omnia*, vols. X–XIII. Appendix C lists all contributing files (1576–1597).

### 3.2 One printed number is one row

Every printed number is extracted into a tab-separated row in
`data/observations/*.tsv` recording its source file and line, date, written time,
body, limb, kind of reading, printed value, direction, reference body/star, and
instrument.

Example — evening of 12 February 1595 (Julian),
`tycho-notebooks/transcriptions/bookXII_moon_1595_pp374-419.md`, lines 533–541:

> ### Obſeruabatur hoc modo per Sextantem in diſtantia a fixis.
> ### Capiebatur vero occidentalis limbus ☾.
>
> | H. M. S. | Diſt. a luc. pede ♊ | Azim. occ. limbi | Altit. ſup. limbi | Declinatio ſup. | inf. | Luc. pes Orionis occ. |
> |---|---|---|---|---|---|---|
> | 7 25 30 | 39 7 | 65 57 | 41 3 | 22 8½ | 21 35 | 13 0½ |

That single printed line yields six readings at clock time 19:25:30: the sextant
distance of the Moon's west limb from $\gamma$ Gem (K564, $39^\circ 7'$), azimuth,
altitude, upper/lower declinations, and the clock check — hour angle of Rigel
(K875, $13^\circ 0\tfrac{1}{2}'$ W). Method A uses the sextant distance and uses
Rigel's hour angle to calibrate the night's clock.

### 3.3 Extraction rules (`src/notebook.py`, `src/provenance.py`)

- **Dates and hours.** Julian calendar dates as Tycho writes them; local civil
  date (hours past midnight in an evening record belong to the next date), written
  in 24-hour format.
- **Values.** Degrees, minutes, and Unicode fractions (`½ ⅓ ⅔ ¼ ¾ ⅙ ⅚ …`) or
  seconds. Where degrees are printed once at the top of a column, the full value
  is used. Hour angles and RA differences printed in hours/minutes of time are
  converted at $15^\circ/\text{h}$. Values marked illegible (`?`, `…`, brackets,
  ranges) are omitted.
- **Limbs.** `ſup.`/`inf.` (`U`/`L`), `orient.`/`occid.` (`E`/`W`),
  `bor.`/`auſt.` (`A`/`B` for distances). Unnamed limbs are exported as `n`
  (distance) or `v` (other) for the fit to resolve.
- **Signs.** `B.`/`A.` give declination $+$/$-$; `orient.`/`occid.` give hour
  angle and south-based azimuth $-$/$+$ and RA difference $+$/$-$. Unsigned
  readings are exported with `?` and take whichever sign gives the smaller
  residual at each evaluation.
- **Stars.** Every printed name is mapped by Tycho's description to its Kepler
  catalogue number `K` in `data/tycho_star_ids.tsv`.
- **Exclusions.** Duplicates, readings taken away from Hven (Gellius, Wittenberg,
  Rostock, Sorø, …), unsupported observables (planet distances, eclipse
  lit-part midpoints, transit times, solar diameters), and structurally derived
  values (`src/provenance.py`: diameters printed within 15 lines of an upper+lower
  limb pair on the same date; equatorial distances printed on the same line as the
  Moon's hour angle).

Every exported reading (all 16,242) is checked programmatically against its cited
line in `tycho-notebooks/transcriptions/` by `src/audit_markdown.py` (see
`results/READINGS_AUDIT.md`).

### 3.4 Raw clock times and observing sessions

Only **raw clock readings printed in the notebook** are used:

- Raw clock times (`clock`) and approximate timings (*tunc*, *circa hæc tempora*).
- Where Tycho prints a corrected time beside the raw clock reading, the raw clock
  reading is used.
- Corrected times without a raw clock time, times on a scale Tycho declared
  corrected (*Tempora correcta sunt*), `[given time: …]`, and times with
  unresolved basis are withheld. None of Tycho's own clock corrections is used.

Readings are grouped into **sessions**: one file, one clock epoch, no gap over 3
hours. Sessions split at documented physical clock resets (`data/clock_resets.tsv`)
and across separately collected source records (`data/clock_regimes.tsv`), and
merge across files only where the logs explicitly prove the same physical clock
was read (`data/clock_links.tsv`).

### 3.5 Night clocks from Tycho's stars (`src/export_obs.py`)

For every catalogue star hour angle read on the armillary sphere:

1. **Uniform local time scale:** $t = \mathrm{JDN}(\text{Julian date}) - 0.5 + h/24$.
   Its zero is arbitrary (absorbed exactly by the fitted orbits); no $\Delta T$
   and no longitude.
2. **Sidereal time:**
   $$\mathrm{LST}(t) = \bigl[15\cdot(\mathrm{lmt} - 12) + 360\cdot(t - T_{\mathrm{EQ}})/Y\bigr] \bmod 360^\circ$$
   with $\mathrm{lmt} = 24\,\mathrm{frac}(t + 0.5)$,
   $T_{\mathrm{EQ}} = \mathrm{JDN}(1590\text{ March }10)$ (arbitrary), and
   Tycho's tropical year $Y = 365.2421875\text{ d}$
   ($\Omega = 360(1 + 1/Y)^\circ/\text{d}$).
3. **Star place of date:** Tycho's 1601.0 ecliptic $(\lambda, \beta)$ is rotated
   to his 1601.0 equator with his obliquity $\varepsilon = 23^\circ 31' 30''$:
   $\mathbf{v} = R_1(-\varepsilon)(\cos\beta\cos\lambda, \cos\beta\sin\lambda, \sin\beta)$,
   and precessed to date via
   $M(t) = R_1(-\varepsilon)\,R_3(-\psi)\,R_1(\varepsilon)$,
   $\psi = 51''\cdot(t - T_{1601})/365.25$ (no nutation, proper motion, or
   aberration).
4. **Refracted hour angle:** Convert $(H = \mathrm{LST} - \mathrm{RA}, \delta)$
   to altitude/azimuth at $\varphi_0 = 55^\circ 54' 27''$ (starting Uraniborg
   latitude; Tycho's notebooks state *Altitudo æquatoris* $34^\circ 5' 30''$, i.e.
   $55^\circ 54' 30''$, a $3''$ difference negligible in refraction; $\Delta\varphi$
   is fitted freely), add Cassini refraction ($N_1 = 2.9\times 10^{-4}$,
   $h = 1.3\times 10^{-3}\,R_E$, 8 fixed-point iterations on
   $z_a \leftarrow z_t - [\arcsin((1+N_1)\sin z_a/(1+h)) - \arcsin(\sin z_a/(1+h))]$,
   zero below $-1.5^\circ$), and convert back.
5. **Clock offset:** $\mathrm{off} = \mathrm{wrap}_{180}(H_{\text{read}} - H_{\text{pred}})/\Omega \times 1440\text{ min}$.
   Offsets $|\mathrm{off}| \ge 90\text{ min}$ and readings marked `not for clock`
   in the logbook are dropped.
6. **Per-session evaluation** at hours $s$ since session start:
   - If $\ge 3$ star offsets lie within $0.75\text{ h}$ of $s$: median of the
     nearest 5 (or all within $0.75\text{ h}$).
   - Else if the nearest star offset lies within $1.5\text{ h}$: robust linear fit
     $a_0 + b(s - s_0)$ (Theil–Sen median slope $b$ over pairs $>0.25\text{ h}$
     apart when $\ge 4$ points span $\ge 1\text{ h}$, else $b = 0$).
   - Otherwise the reading has no star clock.

In total, **1,512 star hour angles** calibrate **238 night sessions**. Exported
readings are tagged class `S` (star-timed, 3,801), `A` (daytime/unstarred written
local time, 7,983; clocks solved from the model's own Sun in stage 5), or `M`
(meridian altitude, 4,458; transit solved by the fit): **16,242 readings** in
`build/obs.dat`.

### 3.6 Method A selection (applied at the start of Stage 5)

- **All 10,046 Sun readings** (4,027 meridian altitudes, 3,216 declinations, 1,926
  altitudes, 480 hour angles, 397 azimuths), 1576–1597.
- **Star-timed Moon–star distances**, subject to two geometric rules evaluated
  from the model's own Stage-4 Moon and Tycho's star catalogue:
  1. Exclude distances to the **far limb** (measured across the lunar disk to the
     lit limb when the star lies on the dark side; any limb bias would couple
     directly with waxing/waning phase).
  2. Exclude distances with an **unnamed limb** when the star lies within
     $20^\circ$ of the Moon's line of horns (where near/far flips ambiguously).
- **1 independent lunar diameter** (1594, *per radium*).

This yields **492 Moon–star distances** (294 W, 143 E, 46 unnamed, 5 L, 4 N) across
28 stars plus 1 diameter and 10,046 Sun readings: **10,539 readings fitted**.

---

## 4. Physical model (`src/fortran/tycho_fit.f90`)

### 4.1 Coordinates, epoch, and parameters

All vectors live in Tycho's mean equator and equinox of 1601.0. Epoch
$t_0 = 2301976.5$ (1590 June 21 Julian, 0 h local time). The Earth's radius
$R_E = 6378.137\text{ km}$ is the sole length scale.

| Parameters | Meaning |
|---|---|
| $e, i, \Omega, \omega, M_0, n, a$ (Earth) | Osculating heliocentric Earth orbit at $t_0$; $a \equiv a_E$ |
| $e, i, \Omega, \omega, M_0, n, a$ (Moon) | Osculating geocentric Moon orbit at $t_0$; $a \equiv a_M$ |
| $k_M$ | Moon radius scale ($1737.4\,k_M\text{ km}$, free without prior) |
| $k_r, k_h$ | Cassini refraction ($N_1 = 2.9\times 10^{-4}k_r$, $h = 1.3\times 10^{-3}k_h\,R_E$) |
| $\Delta\varphi$ | Observer latitude $\varphi = 55^\circ 54' 27'' + \Delta\varphi$ |
| $z_{\text{alt}}$ | Global quadrant altitude zero |
| $z_{\text{dec}}(1586, 1594, 1595)$ | Yearly armillary declination zeros for those three years |
| $z_{\text{dec}}(c), z_{\text{alt}}(c), z_{\text{dist}}(c)$ | Campaign random-effect zeros (114 campaigns, separated by $>5\text{ d}$ gaps in all Moon readings; 125 slots each) |
| $f$ | First-order annual aberration factor (free, no prior; physical value 1) |

Gravitational parameters follow from Kepler's third law with a massless Moon:
$\mu_{SE} = n_E^2 a_E^3$, $\mu_{EM} = n_M^2 a_M^3$, $GM_M = 0$, $GM_E = \mu_{EM}$,
$GM_S = \mu_{SE} - \mu_{EM}$.

### 4.2 N-body dynamics

At $t_0$ the Sun sits at rest at the origin; Earth and Moon start from their
Kepler elements. Pure 3-body Newtonian gravity (no planets, no $J_2$, no
relativity) is integrated forward and backward through the time-sorted readings
with Yoshida's 4th-order symplectic integrator ($w_1 = 1/(2 - 2^{1/3})$,
$w_0 = -2^{1/3}/(2 - 2^{1/3})$) using $\lceil |\Delta t|/1\text{ h} \rceil$ equal
steps between consecutive moments.

### 4.3 Observation model

1. **Moment:** Class `S` uses $t$ from `obs.dat`. Class `A` solves 4 Newton steps
   ($360^\circ/\text{d}$) for the model Sun's hour angle to match the clock-corrected
   written time; class `M` solves for zero hour angle ($360^\circ/\text{d}$ Sun,
   $347.8^\circ/\text{d}$ Moon), using 2nd-order Taylor updates and sidereal rate
   $360.98564736629^\circ/\text{d}$.
2. **Annual aberration:** $\mathbf{r}' = \mathbf{r} + |\mathbf{r}|\,f\bigl(\mathbf{v}_E/c - \hat{\mathbf{u}}(\hat{\mathbf{u}}\cdot\mathbf{v}_E/c)\bigr)$
   applied identically to Sun, Moon, and catalogue stars.
3. **Frame of date:** $\boldsymbol{\rho} = M(t)\,\mathbf{r}'$.
4. **Topocentric parallax:** Moon seen from spherical Earth
   $\mathbf{o} = R_E(\cos\varphi\cos\mathrm{LST}, \cos\varphi\sin\mathrm{LST}, \sin\varphi)$;
   Sun geocentric (no solar diurnal parallax).
5. **Semidiameters:** Moon $s = \arcsin(1737.4\,k_M / r_M)$; Sun
   $s_\odot = \arcsin(a_E \sin 16' / r_\odot)$.
6. **Refraction & lit limb:** Cassini refraction at fitted $(\varphi, k_r, k_h)$.
   Distances are computed between refracted centres with the lit-limb semidiameter
   applied afterwards ($s$ if limb direction $\boldsymbol{\ell}\cdot\boldsymbol{\sigma} \ge 0$,
   else $s\sqrt{c_p^2 + c_i^2 c_t^2}$ with $c_p = |\boldsymbol{\ell}\times\boldsymbol{\sigma}|$,
   $c_i = \max(-\cos E, 0)$). Named distance limbs are near if the star lies on
   their side; unnamed limbs take the lit side.
7. **Weights and objective:** Groups are $\text{year}\times\text{body}\times\text{kind}\times\text{timing class}$.
   Robust scatter $\sigma_g = \max(0.2', 1.4826\,\mathrm{median}|r|)$ (groups with
   $<5$ readings keep their previous $\sigma_g$). Huber weights
   $w = \min(1, 1.5\sigma_g/|r|)$ keep every reading without hard rejection.
   Objective:
   $$F = \sum_i w_i \left(\frac{r_i}{\sigma_{g(i)}}\right)^2 + \sum_{\text{kind}}\sum_{c=1}^{125} \left(\frac{z(c)}{\tau_{\text{kind}}}\right)^2$$
   with EM updates $\tau^2 \leftarrow \frac{1}{125}\sum_c [z(c)^2 + \mathrm{Var}(z(c))]$
   (floor $0.05'$).

---

## 5. Five-stage blind fit from scratch

The minimiser is Levenberg–Marquardt with central-difference Jacobians (relative
step $10^{-3}$ on $a_E$, $10^{-5}$ on $a_M$, $10^{-7}$ on $n$, $10^{-6}$ on
angles/eccentricities, $10^{-4}$ on scales, $0.05'$ on zeros; analytic $1$ for
campaign zeros). Stages 1–4 use all 16,242 readings ($5\sigma_g$ clip) to build
the initial orbits from nothing:

1. **Stage 1 — Sun orbit:** Half 2nd–98th percentile range of Sun noon altitudes
   gives starting obliquity ($23.36^\circ$). Fit 12 circular starts
   ($M_0 = 0^\circ, 30^\circ, \dots, 330^\circ$), then 4 elliptical starts
   ($\omega = 0^\circ, 90^\circ, 180^\circ, 270^\circ$) from each circle. Best
   ellipse: $e = 0.01676$, $i = 23.498^\circ$, year $365.2569\text{ d}$, median
   $|r| = 0.823'$.
2. **Stage 2 — Moon Kepler ellipse:** Find the densest 10-day Moon window (644
   readings centred on JD 2303673.0, 11 Feb 1595). Fit 72 circular starts (6 poles
   tilted $5^\circ$ from the ecliptic $\times$ 12 anomalies) with solar
   perturbations off, then 4 perigee starts.
3. **Stage 3 — Perturbed 3-body Moon:** Turn on solar gravity and widen the window
   about the seed: $\pm 5, 10, 20, 40, 80, 160, 400\text{ d}$ (freeing $n_M$ from
   $\pm 20\text{ d}$ and $a_M$ from $\pm 40\text{ d}$).
4. **Stage 4 — Coarse $a_E$ scan:** On all 10,018 readings before $t_0$, scan
   $a_E$ across 14 values from $1{,}150$ to $100{,}000\,R_E$, release $a_E$ from
   the minimum ($22{,}000\,R_E \to 98.25\text{ M km}$), and transfer epoch back to
   $t_0$.
5. **Stage 5 — Method A final fit:**
   - Enable the full model (398 parameters, Huber weights, lit limb, star
     aberration, campaign random effects, free aberration factor).
   - Freeze limb masks (`nofar`, `nohorns`, `nodarkdec`) once from the Stage-4
     solution and apply the Method A selection (10,539 readings).
   - Fit with $a_E$ fixed, then all 398 parameters free.
   - Four passes calibrating daytime Sun session clocks (local median over clock
     readings within $0.75\text{ h}$ if $\ge 3$, else $1.5\text{ h}$, rate
     $\ge 3'/\text{min}$, altitude $\ge 5^\circ$), then freeze clocks.
   - Six passes of `[EM update of τ, fit]`.
   - **Outer fixed-point loop** (up to 200 passes): fit with fixed
     $(\sigma_g, w, \tau)$, then renew them, stopping when 3 consecutive passes
     change every $\sigma_g$ and $w$ by $<10^{-4}$, every $\tau$ by $<10^{-4}\,'$,
     $a_E$ by $\le 1000\text{ km}$, and span $\le 0.01$ in objective. One final
     fit gives the reported solution and formal covariance $N^{-1}$.
6. **Post-fit uncertainty checks:**
   - **χ² profile** at $a_E \in \{80, 90, \dots, 170, 200, 250, 300\}\text{ M km}$
     with fixed weights, clocks, and $\tau$, marching outward from the solution
     with two limb-choice starts per point.
   - **22-year leave-one-year-out jackknife**, warm-started from the solution
     through `[fit, 3×(EM, fit), outer loop]` for each year with readings.

---

## 6. Detailed results

### 6.1 Solution and fitted parameters

- **$a_E = 141.006 \pm 21.57\text{ million km}$** ($22{,}108\,R_E$); outer loop
  converged in 70 passes using all 10,539 readings (`results/fit_nojack.log`;
  within $0.31\text{ M km}$ / $0.014\sigma$ of the earlier reference run's
  $140.694 \pm 21.48\text{ M km}$).
- **Earth orbit:** sidereal year $365.2564\text{ d}$, $e = 0.01675$,
  $i = 23^\circ 29.6'$, $GM_S = (1.11 \pm 0.51)\times 10^{11}\text{ km}^3/\text{s}^2$.
- **Moon orbit:** $a_M = 60.57 \pm 0.48\,R_E$ ($386{,}344\text{ km}$),
  $e = 0.0412$, $i = 20.85^\circ$ (1601 equator), osculating month $27.5336\text{ d}$,
  $G(M_E + M_M) = 402{,}283 \pm 9{,}500\text{ km}^3/\text{s}^2$.
- **Nuisances:** Moon radius $0.910 \times 1737.4 = 1582 \pm 50\text{ km}$;
  Cassini refraction $N_1 = 2.32\times 10^{-4}$, $h = 5.07\times 10^{-4}\,R_E$
  ($3.23\text{ km}$); latitude $55^\circ 56' 54''$ ($\Delta\varphi = +2.45'$);
  altitude zero $+2.39'$; declination zeros $-0.30'$ (1586), $+0.14'$ (1594),
  $-0.92'$ (1595); aberration factor $0.47 \pm 1.45$.

### 6.2 χ² profile ($\Delta F$ above minimum)

| $a_E$ (M km) | 80 | 90 | 100 | 110 | 120 | 130 | 140 | 150 | 160 | 170 | 200 | 250 | 300 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\Delta F$ | 25.28 | 13.95 | 7.30 | 3.46 | 1.34 | 0.32 | 0.00 | 0.15 | 0.59 | 1.22 | 3.67 | 8.02 | 11.84 |

Minimum near $141.3\text{ M km}$; $\Delta F = 1$ at **123.3** and **166.5 M km**;
$\Delta F = 4$ at **108.6** and **203.8 M km**. Holding $a_E = 1000\text{ M km}$
(effectively removing the parallactic inequality) costs $\Delta F = 30.1$; at
$10{,}000\text{ M km}$ the cost is $\ge 36$.

### 6.3 Year jackknife (22 years)

Jackknife standard error: **± 70.4 million km** (one standard error in $1/a_E$:
**101.6 – 228.7 M km**; $1/a_E$ is $2.6\sigma$ from zero across years).

| Year | Distances | Waxing | Waning | Information share | $a_E$ without year (M km) |
|---|---:|---:|---:|---:|---:|
| 1585 | 23 | 23 | 0 | 0.9% | 133.2 |
| 1586 | 10 | 0 | 10 | 0.0% | 141.6 |
| 1587 | 22 | 11 | 11 | 1.5% | 140.6 |
| 1588 | 30 | 16 | 14 | 2.7% | 137.8 |
| 1590 | 16 | 16 | 0 | 2.3% | 138.6 |
| 1591 | 42 | 34 | 8 | 9.3% | 126.0 |
| 1592 | 23 | 20 | 3 | 0.4% | 132.7 |
| 1594 | 62 | 32 | 30 | 11.7% | 177.7 |
| 1595 | 190 | 111 | 79 | 58.0% | 200.8 |
| 1596 | 70 | 46 | 24 | 13.0% | 136.3 |
| 1597 | 4 | 4 | 0 | 0.2% | 149.1 |

The other 11 years (1576–1584, 1589, 1593) contribute Sun readings only; omitting
any one keeps $a_E$ between 139.95 and 147.67 M km.

### 6.4 Self-consistency control

Replacing every reading with the noiseless prediction of the model itself at
$a_E = 149.6\text{ M km}$ and running the identical blind procedure from scratch
returns **$150.85 \pm 3.44\text{ M km}$** ($\Delta F = 1$ at 149.25–151.64 M km).

---

## 7. Implementation notes and approximations

1. **Instrument zeros:** Only 1586, 1594, and 1595 carry year-level declination
   zeros; all years share $z_{\text{alt}}$ and have per-campaign random effects.
2. **Limb masks:** Frozen once from the Stage-4 solution before Stage 5.
3. **Campaigns:** Defined from 5-day gaps across *all* Moon readings in `obs.dat`
   before subset selection (114 campaigns).
4. **Class A/M frame matrices:** Frame matrix $M(t)$ and Earth velocity for
   aberration are evaluated at the written time rather than the solved transit/LAT
   moment.
5. **Massless Moon:** The Sun's octupole tide scales with
   $(M_E - M_M)/(M_E + M_M)$, which is $1$ for a massless Moon vs $0.976$ for
   $M_M/M_E = 1/81$; thus a massless-Moon fit yields $a_E$ 2.5% higher than a
   finite-mass Moon fit (137.3 vs 140.7 M km).
6. **Aberration factor:** Reported from the final `OUTER_BLIND` vector
   (`1 + x(759)`), not the pre-outer-loop log line.

---

## Appendix A. Constants

| Constant | Value | Role |
|---|---|---|
| Earth radius $R_E$ | $6378.137\text{ km}$ | Length unit (display in km only) |
| Starting latitude $\varphi_0$ | $55^\circ 54' 27''$ | Starting point; fitted freely as $\Delta\varphi$ |
| Tycho's obliquity $\varepsilon$ | $23^\circ 31' 30''$ | 1601 catalogue to equator and frame of date |
| Tycho's precession | $51''/\text{Julian yr}$ | Frame of date (ecliptic longitude) |
| Tycho's tropical year $Y$ | $365.2421875\text{ d}$ | Local sidereal time |
| Sidereal time zero | JDN(1590 March 10), noon | Arbitrary (absorbed by orbits) |
| Catalogue epoch | Start of 1601 | Frame of 1601.0 |
| Orbit epoch $t_0$ | 2301976.5 (local uniform JD) | 1590 June 21 Julian, 0 h |
| Moon radius unit | $1737.4\text{ km}\times k_M$ | Scale unit for freely fitted $k_M$ |
| Sun semidiameter | $16'$ at $a_E$ | Scaled by $a_E / r_\odot$ |
| Speed of light $c$ | $299{,}792.458\text{ km/s}$ | Annual aberration, scaled by fitted $f$ |
| Cassini refraction units | $N_1 = 2.9\times 10^{-4}k_r$, $h = 1.3\times 10^{-3}k_h\,R_E$ | 8 iterations; zero below $-1.5^\circ$ |
| Sidereal rate | $360.98564736629^\circ/\text{d}$ | Moving class A/M readings |
| Integration step | $\le 1\text{ h}$ | Yoshida 4th-order symplectic |
| Campaign gap | $5\text{ d}$ | Gaps in all Moon readings |
| Huber $k$; scatter factor; floor; min group | $1.5$; $1.4826$; $0.2'$; $5$ | Robust weighting |
| $\tau$ start; floor | $1'$; $0.05'$ | Campaign random-effect spreads |
| Star clocks | $\ge 3$ within $0.75\text{ h}$ (median of 5), else line within $1.5\text{ h}$; $|\mathrm{off}|<90\text{ min}$ | Night clock reduction |
| Daytime Sun clocks | $\ge 3$ within $0.75\text{ h}$, else $1.5\text{ h}$; alt $\ge 5^\circ$, rate $\ge 3'/\text{min}$; 4 passes | Stage 5 daytime clocks |
| Outer loop stop | $\Delta\sigma/\sigma, \Delta w < 10^{-4}$; $\Delta\tau < 10^{-4}\,'$; $\Delta a_E \le 1000\text{ km}$; $\Delta F \le 0.01$ over 3 passes; $\le 200$ passes | Fixed-point convergence |

---

## Appendix B. Tycho's stars used

Ecliptic longitude and latitude for the end of 1600 from Tycho's catalogue
(Kepler 1627 as transcribed by Verbunt & van Gent 2010, *A&A* 516, A28; for
Arcturus K134, Tycho's own 1598/1602 value is used). Modern Hipparcos comparison
columns from the VizieR table are omitted from `data/tycho_catalogue.tsv`.

| K | Const. | Tycho's description | Longitude 1601 | Latitude 1601 | Clock HAs | Distances |
|---:|---|---|---|---:|---:|---:|
| 134 | Boo 15 | In fimbria tunicae Arcturus dicta | 198° 39.5′ | +31° 02′ | 75 | 10 |
| 184 | Lyr 1 | Lucida Lyrae | 279° 43.0′ | +61° 47′ | | 4 |
| 303 | Aur 3 | In sinistro humero fulgens, Capella | 76° 16.0′ | +22° 50′ | | 1 |
| 328 | Oph 1 | In capite | 256° 50.0′ | +35° 57′ | 7 | 4 |
| 340 | Oph 13 | Quae in sinistro genu | 243° 39.0′ | +11° 30′ | 1 | 8 |
| 388 | Aql 3 | Lucida in scapulis | 296° 09.0′ | +29° 21′ | 283 | 5 |
| 419 | Peg 1 | Os Pegasi | 326° 22.0′ | +22° 07′ | 12 | 9 |
| 435 | Peg 17 | Prima alae, Marchab | 347° 56.5′ | +19° 26′ | 35 | 15 |
| 436 | Peg 18 | Eductio cruris, Scheat | 353° 49.0′ | +31° 07′ | 1 | |
| 437 | Peg 19 | Extrema alae | 3° 38.0′ | +12° 35′ | 3 | 4 |
| 442 | And 1 | Caput | 8° 47.0′ | +25° 42′ | | 3 |
| 486 | Ari 3 | Lucida in vertice capitis: Principalis | 32° 06.0′ | +9° 57′ | 69 | 62 |
| 518 | Tau 14 | In austr.ocul. Aldebaran, Pililicium | 64° 12.5′ | −5° 31′ | 149 | 58 |
| 525 | Tau 21 | In extremitate, communis cum dex.ped.Heniochi | 76° 59.5′ | +5° 20′ | | 34 |
| 536 | Tau 32 | Media et lucida pleiadem | 54° 24.0′ | +4° 00′ | | 1 |
| 548 | Gem 1 | In superiore capite Castor, Apollo | 104° 41.0′ | +10° 02′ | | 3 |
| 549 | Gem 2 | In inferiore capite Pollux, Hercules | 107° 43.0′ | +6° 38′ | 9 | 74 |
| 564 | Gem 17 | Lucida pedis | 93° 31.0′ | −6° 48′ | | 7 |
| 597 | Leo 6 | Media et lucida coli | 143° 59.0′ | +8° 47′ | 3 | 3 |
| 599 | Leo 8 | Cor, regulus, Basiliscus | 144° 17.0′ | +0° 26′ | 139 | 80 |
| 618 | Leo 27 | In extremo caudae lucida | 166° 03.0′ | +12° 18′ | 3 | 9 |
| 645 | Vir 14 | In sinistra manu spica virgo | 198° 16.0′ | −1° 59′ | 193 | 49 |
| 673 | Lib 3 | Lanx borea | 223° 48.0′ | +8° 35′ | 2 | 4 |
| 696 | Sco 8 | Inmed. rutlinas, Antares seu Cor dicta | 244° 13.0′ | −4° 27′ | | 8 |
| 715 | Cap 3 | Australis | 298° 31.0′ | +4° 41′ | | 11 |
| 736 | Cap 24 | Sequens | 318° 00.0′ | −2° 29′ | | 11 |
| 742 | Aqr 2 | In humero dextro, clarior | 327° 49.5′ | +10° 42′ | | 3 |
| 744 | Aqr 4 | In humero sinistro | 317° 51.0′ | +8° 42′ | | 7 |
| 819 | Cet 2 | Lucida mandibulae Cetae | 38° 47.0′ | −12° 37′ | 11 | |
| 842 | Ori 4 | Sequens seu lucidus humerus | 83° 12.0′ | −16° 06′ | 121 | |
| 843 | Ori 5 | Sinister seu praecedens humerus | 75° 23.0′ | −16° 53′ | 18 | |
| 875 | Ori 37 | Lucida in sinistro pede, Regel | 71° 17.0′ | −31° 11′ | 146 | |
| 933 | CMa 1 | In ore splendidissima, Sirius vocata | 98° 35.5′ | −39° 30′ | 42 | |
| 947 | CMi 2 | In femore, Procyon | 110° 18.5′ | −15° 57′ | 190 | 5 |
| 972 | Hya 11 | Lucida Hydrae sive Cor | 141° 45.5′ | −22° 24′ | 4 | |

---

## Appendix C. Contributing transcription files in `tycho-notebooks`

All files live in `transcriptions/` of [`tycho-notebooks`](https://github.com/certik/tycho-notebooks)
(commit `dd9582d`), verified against `data/notebooks_manifest.json`:

| Year | Files | Vol. | Sun | Moon (Method A) |
|---|---|---|---:|---:|
| 1576 | `bookX_sun_moon_1576_raw.md` | X | 2 | |
| 1577 | `bookX_sun_moon_1577_raw.md`, `bookXIII_moon_1577_comet_supplement.md` | X, XIII | 59 | |
| 1578 | `bookX_sun_moon_1578_raw.md` | X | 119 | |
| 1579 | `bookX_sun_moon_1579_raw.md` | X | 111 | |
| 1580 | `bookX_sun_moon_1580_raw.md` | X | 109 | |
| 1581 | `bookX_sun_1581_pp92-93.md` | X | 127 | |
| 1582 | `bookX_sun_1582_pp130-135.md` | X | 251 | |
| 1583 | `bookX_sun_1583_pp231-236.md` | X | 423 | |
| 1584 | `bookX_sun_1584_pp289-297.md`, `bookX_sun_1584_pp299-301.md` | X | 358 | |
| 1585 | `bookX_sun_1585_pp349-362.md`, `bookX_sun_moon_1585_supplement.md`, `bookX_moon_1585_pp363-377.md` | X | 1,126 | 23 |
| 1586 | `bookXI_sun_1586_pp01-18.md`, `bookXI_sun_moon_1586_supplement.md`, `bookXI_moon_1586_pp19-29.md`, `bookXI_moon_1586_pp30-47.md` | XI | 1,317 | 10 |
| 1587 | `bookXI_sun_1587_pp129-140.md`, `bookXI_sun_moon_1587_supplement.md`, `bookXI_moon_1587_pp141-165.md` | XI | 1,197 | 22 |
| 1588 | `bookXI_sun_1588_pp244-253.md`, `bookXI_sun_moon_1588_supplement.md`, `bookXI_moon_1588_pp254-267.md` | XI | 844 | 30 |
| 1589 | `bookXI_sun_1589_pp311-325.md`, `bookXI_sun_moon_1589_supplement.md` | XI | 713 | |
| 1590 | `bookXII_sun_1590_pp001-015.md`, `bookXII_sun_moon_1590_supplement.md`, `bookXIII_sun_moon_1590_comet_supplement.md`, `bookXII_moon_1590_pp016-029.md` | XII, XIII | 1,133 | 16 |
| 1591 | `bookXII_sun_1591_pp106-117.md`, `bookXII_moon_1591_pp118-126.md` | XII | 549 | 42 |
| 1592 | `bookXII_sun_1592_pp184-187.md`, `bookXII_sun_moon_1592_supplement.md`, `bookXII_moon_1592_pp188-211.md` | XII | 349 | 23 |
| 1593 | `bookXII_sun_1593_pp266-267.md`, `bookXII_sun_1593_pp269-270.md` | XII | 89 | |
| 1594 | `bookXII_sun_1594_pp311-315.md`, `bookXII_moon_1594_pp316-331.md` | XII | 321 | 63 |
| 1595 | `bookXII_sun_1595_pp363-373.md`, `bookXII_sun_moon_1595_supplement.md`, `bookXII_moon_1595_pp374-419.md` | XII | 567 | 190 |
| 1596 | `bookXIII_sun_1596_pp01-04.md`, `bookXIII_moon_1596_pp05-24.md` | XIII | 227 | 70 |
| 1597 | `bookXIII_sun_1597_pp78-79.md`, `bookXIII_moon_1597_pp79-82.md` | XIII | 55 | 4 |
| | **Total** | | **10,046** | **493** |
