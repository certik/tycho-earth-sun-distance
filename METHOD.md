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
than when it is on the far side. Over a synodic month this tidal asymmetry causes
the Moon to lag behind its mean place near first quarter and run ahead near last
quarter. In Newtonian 3-body perturbation theory, this **parallactic inequality**
shifts the Moon's ecliptic longitude in proportion to $-(a_M / a_E)\sin D$, where
$D$ is the Moon's elongation from the Sun and $a_M / a_E$ is the ratio of the
Moon's distance to the Sun's (at leading order in the mean-motion ratio
$m = n_E/n_M$, $\Delta\lambda_{\text{par}} \approx -\frac{15}{8} m (a_M/a_E)\sin D$,
and including higher orders in $m$, $\approx -0.236\,(a_M/a_E)\sin D$). Half the
Sun's distance produces twice the inequality.

Before fitting the observations, we do **not** assume how large this shift is —
at Tycho's classical $a_E = 1{,}150\,R_E$ it would exceed $40'$, whereas for a
distant Sun it could be only a few arcminutes or less. Nor do we write any
analytical perturbation series into the code: Sun, Earth, and Moon move under
their mutual Newtonian gravity in a 3-body N-body integration, and the
parallactic inequality emerges directly from the dynamics with $a_E$ as a fitted
parameter. (At the distance our fit ultimately recovers, $a_E \approx 22{,}108\,R_E$
and $a_M/a_E \approx 1/365$, the inequality turns out to have an amplitude of only
$\approx 2.2'$ — comparable to Tycho's ~1′ single-reading scatter, which explains
in hindsight why it must be extracted statistically across hundreds of readings
covering both waxing and waning phases.) Three ingredients are required:

1. **The Sun's orbit** (period, eccentricity, perihelion, obliquity), determined
   by 10,046 Sun readings. The Sun's diurnal parallax ($R_E / a_E$) is omitted
   on purpose: Tycho's Sun readings have ~1′ systematics (refraction and
   instrument zeros) that could otherwise impersonate solar parallax and bias
   $a_E$. Thus the Sun's readings fix only the Sun's direction and orbital motion,
   not its distance. (At the fitted $a_E$, the omitted solar diurnal parallax
   turns out to be only $\approx 9.3''$, far below the Sun readings' scatter.)
2. **The Moon's orbit and $a_E$**, determined from the Moon's sextant distances to
   catalogue stars. The Moon's diurnal parallax (measured directly from the
   observations at $\approx 57'$) gives $a_M$ in Earth radii; the parallactic
   inequality gives $a_M / a_E$; together they yield $a_E$ in Earth radii.
3. **Night clocks.** Because the Moon moves among the stars at $\approx 0.55'/\text{min}$,
   any arcminute-scale longitude perturbation translates directly into minutes of
   clock error (at the fitted $\approx 2.2'$ amplitude, ~4 minutes of lunar
   motion). Each night's clock is calibrated solely from Tycho's own armillary
   hour-angle readings of his catalogue stars taken on the same nights.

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

## 4. Physical model (`app/tycho_fit.f90`)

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

## 5. The five-stage blind fit: walkthrough after every stage

The minimiser throughout is Levenberg–Marquardt with central-difference
Jacobians (relative steps $10^{-3}$ on $a_E$, $10^{-5}$ on $a_M$, $10^{-7}$ on
mean motions $n$, $10^{-6}$ on angles and eccentricities, $10^{-4}$ on scales,
and $0.05'$ on zeros; analytic derivative $1$ for campaign zeros). Stages 1–4
build starting orbits from **nothing** using all 16,242 readings ($5\sigma_g$
clip), without any prior orbit, distance, or daytime clock. Stage 5 then applies
the Method A selection (10,539 readings) and converges the full 398-parameter
model.

All figures below are generated directly from `results/fit_nojack.log` and the
output tables by [`app/plot_results.f90`](app/plot_results.f90) using
[`fplotlib`](https://github.com/fortran-lang/fplotlib).

### Stage 1 — Recovering the Sun's orbit from nothing

1. **Starting obliquity from noon altitudes.** Taking half the 2nd–98th
   percentile range of all 4,027 Sun meridian altitudes ($11.15^\circ$ in winter
   to $57.87^\circ$ in summer) immediately gives $\varepsilon_0 = 23.360^\circ$.
   The Earth starts on a circle ($e = 10^{-7}$, $i = \varepsilon_0$,
   $n = 2\pi / 365.25\text{ d}^{-1}$, placeholder $a_E = 1{,}150\,R_E$).
2. **12 circular starts, then 4 ellipses from each circle.** Because a nonlinear
   orbital fit from an arbitrary phase can fall into false local minima, Stage 1a
   fits a circle from 12 starting mean anomalies ($M_0 = 0^\circ, 30^\circ, \dots, 330^\circ$).
   Stage 1b releases eccentricity from *every* circle across 4 starting perihelion
   directions ($\omega = 0^\circ, 90^\circ, 180^\circ, 270^\circ$).
3. **State after Stage 1:** Six starts stay trapped in high-residual local minima
   ($209'$–$592'$), three land in a secondary basin at $1.17'$–$1.34'$ (wrong
   year $365.240\text{ d}$ and obliquity $23.57^\circ$), and **five independent
   starts** ($M_0 = 0^\circ, 240^\circ, 270^\circ, 300^\circ, 330^\circ$)
   collapse onto the same global minimum:
   - **Median $|r|$ drops from $16.3'$ (circular) to $0.823'$ (elliptical)**
     across 10,046 Sun readings (9,686 within $5\sigma_g$).
   - **Fitted Sun orbit:** $e = 0.01676$, $i = 23.498^\circ$, sidereal year
     $365.2569\text{ d}$.

![Stage 1: Recovering the Sun's orbit from nothing](results/figures/stage1_sun_buildup.png)

### Stage 2 — The Moon's initial Kepler ellipse (densest 10 days)

With the Sun fixed at Stage 1's solution, the procedure finds the densest 10-day
window of Moon readings across all 22 years: **644 readings centred on JD
2303673.0** (11 February 1595 Julian), and transfers the epoch there. Solar
perturbations on the Moon are temporarily switched off so the Moon moves on a
pure geocentric Kepler ellipse:

1. **Stage 2a (72 circular starts):** 6 orbital poles tilted $5^\circ$ from the
   fitted ecliptic pole ($\Delta A = 60^\circ$) $\times$ 12 mean anomalies
   ($\Delta M_0 = 30^\circ$), fixed month $27.3217\text{ d}$ and distance
   $60\,R_E$. Best circle: **median $|r| = 51.97'$**.
2. **Stage 2b (4 perigee starts):** Releasing eccentricity ($e = 0.05$,
   $\omega = 0^\circ, 90^\circ, 180^\circ, 270^\circ$) immediately collapses the
   10-day lunar residuals by a factor of 25:
   - **State after Stage 2:** **median $|r| = 2.118'$**, $e = 0.0737$,
     equatorial inclination $27.870^\circ$.

### Stage 3 — Turning on 3-body solar gravity and widening the Moon window

Solar gravity on the Moon is now switched on (full 3-body Yoshida N-body
integration), and the Moon window around JD 2303673.0 is doubled step by step
from $\pm 5\text{ d}$ to $\pm 400\text{ d}$, freeing the lunar mean motion $n_M$
at $\pm 20\text{ d}$ and the lunar semi-major axis $a_M$ (measured via diurnal
parallax) at $\pm 40\text{ d}$:

| Window around seed | Moon readings | Median $\|r\|$ | Osculating month (d) | Fitted $a_M$ ($R_E$) |
|---|---:|---:|---:|---:|
| Stage 2a (Kepler circle, $\pm 5\text{ d}$) | 644 | $51.97'$ | 27.3217 (fixed) | 60.00 (fixed) |
| Stage 2b (Kepler ellipse, $\pm 5\text{ d}$) | 644 | $2.12'$ | 27.3217 (fixed) | 60.00 (fixed) |
| Stage 3, $\pm 5\text{ d}$ (N-body on) | 644 | $1.99'$ | 27.3217 (fixed) | 60.00 (fixed) |
| Stage 3, $\pm 10\text{ d}$ | 665 | $2.01'$ | 27.3217 (fixed) | 60.00 (fixed) |
| Stage 3, $\pm 20\text{ d}$ ($n_M$ freed) | 668 | $2.00'$ | 27.2572 | 60.00 (fixed) |
| Stage 3, $\pm 40\text{ d}$ ($a_M$ freed) | 816 | $2.34'$ | 27.2051 | 61.51 |
| Stage 3, $\pm 80\text{ d}$ | 1,282 | $2.85'$ | 27.2053 | 62.38 |
| Stage 3, $\pm 160\text{ d}$ | 1,385 | $3.04'$ | 27.2059 | 62.10 |
| Stage 3, $\pm 400\text{ d}$ | 2,504 | $6.43'$ | 27.2097 | 59.34 |

**Why does median $|r|$ climb to $6.43'$ at $\pm 400\text{ d}$?** Turning on
3-body gravity initially improves the 10-day fit ($2.12' \to 1.99'$), and
freeing $n_M$ and $a_M$ locks onto the lunar period and diurnal parallax near
$60\,R_E$. Over a full year ($\pm 400\text{ d}$), however, $a_E$ is still parked
at Tycho's classical placeholder of $1{,}150\,R_E$ ($7.3\text{ M km}$), which
makes the model's parallactic inequality nearly **20× too large**! That mismatch
is precisely what Stage 4 resolves.

![Stages 2 and 3: Building the perturbed 3-body Moon orbit](results/figures/stage23_moon_buildup.png)

### Stage 4 — Coarse scan of $a_E$ across two orders of magnitude

Using all 10,018 Sun and Moon readings before the epoch $t_0$, the procedure
scans $a_E$ across 14 values spanning two orders of magnitude — from Tycho's
classical $1{,}150\,R_E$ ($7.33\text{ M km}$) out to $100{,}000\,R_E$
($637.8\text{ M km}$) — refitting both orbits and instrument zeros at every step:

- At Tycho's $1{,}150\,R_E$, the median residual is $1.288'$.
- As $a_E$ moves outward, the excessive parallactic inequality shrinks and the
  median residual drops monotonically until it hits a clear minimum at
  **$22{,}000\,R_E$ ($140.32\text{ M km}$, median $|r| = 1.057'$)**, then rises
  again toward $100{,}000\,R_E$ ($1.074'$) where the inequality vanishes.
- Releasing $a_E$ freely from the scan minimum gives **$a_E = 98.25\text{ M km}$**
  (median $|r| = 1.0525'$), and the state is transferred back to epoch
  $t_0 = 2301976.5$.

Panel A of the figure below shows this Stage-4 scan across 7.3–638 M km beside
the Stage-5 final $\chi^2$ profile.

![Stage 4 coarse scan and Stage 5 chi-squared profile](results/figures/ae_chi2_profile.png)

### Stage 5 — Full Method A model, clocks, campaign spreads, and outer fixed point

At the start of Stage 5 the full physical model is enabled (398 parameters:
free $k_M$, Cassini $k_r, k_h$, $\Delta\varphi$, lit-limb geometry, star
aberration, 114 campaign random-effect zeros, free aberration factor $f$, Huber
weights). The limb masks (`nofar`, `nohorns`, `nodarkdec`) are evaluated once
from the Stage-4 solution and the Method A selection is applied (**10,539
readings**: 10,046 Sun + 492 Moon–star distances + 1 diameter). Stage 5 then
proceeds through four distinct calibration steps:

1. **Initial full-model fit (before daytime clocks):** Fitting with $a_E$ fixed
   gives median $|r| = 0.699'$; releasing all 398 parameters yields
   $a_E = 148.32\text{ M km}$ with overall RMS $41.24'$ (still inflated by
   uncalibrated daytime Sun clocks).
2. **Daytime Sun session clocks (4 passes):** Local median clock offsets are
   estimated from each daytime session's class-A Sun readings (altitude
   $\ge 5^\circ$, clock rate $\ge 3'/\text{min}$, $|\mathrm{off}| < 90\text{ min}$)
   and refitted four times. On pass 1, 3,976 readings are corrected (median
   shift $1.64\text{ min}$), plunging the global RMS in half from $41.24'$ to
   $22.49'$ and moving $a_E$ to $125.1\text{ M km}$. By passes 2–4 the median
   clock shift drops to $0.02\text{ min}$ ($a_E = 125.90\text{ M km}$), and the
   daytime clocks are frozen for the rest of the run.
3. **Campaign random-effect spreads $\tau$ (6 EM passes):** Six alternating
   expectation–maximisation updates of $(\tau_{\text{dec}}, \tau_{\text{alt}}, \tau_{\text{dist}})$
   and fits learn how much each instrument's zero actually drifts between the 114
   observing campaigns:
   - Quadrant altitudes ($\tau_{\text{alt}}$) tighten from $1.0'$ down to **$0.53'$**.
   - Armillary declinations ($\tau_{\text{dec}}$) tighten to **$0.80'$**.
   - Sextant distances ($\tau_{\text{dist}}$) relax upward to **$2.66'$** (reflecting
     real campaign-to-campaign zero variation because no Sun readings anchor the
     sextant).
   - Over these 6 passes, $a_E$ moves smoothly from $125.9$ to **$134.99\text{ M km}$**.

![Stage 5 calibration: daytime clocks and campaign spreads](results/figures/stage5_progression.png)

4. **Outer fixed-point loop (IRLS + EM, 70 passes):** Finally, the procedure
   iterates to a self-consistent fixed point of the group scatters $\sigma_g$,
   Huber weights $w_i$, and campaign spreads $\tau$ — holding them fixed during
   each inner Levenberg–Marquardt fit and renewing them between passes — until
   three consecutive passes satisfy $\Delta\sigma/\sigma < 10^{-4}$,
   $\Delta w < 10^{-4}$, $\Delta\tau < 10^{-4}\,'$, $\Delta a_E \le 1000\text{ km}$,
   and objective span $\le 0.01$. Over 70 passes, $a_E$ climbs steadily from
   $134.99$ to its converged fixed point **$141.006\text{ M km}$** while the
   objective $F$ settles cleanly into its plateau ($F_{70} = 28{,}182.39$,
   last-3-pass span $0.0025$).

![Stage 5 outer fixed-point loop convergence](results/figures/outer_convergence.png)

---

## 6. Detailed results and understanding the uncertainties

### 6.1 Final solution, all fitted parameters, and derived constants

The outer fixed-point loop converges in 70 passes using all 10,539 readings
(`results/fit_nojack.log`), yielding **$a_E = 141.006 \pm 21.57\text{ million km}$**
($22{,}107.8 \pm 3{,}382.2\,R_E$; within $0.31\text{ M km}$ / $0.014\sigma$ of the
earlier `tycho2` reference run's $140.694 \pm 21.48\text{ M km}$).

#### All fitted parameters (Section 4.1, best fit at epoch $t_0 = 2301976.5$)

Every active parameter of the 398-parameter model (Section 4.1) from the converged
outer fixed-point solution (`results/fit_nojack.log`), with its formal $1\sigma$
uncertainty from $N^{-1}$:

| Parameter | Best-fit value | Formal $1\sigma$ | Meaning / frame |
|---|---:|---:|---|
| **Earth osculating orbit** | | | *Heliocentric, 1601.0 mean equator & equinox* |
| $e_E$ | $0.0167461$ | $0.0000094$ | Eccentricity |
| $i_E$ | $23.49358^\circ$ | $0.00039^\circ$ | Inclination to 1601.0 equator ($23^\circ 29' 36.9'' \pm 1.4''$) |
| $\Omega_E$ | $359.704^\circ$ | $0.020^\circ$ | Longitude of ascending node |
| $\omega_E$ | $96.003^\circ$ | $0.032^\circ$ | Argument of perihelion |
| $M_{0,E}$ | $182.793^\circ$ | $0.032^\circ$ | Mean anomaly at $t_0$ |
| $n_E$ | $0.98560901^\circ/\text{d}$ | $0.00000062^\circ/\text{d}$ | Mean motion |
| $a_E$ | $22{,}107.8\,R_E$ | $3{,}382.2\,R_E$ | Semi-major axis ($141.006 \pm 21.572\text{ M km}$) |
| **Moon osculating orbit** | | | *Geocentric, 1601.0 mean equator & equinox* |
| $e_M$ | $0.041166$ | $0.000040$ | Eccentricity |
| $i_M$ | $20.848^\circ$ | $0.011^\circ$ | Inclination to 1601.0 equator |
| $\Omega_M$ | $11.856^\circ$ | $0.032^\circ$ | Longitude of ascending node |
| $\omega_M$ | $333.865^\circ$ | $0.083^\circ$ | Argument of perigee |
| $M_{0,M}$ | $99.676^\circ$ | $0.074^\circ$ | Mean anomaly at $t_0$ |
| $n_M$ | $13.07496^\circ/\text{d}$ | $0.00013^\circ/\text{d}$ | Osculating mean motion at $t_0$ |
| $a_M$ | $60.573\,R_E$ | $0.476\,R_E$ | Osculating semi-major axis ($386{,}344 \pm 3{,}039\text{ km}$) |
| **Physical & instrumental** | | | |
| $k_M$ | $0.9103$ | $0.0285$ | Moon radius scale ($\times 1737.4\text{ km}$) |
| $k_r$ | $0.7989$ | $0.0071$ | Cassini refractivity scale ($\times 2.9\times 10^{-4}$) |
| $k_h$ | $0.3899$ | $0.0096$ | Cassini atmosphere height scale ($\times 1.3\times 10^{-3}\,R_E$) |
| $\Delta\varphi$ | $+2.454'$ | $0.152'$ | Latitude offset from $\varphi_0 = 55^\circ 54' 27''$ |
| $z_{\text{alt}}$ | $+2.394'$ | $0.165'$ | Global quadrant altitude zero |
| $z_{\text{dec}}(1586)$ | $-0.299'$ | $0.284'$ | 1586 armillary declination zero |
| $z_{\text{dec}}(1594)$ | $+0.143'$ | $0.254'$ | 1594 armillary declination zero |
| $z_{\text{dec}}(1595)$ | $-0.916'$ | $0.247'$ | 1595 armillary declination zero |
| $f$ | $0.466$ | $1.453$ | Annual aberration factor ($1 + \Delta f_{\text{ab}}$; physical value $1$) |
| **Campaign random effects** | | | *375 slots ($3 \times 125$) across 114 campaigns; EM spreads $\tau$* |
| $z_{\text{dec}}(c)$ | RMS $0.71'$ | $\tau_{\text{dec}} = 0.783'$ | 91 populated campaigns; range $-2.50'$ to $+2.03'$ |
| $z_{\text{alt}}(c)$ | RMS $0.50'$ | $\tau_{\text{alt}} = 0.529'$ | 111 populated campaigns; range $-1.66'$ to $+1.66'$ |
| $z_{\text{dist}}(c)$ | RMS $5.33'$ | $\tau_{\text{dist}} = 5.437'$ | 46 populated campaigns; range $-15.17'$ to $+23.81'$ |

#### Derived physical and astronomical constants

Propagating the fitted parameters above (using $R_E = 6378.137\text{ km}$ only to
convert lengths and gravitational parameters into SI/km units) yields the
following physical constants directly from Tycho's logs:

| Constant | Measured value | Formal $1\sigma$ | Formula / notes |
|---|---:|---:|---|
| Earth–Sun distance $a_E$ | $141.01\text{ M km}$ ($22{,}108\,R_E$) | $\pm 21.57\text{ M km}$ ($\pm 3{,}382\,R_E$) | Primary result ($\chi^2$ profile $1\sigma$: $123.3$–$166.5\text{ M km}$) |
| Earth–Moon distance $a_M$ | $386{,}344\text{ km}$ ($60.57\,R_E$) | $\pm 3{,}039\text{ km}$ ($\pm 0.48\,R_E$) | Osculating semi-major axis at $t_0$ |
| Distance ratio $a_E / a_M$ | $365.0$ | $\pm 55.9$ | Measured directly by the parallactic inequality |
| Sidereal year $T_E$ | $365.25640\text{ d}$ | $\pm 0.00023\text{ d}$ | $2\pi / n_E$ |
| Osculating lunar month $T_M$ | $27.53355\text{ d}$ | $\pm 0.00026\text{ d}$ | $2\pi / n_M$ at $t_0$ |
| Solar $GM_S$ | $1.11 \times 10^{11}\text{ km}^3/\text{s}^2$ | $\pm 0.51 \times 10^{11}\text{ km}^3/\text{s}^2$ | $n_E^2 a_E^3 - n_M^2 a_M^3$ |
| Earth $GM_E$ | $4.023 \times 10^5\text{ km}^3/\text{s}^2$ | $\pm 0.095 \times 10^5\text{ km}^3/\text{s}^2$ | $n_M^2 a_M^3$ (massless-Moon model; physically $G(M_E + M_M)$) |
| Sun-to-Earth mass ratio $M_S / M_E$ | $2.76 \times 10^5$ | $\pm 1.27 \times 10^5$ | $GM_S / GM_E$ |
| Implied Earth surface gravity $g_E$ | $9.89\text{ m/s}^2$ | $\pm 0.23\text{ m/s}^2$ | $GM_E / R_E^2$ (recovered purely from lunar motion & parallax) |
| Mean Earth orbital speed $v_E$ | $28.1\text{ km/s}$ | $\pm 4.3\text{ km/s}$ | $n_E a_E$ |
| Mean Moon orbital speed $v_M$ | $1.020\text{ km/s}$ | $\pm 0.008\text{ km/s}$ | $n_M a_M$ |
| Moon physical radius $R_M$ | $1{,}582\text{ km}$ ($0.2480\,R_E$) | $\pm 50\text{ km}$ ($\pm 0.0078\,R_E$) | $1737.4\,k_M\text{ km}$ (free without prior) |
| Lunar horizontal parallax $\pi_M$ | $56.76'$ | $\pm 0.45'$ | $\arcsin(R_E / a_M)$ |
| Implied solar horizontal parallax $\pi_S$ | $9.33''$ | $\pm 1.43''$ | $\arcsin(R_E / a_E)$ (omitted from Sun observation model) |
| Implied parallactic inequality amplitude | $2.22'$ ($133.5''$) | $\pm 0.34'$ ($\pm 20.4''$) | $\approx 0.236\,(a_M / a_E)$ in ecliptic longitude |
| Observer latitude $\varphi$ | $55^\circ 56' 54.2''$ | $\pm 9.1''$ | $\varphi_0 + \Delta\varphi$ (absorbs ~2.5′ of Tycho's declination frame) |
| Cassini refractivity $N_1$ | $2.317 \times 10^{-4}$ | $\pm 0.021 \times 10^{-4}$ | $2.9 \times 10^{-4}\,k_r$ |
| Cassini atmosphere height $h$ | $3.23\text{ km}$ ($5.07 \times 10^{-4}\,R_E$) | $\pm 0.08\text{ km}$ ($\pm 0.12 \times 10^{-4}\,R_E$) | $1.3 \times 10^{-3}\,k_h\,R_E$ |

Across the **492 fitted Moon–star sextant distances**, the median absolute
residual is **$1.09'$**, and **95% lie within $6.1'$** (11 exceed $10'$,
including one source recording error `m96a:317` at $-22.7^\circ$, all bounded
automatically by Huber weighting without deleting a single reading).

![Tycho's Moon-star sextant distance residuals](results/figures/moon_distance_residuals.png)

### 6.2 Why we report three uncertainty measures: formal error, $\chi^2$ profile, and year jackknife

A single error bar cannot tell the whole story for 16th-century naked-eye data.
We report three complementary measures, each answering a different question:

1. **Formal $1\sigma$ error ($\pm 21.57\text{ M km}$)** — from the inverse normal
   matrix $N^{-1}$ at the solution. It assumes a quadratic objective near the
   minimum and **statistically independent** residuals after removing the fitted
   campaign zeros. Because the parallactic inequality scales as $1/a_E$ (not
   $a_E$), the likelihood is asymmetric — steeper on the near side than the far
   side — so a symmetric $\pm\sigma$ error is only a local linear approximation.
2. **$\chi^2$ profile ($\Delta F = 1$: $123.3$–$166.5\text{ M km}$; $\Delta F = 4$:
   $108.6$–$203.8\text{ M km}$)** — holds $a_E$ fixed at 13 grid values from 80
   to 300 M km and refits all other 397 parameters with frozen weights, clocks,
   and $\tau$. This captures the exact **non-Gaussian asymmetry** of $1/a_E$ and
   all nonlinear parameter degeneracies (such as trade-offs with $a_M$, lunar
   elements, and sextant campaign zeros). Still, like the formal error, it
   assumes the noise model is exact and readings across different campaigns are
   independent.
3. **22-year leave-one-year-out jackknife ($\pm 70.4\text{ M km}$; $1\sigma$ in
   $1/a_E$: $101.6$–$228.7\text{ M km}$)** — drops one entire observing year at a
   time and refits all parameters through the outer fixed-point loop, without
   ever consulting modern astronomy. It answers two crucial questions that the
   formal error and $\chi^2$ profile **cannot**:
   - **How large are real year-to-year systematics?** Correlated errors within a
     year (seasonal refraction anomalies, sextant zero drifts, clock habits, or
     errors in the specific catalogue stars observed that season) do not average
     down like independent white noise. The jackknife error is ~3× wider than
     the formal error, giving an honest empirical bound on those unmodelled
     year-to-year effects.
   - **Is the distance driven by a single anomalous year?** Leaving out each year
     exposes exactly which years carry the measurement and whether the remaining
     years still agree on a finite distance.

### 6.3 $\chi^2$ profile ($\Delta F$ above minimum)

| $a_E$ (M km) | 80 | 90 | 100 | 110 | 120 | 130 | 140 | 150 | 160 | 170 | 200 | 250 | 300 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\Delta F$ | 25.28 | 13.95 | 7.30 | 3.46 | 1.34 | 0.32 | 0.00 | 0.15 | 0.59 | 1.22 | 3.67 | 8.02 | 11.84 |

Minimum near $141.3\text{ M km}$; $\Delta F = 1$ at **123.3** and **166.5 M km**;
$\Delta F = 4$ at **108.6** and **203.8 M km**. Holding $a_E = 1000\text{ M km}$
(effectively removing the parallactic inequality) costs $\Delta F = 30.1$; at
$10{,}000\text{ M km}$ the cost is $\ge 36$.

### 6.4 Year jackknife (22 years) and lunar phase sampling

Because the parallactic inequality ($\propto -\sin D$) flips sign between first
quarter (waxing, $D < 180^\circ$) and last quarter (waning, $D > 180^\circ$), a
year whose sextant distances all fall on one side of full Moon cannot separate
the inequality from the sextant's campaign zero. Only years with **both waxing
and waning** coverage carry strong leverage:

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
any one keeps $a_E$ between 139.95 and 147.67 M km. Dropping 1595 (58% of the
information) shifts $a_E$ to $200.8\text{ M km}$ and dropping 1594 (11.7%) shifts
it to $177.7\text{ M km}$ — demonstrating both that the signal persists without
any single year (even without 1595, Tycho's logs still demand a finite distance,
and across all 22 years $1/a_E$ sits **$2.6\sigma$ above zero**) and that Method
A's precision rests heavily on the balanced 1594–1595 campaigns.

![22-year leave-one-year-out jackknife and lunar phase coverage](results/figures/jackknife_and_coverage.png)

### 6.5 Self-consistency control

Replacing every reading with the noiseless prediction of the model itself at
$a_E = 149.6\text{ M km}$ and running the identical blind procedure from scratch
returns **$150.85 \pm 3.44\text{ M km}$** ($\Delta F = 1$ at 149.25–151.64 M km),
confirming the pipeline introduces no systematic bias on its own sky.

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
