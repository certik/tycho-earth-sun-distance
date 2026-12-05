# Measuring the Distance to the Sun from Tycho Brahe's 16th-Century Notebooks

Between 1576 and 1597, working on the Danish island of Hven without a single telescope, Tycho Brahe compiled the most accurate naked-eye astronomical record in history. With giant brass quadrants, armillary spheres, and sextants, he and his assistants measured the Sun, Moon, planets, and stars to about one arcminute — roughly the thickness of a coin held at arm's length.

Yet Tycho got one fundamental number spectacularly wrong. Following Ptolemy and Aristarchus, he believed the Sun lay only about **1,150 Earth radii** away — roughly **7.3 million kilometers**, twenty times too close. Direct solar parallax is far too small to see with the naked eye, so it seemed obvious that naked-eye observations could never tell how far away the Sun really is.

It turns out that was wrong. The true Earth–Sun distance was sitting inside Tycho's observation logs the entire time — not in direct parallax of the Sun, but in the Sun's subtle gravitational tug on the Moon.

Using **only** Tycho's transcribed 1576–1597 notebooks, his 1601 star catalogue, and Newton's law of gravity — with **zero** modern astronomy — a blind 3-body N-body fit recovers:

- **Earth–Sun distance:** **$141.0 \pm 21.6\text{ million km}$** ($22{,}108 \pm 3{,}382$ Earth radii, formal $1\sigma$)
- **Asymmetric $\chi^2$ profile:** $1\sigma$ interval **$123.3$–$166.5\text{ M km}$** ($2\sigma$: **$108.6$–$203.8\text{ M km}$**)
- **22-year leave-one-year-out jackknife:** $1\sigma$ interval **$101.6$–$228.7\text{ M km}$** ($1/a_E$ is $2.6\sigma$ above zero across all 22 years)

For comparison outside the procedure, the modern astronomical unit is **149.6 million km** — within 6% (and $0.4\sigma$) of what falls straight out of 16th-century naked-eye observations.

![Stage 4 blind distance scan and Stage 5 chi-squared profile](results/figures/ae_chi2_profile.png)

Everything — the transcribed Latin notebooks (browsable online alongside the original scans and typeset facsimiles at [certik.github.io/tycho-notebooks](https://certik.github.io/tycho-notebooks/), source in [`tycho-notebooks`](https://github.com/certik/tycho-notebooks)), the curated observation tables, the line-by-line audit, the standalone Fortran N-body fitter, and the pure-Fortran plotting code — is open and reproducible in [`tycho-earth-sun-distance`](https://github.com/certik/tycho-earth-sun-distance) (with the full specification in [`METHOD.md`](METHOD.md)).

---

## The "Alien Physicist" Rule

Whenever someone extracts a delicate signal from 440-year-old naked-eye data, there is an obvious danger: accidentally leaking modern knowledge into the pipeline. If you calibrate Tycho's clocks with JPL DE441, look up star positions in Hipparcos, or initialize an orbit fit near modern values, it is dangerously easy to "recover" 150 million km from your own assumptions.

To make that impossible, we imposed a strict **alien physicist rule**: imagine handing Tycho's logbooks and star catalogue to an alien who knows Newtonian mechanics, geometry, and optics, and knows the Earth's radius $R_E$ as a unit of length — and **nothing else about our Solar System**.

Allowed inputs:
1. **Tycho's raw observation notebooks** (1576–1597, Volumes X–XIII of Dreyer's *Opera Omnia*, transcribed into Markdown and browsable side by side with the scans at [certik.github.io/tycho-notebooks](https://certik.github.io/tycho-notebooks/)).
2. **Tycho's own 1601 star catalogue** (1,004 stars, with all modern Hipparcos comparison columns stripped).
3. **Basic physics:** 3-body Newtonian gravity, geometry of an illuminated sphere, Cassini's homogeneous-atmosphere refraction model, first-order annual aberration (with a freely fitted scale factor), and $R_E = 6378.137\text{ km}$ solely to express final lengths in kilometers.

Forbidden: no JPL ephemeris, no Hipparcos star positions, no planetary masses, no modern Solar System constants, no $\Delta T$, no modern refraction tables, not even Uraniborg's longitude. An automated audit checks every single one of the **16,242** exported readings back to its exact line in the Latin transcription, and verifies that zero modern astronomy files or constants exist anywhere in the codebase.

---

## How Can Naked-Eye Data Measure 150 Million Kilometers?

Not through solar parallax. In fact, we explicitly **switch off the Sun's diurnal parallax** in the observation model. Tycho's Sun readings have ~1′ systematics (from refraction and instrument zero drifts) that could otherwise impersonate solar parallax and bias $a_E$. Turning solar parallax off guarantees that the Sun's readings determine only the Sun's direction and orbital shape — never its distance.

Instead, the measurement comes from the Moon's dynamics — specifically the **parallactic inequality**.

The Sun pulls slightly harder on the Moon when the Moon is on the sunward side of the Earth than when it is on the far side. Over a synodic month, that tidal asymmetry causes the Moon to lag behind its mean place near first quarter and run ahead near last quarter. In Newtonian 3-body perturbation theory, this shifts the Moon's ecliptic longitude in proportion to:

$$\Delta\lambda_{\text{par}} \propto -\frac{a_M}{a_E}\,\sin D$$

where $D$ is the Moon's elongation from the Sun and $a_M / a_E$ is the ratio of the Moon's distance to the Sun's (more precisely, $\approx -0.236\,(a_M/a_E)\,\sin D$ once higher-order terms in the month-to-year ratio $m = n_E/n_M$ are included). Halving the Sun's distance doubles the perturbation.

We do **not** assume how big this shift is beforehand — at Tycho's classical $1{,}150\,R_E$ it would exceed $40'$, whereas for a distant Sun it could be only a couple of arcminutes or less. Nor do we hardcode any analytical lunar theory: Sun, Earth, and Moon simply move under their mutual Newtonian gravity in a 4th-order symplectic N-body integration, and the parallactic inequality emerges directly from the equations of motion with $a_E$ as a free parameter.

Together, two lunar effects give the Sun's distance in Earth radii:
1. **Lunar diurnal parallax** (~57′, easily measured by Tycho) fixes the Earth–Moon distance $a_M$ in Earth radii ($\approx 60.6\,R_E$).
2. **The parallactic inequality** fixes the ratio $a_M / a_E$ ($\approx 1/365$).
3. Multiplying them gives $a_E$ in Earth radii ($\approx 22{,}100\,R_E$).

Only *after* the fit settles at $a_E \approx 141\text{ M km}$ do we see why Tycho never noticed the effect by eye: at that distance, the parallactic inequality turns out to have an amplitude of just **$\approx 2.2'$** (about 4 minutes of lunar motion), sitting right beside Tycho's ~1′ single-reading scatter, while the omitted solar diurnal parallax turns out to be only **$\approx 9.3''$**.

---

## Why Moon–Star Sextant Distances (and How We Tamed 16th-Century Clocks)

Tycho observed the Moon with quadrants, armillary spheres, and sextants. For measuring a subtle $2'$ tidal shift in lunar longitude, **sextant distances between the Moon and bright catalogue stars** are by far the cleanest observables in the notebooks:

- A sextant distance is a **differential measurement**: one angle, on one instrument, between the Moon's lit near limb and a nearby star at the same instant.
- Because both objects are measured together, the reading is insensitive to how the instrument is pointed, to polar alignment, and to meridian zeros.
- We exclude distances measured across the lunar disk to the far limb (where any limb-radius bias couples directly to waxing/waning phase) and unnamed-limb distances within $20^\circ$ of the Moon's line of horns (where near vs. far flips ambiguously).

That leaves **10,539 fitted readings** across 1576–1597:
- **10,046 Sun readings** (meridian altitudes, off-meridian altitudes, declinations, azimuths) fixing Earth's orbit, latitude, refraction, and instrument zeros.
- **492 Moon–star sextant distances** (to 28 of Tycho's catalogue stars) + **1 independent lunar diameter** fixing the Moon's orbit, $a_M$, $R_M$, and $a_E$.

And what about the **clocks**? Because the Moon moves among the stars at $\approx 0.55'/\text{min}$, a few minutes of clock error looks just like a $2'$ shift in lunar longitude. Worse, Tycho sometimes printed "corrected" times that he had computed backward from his own lunar model — using those would circularly bake Tycho's own model into the timestamps.

Our rule is strict: we use **raw mechanical clock times only**, split sessions at documented physical clock resets, and calibrate every night's clock exclusively from **1,512 armillary hour-angle readings of Tycho's catalogue stars** taken on the same nights (35 catalogue stars in total). Daytime Sun clocks are calibrated solely against the fit's own Sun orbit during Stage 5.

---

## Building the Solar System from Scratch: The Five-Stage Blind Fit

The standalone Fortran fitter (`app/tycho_fit.f90`) starts with **no prior orbit, no prior distance, and no daytime clocks**, and bootstraps the Sun–Earth–Moon system in five stages:

### Stage 1 — Recovering the Sun's orbit from nothing

Take the 2nd–98th percentile range of all 4,027 Sun meridian altitudes ($11.15^\circ$ in winter to $57.87^\circ$ in summer): half that span immediately gives a starting obliquity of $23.36^\circ$. Starting from a circle at Tycho's placeholder $a_E = 1{,}150\,R_E$, the fitter launches 12 circular starts around the sky and releases eccentricity from every circle across 4 perihelion directions. Five independent starts collapse onto the exact same global minimum, dropping the median Sun residual from **$16.3'$** (circle) to **$0.82'$** (ellipse) and recovering $e = 0.01676$, obliquity $23.50^\circ$, and a sidereal year of $365.2569\text{ d}$.

![Stage 1: Recovering the Sun's orbit from nothing](results/figures/stage1_sun_buildup.png)

### Stages 2 & 3 — Building the Moon's 3-body orbit

Next, the code locates the densest 10-day window of Moon readings across all 22 years (644 readings centered on 11 February 1595 Julian) and fits a pure geocentric Kepler ellipse from 72 circular starts. Releasing eccentricity collapses the 10-day lunar residuals by a factor of 25, from **$52.0'$** down to **$2.12'$**.

Then **3-body solar gravity is switched on** and the Moon window is doubled step by step from $\pm 5$ days out to $\pm 400$ days, freeing the lunar mean motion $n_M$ and Earth–Moon distance $a_M$ (which immediately locks onto $\approx 60\,R_E$ via lunar diurnal parallax).

And here something telling happens: turning on solar gravity first *improves* the 10-day fit ($2.12' \to 1.99'$), yet as the window widens to a full year ($\pm 400\text{ d}$), the median residual **climbs to $6.43'$**. Why? Because $a_E$ is still parked at Tycho's classical $1{,}150\,R_E$ — making the model's parallactic inequality nearly **20× too large** ($\approx 43'$)!

![Stages 2 and 3: Building the 3-body Moon orbit](results/figures/stage23_moon_buildup.png)

### Stage 4 — The "Aha!" scan across two orders of magnitude

Now the procedure scans $a_E$ across 14 values spanning two orders of magnitude — from Tycho's $1{,}150\,R_E$ ($7.3\text{ M km}$) out to $100{,}000\,R_E$ ($638\text{ M km}$) — refitting both orbits and instrument zeros at every point (Panel A of the opening figure above):

- At Tycho's $7.3\text{ M km}$, the excessive solar tide leaves a median residual of $1.288'$.
- As the Sun moves outward, the median residual drops monotonically all the way to a clear minimum at **$22{,}000\,R_E$ ($140.3\text{ M km}$, $1.057'$)**, and then climbs back up toward $638\text{ M km}$ ($1.074'$) where the parallactic inequality disappears.

Even in this coarse blind scan, Tycho's data reject Tycho's own distance decisively and point straight to ~140 million km.

### Stage 5 — Full 398-parameter calibration and outer fixed point

Finally, Stage 5 enables the full physical model (398 active parameters: 14 Earth/Moon orbital elements, free Moon radius $k_M$, Cassini refraction $(k_r, k_h)$, observer latitude $\Delta\varphi$, global and yearly instrument zeros, free annual aberration factor $f$, lit-limb geometry, and 375 campaign random-effect zero slots across 114 observing campaigns separated by $>5$-day gaps), applies the Method A selection (10,539 readings), and calibrates in three steps:

1. **4 daytime Sun clock passes:** halving the global RMS from $41.2'$ to $22.5'$.
2. **6 expectation–maximization passes** learning how much each instrument's zero drifts from campaign to campaign ($\tau_{\text{alt}}$, $\tau_{\text{dec}}$, $\tau_{\text{dist}}$).
3. **70 outer fixed-point passes** alternating Huber robust reweighting, group scatters $\sigma_g$, campaign spreads $\tau$, and full Levenberg–Marquardt fits until three consecutive passes settle to $\Delta a_E \le 1000\text{ km}$ and objective span $\le 0.01$.

![Stage 5 calibration: daytime clocks and campaign spreads](results/figures/stage5_progression.png)

![Stage 5 outer fixed-point convergence](results/figures/outer_convergence.png)

At convergence, **$a_E = 141.006 \pm 21.57\text{ M km}$**, and across all 492 Moon–star sextant distances the median absolute residual is **$1.09'$** (with 95% within $6.1'$ and every gross recording error bounded automatically by Huber weights without deleting a single observation).

![Moon-star sextant distance residuals](results/figures/moon_distance_residuals.png)

---

## Bonus Physics: What Else Falls Out of Tycho's Logs

Because the fitter solves the full 3-body problem from scratch, the Earth–Sun distance is far from the only fundamental constant that emerges from Tycho's 16th-century numbers. Using $R_E = 6378.137\text{ km}$ solely to express lengths in kilometers, the same converged fit directly measures:

| Physical constant | Measured from Tycho's logs | Formal $1\sigma$ | Notes |
|---|---:|---:|---|
| Earth–Sun distance $a_E$ | **$141.01\text{ M km}$** ($22{,}108\,R_E$) | $\pm 21.57\text{ M km}$ | $\chi^2$ profile $1\sigma$: $123.3$–$166.5\text{ M km}$ |
| Earth–Moon distance $a_M$ | **$386{,}344\text{ km}$** ($60.57\,R_E$) | $\pm 3{,}039\text{ km}$ | Osculating semi-major axis at epoch $t_0$ |
| Distance ratio $a_E / a_M$ | **$365.0$** | $\pm 55.9$ | From the parallactic inequality |
| Sidereal year $T_E$ | **$365.25640\text{ d}$** | $\pm 0.00023\text{ d}$ | $2\pi / n_E$ |
| Earth orbital eccentricity $e_E$ | **$0.0167461$** | $\pm 0.0000094$ | |
| Obliquity $i_E$ (1601.0 equator) | **$23^\circ 29' 36.9''$** | $\pm 1.4''$ | |
| Solar $GM_S$ | **$1.11 \times 10^{11}\text{ km}^3/\text{s}^2$** | $\pm 0.51 \times 10^{11}$ | $n_E^2 a_E^3 - n_M^2 a_M^3$ |
| Earth $GM_E$ | **$4.023 \times 10^5\text{ km}^3/\text{s}^2$** | $\pm 0.095 \times 10^5$ | $n_M^2 a_M^3$ (physically $G(M_E + M_M)$) |
| Sun-to-Earth mass ratio $M_S / M_E$ | **$2.76 \times 10^5$** | $\pm 1.27 \times 10^5$ | $GM_S / GM_E$ |
| **Implied Earth surface gravity $g_E$** | **$9.89\text{ m/s}^2$** | $\pm 0.23\text{ m/s}^2$ | **$GM_E / R_E^2$ — from naked-eye Moon data alone!** |
| Mean Earth orbital speed $v_E$ | **$28.1\text{ km/s}$** | $\pm 4.3\text{ km/s}$ | $n_E a_E$ |
| Mean Moon orbital speed $v_M$ | **$1.020\text{ km/s}$** | $\pm 0.008\text{ km/s}$ | $n_M a_M$ |
| Moon physical radius $R_M$ | **$1{,}582\text{ km}$** ($0.248\,R_E$) | $\pm 50\text{ km}$ | Free without prior |
| Lunar horizontal parallax $\pi_M$ | **$56.76'$** | $\pm 0.45'$ | $\arcsin(R_E / a_M)$ |
| Implied solar parallax $\pi_S$ | **$9.33''$** | $\pm 1.43''$ | $\arcsin(R_E / a_E)$ (omitted from fit) |
| Cassini refractivity $N_1$ | **$2.317 \times 10^{-4}$** | $\pm 0.021 \times 10^{-4}$ | Fitted from low-altitude Sun/Moon readings |

One honest physical caveat: because an alien cannot determine the Earth–Moon mass ratio $M_M / M_E$ from Tycho's logs, the model treats the Moon as massless ($M_M = 0$). In 3-body mechanics the Sun's octupole tide scales as $(M_E - M_M)/(M_E + M_M)$, which is $1$ for a massless Moon versus $0.976$ for the real $M_M / M_E = 1/81$. Including the Moon's finite mass lowers the fitted $a_E$ by 2.5%, from $141.0$ to $137.5\text{ M km}$.

---

## Can We Trust It? Uncertainties, Jackknife, and Self-Consistency

With 16th-century naked-eye observations, a single symmetric error bar is never the whole story. We compute three complementary uncertainty measures:

1. **Formal $1\sigma$ error ($\pm 21.6\text{ M km}$):** from the inverse normal matrix at the solution. Fast and local, but assumes Gaussian symmetry in $a_E$ and statistically independent errors across campaigns.
2. **$\chi^2$ profile ($1\sigma$: $123.3$–$166.5\text{ M km}$; $2\sigma$: $108.6$–$203.8\text{ M km}$):** holds $a_E$ fixed on a 13-point grid from 80 to 300 M km and refits all other 397 parameters. Because the parallactic inequality scales as $1/a_E$, the likelihood is noticeably steeper on the near side than the far side — and pushing the Sun out to $1000\text{ M km}$ (turning off the inequality) costs $\Delta F = 30.1$ ($\ge 36$ at $10{,}000\text{ M km}$).
3. **22-year leave-one-year-out jackknife ($1\sigma$ in $1/a_E$: $101.6$–$228.7\text{ M km}$):** drops one entire observing year at a time and refits from scratch through the outer fixed-point loop, without ever consulting modern astronomy.

Why bother with a 22-year jackknife? Because it answers two questions the formal error and $\chi^2$ profile *cannot*:

- **How big are real year-to-year systematics?** Seasonal weather anomalies, sextant zero drifts, or errors in the particular catalogue stars observed in a given season correlate within a year and do not average down like independent white noise. The jackknife error is ~3× wider than the formal error, giving an honest empirical bound on those unmodelled effects.
- **Is the result driven by a single lucky year?** Because the parallactic inequality ($\propto -\sin D$) flips sign between waxing (first quarter) and waning (last quarter), only years with **both** waxing and waning Moon–star distances can separate the tidal signal from a constant sextant zero.

![22-year leave-one-year-out jackknife and lunar phase coverage](results/figures/jackknife_and_coverage.png)

As the jackknife figure shows, Tycho's extraordinarily rich **1595** campaign (190 Moon–star distances: 111 waxing, 79 waning) supplies **58%** of the total information. Dropping 1595 shifts $a_E$ to $200.8\text{ M km}$, and dropping 1594 (11.7% of the information) shifts it to $177.7\text{ M km}$. Crucially, **even without 1595**, the remaining 21 years still demand a finite Sun distance — and across all 22 years, $1/a_E$ sits **$2.6\sigma$ above zero**.

Finally, as a **self-consistency control**, we replaced every reading with the noiseless prediction of the model itself at $a_E = 149.6\text{ M km}$ and ran the identical blind pipeline from scratch. It returned **$150.9 \pm 3.4\text{ M km}$** ($\Delta F = 1$: $149.3$–$151.6\text{ M km}$), confirming that the blind build-up and outer loop introduce no systematic bias on their own sky.

---

## Open, Reproducible, and Pure Fortran

Anyone can verify and reproduce the entire pipeline directly from Tycho's transcribed logs using [`pixi`](https://pixi.sh), Python 3.12+, and `gfortran` (with OpenMP):

```sh
git clone https://github.com/certik/tycho-notebooks
git clone https://github.com/certik/tycho-earth-sun-distance
cd tycho-earth-sun-distance

# Export from tycho-notebooks, audit every value against its cited line,
# compile Fortran, and run internal physics self-tests
pixi run verify

# Run the blind Method A fit + 13-point chi^2 profile (skips 22-year jackknife)
pixi run fit-nojack

# Regenerate all 7 SVG & PNG figures in pure Fortran via fpm + fplotlib
pixi run plot
```

A fun engineering footnote: all seven figures in this post are generated directly in pure Fortran using [`fpm`](https://fpm.fortran-lang.org) and [`fortran-lang/fplotlib`](https://github.com/fortran-lang/fplotlib) — and while rendering the PNGs with `gfortran 16.1.0`, we stumbled onto a genuine `-O2` GCC compiler bug in the `-foptimize-crc` pass that turned `fplotlib`'s `crc32` loop into an infinite loop (worked around with `-fno-optimize-crc` and reported in [fortran-lang/fplotlib#146](https://github.com/fortran-lang/fplotlib/issues/146)).

Four and a half centuries later, Tycho Brahe's naked-eye notebooks still hold up under modern numerical orbital mechanics — not just to map the planets as Kepler famously did, but to weigh the Earth and measure the distance to the Sun.

### Links

- **Tycho Brahe's observation notebooks (browsable website):** [certik.github.io/tycho-notebooks](https://certik.github.io/tycho-notebooks/) — every Latin transcription side by side with the original printed scans and typeset facsimiles (Volumes X–XIII of *Opera Omnia*, 1576–1598).
- **Notebooks source repository:** [`certik/tycho-notebooks`](https://github.com/certik/tycho-notebooks) — Markdown transcriptions, LaTeX facsimile renderer, and static site generator.
- **Analysis repository & full specification:** [`certik/tycho-earth-sun-distance`](https://github.com/certik/tycho-earth-sun-distance) — see [`METHOD.md`](METHOD.md) for every extraction rule, parameter table, star coordinate, and implementation detail.
