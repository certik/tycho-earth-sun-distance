# Earth–Sun Distance from Tycho Brahe's Notebooks Alone (Method A)

**Can someone who knows physics, but nothing about our Solar System, determine the
distance from the Earth to the Sun from Tycho Brahe's naked-eye observing notebooks
alone?**

This standalone repository answers that question with **Method A** (the Moon's
sextant distances to Tycho's catalogue stars, together with all of Tycho's Sun
readings, Hven 1576–1597):

- **Earth–Sun distance:** **141.0 million km** (22,108 Earth radii; `results/fit_nojack.log`)
- **Formal 1σ uncertainty:** ± 21.6 million km
- **χ² profile ΔF = 1 interval:** **123.3 – 166.5 million km** (ΔF = 4: 108.6 – 203.8)
- **22-year leave-one-year-out jackknife:** ± 70.4 million km (1σ in $1/a_E$: 101.6 – 228.7 million km)
- **Self-consistency control** (same procedure on the model's own noiseless sky at 149.6 M km): **150.9 ± 3.4 million km**

Nothing from modern astronomy enters any step of the pipeline: **no JPL ephemeris,
no modern star catalogue, no planetary masses, no modern Solar System constants,
no $\Delta T$, and no Uraniborg longitude**. The only inputs are:

1. The Latin transcriptions of Tycho Brahe's observation logs in the companion
   repository [`tycho-notebooks`](https://github.com/certik/tycho-notebooks)
   (*Opera Omnia*, vols. X–XIII, Hven 1576–1597).
2. Tycho Brahe's own 1601.0 star catalogue (`data/tycho_catalogue.tsv`, Kepler's
   1627 edition as transcribed by Verbunt & van Gent 2010, with all modern
   Hipparcos comparison columns stripped).
3. Physics: Newtonian 3-body gravity, geometry of an illuminated sphere, Cassini's
   homogeneous atmosphere refraction, first-order annual aberration (with a freely
   fitted scale factor), and the Earth's radius as the unit of length.

## How it works

The Sun pulls slightly harder on the Moon on the sunward side of the Earth than on
the far side, shifting the Moon's longitude in proportion to $-(a_M / a_E)\sin D$
(the **parallactic inequality**). Without assuming its amplitude in advance, we
fit a full Newtonian 3-body (Sun–Earth–Moon) N-body integration from scratch across
22 years of Tycho's logs; at the fitted distance ($a_E \approx 22{,}108\,R_E$),
this tidal signal turns out to be $\approx 2.2'$ (comparable to Tycho's ~1′
single-reading scatter):

- **The Sun's orbit** (year, eccentricity, perihelion, obliquity) is fixed by
  10,046 Sun readings. The Sun's diurnal parallax ($R_E / a_E$) is intentionally
  omitted so ~1′ Sun systematics cannot bias $a_E$, leaving only the Moon's
  dynamics to measure the Sun's distance.
- **The Moon's orbit and $a_E$** are fixed by **492 sextant distances** from the
  Moon's lit near limb to 28 of Tycho's catalogue stars (plus 1 independent lunar
  diameter). A sextant distance is a *differential measurement* — one angle between
  two objects at the same instant, insensitive to instrument pointing or polar
  alignment.
- **Night clocks** come exclusively from **1,512 hour angles of Tycho's catalogue
  stars** read on the armillary spheres during the same nights.

See **[METHOD.md](METHOD.md)** for the complete, self-contained specification: the
"alien" motivation, exact data-extraction rules from the Markdown logs, clock
reduction, 3-body model, 5-stage blind build-up from nothing, full results,
constants, the 35 catalogue stars used, and all source files.

## Figures (pure Fortran via `fpm` + `fplotlib`)

All seven figures (covering Stages 1–5 step by step, the $\chi^2$ profile,
Moon–star residuals, outer-loop convergence, and the 22-year jackknife) are
generated directly from the Method A outputs by
[`app/plot_results.f90`](app/plot_results.f90) using
[`fplotlib`](https://github.com/fortran-lang/fplotlib) via `fpm`:

```sh
fpm run plot_results --flag "-O2 -fno-optimize-crc -ffree-line-length-none"
```

*(Note: `-fno-optimize-crc` works around a GCC 16.1.0 `-foptimize-crc` bug in
`fplotlib_png`'s `crc32`; see [fortran-lang/fplotlib#146](https://github.com/fortran-lang/fplotlib/issues/146).)*

See **[METHOD.md](METHOD.md)** for the full illustrated walkthrough of every
stage (Stages 1 → 5) and a detailed discussion of the formal error, $\chi^2$
profile, and 22-year jackknife. Key figures:

![Earth–Sun distance blind scan and chi-squared profile](results/figures/ae_chi2_profile.png)

![22-year leave-one-year-out jackknife and lunar phase coverage](results/figures/jackknife_and_coverage.png)

![Moon–star sextant distance residuals](results/figures/moon_distance_residuals.png)

![Stage-5 outer fixed-point convergence](results/figures/outer_convergence.png)

## Quick start

Requirements: [pixi](https://pixi.sh) (manages Python and `gfortran`), or any
Python 3.12+ and `gfortran` with OpenMP, plus a local clone of
[`tycho-notebooks`](https://github.com/certik/tycho-notebooks).

```sh
# 1. Clone the companion transcription repository beside this one
git clone https://github.com/certik/tycho-notebooks ../tycho-notebooks

# 2. Export readings from tycho-notebooks + Tycho's star catalogue, audit every
#    value against its cited Markdown line, compile Fortran, and run self-tests
pixi run verify

# 3. Run Method A from scratch + 13-point chi^2 profile (skips 22-year jackknife, ~5-10 min)
pixi run fit-nojack

# 4. Run full Method A including the 22-year leave-one-year-out jackknife (~2-3 hours)
pixi run fit
# 5. Regenerate all SVG and PNG figures using fpm + fplotlib
pixi run plot
```

Without `pixi`:

```sh
python3 src/export_obs.py --notebooks ../tycho-notebooks --out build/obs.dat
python3 src/audit_markdown.py build/obs.dat build/audit_flags.tsv --notebooks ../tycho-notebooks --clocks
gfortran -O3 -march=native -ffp-contract=off -fopenmp -ffree-line-length-none \
    -J build -o build/tycho_fit src/fortran/constants_mod.f90 app/tycho_fit.f90
build/tycho_fit selftest
cd build && OMP_NUM_THREADS=4 OMP_STACKSIZE=64M TYCHO_JACK=0 ./tycho_fit obs.dat 2301976.5
cd .. && fpm run plot_results --flag "-O2 -fno-optimize-crc -ffree-line-length-none"
```

(On macOS, add `-Wl,-stack_size,0x20000000` to `gfortran`, or use `pixi run build-macos`.)

## Repository layout

| Path | Contents |
|---|---|
| `README.md` | Overview, motivation, quick start |
| `METHOD.md` | Complete standalone specification of Method A, extraction rules, model, fit, stars, sources, and results |
| `data/observations/*.tsv` | 86 curated observation tables (26,837 raw rows extracted from `tycho-notebooks`, line numbers verified against `transcriptions/*.md`) |
| `data/observations/README.md` | Schema and exact Markdown-to-TSV extraction rules |
| `data/tycho_catalogue.tsv` | Tycho Brahe's 1601.0 star catalogue (1,004 stars; pure Tycho columns only) |
| `data/tycho_star_ids.tsv` | Logbook star-name spellings mapped to catalogue Kepler numbers `K` |
| `data/clock_resets.tsv` | Documented physical clock resets splitting observing sessions |
| `data/clock_links.tsv` | Cross-file raw-clock links proven by the source logs |
| `data/clock_regimes.tsv` | Source-record boundaries within combined transcription files |
| `data/notebooks_manifest.json` | Pinned `tycho-notebooks` commit (`dd9582d`) and SHA-256 of every referenced Markdown file |
| `src/notebook.py` | Pure-Python logbook parser and raw-clock session builder |
| `src/provenance.py` | Structural filter excluding Tycho's derived diameters and RA differences |
| `src/export_obs.py` | Exports `build/obs.dat`, `build/obs.times.tsv`, and `build/obs.provenance.tsv` |
| `src/audit_markdown.py` | Audits every exported reading (value, date, time, limb, star) against `tycho-notebooks` |
| `fpm.toml` | Fortran Package Manager manifest (`tycho_fit` and `plot_results` with `fplotlib`) |
| `src/fortran/constants_mod.f90` | Pure math/physics constants (`PI`, `DAY_S`, `C_LIGHT_KMS`, `R_EARTH_KM`) |
| `app/tycho_fit.f90` | Standalone 3-body N-body Method A orbit fitter, χ² profiler, and year jackknife |
| `app/plot_results.f90` | Pure-Fortran figure generator using `fplotlib` (SVG + PNG) |
| `results/summary.json` | Published Method A solution, χ² profile, 22-year jackknife, and control check |
| `results/fit_nojack.log` | Complete verified from-scratch Method A + 13-point χ² profile run log |
| `results/jackknife.dat`, `results/moon_residuals.dat`, `results/sun_altm_doy.dat` | Plain-text tables of jackknife folds, 492 Moon–star residuals, and seasonal Sun meridian altitudes for plotting |
| `results/figures/*.{svg,png}` | Seven publication-ready Method A figures (Stages 1–5, profile, residuals, jackknife) generated by `fpm run plot_results` |
| `results/READINGS_AUDIT.md` | Line-by-line audit report for all 16,242 exported readings |
| `results/verify.py` | Automated end-to-end verification script |

## Licence

MIT Licence — see [LICENSE](LICENSE). Tycho Brahe's observations and Dreyer's
*Opera Omnia* are in the public domain.
