# Raw observation tables (`data/observations/*.tsv`)

This directory holds all 86 tab-separated observation tables extracted from the Latin
transcriptions of Tycho Brahe's *Thesaurus observationum* (J. L. E. Dreyer,
*Tychonis Brahe Dani Opera Omnia*, vols. X–XIII, Hven 1576–1597) in the companion
repository [`tycho-notebooks`](https://github.com/certik/tycho-notebooks).

Each row represents **one printed number** in the notebooks, together with the
interpretation stated by the logbook's headings, table columns, and Latin remarks.
Every row cites its exact Markdown file and 1-based line number in
`tycho-notebooks/transcriptions/`, pinned by SHA-256 in
`data/notebooks_manifest.json`. `src/audit_markdown.py` checks every exported
reading against that cited line.

## File naming

- `s76`–`s97`, `s86*`–`s95*` — Sun sections (and combined early 1576–1580 raw files).
- `m84*`–`m97*` — Moon sections.
- `*x.tsv` — yearly supplements (Sun, Moon, and clock-star readings printed inside
  planetary or comet chapters).

## Schema

| Column | Meaning |
|---|---|
| `file`, `line` | Markdown file in `tycho-notebooks/transcriptions/` and 1-based line of the printed value |
| `date` | Civil date of the reading (Julian calendar as Tycho dates it; evening readings past midnight get the next date) |
| `time` | Written local time, 24 h (`HH:MM[:SS]`); empty for untimed meridian readings |
| `time_raw`, `time_kind` | Time as printed; `clock` (raw clock reading), `corr` (Tycho's corrected time), `approx` (approximate wording such as *tunc*, *circa*) |
| `body`, `name`, `point` | `sun`, `moon`, `star` (or planet); star name as printed; `center`, `upper`, `lower`, `east`, `west`, `north`, `south` |
| `quantity` | `alt_merid`, `alt`, `decl`, `azimuth`, `hour_angle`, `ra_diff`, `distance`, `diameter`, `transit_time`, `other` |
| `value_raw`, `unit` | Value as printed; `deg` (`D M S`), `min` (`M S`), `time` (hours/minutes of time, converted at 15°/h for hour angles and RA differences) |
| `dir` | `N`/`S` for printed *B.*/*A.*, `E`/`W` for *orient.*/*occid.* |
| `ref_body`, `ref_name`, `ref_point` | Reference object of a `distance` or `ra_diff` |
| `instrument`, `pinnule`, `remark` | As printed in the logbook |
| `note` | Source-based interpretation notes and structured markers below |

## Rules and markers read by `src/notebook.py`

1. **Values.** Fractions use Unicode glyphs (`½ ¼ ¾ ⅓ ⅔ ⅙ ⅚ …`). A value or time
   containing `?`, `…`, `[ ]`, or a range is not fully legible and is skipped.
   Where degrees are printed once at the top of a column and only minutes below,
   `full D M` in `note` supplies the complete reading.
2. **Raw clock times only.** Only raw clock readings (`time_kind = clock` or
   `approx`) are used. Where a `corr` row records the raw clock time beside it in
   `note` (`clock HH:MM[:SS]`, with `(next day` or `(previous day` across
   midnight), that raw clock time is used. A `corr` row without a raw clock time,
   a `[given time: …]` (computed in a reduction or not a clock reading),
   `times declared corrected`, or `[timing basis unresolved: …]` has its time
   withheld. None of Tycho's clock corrections is ever used.
3. **Excluded rows.** Rows marked `duplicate`, `unusable`, `[unsupported: …]`
   (observables outside the 3-body model, such as planet distances or eclipse
   illuminated-part midpoints), or observed away from Hven (`[not Hven: …]`,
   Gellius, Wittenberg, Rostock, …) are excluded.
4. **Unnamed limbs and signs.** Where Tycho did not name a limb (`point = center`
   with no mention of *centr* in the source line or note), it is exported as
   unnamed (`n` for distances, `v` for Moon altitudes/declinations) for the fit to
   resolve from the model's own geometry. Where no N/S or E/W sign is printed, the
   row is exported unsigned (`?`) for the fit to choose.
5. **Derived values (`src/provenance.py`).** Diameters printed within 15 lines of
   an upper+lower limb pair on the same date, and equatorial distances printed on
   the same line as the Moon's hour angle, are excluded structurally so no reading
   is counted twice.
6. **Clock sessions.** Sessions split at pauses exceeding 3 hours, at documented
   physical clock resets (`data/clock_resets.tsv`), and across separately collected
   source records (`data/clock_regimes.tsv`), and join across files where the logs
   prove the same physical clock was read (`data/clock_links.tsv`).
