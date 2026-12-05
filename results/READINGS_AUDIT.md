# Audit: every reading verified against `tycho-notebooks`

All 16,242 exported readings in `build/obs.dat` (3,801 star-timed, 7,983 daytime
local time, 4,458 meridian altitudes) were checked programmatically against their
cited lines in `tycho-notebooks/transcriptions/*.md` (commit `dd9582d`):

```sh
python3 src/export_obs.py --out build/obs.dat
python3 src/audit_markdown.py build/obs.dat build/audit_flags.tsv --clocks
```

## Summary

| Check | Confirmed automatically | Reviewed by hand | Result |
|---|---:|---:|---|
| **Value** printed on cited line | 16,242 | 0 | **All 16,242 confirmed** |
| **Date** from heading or table day column | 16,209 | 33 | All match source text |
| **Time** (raw clock) printed at or near line | 10,574 | 24 | 20 from text; 4 Moon altitudes from neighbouring lines (stages 1–4 only) |
| **Limb** named at reading, in record, or inferred per note | 5,615 | 67 | All verified; 63 inferred from declination/meridian-altitude pairs (not fitted in Method A) |
| **Star** named at reading or in record | 1,134 | 22 | All printed |

How the 16,242 values appear on their cited lines:
- 15,742 exact table cells (or `<br>` sub-cells)
- 444 in prose lines
- 49 inside longer table cells
- 7 minute entries whose degrees are printed once above in the column

## Hand-reviewed flags

- **Dates (33):** 21 opening readings of `bookXI_moon_1588_pp254-267.md` continue
  the heading *DIE 26 DECEMBRIS* at the end of the 1588 Sun section; 12 readings
  in `bookXIII_sun_moon_1590_comet_supplement.md` stand under *Die ſequente*.
- **Times (24):** 12 printed further from the line or in prose (*iuxta horam*,
  *eodem tempore*, *minuto 10*, etc.); 4 approximate by source wording (*circa hæc
  tempora*); 4 Moon meridian altitudes of 23 March 1595 (first guess only; transit
  solved by fit); 4 Moon altitudes of 1586 (`m86:131, 764, 778, 785`) whose times
  were taken from neighbouring lines (stages 1–4 only; Method A fits no Moon
  altitudes).
- **Limbs and stars (89):** 26 printed in hyphenated or inflected forms missed by
  simple string matching (*occi-/dentalem*, *ab Arcturo*, *oc. limb.*, *bor.
  cornu*); 63 pairs of declinations or meridian altitudes assigned by printed
  order/value (none fitted by Method A).

## Clock-star internal consistency (`--clocks`)

- **1,512 star hour angles** calibrate **238 night sessions** (each compared
  against the nearest 5 stars of its night).
- 18 differ from their neighbours by 6–80 minutes and are outvoted by the median
  of five.
- 4 more are 1.5–3 hours off and are dropped by the 90-minute rule.
- All values match the printed transcriptions.
