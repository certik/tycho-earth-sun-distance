#!/usr/bin/env python3
"""Export Tycho Brahe's Sun and Moon readings (1576–1597) from his observation
logbooks and his own star catalogue alone — no modern ephemeris, no modern
star positions, no Delta T, no longitude.

Usage:
    python src/export_obs.py [--notebooks DIR] [--out build/obs.dat]
"""
from __future__ import annotations

import argparse
import hashlib
import math
import os
import re
import statistics
from collections import defaultdict
from pathlib import Path

import notebook
import provenance

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
CAT_PATH = DATA_DIR / "tycho_catalogue.tsv"
IDS_PATH = DATA_DIR / "tycho_star_ids.tsv"

D2R = math.pi / 180.0
LAT_DEG = 55.0 + 54.0 / 60 + 27.0 / 3600       # starting Uraniborg latitude (fitted freely as Delta phi)
EPS = (23.0 + 31.0 / 60 + 30.0 / 3600) * D2R   # Tycho's obliquity (23 deg 31' 30")
PREC = 51.0 / 3600.0                           # Tycho's precession (51"/yr in longitude)
YEAR_T = 365.0 + (5 + (48 + 45 / 60) / 60) / 24  # Tycho's tropical year (365d 5h 48m 45s)
OMEGA = 360.0 * (1.0 + 1.0 / YEAR_T)           # Earth's rotation against the equinox (deg/day)

# Cassini's homogeneous atmosphere (starting defaults for clock-star refraction;
# fitted freely in the orbit fit)
REFR = [2.9e-4, 1.3e-3]

# Tycho's own 1598 manuscript / 1602 Progymnasmata position where Kepler's 1627 print differs
TYCHO_EDITIONS = {134: ("198:39.5", "+31:02")}  # Arcturus (K134)

QCODE = {
    "decl": "DEC", "alt": "ALT", "alt_merid": "ALTM", "hour_angle": "HA",
    "azimuth": "AZ", "distance": "DIST", "ra_diff": "RADIFF", "diameter": "DIAM",
}
POINT = {
    "center": "C", "": "C", "upper": "U", "lower": "L",
    "east": "E", "west": "W", "north": "C", "south": "C",
}


def jd_julian(y: int, m: int, d: int) -> float:
    """Julian day number at noon of a Julian-calendar date."""
    a = (14 - m) // 12
    yy = y + 4800 - a
    mm = m + 12 * a - 3
    return float(d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - 32083)


T_CAT = jd_julian(1601, 1, 1) - 0.5   # start of 1601 (catalogue epoch)
T_EQ = jd_julian(1590, 3, 10)         # arbitrary zero of sidereal time


def t_local(date_str: str, hours: float) -> float:
    y, m, d = map(int, date_str.split("-"))
    return jd_julian(y, m, d) - 0.5 + hours / 24.0


def lmst(t: float) -> float:
    """Local mean sidereal time (deg) of Tycho's equinox of date."""
    lmt = ((t + 0.5) % 1.0) * 24.0
    return (15.0 * (lmt - 12.0) + 360.0 * (t - T_EQ) / YEAR_T) % 360.0


def r1(a: float):
    c, s = math.cos(a), math.sin(a)
    return [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]


def r3(a: float):
    c, s = math.cos(a), math.sin(a)
    return [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def mv(A, v):
    return [sum(A[i][k] * v[k] for k in range(3)) for i in range(3)]


def frame_of_date(t: float):
    """Rotation from Tycho's mean equator and equinox of 1601.0 to date."""
    psi = PREC * (t - T_CAT) / 365.25 * D2R
    return mul(r1(-EPS), mul(r3(-psi), r1(EPS)))


def wrap180(x: float) -> float:
    return (x + 180.0) % 360.0 - 180.0


def cassini(z_app: float) -> float:
    n1, h = REFR
    si = math.sin(z_app) / (1.0 + h)
    so = min(1.0, (1.0 + n1) * si)
    return math.asin(so) - math.asin(si)


def refraction_deg(alt_true: float) -> float:
    if alt_true < -1.5:
        return 0.0
    zt = (90.0 - alt_true) * D2R
    za = zt
    for _ in range(8):
        za = zt - cassini(za)
    return (zt - za) / D2R


def eq_to_hor(H: float, d: float) -> tuple[float, float]:
    h, dd, p = H * D2R, d * D2R, LAT_DEG * D2R
    sa = math.sin(p) * math.sin(dd) + math.cos(p) * math.cos(dd) * math.cos(h)
    a = math.asin(max(-1.0, min(1.0, sa))) / D2R
    A = math.atan2(
        -math.cos(dd) * math.sin(h),
        math.sin(dd) * math.cos(p) - math.cos(dd) * math.cos(h) * math.sin(p),
    )
    return a, A / D2R % 360.0


def hor_to_eq(a: float, A: float) -> tuple[float, float]:
    al, az, p = a * D2R, A * D2R, LAT_DEG * D2R
    sd = math.sin(p) * math.sin(al) + math.cos(p) * math.cos(al) * math.cos(az)
    d = math.asin(max(-1.0, min(1.0, sd))) / D2R
    H = math.atan2(
        -math.sin(az) * math.cos(al),
        math.cos(p) * math.sin(al) - math.sin(p) * math.cos(al) * math.cos(az),
    ) / D2R
    return H, d


def refracted_ha(H: float, d: float) -> float:
    a, A = eq_to_hor(H, d)
    return hor_to_eq(a + refraction_deg(a), A)[0]


def load_catalogue() -> dict[str, list[float]]:
    """Map normalized logbook star name -> unit vector in Tycho's 1601.0 equatorial frame."""
    by_k: dict[int, tuple[float, float]] = {}
    for line in CAT_PATH.read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 7 or not f[2].strip().isdigit():
            continue
        k = int(f[2])
        if k in TYCHO_EDITIONS:
            f[5], f[6] = TYCHO_EDITIONS[k]
        dl, ml = f[5].split(":")
        lam = float(dl) + float(ml) / 60.0
        sb, mb = f[6].split(":")
        beta = abs(float(sb)) + float(mb) / 60.0
        if sb.strip().startswith("-"):
            beta = -beta
        by_k[k] = (lam, beta)

    out: dict[str, list[float]] = {}
    for line in IDS_PATH.read_text(encoding="utf-8").splitlines()[1:]:
        f = line.split("\t")
        if len(f) < 2 or not f[1].strip():
            continue
        lam, beta = by_k[int(f[1])]
        l, b = lam * D2R, beta * D2R
        ecl = [math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)]
        out[notebook.norm_name(f[0])] = mv(r1(-EPS), ecl)
    return out


def star_of_date(v1601: list[float], t: float) -> tuple[float, float]:
    v = mv(frame_of_date(t), v1601)
    ra = math.atan2(v[1], v[0]) / D2R % 360.0
    dec = math.asin(max(-1.0, min(1.0, v[2]))) / D2R
    return ra, dec


def named_ns_limb(r: dict) -> str | None:
    """Distance to the Moon's north or south limb as named in the logbook: A or B."""
    if r["quantity"] != "distance":
        return None
    if r.get("point") in ("north", "south"):
        return "A" if r["point"] == "north" else "B"
    m = re.search(r"printed '(bor|aus|auſ)[a-z]*\.? ?limb", r.get("note") or "")
    if m and (r.get("point") or "center") == "center":
        return "A" if m.group(1) == "bor" else "B"
    return None


def session_clocks(offsets: dict[str, list[tuple[float, float]]]):
    clocks, points = {}, {}
    for k, pts in offsets.items():
        points[k] = pts
        ts_ = [x for x, _ in pts]
        ys_ = [y for _, y in pts]
        t0 = statistics.median(ts_)
        slope = 0.0
        if len(pts) >= 4 and max(ts_) - min(ts_) >= 1.0:
            slopes = [
                (ys_[j] - ys_[i]) / (ts_[j] - ts_[i])
                for i in range(len(pts))
                for j in range(i + 1, len(pts))
                if abs(ts_[j] - ts_[i]) > 0.25
            ]
            if slopes:
                slope = statistics.median(slopes)
        a0 = statistics.median([y - slope * (x - t0) for x, y in pts])
        clocks[k] = (a0, slope, t0)
    return clocks, points


def clock_at(sess: str, s_hours: float, clocks: dict, points: dict) -> float | None:
    if sess not in clocks:
        return None
    near = sorted((abs(x - s_hours), y) for x, y in points[sess] if abs(x - s_hours) <= 0.75)
    if len(near) >= 3:
        return statistics.median([y for _, y in near[:5]])
    gap = min(abs(x - s_hours) for x, _ in points[sess])
    if gap > 1.5:
        return None
    a0, slope, t0 = clocks[sess]
    return a0 + slope * (s_hours - t0)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--notebooks", type=Path, help="path to tycho-notebooks repository (or transcriptions dir)")
    ap.add_argument("--no-verify-notebooks", action="store_true", help="skip sha256 check on transcription files")
    ap.add_argument("--out", type=Path, default=ROOT / "build" / "obs.dat", help="output readings file")
    args = ap.parse_args()

    transcriptions_dir = notebook.resolve_notebooks_dir(args.notebooks)
    out = args.out.resolve()
    out.parent.mkdir(parents=True, exist_ok=True)

    stars = load_catalogue()
    rows = notebook.notebook_rows(transcriptions_dir, verify=not args.no_verify_notebooks)

    assert not any(
        r.get("time_kind") == "corr" and r.get("lat_h") is not None for r in rows
    ), "a corrected time reached the exported readings"

    # Session start (written local time) for s_hours
    start: dict[str, float] = {}
    for r in rows:
        s = r.get("session_id")
        if s and r.get("lat_h") is not None:
            t = t_local(r["date"], r["lat_h"])
            start[s] = min(start.get(s, t), t)

    # Night clocks from Tycho's catalogue star hour angles
    offsets: dict[str, list[tuple[float, float]]] = defaultdict(list)
    nstar = 0
    for r in rows:
        if r["body"] != "star" or r["quantity"] != "hour_angle":
            continue
        s, lat = r.get("session_id"), r.get("lat_h")
        v = stars.get(notebook.norm_name(r["name"] or ""))
        if not s or lat is None or v is None or r.get("value") is None:
            continue
        if r.get("not_for_clock"):
            continue
        t = t_local(r["date"], lat)
        ra, dec = star_of_date(v, t)
        pred = refracted_ha(wrap180(lmst(t) - ra), dec)
        if r["dir"] in ("E", "W"):
            obs = -r["value"] if r["dir"] == "E" else r["value"]
        else:
            obs = math.copysign(r["value"], pred)
        off = wrap180(obs - pred) / OMEGA * 1440.0
        if abs(off) < 90.0:
            offsets[s].append(((t - start[s]) * 24.0, off))
            nstar += 1
    clocks, points = session_clocks(offsets)

    lines: list[str] = []
    line_ids: list[str] = []
    line_tk: list[str] = []
    sessions: dict[str, int] = {}
    nns: list[str] = []
    nuns = 0

    for r in rows:
        if r["body"] not in ("sun", "moon") or r["quantity"] not in QCODE or r.get("value") is None:
            continue
        if r["problems"]:
            continue
        if notebook.UNSUPPORTED in (r.get("note") or ""):
            nuns += 1
            continue
        if r["body"] == "sun" and r["quantity"] == "diameter":
            nuns += 1
            continue
        if r.get("obs_signed") is None and r["quantity"] != "decl":
            continue
        q = r["quantity"]
        if q in ("distance", "ra_diff"):
            if r["ref_body"] not in ("star", "sun"):
                continue
            if r["ref_body"] == "star" and stars.get(notebook.norm_name(r["ref_name"] or "")) is None:
                continue

        s = r.get("session_id")
        corr = None
        if q == "alt_merid":
            tkind, lat = "M", r.get("lat_guess")
        else:
            lat = r["lat_h"] if r.get("lat_h") is not None else r.get("lat_guess")
            if lat is not None and s and r.get("lat_h") is not None:
                corr = clock_at(s, (t_local(r["date"], lat) - start[s]) * 24.0, clocks, points)
            tkind = "S" if corr is not None else "A"
        if lat is None:
            continue

        t = t_local(r["date"], lat) + (corr or 0.0) / 1440.0
        last = lmst(t)
        M = frame_of_date(t)
        sra = sdec = 0.0
        refkind, refpoint = "-", "C"
        if q in ("distance", "ra_diff"):
            if r["ref_body"] == "star":
                sra, sdec = star_of_date(stars[notebook.norm_name(r["ref_name"])], t)
                refkind = "STAR"
            else:
                refkind = "SUN"
                refpoint = POINT.get(r["ref_point"] or "center", "C")

        if named_ns_limb(r):
            point = named_ns_limb(r)
            nns.append(r["id"])
        elif r.get("limb_assumed"):
            point = "n" if q == "distance" else "v"
        else:
            point = POINT.get(r["point"] or "center", "C")

        sgn = "?" if (r.get("sign_from_pred") or r.get("obs_signed") is None) else "+"
        value = abs(r["obs_signed"] if r.get("obs_signed") is not None else r["value"]) if sgn == "?" else r["obs_signed"]
        sess = sessions.setdefault(s, len(sessions) + 1) if (s and tkind == "A") else 0
        clk = "x" if r.get("not_for_clock") else "-"

        lines.append(
            f"{r['id']:<10s} {r['year']} {'S' if r['body'] == 'sun' else 'M'} {QCODE[q]:<6s} "
            f"{point} {refkind:<4s} {refpoint} {t:.9f} {last:.9f} "
            + " ".join(f"{x:+.15f}" for row in M for x in row)
            + f" {sra:.9f} {sdec:+.9f} {value:+.9f} {tkind} {lat:.6f} {sgn} {sess} {clk}"
        )
        line_ids.append(r["id"])
        line_tk.append(tkind)

    # Structural provenance filter: remove derived diameters and derived equatorial distances
    der = provenance.classify(rows)
    ex = provenance.excluded(rows, exported=set(line_ids))
    provenance.write_manifest(out.with_suffix(".provenance.tsv"), rows, ex, der, set(line_ids))
    keep = [i for i, k in enumerate(line_ids) if k not in ex]
    nprim = len(lines) - len(keep)
    lines = [lines[i] for i in keep]
    tks = [line_tk[i] for i in keep]
    nS, nA, nM = tks.count("S"), tks.count("A"), tks.count("M")

    # Record raw clock times and withheld status of every timed row
    final = {l.split()[0] for l in lines}
    nwithheld = 0
    with out.with_suffix(".times.tsv").open("w", encoding="utf-8") as f:
        f.write(
            "id\tfile\tline\tdate\tbody\tquantity\ttime_raw_clock\ttime_corrected_source_only\t"
            "time_status\tclock_epoch\tsession\texported\n"
        )
        for r in rows:
            st = r.get("time_status") or ""
            if r["body"] not in ("sun", "moon", "star") or (
                st == "untimed" and r["quantity"] != "alt_merid" and not r.get("lat_guess")
            ):
                continue
            if st == "untimed" and r["quantity"] == "alt_merid":
                st = (
                    "meridian reading: transit found by the fit"
                    if r.get("lat_guess") is not None
                    else "meridian reading left out: no raw-timed reading within 25 lines for its transit"
                )
            exp = r["id"] in final
            if st.startswith("withheld") and r["body"] in ("sun", "moon") and r["quantity"] in QCODE and not exp:
                nwithheld += 1
            f.write(
                "\t".join(
                    str(x if x is not None else "")
                    for x in (
                        r["id"], r["file"], r["line"], r["date"], r["body"], r["quantity"],
                        r.get("time") or "", r.get("time_corrected") or "", st,
                        r.get("clock_epoch") or 0, r.get("session_id") or "", "yes" if exp else "no",
                    )
                )
                + "\n"
            )

    manifest = notebook.load_manifest()
    with out.open("w", encoding="utf-8") as f:
        f.write(
            f"# Tycho Brahe's Sun and Moon readings, 1576-1597, using only Tycho's own\n"
            f"# notebooks (tycho-notebooks commit {manifest['commit'][:7]}) and star catalogue:\n"
            f"# his precession (51\"/yr), obliquity (23 31' 30\") and tropical year.\n"
            f"# {len(lines)} readings ({nS} timed by stars, {nA} by local time, {nM} meridian transits).\n"
            f"# Night clocks from {nstar} star hour angles in {len(clocks)} sessions;\n"
            f"# clock-star refraction: Cassini N1={REFR[0]:.6e}, H={REFR[1]:.6e} R_E; lat {LAT_DEG:.6f} deg.\n"
            f"# Frame: Tycho's mean equator and equinox of 1601.0.\n"
            f"# Raw clock times only; {nwithheld} timed readings without a raw clock time withheld;\n"
            f"# {nprim} derived values excluded (provenance.py); {nuns} unsupported observables skipped.\n"
            f"# Distances to the Moon's north/south limb (point A/B): {' '.join(k for k in nns if k in final)}\n"
            f"#\n"
            f"# id year body qty point refkind refpoint jd_tt last_deg M11 M12 M13 M21 M22 M23 M31 M32 M33 star_ra_deg star_dec_deg value_deg tkind lat_h sgn sess clk\n"
        )
        for l in lines:
            f.write(l + "\n")

    data_sha = hashlib.sha256(("\n".join(lines) + "\n").encode("utf-8")).hexdigest()
    print(
        f"Wrote {os.path.relpath(out, ROOT)}: {len(lines)} readings ({nS} S, {nA} A, {nM} M); "
        f"{nstar} star hour angles in {len(clocks)} sessions; data sha256 {data_sha[:16]}..."
    )


if __name__ == "__main__":
    main()
