#!/usr/bin/env python3
"""Audit: verify that every exported reading in obs.dat is a number printed on
the cited line of the companion tycho-notebooks Markdown transcriptions.

Checks for each reading:
  value  printed on the cited line (exact cell, contained, degree above, or prose)
  time   raw clock time printed at or near the line
  date   nearest dated heading above or table day column
  limb   named at the reading, in the day's record, or inferred per row note
  star   named at the reading or in the day's record

Usage:
    python src/audit_markdown.py build/obs.dat build/audit_flags.tsv [--notebooks DIR] [--clocks]
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime
import math
import re
import statistics
from pathlib import Path

import export_obs
import notebook

FR = "½¼¾⅓⅔⅙⅚⅛⅜⅝⅕⅞"
NUM = re.compile(r"\d+(?:[.,]\d+)?\s?(?:[" + FR + r"]|[⁰¹²³⁴⁵⁶⁷⁸⁹]+⁄[₀₁₂₃₄₅₆₇₈₉]+)?|[" + FR + "]")

MONTHS = [
    (1, r"(IANUAR|JANUAR)\w*|IAN|JAN"), (2, r"FEBR?U?AR\w*|FEBR?"), (3, r"MARTI(I|J|US|O)|MART"),
    (4, r"APRIL\w*|APR"), (5, r"MA(II|IJ|IUS|IO|Y|J|I)"), (6, r"(IUNI|JUNI)\w*|IUN|JUN"),
    (7, r"(IULI|JULI)\w*|IUL|JUL"), (8, r"AUGUST\w*|AUG"), (9, r"SEPTEMB\w*|SEPT?"),
    (10, r"OCTOB\w*|OCT"), (11, r"NO[UV]EMB\w*|NO[UV]"), (12, r"DECEMB\w*|DEC"),
]
WORD = re.compile(r"[A-Za-zſ]{3,}")
LIMB = {
    "upper": r"ſup|sup|superi|ſuperi|alt(?:ior|ius)",
    "lower": r"inf|inferi|humil",
    "east": r"orient|or\.|ortiu|ortiv|\bor\b",
    "west": r"occid|occ\.|occaſ|occas|\bocc\b",
    "north": r"\bbor|boreal|ſeptentr|septentr",
    "south": r"auſt|aust|meridion",
}
INFER = re.compile(
    r"(?i)inferred|viceversa|vice versa|same (\w+ )?limb|eadem|idem limb|as above|"
    r"from (the )?(context|layout|heading|previous|Tycho)|continu|named (once|in)|limb of the series"
)


def toks(s: str) -> list[str]:
    return [t.replace(" ", "") for t in NUM.findall(s or "")]


def clean(s: str) -> str:
    return re.sub(r"</?u>|\*|`[^`]*`", " ", s)


def cells(line: str) -> list[str]:
    if not line.lstrip().startswith("|"):
        return []
    return [clean(p) for p in line.strip().strip("|").split("|")]


def contains(seq, sub) -> bool:
    n = len(sub)
    return n > 0 and any(seq[i:i + n] == sub for i in range(len(seq) - n + 1))


def month_of(word: str):
    w = word.upper().replace("ſ", "S")
    for m, pat in MONTHS:
        if re.fullmatch(pat, w):
            return m
    return None


def heading_date(line: str):
    bold = line.startswith("**") and re.search(r"\bDIE\b|\bANNO\b|\bDie\b|\bAnno\b", line)
    if not (line.startswith("#") or bold) or re.search(r"(?i)eodem", line):
        return None
    first = WORD.search(line)
    for m in WORD.finditer(line):
        w = m.group(0)
        mo = month_of(w)
        if not mo or re.match(r"(?i)decl", w):
            continue
        before = re.search(r"(\d{1,2})\D{0,6}$", line[:m.start()])
        after = re.match(r"\W{0,3}(\d{1,2})\b", line[m.end():])
        d = int(before.group(1)) if before else (int(after.group(1)) if after else None)
        if d is None and re.search(r"(?i)\b[UV]LTIM", line[:m.start()]):
            d = {1: 31, 2: 28, 3: 31, 4: 30, 5: 31, 6: 30, 7: 31, 8: 31, 9: 30, 10: 31, 11: 30, 12: 31}[mo]
        if d is not None and not 1 <= d <= 31:
            d = None
        if d is None and m.start() != first.start():
            continue
        return d, mo
    return None


def norm(s: str) -> str:
    s = s.lower().replace("ſ", "s").replace("æ", "ae").replace("œ", "oe").replace("ij", "ii")
    s = s.replace("j", "i").replace("v", "u")
    return re.sub(r"[\s.,;:'’`*()\[\]]+", "", s)


def tval(t: str) -> float:
    t = t.replace(" ", "")
    fr = {
        "½": .5, "¼": .25, "¾": .75, "⅓": 1 / 3, "⅔": 2 / 3, "⅙": 1 / 6,
        "⅚": 5 / 6, "⅛": .125, "⅜": .375, "⅝": .625, "⅕": .2, "⅞": .875,
    }
    m = re.match(r"(\d+(?:[.,]\d+)?)?(.*)$", t)
    v = float(m.group(1).replace(",", ".")) if m.group(1) else 0.0
    rest = m.group(2)
    if rest in fr:
        v += fr[rest]
    elif "⁄" in rest:
        sup = "⁰¹²³⁴⁵⁶⁷⁸⁹"
        sub = "₀₁₂₃₄₅₆₇₈₉"
        a, b = rest.split("⁄")
        v += int("".join(str(sup.index(c)) for c in a)) / int("".join(str(sub.index(c)) for c in b))
    return v


def printed_times(text: str) -> list[float]:
    ts = [tval(t) for t in toks(text)]
    out = []
    for i in range(len(ts)):
        h = ts[i]
        if i + 1 < len(ts) and h < 25 and h == int(h) and ts[i + 1] < 60:
            m = ts[i + 1]
            out.append((h * 3600 + m * 60) % 43200)
            if i + 2 < len(ts) and m == int(m) and ts[i + 2] < 60:
                out.append((h * 3600 + m * 60 + ts[i + 2]) % 43200)
        if h < 25 and h != int(h):
            out.append((h * 3600) % 43200)
    return out


def word_times(text: str) -> list[float]:
    out = []
    for m in re.finditer(r"(?i)\b(?:H\.|hora[m]?)\s*(\d{1,2}(?:[" + FR + r"])?)(?!\s*(?:M\.|\d))", text):
        out.append((tval(m.group(1)) * 3600) % 43200)
    for m in re.finditer(r"(?<![\w.])M\.\s*(\d{1,2}(?:[" + FR + r"])?)", text):
        if not re.search(r"H\.\s*\d+\s*$", text[:m.start()]):
            out.append(tval(m.group(1)) * 60)
    return out


def same_time(sec: float, cands: list[float]) -> bool:
    return any(min(abs(sec - c), 43200 - abs(sec - c)) <= 1.0 for c in cands)


def audit(obs_path: Path, out_path: Path, transcriptions_dir: Path, verify: bool) -> None:
    rows = {r["id"]: r for r in notebook.notebook_rows(transcriptions_dir, verify=verify)}
    ids = [l.split()[0] for l in obs_path.read_text(encoding="utf-8").splitlines() if l.strip() and not l.startswith("#")]
    used = {}
    tpath = obs_path.with_suffix(".times.tsv")
    if tpath.exists():
        with tpath.open(encoding="utf-8") as f:
            for t in csv.DictReader(f, delimiter="\t"):
                if t.get("time_raw_clock") and re.fullmatch(r"\d+:\d+(:\d+(\.\d+)?)?", t["time_raw_clock"]):
                    hh, mm, *ss = t["time_raw_clock"].split(":")
                    used[t["id"]] = int(hh) * 3600 + int(mm) * 60 + (float(ss[0]) if ss else 0.0)

    md: dict[str, list[str]] = {}

    def lines(fname: str) -> list[str]:
        if fname not in md:
            md[fname] = (transcriptions_dir / fname).read_text(encoding="utf-8").split("\n")
        return md[fname]

    flags = []
    stats = collections.Counter()
    SUPS = "¹²³⁴⁵⁶⁷⁸⁹⁰*†"

    def int_cell(c: str):
        c = re.sub(r"[" + SUPS + r"]", "", clean(c).strip()).strip()
        return int(c) if re.fullmatch(r"\d{1,2}", c) else None

    def month_cell(c: str):
        ws = WORD.findall(clean(c))
        if ws and all(month_of(w) or w.upper() in ("MENSE", "MENSIS") for w in ws):
            return next(month_of(w) for w in ws if month_of(w))
        return None

    for rid in ids:
        r = rows[rid]
        L = lines(r["file"])
        n = int(r["line"])
        line = L[n - 1]
        in_table = line.lstrip().startswith("|")
        a = b = n - 1
        while in_table and a - 1 >= 0 and L[a - 1].lstrip().startswith("|"):
            a -= 1
        while in_table and b + 1 < len(L) and L[b + 1].lstrip().startswith("|"):
            b += 1

        h0 = None
        for k in range(n - 1, -1, -1):
            if L[k].startswith("#") and heading_date(L[k]):
                h0 = k
                break
        rec_start = h0 if h0 is not None else max(0, n - 60)

        # ---- value
        vt = toks(r["value_raw"])
        cs = cells(line)
        how = col = None
        for mode in ("exact", "contains", "deg_above"):
            for ci, c in enumerate(cs):
                for sub in c.split("<br>"):
                    st = toks(sub)
                    if mode == "exact" and st == vt:
                        how, col = mode, ci
                    elif mode == "contains" and contains(st, vt):
                        how, col = mode, ci
                    elif mode == "deg_above" and len(vt) >= 2 and st == vt[1:]:
                        for k in range(n - 2, a, -1):
                            ck = cells(L[k])
                            if ci < len(ck) and toks(ck[ci])[:1] == vt[:1]:
                                how, col = mode, ci
                                break
                    if how:
                        break
                if how:
                    break
            if how:
                break
        if not how and contains(toks(clean(line)), vt):
            how = "prose"
        stats["value:" + (how or "NOT FOUND")] += 1
        if not how:
            flags.append((rid, "value", f"{r['value_raw']!r} not on the line: {line.strip()[:160]}"))

        # ---- time
        sec = used.get(rid)
        if sec is None and re.fullmatch(r"\d+:\d+(:\d+(\.\d+)?)?", r.get("time") or "") and (r.get("time_raw") or "").strip():
            hh, mm, *ss = r["time"].split(":")
            sec = int(hh) * 3600 + int(mm) * 60 + (float(ss[0]) if ss else 0.0)
        if sec is not None:
            where = None
            if same_time(sec, printed_times(clean(line))):
                where = "line"
            if not where and in_table:
                for k in range(n - 2, a - 1, -1):
                    ck = cells(L[k])
                    if ck and toks(ck[0]):
                        if same_time(sec, printed_times(ck[0])) or same_time(sec, printed_times(clean(L[k]))):
                            where = "table above"
                        break
            if not where:
                lo = max(rec_start, n - 1 - 14)
                near = [clean(L[k]) for k in range(lo, min(len(L), n + 2)) if k != n - 1]
                if any(same_time(sec, printed_times(t)) for t in near):
                    where = "near"
            if not where and in_table:
                c0 = toks(cells(line)[0]) if cells(line) else []
                if 1 <= len(c0) <= 2 and tval(c0[0]) < 60:
                    for k in range(n - 2, a, -1):
                        ck = cells(L[k])
                        tk = toks(ck[0]) if ck else []
                        if len(tk) >= 2 and tval(tk[0]) < 25 and tval(tk[0]) == int(tval(tk[0])):
                            hh = tval(tk[0]) + (1 if tval(c0[0]) < tval(tk[1]) else 0)
                            cand = hh * 3600 + tval(c0[0]) * 60 + (tval(c0[1]) if len(c0) > 1 else 0)
                            if same_time(sec, [cand % 43200]):
                                where = "minutes, hour above"
                            break
            if not where:
                lo = max(rec_start, n - 1 - 14)
                near = [clean(L[k]) for k in range(lo, min(len(L), n + 2))]
                if any(same_time(sec, word_times(t)) for t in near):
                    where = "whole hour / M. n"
            if not where:
                note = r.get("note") or ""
                if same_time(sec, printed_times(note)) and re.search(r"(?i)clock|horolog", note):
                    where = "note (raw clock)"
                    flags.append((rid, "time-note", f"used time only in the note: {note[:120]}"))
            stats["time:" + (where or "NOT FOUND")] += 1
            if not where:
                flags.append((
                    rid, "time",
                    f"used {int(sec // 3600) % 12}h{(sec % 3600) / 60:.2f}m not printed near; "
                    f"time_raw {r.get('time_raw')!r}: {line.strip()[:110]}",
                ))

        # ---- date
        _, mo, d = (int(x) for x in r["date"].split("-"))
        dd = None
        if in_table:
            hdr = cells(L[a])
            daycol = moncol = hmon = None
            for ci, hc in enumerate(hdr):
                if re.search(r"(?i)\bmens", hc):
                    moncol = ci
                elif re.search(r"(?i)\bdies?\b", hc) and not re.search(r"(?i)\bH\.|hora", hc):
                    daycol = ci
                    for w in WORD.findall(hc):
                        hmon = hmon or month_of(w)
                elif ci == 0 and month_cell(hc):
                    daycol, hmon = 0, month_cell(hc)
            if daycol is None and moncol is not None:
                daycol = moncol + 1
            if daycol is not None:
                day = None
                for k in range(n - 1, a, -1):
                    ck = cells(L[k])
                    if daycol < len(ck) and int_cell(ck[daycol]) is not None:
                        day = int_cell(ck[daycol])
                        break
                mon = hmon
                for k in range(n - 1, a, -1):
                    ck = cells(L[k])
                    for ci in ([moncol] if moncol is not None else []) + [0]:
                        if ci < len(ck) and ci != daycol and month_cell(ck[ci]):
                            mon = month_cell(ck[ci])
                            break
                    else:
                        continue
                    break
                if day:
                    dd = (day, mon)
        if dd is None and not in_table:
            m_ = re.match(r"\s*\*?Die (\d{1,2})\b", line)
            if m_:
                dd = (int(m_.group(1)), None)
        hd = None
        k_hd = n - 1
        if dd is None:
            for k in range(n - 1, -1, -1):
                hd = heading_date(L[k])
                if hd:
                    k_hd = k
                    break
        src = "day column" if dd else "heading"
        day, mon = dd if dd else (hd if hd else (None, None))
        if dd and mon is None:
            for k in range(n - 1, -1, -1):
                hdx = heading_date(L[k])
                if hdx:
                    mon = hdx[1]
                    break
                if L[k].lstrip().startswith("|") and month_cell(cells(L[k])[0] if cells(L[k]) else ""):
                    mon = month_cell(cells(L[k])[0])
                    break
        if mon is None and hd:
            mon = hd[1]
        if mon is None:
            for k in range(n - 1, -1, -1):
                hdx = heading_date(L[k])
                if hdx:
                    mon = hdx[1]
                    break
        if mon is None:
            stats["date:no heading"] += 1
            flags.append((rid, "date?", f"no dated heading above; row {r['date']}: {line.strip()[:100]}"))
        elif day is None:
            ok = mon == mo
            stats["date:month only " + ("ok" if ok else "BAD")] += 1
            if not ok:
                flags.append((rid, "date", f"row {r['date']}, month heading {mon}"))
        else:
            try:
                diff = (datetime.date(2000, mo, d) - datetime.date(2000, mon, day)).days
            except ValueError:
                diff = None
            if diff == 0:
                stats[f"date:{src} same day"] += 1
            elif diff == 1:
                stats[f"date:{src} next day (after midnight)"] += 1
            else:
                stats["date:BAD"] += 1
                flags.append((
                    rid, "date",
                    f"row {r['date']} but {src} gives {day}/{mon}: {(L[k_hd] if not dd else line).strip()[:90]}",
                ))

        # ---- limb and star
        def colhead(ci):
            if ci is None:
                return ""
            parts = []
            for k in range(a, n - 1):
                ck = cells(L[k])
                if ci < len(ck) and (not toks(ck[ci]) or re.search(r"[A-Za-zſ]{3,}", ck[ci])):
                    parts.append(ck[ci])
            return " ".join(parts)

        labels = " ".join(
            c for k in range(max(a, n - 3), min(b + 1, n + 2)) for c in cells(L[k])
            if re.search(r"[A-Za-zſ♈-♓☉☾]", c)
        )
        at_reading = " ".join([
            colhead(col),
            line,
            labels,
            " ".join(L[max(rec_start, (a if in_table else n - 1) - 3):(a if in_table else n - 1)]),
        ])
        record = " ".join(L[rec_start:min(len(L), n + 3)])
        note = r.get("note") or ""

        def grade(test):
            if test(at_reading):
                return "at the reading"
            if test(record):
                return "in the record"
            if INFER.search(note):
                return "inferred (note)"
            return None

        p = r.get("point") or "center"
        if r["body"] in ("moon", "sun") and p in LIMB:
            g = grade(lambda t: re.search(LIMB[p], t, re.I))
            stats["limb:" + (g or "NOT FOUND")] += 1
            if not g:
                flags.append((rid, "limb", f"{p} not named: {line.strip()[:110]} | note: {note[:90]}"))

        star = r.get("name") if r["body"] == "star" else (r.get("ref_name") if r.get("ref_body") == "star" else "")
        if star:
            ns = norm(star)
            words = [norm(w) for w in re.split(r"[\s.]+", star) if len(norm(w)) >= 4 or re.search(r"[♈-♓]", w)]

            def has_star(t):
                nt = norm(t)
                return ns in nt or (words and all(w in nt for w in words))

            g = grade(has_star)
            stats["star:" + (g or "NOT FOUND")] += 1
            if not g:
                flags.append((rid, "star", f"{star!r} not named: {line.strip()[:110]} | note: {note[:90]}"))

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        f.write("id\tcheck\tdetail\n")
        for fl in flags:
            f.write("\t".join(fl) + "\n")

    print(len(ids), "readings audited against", transcriptions_dir)
    for k, v in sorted(stats.items()):
        print(f"  {k:42s} {v}")
    print("flags:", dict(collections.Counter(fl[1] for fl in flags)))
    if stats.get("value:NOT FOUND", 0) > 0:
        raise SystemExit(f"ERROR: {stats['value:NOT FOUND']} reading values were not found on their cited lines")


def check_clocks(transcriptions_dir: Path, verify: bool) -> None:
    stars = export_obs.load_catalogue()
    pts = collections.defaultdict(list)
    for r in notebook.notebook_rows(transcriptions_dir, verify=verify):
        if r["body"] != "star" or r["quantity"] != "hour_angle":
            continue
        s, lat = r.get("session_id"), r.get("lat_h")
        v = stars.get(notebook.norm_name(r["name"] or ""))
        if not s or lat is None or v is None or r.get("value") is None or r.get("not_for_clock"):
            continue
        t = export_obs.t_local(r["date"], lat)
        ra, dec = export_obs.star_of_date(v, t)
        pred = export_obs.refracted_ha(export_obs.wrap180(export_obs.lmst(t) - ra), dec)
        obs = (
            (-r["value"] if r["dir"] == "E" else r["value"])
            if r["dir"] in ("E", "W")
            else math.copysign(r["value"], pred)
        )
        pts[s].append((t, export_obs.wrap180(obs - pred) / export_obs.OMEGA * 1440.0, r))
    used, out = 0, []
    for P in pts.values():
        good = [p for p in P if abs(p[1]) < 90]
        for t, off, r in P:
            if abs(off) >= 90:
                out.append((r["id"], r["date"], r["name"], off, "90 min or more: not used"))
                continue
            used += 1
            near = sorted(good, key=lambda q: abs(q[0] - t))[1:6]
            if len(near) >= 2 and abs(off - statistics.median(q[1] for q in near)) > 6:
                out.append((r["id"], r["date"], r["name"], off - statistics.median(q[1] for q in near),
                            "against the nearest stars of its night"))
    print(f"clock star hour angles used: {used}; inconsistent with their night by >6 min: {len(out)}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("obs", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--notebooks", type=Path)
    ap.add_argument("--no-verify-notebooks", action="store_true")
    ap.add_argument("--clocks", action="store_true")
    a = ap.parse_args()
    tdir = notebook.resolve_notebooks_dir(a.notebooks)
    audit(a.obs, a.out, tdir, verify=not a.no_verify_notebooks)
    if a.clocks:
        check_clocks(tdir, verify=not a.no_verify_notebooks)


if __name__ == "__main__":
    main()
