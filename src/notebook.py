"""Tycho Brahe's observation logbooks as data (pure Python, no modern ephemeris
or star catalogue).

Reads the curated observation tables in data/observations/*.tsv, checks every
printed value against its cited Markdown line in the companion tycho-notebooks
repository (transcriptions/*.md), applies the raw-clock timing rule, and groups
readings into observing sessions using data/clock_resets.tsv,
data/clock_links.tsv, and data/clock_regimes.tsv.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import statistics
from collections import defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OBS_DIR = DATA_DIR / "observations"
MANIFEST_PATH = DATA_DIR / "notebooks_manifest.json"
RESETS_PATH = DATA_DIR / "clock_resets.tsv"
LINKS_PATH = DATA_DIR / "clock_links.tsv"
REGIMES_PATH = DATA_DIR / "clock_regimes.tsv"

FRAC = {
    "½": 1 / 2, "¼": 1 / 4, "¾": 3 / 4, "⅓": 1 / 3, "⅔": 2 / 3, "⅙": 1 / 6,
    "⅚": 5 / 6, "⅛": 1 / 8, "⅜": 3 / 8, "⅝": 5 / 8, "⅞": 7 / 8, "⅕": 1 / 5,
    "⅖": 2 / 5, "⅗": 3 / 5, "⅘": 4 / 5,
}
SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")
SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")

SIGNED = ("decl", "hour_angle", "azimuth", "ra_diff")
# Value or time marked as not fully legible in the transcription: never a reading.
UNCERTAIN = re.compile(r"[?…\[\]]|\.\.\.|\d\s*[-–—]\s*\d")
# Markers in the row's note column:
UNSUPPORTED = "[unsupported:"
DERIVED_TIME = "[derived time:"
GIVEN_TIME = "[given time:"
DECLARED_CORRECTED = "times declared corrected"
UNRESOLVED_BASIS = "[timing basis unresolved:"
REQUIRES_RECORD = "VALID ONLY WITH the source-record segment"
CLOCK_NOTE = re.compile(r"\bclock (\d+):(\d+)(?::(\d+(?:\.\d+)?))?(?: \((next|previous) day)?")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_manifest() -> dict:
    return json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))


def resolve_notebooks_dir(override: str | Path | None = None) -> Path:
    """Locate the tycho-notebooks transcriptions directory."""
    candidates = []
    if override is not None:
        candidates.append(Path(override))
    env = os.environ.get("TYCHO_NOTEBOOKS")
    if env:
        candidates.append(Path(env))
    candidates.append(ROOT.parent / "tycho-notebooks")

    for cand in candidates:
        p = cand.expanduser().resolve()
        if (p / "transcriptions").is_dir():
            return p / "transcriptions"
        if p.is_dir() and any(p.glob("bookXI_*.md")):
            return p

    raise SystemExit(
        "Could not find the tycho-notebooks transcriptions directory.\n"
        "Clone https://github.com/certik/tycho-notebooks beside this repository\n"
        "  git clone https://github.com/certik/tycho-notebooks ../tycho-notebooks\n"
        "or pass --notebooks /path/to/tycho-notebooks (or set TYCHO_NOTEBOOKS)."
    )


def verify_notebooks(transcriptions_dir: Path, strict: bool = True) -> None:
    """Check every referenced transcription file against data/notebooks_manifest.json."""
    manifest = load_manifest()
    mismatches = []
    missing = []
    for fname, info in manifest["files"].items():
        p = transcriptions_dir / fname
        if not p.exists():
            missing.append(fname)
        elif _sha256(p) != info["sha256"]:
            mismatches.append(fname)
    if missing:
        raise SystemExit(
            f"Missing {len(missing)} transcription file(s) in {transcriptions_dir}: "
            f"{', '.join(missing[:5])}"
        )
    if mismatches and strict:
        raise SystemExit(
            f"{len(mismatches)} transcription file(s) in {transcriptions_dir} differ from "
            f"data/notebooks_manifest.json (commit {manifest['commit'][:7]}): "
            f"{', '.join(mismatches[:5])}\n"
            "Pass --no-verify-notebooks to proceed anyway."
        )


def parse_numbers(s: str) -> list[float]:
    """'55 26⅚' -> [55, 26.8333]; '12⅙' -> [12.1667]; ignores ° ' \" marks."""
    s = s.replace("°", " ").replace("'", " ").replace('"', " ").replace("ᴴ", " ").replace("ᵍ", " ")
    s = re.sub(r"[^\d\s½¼¾⅓⅔⅙⅚⅛⅜⅝⅞⅕⅖⅗⅘⁰¹²³⁴⁵⁶⁷⁸⁹₀₁₂₃₄₅₆₇₈₉⁄]", " ", s)
    out: list[float] = []
    for m in re.finditer(r"(\d+)?([½¼¾⅓⅔⅙⅚⅛⅜⅝⅞⅕⅖⅗⅘]|[⁰¹²³⁴⁵⁶⁷⁸⁹]+⁄[₀₁₂₃₄₅₆₇₈₉]+)?", s):
        whole, frac = m.group(1), m.group(2)
        if not whole and not frac:
            continue
        v = float(whole) if whole else 0.0
        if frac:
            if frac in FRAC:
                v += FRAC[frac]
            else:
                a, b = frac.split("⁄")
                v += int(a.translate(SUP)) / int(b.translate(SUB))
        out.append(v)
    return out


def parse_value(raw: str, unit: str) -> float | None:
    """Degrees (unit deg: D [M [S]]; unit min: M [S]); hours for unit time."""
    if UNCERTAIN.search(raw):
        return None
    nums = parse_numbers(raw)
    if not nums:
        return None
    if unit == "min":
        nums = [0.0] + nums
    return nums[0] + (nums[1] / 60 if len(nums) > 1 else 0) + (nums[2] / 3600 if len(nums) > 2 else 0)


def parse_hms(s: str) -> float | None:
    if not s or UNCERTAIN.search(s):
        return None
    parts = [float(p) for p in s.split(":")]
    while len(parts) < 3:
        parts.append(0.0)
    return parts[0] + parts[1] / 60 + parts[2] / 3600


def norm_name(s: str) -> str:
    s = s.lower().replace("ſ", "s").replace("æ", "ae").replace("œ", "oe")
    s = re.sub(r"[.,;:()\[\]*]", " ", s)
    return " ".join(s.split())


def observation_tsvs() -> list[Path]:
    return sorted(p for p in OBS_DIR.glob("*.tsv") if not p.name.endswith("_notes.tsv"))


def load_rows(transcriptions_dir: Path) -> tuple[list[dict], dict[str, list[str]]]:
    rows = []
    lines_cache: dict[str, list[str]] = {}
    for path in observation_tsvs():
        with path.open(encoding="utf-8") as f:
            for i, r in enumerate(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)):
                r = {k: (v or "").strip() for k, v in r.items() if k}
                r["chunk"] = path.stem
                r["id"] = f"{path.stem}:{i + 1}"
                fname = r["file"]
                if fname not in lines_cache:
                    lines_cache[fname] = (transcriptions_dir / fname).read_text(encoding="utf-8").split("\n")
                ln = int(r["line"])
                r["line"] = ln
                src = lines_cache[fname][ln - 1] if 0 < ln <= len(lines_cache[fname]) else ""
                r["source"] = src
                r["problems"] = []
                if r["value_raw"] and r["value_raw"] not in src:
                    r["problems"].append("value not found on the given line")
                rows.append(r)
    return rows, lines_cache


def parse_row(r: dict, file_years: dict[str, str]) -> None:
    """Parse value, date, written time and printed sign of a row (in place)."""
    r["year"] = file_years[r["file"]]
    try:
        y, m, d = map(int, r["date"].split("-"))
        r["jdate"] = date(y, m, d)
    except Exception:
        r["jdate"] = None
        r["problems"].append("bad date")
    r["value"] = parse_value(r["value_raw"], r["unit"]) if r["value_raw"] else None
    full = re.search(r"\bfull ([0-9][^;,]*)", r["note"])
    if r["unit"] == "min" and full:
        r["value"] = parse_value(full.group(1), "deg")
    if r["unit"] == "time" and r["quantity"] in ("hour_angle", "ra_diff"):
        if full:
            r["value"] = parse_value(full.group(1), "deg")
        if r["value"] is not None:
            r["value"] *= 15.0
    if r["value_raw"] and UNCERTAIN.search(r["value_raw"]):
        r["problems"].append("value marked as not fully read in the transcription")
    elif r["value"] is None and r["quantity"] != "other":
        r["problems"].append("value not parsed")
    if r["time"] and UNCERTAIN.search(r["time"]):
        r["problems"].append("time marked as not fully read in the transcription")
    if DERIVED_TIME in r["note"]:
        m = re.search(r"\bclock (\d+):(\d+)(?::(\d+(?:\.\d+)?))?", r["note"])
        if m:
            r["time_derived"] = r["time"]
            r["time"] = f"{int(m.group(1)):02d}:{m.group(2)}" + (f":{m.group(3)}" if m.group(3) else "")
            r["time_kind"] = "clock"
        else:
            r["problems"].append("derived time without its raw clock time")
    r["lat"] = parse_hms(r["time"]) if r["time"] else None
    dirn = r["dir"]
    q = r["quantity"]
    r["value_signed"] = None
    if r["value"] is not None and dirn:
        if q == "ra_diff":
            r["value_signed"] = r["value"] if dirn == "E" else -r["value"] if dirn == "W" else None
        elif q in ("decl", "hour_angle", "azimuth"):
            if dirn in ("S", "E"):
                r["value_signed"] = -r["value"]
            elif dirn in ("N", "W"):
                r["value_signed"] = r["value"]


def not_compared(r: dict) -> str | None:
    """Return reason a row is not a usable Hven reading, else None."""
    if re.search(r"\bduplicate\b", r["note"], re.I):
        return "duplicate of a reading recorded elsewhere: not used"
    if re.search(r"\bunusable\b", r["note"], re.I):
        return "value incomplete in the source: not used"
    place = re.match(r"(Viborg|Strasbourg|Rostock|Wittenberg|Zerbst|Sorø|Soro|Pegelius)\b", r["note"])
    if place is None and r["note"].startswith("[not Hven:"):
        place = re.match(r"\[not Hven:[^\]]*\]", r["note"])
    if place is None and r["file"].startswith("bookXII_moon_1594") and r["note"].startswith("Gellius"):
        place = re.match(r"Gellius", r["note"])
    if place:
        return f"observed at {place.group(0)}, not at Hven: not used"
    return None


def unstated_limb(r: dict) -> str | None:
    """Kind of limb left open when the logbook does not name it."""
    unstated = (
        r["body"] in ("moon", "sun")
        and (r["point"] or "center") == "center"
        and not re.search(r"centr", r.get("source", "") + " " + r.get("note", ""), re.I)
    )
    if not unstated:
        return None
    if r["quantity"] == "distance":
        return "distance"
    if r["body"] == "moon" and r["quantity"] in ("alt", "alt_merid", "decl"):
        return "altdec"
    return None


def raw_clock_time(r: dict) -> None:
    """Keep only raw clock readings printed in the notebook (in place)."""
    note = r["note"]
    r["time_corrected"] = r.get("time_derived")
    r["time_withheld"] = False
    if not r["time"]:
        r["time_status"] = "untimed"
        return
    if r["time_kind"] == "corr":
        r["time_corrected"] = r["time"]
        m = CLOCK_NOTE.search(note)
        if m:
            raw = f"{int(m.group(1)):02d}:{m.group(2)}" + (f":{m.group(3)}" if m.group(3) else "")
            if m.group(4) and r["jdate"] is not None:
                r["jdate"] = date.fromordinal(r["jdate"].toordinal() + (1 if m.group(4) == "next" else -1))
                r["date"] = r["jdate"].isoformat()
            r["time"], r["time_kind"] = raw, "clock"
            r["time_status"] = "raw clock printed beside Tycho's corrected time"
        else:
            r["time_status"] = "withheld: a corrected time without its raw clock time"
    elif GIVEN_TIME in note:
        r["time_corrected"] = r["time"]
        r["time_status"] = "withheld: a given time, not a clock reading"
    elif UNRESOLVED_BASIS in note:
        r["time_corrected"] = r["time"]
        r["time_status"] = "withheld: timing basis unresolved (not certified raw)"
    elif DECLARED_CORRECTED in note:
        r["time_corrected"] = r["time"]
        r["time_status"] = "withheld: on a scale Tycho declared corrected"
    elif r.get("time_derived"):
        r["time_status"] = "raw clock printed beside Tycho's corrected time (derived from a model)"
    else:
        r["time_status"] = "raw clock" if r["time_kind"] == "clock" else f"{r['time_kind']} (raw clock)"
    if r["time_status"].startswith("withheld"):
        r["time"], r["time_withheld"] = "", True
    r["lat"] = parse_hms(r["time"]) if r["time"] else None


def load_resets() -> dict[str, list[int]]:
    out: dict[str, list[int]] = defaultdict(list)
    if RESETS_PATH.exists():
        with RESETS_PATH.open(encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
                out[r["file"]].append(int(r["first_line_on_new_clock"]))
    return out


def load_links() -> list[dict]:
    out = []
    if not LINKS_PATH.exists():
        return out
    with LINKS_PATH.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            def ranges(txt: str) -> list[tuple[int, int]]:
                res = []
                for part in txt.split(";"):
                    lo, _, hi = part.strip().partition("-")
                    res.append((int(lo), int(hi or lo)))
                return res

            out.append({
                "id": r["link_id"],
                "dates": {d.strip() for d in r["dates"].split(";")},
                "sides": [(r["file_a"], ranges(r["lines_a"])), (r["file_b"], ranges(r["lines_b"]))],
            })
    return out


def load_regimes() -> list[dict]:
    out = []
    if not REGIMES_PATH.exists():
        return out
    with REGIMES_PATH.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            out.append({
                "file": r["file"],
                "lo": int(r["first_line"]),
                "hi": int(r["last_line"]),
                "record": r["record"],
            })
    for i, a in enumerate(out):
        for b in out[i + 1:]:
            if a["file"] == b["file"] and not (a["hi"] < b["lo"] or b["hi"] < a["lo"]):
                raise SystemExit(f"source records {a['record']} and {b['record']} of {a['file']} overlap")
    return out


def session_key(fname: str, start: dict, kind: str) -> tuple[str, str, str, str]:
    lat = start["lat"]
    return (fname, start["date"], f"{int(lat):02d}:{int(lat * 60) % 60:02d}", kind)


def assign_sessions(rows: list[dict], resets: dict[str, list[int]], links: list[dict], regimes: list[dict]) -> None:
    """Group raw-clock readings into sessions, splitting at >3 h pauses, clock resets,
    and distinct source records, and joining reviewed cross-file clock links."""
    def t_written(r: dict) -> float:
        return r["jdate"].toordinal() + r["lat"] / 24.0

    by_file: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in rows:
        r["session"] = None
        r["clock_epoch"] = sum(r["line"] >= first for first in resets.get(r["file"], ()))
        if r["lat"] is not None and r["timed"]:
            kind = "corrected times" if r["time_kind"] == "corr" else "clock times"
            if r["clock_epoch"]:
                kind += f" (clock epoch {r['clock_epoch']})"
            rec = next(
                (g["record"] for g in regimes if g["file"] == r["file"] and g["lo"] <= r["line"] <= g["hi"]),
                None,
            )
            if rec is not None:
                kind += f" (record {rec})"
            elif REQUIRES_RECORD in (r.get("note") or ""):
                raise SystemExit(f"{r['id']}: valid only with its source-record segment, which is missing")
            by_file[(r["file"], kind)].append(r)

    for (fname, kind), rs in by_file.items():
        rs.sort(key=t_written)
        start = prev = None
        for r in rs:
            if prev is None or (t_written(r) - t_written(prev)) * 24 > 3.0:
                start = r
            prev = r
            r["session"] = session_key(fname, start, kind)

    if not links:
        return

    parent: dict = {}

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for ln in links:
        named = []
        for fname, rngs in ln["sides"]:
            for lo, hi in rngs:
                if hi < lo:
                    raise SystemExit(f"clock link {ln['id']}: bad range {lo}-{hi} of {fname}")
                if any(lo < first <= hi for first in resets.get(fname, ())):
                    raise SystemExit(f"clock link {ln['id']}: {fname} lines {lo}-{hi} span a clock reset")
                inside = [r for r in rows if r["file"] == fname and lo <= r["line"] <= hi and r["session"]]
                if not inside:
                    raise SystemExit(f"clock link {ln['id']}: no timed row of {fname} in lines {lo}-{hi}")
                for r in inside:
                    if r["time_kind"] == "corr":
                        raise SystemExit(f"clock link {ln['id']}: {r['id']} is on corrected times")
                    if r["date"] not in ln["dates"]:
                        raise SystemExit(f"clock link {ln['id']}: {r['id']} dated {r['date']}, not {sorted(ln['dates'])}")
                keys = {r["session"] for r in inside}
                if len(keys) != 1:
                    raise SystemExit(f"clock link {ln['id']}: {fname} lines {lo}-{hi} fall in {len(keys)} stretches")
                key = keys.pop()
                outside = [
                    r["id"] for r in rows
                    if r["session"] == key and not any(a <= r["line"] <= b for a, b in rngs)
                ]
                if outside:
                    raise SystemExit(
                        f"clock link {ln['id']}: stretch of {fname} lines {lo}-{hi} also holds "
                        f"timed rows outside the link's ranges: {', '.join(outside[:8])}"
                    )
                named.append(key)
        for k in named:
            parent.setdefault(k, k)
        for k in named[1:]:
            parent[find(k)] = find(named[0])

    groups: dict = defaultdict(list)
    for r in rows:
        if r["session"] in parent:
            groups[find(r["session"])].append(r)

    order = {f: i for i, f in enumerate(f for ln in links for f, _ in ln["sides"])}
    for rs in groups.values():
        members = sorted({r["session"] for r in rs})
        if len(members) < 2:
            continue
        first = min(rs, key=t_written)
        label = "link " + "+".join(sorted({m[0] for m in members}))
        key = session_key(
            label,
            first,
            "clock times (linked: " + "; ".join(f"{m[0]} {m[1]} {m[2]} {m[3]}" for m in members) + ")",
        )
        for r in rs:
            r["session"] = key
        seen: dict = {}
        for r in sorted(rs, key=lambda r: (order.get(r["file"], 99), r["file"], r["line"])):
            k = (
                r["date"], r["lat"], r["body"], norm_name(r["name"] or ""),
                r.get("point") or "", r["quantity"], r["value_raw"], r["dir"],
            )
            if k in seen and seen[k]["file"] != r["file"]:
                if r["body"] == "star" and r["quantity"] == "hour_angle":
                    r["duplicate_anchor_of"] = seen[k]["id"]
                else:
                    r["duplicate_reading_of"] = seen[k]["id"]
                    r.setdefault("problems", []).append(
                        f"duplicate of {seen[k]['id']} (one reading printed in two linked files): not used"
                    )
            else:
                seen.setdefault(k, r)


def notebook_rows(transcriptions_dir: Path, verify: bool = True) -> list[dict]:
    """Load, verify and interpret every row from data/observations/*.tsv and tycho-notebooks."""
    verify_notebooks(transcriptions_dir, strict=verify)
    manifest = load_manifest()
    file_years = {fname: info["year"] for fname, info in manifest["files"].items()}

    rows, _ = load_rows(transcriptions_dir)
    for r in rows:
        parse_row(r, file_years)
        raw_clock_time(r)

    timed_by_day: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in rows:
        if r["lat"] is not None:
            timed_by_day[(r["file"], r["date"])].append(r)

    for r in rows:
        r["timed"] = False
        why = not_compared(r)
        if why:
            r["problems"].append(why)
            continue
        if r["jdate"] is None or r["value"] is None:
            continue
        q = r["quantity"]
        r["lat_guess"] = None
        if q == "alt_merid" or (q == "decl" and r["lat"] is None and r["body"] == "sun" and not r["time_withheld"]):
            if r["body"] == "sun":
                r["lat_guess"] = 12.0
            else:
                guess = r["lat"]
                if guess is None:
                    near = [x["lat"] for x in timed_by_day[(r["file"], r["date"])] if abs(x["line"] - r["line"]) <= 25]
                    guess = statistics.median(near) if near else None
                r["lat_guess"] = guess
            r["timed"] = True
        elif r["lat"] is not None:
            r["timed"] = True

    assign_sessions(rows, load_resets(), load_links(), load_regimes())

    out = []
    for r in rows:
        q = r["quantity"]
        res = {
            k: r.get(k)
            for k in (
                "id", "chunk", "year", "file", "line", "date", "time", "time_raw", "time_kind",
                "body", "name", "point", "quantity", "value_raw", "unit", "dir", "ref_body",
                "ref_name", "ref_point", "instrument", "pinnule", "remark", "note", "source",
            )
        }
        res["problems"] = list(r["problems"])
        res["value"] = r["value"]
        res["value_signed"] = r.get("value_signed")
        res["time_corrected"] = r.get("time_corrected")
        res["time_status"] = r.get("time_status")
        res["clock_epoch"] = r.get("clock_epoch")
        if r.get("timed"):
            res["obs_signed"] = r["value_signed"] if r["value_signed"] is not None else r["value"]
            res["sign_from_pred"] = r["value_signed"] is None and q in SIGNED
            res["lat_h"] = r["lat"]
            res["lat_guess"] = r.get("lat_guess")
            res["session_id"] = "|".join(map(str, r["session"])) if r.get("session") else None
            res["not_for_clock"] = "not for clock" in r["note"] or bool(r.get("duplicate_anchor_of"))
            if r.get("duplicate_anchor_of"):
                res["duplicate_anchor_of"] = r["duplicate_anchor_of"]
            u = unstated_limb(r)
            if u:
                res["limb_assumed"] = "nearer or farther limb" if u == "distance" else "upper or lower limb"
        out.append(res)
    return out
