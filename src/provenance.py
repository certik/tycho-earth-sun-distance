"""Structural provenance filter: identify values Tycho computed from other readings.

Tycho often prints, beside two readings, a value computed from them:
  * a Moon diameter printed within WINDOW lines of its upper and lower limbs
    read in the same quantity on the same date (their difference);
  * an equatorial distance ("Dist. aequat.", ra_diff) printed on the same
    line as the Moon's hour angle (the difference of two hour angles).

The rule is purely structural (file, line, date, body, quantity, limb);
arithmetic corroboration is recorded in the manifest only and never decides.
"""
from __future__ import annotations

import itertools
import re
from collections import defaultdict

WINDOW = 15
LIMB_QTY = ("decl", "alt", "alt_merid")


def _signed(r: dict):
    return r["obs_signed"] if r.get("obs_signed") is not None else r.get("value")


def _sign_choices(r: dict) -> list[float]:
    v = _signed(r)
    if v is None:
        return []
    if r.get("sign_from_pred") or r.get("obs_signed") is None:
        return [abs(v), -abs(v)]
    return [v]


def _check(parents: list[dict], value: float, combine) -> tuple[float | None, str]:
    opts = [_sign_choices(p) for p in parents]
    if any(not o for o in opts):
        return None, "parent value missing"
    vals = sorted({round(combine(*c, value) * 60.0, 6) for c in itertools.product(*opts)}, key=abs)
    notes = []
    if any(len(o) > 1 for o in opts):
        notes.append(
            "sign not printed for "
            + ",".join(p["id"] for p, o in zip(parents, opts) if len(o) > 1)
            + ": checks "
            + " / ".join(f"{v:+.3f}" for v in vals)
        )
    if any(re.search(r"(?i)\bcod(ex|\.)", (p.get("note") or "")) for p in parents):
        notes.append("codex variant noted")
    return vals[0], "; ".join(notes)


def _norm(s: str | None) -> str:
    return " ".join((s or "").replace("ſ", "s").split()).lower().rstrip(".")


def classify(rows: list[dict]) -> dict[str, dict]:
    out = {}
    by_fd = defaultdict(list)
    by_line = defaultdict(list)
    for r in rows:
        by_fd[(r["file"], r["date"])].append(r)
        by_line[(r["file"], r["line"])].append(r)

    for r in rows:
        if r["body"] != "moon" or r["quantity"] != "diameter":
            continue
        best = None
        for qi, q in enumerate(LIMB_QTY):
            near = {}
            for x in by_fd[(r["file"], r["date"])]:
                if x["body"] != "moon" or x["quantity"] != q or x["point"] not in ("upper", "lower"):
                    continue
                if _signed(x) is None or not 0 <= r["line"] - x["line"] <= WINDOW:
                    continue
                p = near.get(x["point"])
                if p is None or x["line"] > p["line"] or (x["line"] == p["line"] and x["id"] > p["id"]):
                    near[x["point"]] = x
            if len(near) == 2:
                key = (r["line"] - min(near["upper"]["line"], near["lower"]["line"]), qi)
                if best is None or key < best[0]:
                    best = (key, near["upper"], near["lower"])
        if best is None:
            out[r["id"]] = dict(
                kind="diameter-independent",
                parents=[],
                check_arcmin=None,
                check_note="",
                rule=f"no upper+lower limb pair within {WINDOW} lines before",
            )
            continue
        _, u, l = best
        chk, cnote = _check([u, l], r["value"], lambda a, b, v: abs(a - b) - v)
        out[r["id"]] = dict(
            kind="diameter",
            parents=[u, l],
            check_arcmin=chk,
            check_note=cnote,
            rule=f"{u['quantity']} upper+lower limb, {best[0][0]} line(s) before",
        )

    for r in rows:
        if r["body"] != "moon" or r["quantity"] != "ra_diff":
            continue
        same = by_line[(r["file"], r["line"])]
        mh = [x for x in same if x["body"] == "moon" and x["quantity"] == "hour_angle"]
        if not mh:
            continue
        if r.get("ref_body") == "sun":
            rh = [x for x in same if x["body"] == "sun" and x["quantity"] == "hour_angle"]
        else:
            rh = [
                x for x in same
                if x["body"] == "star" and x["quantity"] == "hour_angle"
                and _norm(x["name"]) == _norm(r.get("ref_name"))
            ]
        m = min(mh, key=lambda x: abs(x["line"] - r["line"]))
        chk, cnote = None, "reference hour angle not on the line"
        if rh:
            chk, cnote = _check(
                [rh[0], m],
                abs(_signed(r)),
                lambda a, b, v: min(abs(abs(a - b) - v), abs(abs(a + b) - v)),
            )
        out[r["id"]] = dict(
            kind="ra_diff",
            parents=[m] + rh[:1],
            check_arcmin=chk,
            check_note=cnote,
            rule="Moon hour angle on the same printed line"
            + (" with the reference's hour angle" if rh else ""),
        )
    return out


def excluded(rows: list[dict], exported: set[str] | None = None) -> dict[str, tuple[str, dict]]:
    """Return {id: (reason, derivation)} of derived readings to leave out (ha representation)."""
    der = classify(rows)
    ex = {}
    for rid, d in der.items():
        if d["kind"] == "diameter":
            ex[rid] = ("derived diameter", d)
        elif d["kind"] == "ra_diff":
            ex[rid] = ("derived equatorial distance (Moon HA kept)", d)
    return ex


def write_manifest(path, rows: list[dict], ex: dict, der: dict, exported: set[str]) -> None:
    byid = {r["id"]: r for r in rows}
    with open(path, "w", encoding="utf-8") as f:
        f.write("# provenance.py: derived readings (structural rule; the arithmetic check corroborates only)\n")
        f.write(
            "id\tquantity\tfile\tline\taction\treason\trule\tparents\tparent_lines\t"
            "check_arcmin\tcheck_note\texported_otherwise\n"
        )
        for rid in sorted(set(der) | set(ex), key=lambda k: (byid[k]["file"], byid[k]["line"], k)):
            r = byid[rid]
            d = der.get(rid) or ex[rid][1]
            if rid in ex:
                act, reason = "excluded", ex[rid][0]
            elif d["kind"] == "diameter-independent":
                act, reason = "kept", "a reading of its own"
            else:
                act, reason = "kept", "kept in this representation"
            ck = "" if d["check_arcmin"] is None else f"{d['check_arcmin']:+.3f}"
            f.write(
                f"{rid}\t{r['quantity']}\t{r['file']}\t{r['line']}\t{act}\t{reason}\t{d['rule']}\t"
                + ",".join(p["id"] for p in d["parents"])
                + "\t"
                + ",".join(str(p["line"]) for p in d["parents"])
                + f"\t{ck}\t{d.get('check_note', '')}\t{rid in exported}\n"
            )
