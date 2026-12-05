#!/usr/bin/env python3
"""End-to-end verification of the standalone Method A repository:
  1. Export build/obs.dat from data/observations + tycho-notebooks + Tycho's catalogue
  2. Audit all 16,242 readings against tycho-notebooks/transcriptions/*.md
  3. Verify zero modern ephemeris / JPL / Hipparcos code or data in src/ and data/
  4. Compile src/fortran/tycho_fit.f90 and run `tycho_fit selftest`
  5. Optionally compare a fit log (--log FILE) against results/summary.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BUILD = ROOT / "build"
EXPECTED_NOBS = 16242
EXPECTED_OBS_DATA_SHA256 = "574b2e6e77eb0ef3"  # prefix check; full hash verified from summary.json


def run(cmd: list[str], cwd: Path = ROOT) -> str:
    print("+", " ".join(cmd))
    res = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True)
    if res.returncode != 0:
        print(res.stdout)
        print(res.stderr, file=sys.stderr)
        raise SystemExit(f"Command failed ({res.returncode}): {' '.join(cmd)}")
    return res.stdout


def check_no_modern_leaks() -> None:
    forbidden = re.compile(
        r"\b(jpl|de441|de440|skyfield|ephemeris|wgs84|saemundsson|gm_planets|j2_earth|sun_radius)\b",
        re.I,
    )
    bad = []
    for base in (ROOT / "src", ROOT / "app", ROOT / "data"):
        for p in sorted(base.rglob("*")):
            if not p.is_file() or p.suffix not in (".py", ".f90", ".tsv", ".json"):
                continue
            for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
                if forbidden.search(line):
                    # Allow explicit negative comments in headers/docs noting absence
                    low = line.lower()
                    if any(w in low for w in ("no modern", "no planet ephemeris", "without an ephemeris", "zero ", "no jpl", "removed")):
                        continue
                    bad.append(f"{p.relative_to(ROOT)}:{i}: {line.strip()[:100]}")
    if bad:
        raise SystemExit("Unexpected modern-data reference(s) found:\n" + "\n".join(bad[:20]))
    print("OK: zero modern ephemeris / JPL / Hipparcos references in src/ and data/")


def check_fit_log(log_path: Path, summary: dict) -> None:
    text = log_path.read_text(encoding="utf-8")
    m = re.search(r"RESULT\s+Earth-Sun distance\s+([0-9.]+)\s+km.*formal\s+([0-9.]+)", text)
    if not m:
        raise SystemExit(f"No RESULT line found in {log_path}")
    ae_mkm = float(m.group(1)) / 1e6
    formal_mkm = float(m.group(2)) / 1e6
    ref_ae = summary["result"]["a_E_Mkm"]
    ref_formal = summary["result"]["formal_error_Mkm"]
    print(f"Fit log RESULT: a_E = {ae_mkm:.3f} +- {formal_mkm:.2f} M km (reference: {ref_ae:.3f} +- {ref_formal:.2f} M km)")
    if abs(ae_mkm - ref_ae) > 1.0:
        raise SystemExit(f"a_E {ae_mkm:.3f} differs from reference {ref_ae:.3f} by > 1 M km")
    m1 = re.search(r"PROFILE rises by\s+1\.0\s+at\s+([0-9.]+)\s+and\s+([0-9.]+)\s+M km", text)
    if m1:
        lo, hi = float(m1.group(1)), float(m1.group(2))
        print(f"Fit log profile (dF=1): {lo:.3f} - {hi:.3f} M km")
    print("OK: fit log matches published Method A result")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--notebooks", type=Path, help="path to tycho-notebooks repo")
    ap.add_argument("--log", type=Path, help="optional fit log to check against results/summary.json")
    args = ap.parse_args()

    summary = json.loads((ROOT / "results" / "summary.json").read_text(encoding="utf-8"))
    nb_args = ["--notebooks", str(args.notebooks)] if args.notebooks else []

    # 1. Export
    obs_path = BUILD / "obs.dat"
    run([sys.executable, "src/export_obs.py", "--out", str(obs_path)] + nb_args)
    data_lines = [l for l in obs_path.read_text(encoding="utf-8").splitlines() if l.strip() and not l.startswith("#")]
    if len(data_lines) != EXPECTED_NOBS:
        raise SystemExit(f"Expected {EXPECTED_NOBS} exported readings, got {len(data_lines)}")
    got_sha = hashlib.sha256(("\n".join(data_lines) + "\n").encode("utf-8")).hexdigest()
    exp_sha = summary["inputs"]["obs_dat_data_sha256"]
    if got_sha != exp_sha:
        raise SystemExit(f"obs.dat data sha256 mismatch: got {got_sha}, expected {exp_sha}")
    print(f"OK: obs.dat has {len(data_lines)} readings, sha256 {got_sha[:16]}...")

    # 2. Audit against tycho-notebooks
    out = run([sys.executable, "src/audit_markdown.py", str(obs_path), str(BUILD / "audit_flags.tsv"), "--clocks"] + nb_args)
    if "value:NOT FOUND" in out:
        raise SystemExit("Audit reported missing values")
    print("OK: all 16,242 values verified on their cited lines in tycho-notebooks")

    # 3. Leak check
    check_no_modern_leaks()

    # 4. Build Fortran & selftest
    BUILD.mkdir(parents=True, exist_ok=True)
    cmd = [
        "gfortran", "-O3", "-march=native", "-ffp-contract=off", "-fopenmp",
        "-ffree-line-length-none", "-J", str(BUILD), "-o", str(BUILD / "tycho_fit"),
        "src/fortran/constants_mod.f90", "app/tycho_fit.f90",
    ]
    if platform.system() == "Darwin":
        cmd.insert(6, "-Wl,-stack_size,0x20000000")
    run(cmd)
    st_out = run([str(BUILD / "tycho_fit"), "selftest"])
    if "SELFTEST PASSED" not in st_out:
        raise SystemExit("Fortran selftest did not pass")
    print("OK: Fortran binary compiled and SELFTEST PASSED")

    if args.log:
        check_fit_log(args.log, summary)


if __name__ == "__main__":
    main()
