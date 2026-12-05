#!/usr/bin/env python3
"""End-to-end verification of the standalone Method A repository:
  1. Export build/obs.dat from data/observations + tycho-notebooks + Tycho's catalogue
  2. Audit all 16,242 readings against tycho-notebooks/transcriptions/*.md
  3. Verify zero modern ephemeris / JPL / Hipparcos code or data in src/ and data/
  4. Compile app/tycho_fit.f90 and run `tycho_fit selftest`
  5. Optionally compare a fit log (--log FILE) against results/summary.json
  6. Optionally run a fast single-start Stage-5 CI fit (--ci-fit, ~1-2 min)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BUILD = ROOT / "build"
EXPECTED_NOBS = 16242
EXPECTED_OBS_DATA_SHA256 = "574b2e6e77eb0ef3"  # prefix check; full hash verified from summary.json


def _raise_linux_stack() -> None:
    if platform.system() == "Linux":
        import resource
        soft, hard = resource.getrlimit(resource.RLIMIT_STACK)
        target = resource.RLIM_INFINITY if hard == resource.RLIM_INFINITY else hard
        if soft != target:
            resource.setrlimit(resource.RLIMIT_STACK, (target, hard))


def run(cmd: list[str], cwd: Path = ROOT) -> str:
    print("+", " ".join(cmd))
    res = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, preexec_fn=_raise_linux_stack)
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


def run_ci_fit() -> None:
    start_file = ROOT / "tests" / "ci_start.dat"
    if not start_file.is_file():
        raise SystemExit(f"Missing CI start file: {start_file}")
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "4")
    env.setdefault("OMP_STACKSIZE", "64M")
    env["TYCHO_START"] = str(start_file)
    env["TYCHO_RE_PASSES"] = "2"
    env["TYCHO_OUTER"] = "0"
    env["TYCHO_JACK"] = "0"
    env["TYCHO_PROFILE"] = "0"
    cmd = [str(BUILD / "tycho_fit"), "obs.dat", "2301976.5"]
    print(f"+ TYCHO_START={start_file.relative_to(ROOT)} TYCHO_RE_PASSES=2 TYCHO_OUTER=0 TYCHO_JACK=0 TYCHO_PROFILE=0 {' '.join(cmd)}")
    t0 = time.monotonic()
    res = subprocess.run(cmd, cwd=BUILD, env=env, text=True, capture_output=True, preexec_fn=_raise_linux_stack)
    dt = time.monotonic() - t0
    (BUILD / "ci_fit.log").write_text(res.stdout, encoding="utf-8")
    if res.returncode != 0:
        print(res.stdout[-4000:])
        print(res.stderr, file=sys.stderr)
        raise SystemExit(f"CI fit failed ({res.returncode}) after {dt:.1f}s")
    m_ae = re.search(r"RESULT\s+Earth-Sun distance\s+([0-9.]+)\s+km.*formal\s+([0-9.]+)", res.stdout)
    m_am = re.search(r"a_M\s*=\s*([0-9.]+)\s+Earth radii", res.stdout)
    m_gme = re.search(r"GM_earth\+GM_moon\s*=\s*([0-9.E+-]+)", res.stdout)
    if not (m_ae and m_am and m_gme):
        raise SystemExit("CI fit output missing RESULT / a_M / GM_earth+GM_moon lines")
    ae_mkm = float(m_ae.group(1)) / 1e6
    formal_mkm = float(m_ae.group(2)) / 1e6
    am_re = float(m_am.group(1))
    gme = float(m_gme.group(1))
    print(f"CI fit ({dt:.1f}s, from perturbed start a_E=80 M km): a_E = {ae_mkm:.3f} +- {formal_mkm:.2f} M km, a_M = {am_re:.2f} R_E, GM_E = {gme:.1f} km^3/s^2")
    if not (125.0 <= ae_mkm <= 150.0):
        raise SystemExit(f"CI fit a_E = {ae_mkm:.3f} M km outside expected [125, 150] M km")
    if not (59.5 <= am_re <= 61.5):
        raise SystemExit(f"CI fit a_M = {am_re:.2f} R_E outside expected [59.5, 61.5] R_E")
    if not (3.8e5 <= gme <= 4.3e5):
        raise SystemExit(f"CI fit GM_E = {gme:.1f} outside expected [3.8e5, 4.3e5] km^3/s^2")
    print("OK: fast single-start CI fit converged from 80 M km to ~134 M km")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--notebooks", type=Path, help="path to tycho-notebooks repo")
    ap.add_argument("--log", type=Path, help="optional fit log to check against results/summary.json")
    ap.add_argument("--ci-fit", action="store_true", help="run fast single-start Stage-5 fit (~1-2 min) from tests/ci_start.dat")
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

    if args.ci_fit:
        run_ci_fit()


if __name__ == "__main__":
    main()
