"""Chunk 11: run every checks/check_cNN.py and collect the results in results/final_report.md.
    python checks/check_all.py [--results DIR] [--baseline ee2db14]

The report has: a summary table (PASS/WARN/FAIL/FLAG counts per chunk), the chunk 11 "Expected results" rows of
plan/c11_final_run.md, every WARN, FAIL and FLAG line, the run log (DIR/run_all_log.csv), the machine metadata,
and a table of changes against the CSVs committed at --baseline (default ee2db14, the run before the final one).
That table is not judged here: it is listed for review by the authors. Only rows (or whole CSVs) missing against
the baseline are a FAIL.

gr.runlog.git_hash stamps every CSV row with HEAD at the time of the run (plus "-dirty" if gr/ or experiments/ had
uncommitted changes). HEAD can be later than the code: the results commit, a README commit, a fresh clone. So the
hash rows map every stamp to its code hash, the last commit at or before it that touched gr/ or experiments/
(code_hash_at), and compare that with the code hash of this checkout (code_hash). Results stamped at any commit
with the same code pass, so a full or partial rerun at a later commit that left gr/ and experiments/ alone passes
too. Without git history (a ZIP download) the hashes cannot be checked: those rows are WARN, not FAIL, and the
manifest row still checks every CSV by sha256.
The row "CSVs match the run manifest" checks DIR/run_all_manifest.json (written by experiments/run_all.py); it is
FAIL when there is no manifest (the final results, from checkpoint 3 on, have one).

Changes table rules:
  * Rows are matched by N (if the CSV has it), the text columns that name a row (method, kind, rhs, ...; not
    the ones that hold a result, such as *_state, status, solver), and the occurrence number within that key.
    Experiments write rows in a fixed order, so this pairs the same rows of the old and new CSV.
  * Every column except the metadata stamp, timings and memory (see is_timing_or_memory) is compared. Numbers: largest
    |new - old| / |old| (0 if equal or both NaN; inf if only one is NaN or old is 0). Text and booleans: the
    number of matched rows that differ. Changes above 1e-12 (or any differing text) are marked.
"""
import argparse
import functools
import hashlib
import importlib.metadata
import io
import json
import os
import pathlib
import re
import subprocess
import sys

import numpy as np
import pandas as pd
from pandas.api.types import is_numeric_dtype

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from gr.runlog import metadata  # noqa: E402

META = ["git_hash", "timestamp", "platform", "machine", "python", "numpy", "scipy", "omp_num_threads"]
LOG_NAME = "run_all_log.csv"
MANIFEST_NAME = "run_all_manifest.json"  # written by experiments/run_all.py (checkpoint 3)
BIG_NAME = "e02_direct_big"  # optional e02 --big output, rerun separately with run_all.py --e02-big
PACKAGES = ["scikit-sparse", "pyamg", "numba", "python-flint", "pandas", "matplotlib"]
THREAD_VARS = ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"]
LINE = re.compile(r"^(PASS|WARN|FAIL|FLAG)\s+(.*)$")
RESULT_TEXT = {"status", "solver", "corrections", "at_reference_accuracy"}  # text columns that are results
TOLERANCE = 1e-12
# Run cost of the final run on one Mac (results/run_all_log.csv): 1.33 h in all, peak 6292 MB (e04_errors).
# The bands allow about 50% either way for the time and about 30% above for the memory.
HOURS_MIN, HOURS_MAX = 0.67, 2.0
PEAK_LIMIT_MB = 8192


# ---------------------------------------------------------------- git hashes
def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()


def code_hash():
    """Short hash of the last commit that touched gr/ or experiments/, with "-dirty" if either has uncommitted
    (or untracked) changes; "unknown" without git history. gr.runlog.git_hash, which stamps the CSVs, uses HEAD
    instead: code_hash_at maps one to the other."""
    try:
        h = git("log", "-1", "--format=%h", "--", "gr", "experiments")
        if not h:
            return "unknown"
        if git("status", "--porcelain", "--", "gr", "experiments"):
            h += "-dirty"
        return h
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def head_hash():
    try:
        return git("rev-parse", "--short", "HEAD")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


@functools.lru_cache(maxsize=None)
def code_hash_at(stamp):
    """The code hash of the commit a result was stamped at: the last commit at or before it that touched gr/ or
    experiments/. A stamp that is "-dirty", "unknown", not a hash, or not a commit of this clone comes back
    unchanged, so it never equals a clean code hash."""
    stamp = str(stamp)
    if not re.fullmatch(r"[0-9a-f]{4,40}", stamp):
        return stamp
    try:
        return git("log", "-1", "--format=%h", stamp, "--", "gr", "experiments") or stamp
    except (OSError, subprocess.CalledProcessError):
        return stamp


# ---------------------------------------------------------------- the per-chunk check scripts
def run_check_scripts(results):
    """[(chunk, script name, exit code, [(status, text)], stderr tail)] for every check_cNN.py."""
    out = []
    for script in sorted((ROOT / "checks").glob("check_c[0-9][0-9].py")):
        p = subprocess.run([sys.executable, str(script), "--results", str(results)], cwd=ROOT,
                           env=dict(os.environ, PYTHONPATH=str(ROOT), MPLBACKEND="Agg"), capture_output=True, text=True)
        lines = [m.groups() for m in map(LINE.match, p.stdout.splitlines()) if m]
        out.append((script.stem[-3:], script.name, p.returncode, lines, p.stderr[-2000:]))
        print(f"{script.name}: exit {p.returncode}, " + ", ".join(
            f"{sum(s == k for s, _ in lines)} {k}" for k in ("PASS", "WARN", "FAIL", "FLAG")), flush=True)
    return out


# ---------------------------------------------------------------- run log and CSV hashes
def latest_log_rows(results):
    """The last log row per script, in the order the scripts first appear."""
    path = results / LOG_NAME
    if not path.exists():
        return pd.DataFrame(columns=["script"])
    log = pd.read_csv(path)
    return log.groupby("script", sort=False).tail(1).set_index("script", drop=False)


def csv_hashes(results):
    """{csv stem: sorted list of its git hashes} for every results CSV except the run log."""
    return {p.stem: sorted(pd.read_csv(p, usecols=["git_hash"])["git_hash"].astype(str).unique())
            for p in sorted(results.glob("*.csv")) if p.name != LOG_NAME}


def chunk11_rows(checks, log, hashes, commit, changes_flagged, missing_rows, baseline):
    """(check, expected, observed, status) for each row of the chunk 11 Expected results table.
    commit is the code hash (see code_hash). Stamped hashes are compared through code_hash_at. With no git
    history (commit "unknown") a hash mismatch is WARN, not FAIL. baseline is the commit the changes table
    compares against."""
    rows = []
    no_git = commit == "unknown"
    no_git_note = ("; no git history here (a ZIP download?), so the hashes cannot be checked: the manifest row "
                   "checks the CSVs by sha256" if no_git else "")
    experiments = [p.stem for p in sorted((ROOT / "experiments").glob("e[0-9][0-9]_*.py"))]

    bad, other_code = [], []
    for name in experiments:
        if name not in log.index:
            bad.append(f"{name}: not in log")
            continue
        r = log.loc[name]
        if r["exit_code"] != 0 or str(r["quick"]) != "False":
            bad.append(f"{name}: exit {r['exit_code']}, quick {r['quick']}, git {r['git_hash']}")
        elif code_hash_at(r["git_hash"]) != commit:
            other_code.append(f"{name}: git {r['git_hash']}")
    if not no_git:
        bad += other_code
    stamps = sorted({str(log.loc[name, "git_hash"]) for name in experiments if name in log.index})
    rows.append(("every experiment exits 0", "yes",
                 f"{len(experiments) - len(bad)} of {len(experiments)} full runs with the code at git {commit} "
                 f"exit 0 (stamped {', '.join(stamps) if stamps else 'nothing'})"
                 + (f"; {'; '.join(bad)}" if bad else "") + no_git_note,
                 "FAIL" if bad else ("WARN" if no_git else "PASS")))

    n_fail = sum(s == "FAIL" for c in checks for s, _ in c[3])
    crashed = [c[1] for c in checks if c[2] != 0 and not any(s == "FAIL" for s, _ in c[3])]
    rows.append(("every check script: no FAIL lines", "all PASS or WARN",
                 f"{n_fail} FAIL lines" + (f"; crashed: {', '.join(crashed)}" if crashed else ""),
                 "FAIL" if n_fail or crashed else "PASS"))

    n_warn = sum(s == "WARN" for c in checks for s, _ in c[3])
    rows.append(("WARN lines", "only timing rows and rows the chunk specs mark as machine-dependent",
                 f"{n_warn} WARN lines, listed below for review", "WARN" if n_warn else "PASS"))

    big_note = ""
    stamped = dict(hashes)  # {csv: the hashes its rows were stamped with (HEAD at the run)}
    code_of = lambda hs: sorted({code_hash_at(h) for h in hs})  # noqa: E731
    if not no_git and BIG_NAME in stamped and code_of(stamped[BIG_NAME]) != [commit]:
        big_note = (f"; {BIG_NAME}.csv left out: the e02 --big rerun was skipped, the file is from git "
                    f"{', '.join(stamped[BIG_NAME])}, and no check or figure reads it")
        del stamped[BIG_NAME]
    all_stamps = sorted({h for hs in stamped.values() for h in hs})
    all_hashes = code_of(all_stamps)
    others = [f"{k} ({', '.join(v)})" for k, v in stamped.items() if code_of(v) != [commit]]
    one = len(all_hashes) == 1 and "dirty" not in all_hashes[0]
    rows.append(("one git hash across all CSVs", "yes (one code hash: stamps at different commits with the same "
                 "gr/ and experiments/ count as one)",
                 f"{len(stamped)} CSVs, stamped {all_stamps}, code hashes {all_hashes}"
                 + (f"; not at {commit}: {', '.join(others)}" if others and not no_git else "") + big_note
                 + no_git_note,
                 "PASS" if one and not no_git else ("WARN" if no_git and "dirty" not in "".join(all_stamps)
                                                    else "FAIL")))
    equal = all_hashes == [commit] and "dirty" not in commit
    rows.append(("CSV hashes equal the code hash (last commit that touched gr/ or experiments/)", "yes",
                 f"code at git {commit}; CSV code hashes {all_hashes} (stamped {all_stamps})" + no_git_note,
                 "PASS" if equal and not no_git else ("WARN" if no_git and "dirty" not in "".join(all_stamps)
                                                      else "FAIL")))

    main = log[log["script"].isin(experiments)] if len(log) else log
    hours = float(main["seconds"].sum()) / 3600 if len(main) else float("nan")
    rows.append(("total run time", "0.67-2 h on one Mac (sum of the experiment run times with 5 repeats; the final "
                 "run took 1.33 h, and the band allows about 50% either way)", f"{hours:.2f} h",
                 "PASS" if HOURS_MIN <= hours <= HOURS_MAX else "WARN"))

    if len(main):
        peak = main.loc[main["peak_mb"].idxmax()]
        observed, ok = f"{peak['peak_mb']:.0f} MB ({peak['script']})", peak["peak_mb"] < PEAK_LIMIT_MB
    else:
        observed, ok = "no log rows", False
    if BIG_NAME in log.index:
        observed += f"; {BIG_NAME} (not counted): {log.loc[BIG_NAME, 'peak_mb']:.0f} MB"
    rows.append(("peak memory", "under 8 GB on one Mac, without e02's `--big` run (the final run peaked at 6292 MB "
                 "in e04_errors; the limit allows about 30% more)", observed, "PASS" if ok else "WARN"))

    rows.append((f"values changed against the baseline ({baseline})", "fill counts, iteration counts and errors "
                 "identical or within the per-chunk tolerances; only times move (the values are judged by the "
                 "per-chunk check scripts, which run on these CSVs; this row lists what moved, for review by the "
                 "authors)",
                 "not compared: the baseline CSVs are read from git history, and there is none here" if no_git else
                 f"{changes_flagged} columns changed by more than {TOLERANCE:g}; see the changes table "
                 "(for review by the authors)", "WARN" if changes_flagged or no_git else "PASS"))

    rows.append(("no row missing against the baseline run", "yes",
                 "not compared: no git history here" if no_git else
                 "; ".join(missing_rows) if missing_rows else "no rows or CSVs removed",
                 "WARN" if no_git else "FAIL" if missing_rows else "PASS"))
    return rows


def manifest_row(results):
    """Every CSV that results/run_all_manifest.json lists for the latest successful run of each experiment exists
    with the recorded sha256 (FAIL otherwise); CSVs in results/ that no entry lists are named (WARN)."""
    check = "CSVs match the run manifest"
    expected = ("every CSV listed for the latest successful run of each experiment exists with the recorded "
                "sha256; unlisted CSVs are named (WARN)")
    path = results / MANIFEST_NAME
    if not path.exists():
        return (check, expected, f"no {MANIFEST_NAME}: the final results have one (written by "
                "experiments/run_all.py)", "FAIL")
    manifest = json.loads(path.read_text())
    bad, listed = [], set()
    for script, entry in manifest.items():
        for name, digest in entry["csv"].items():
            listed.add(name)
            p = results / name
            if not p.exists():
                bad.append(f"{script}: {name} missing")
            elif hashlib.sha256(p.read_bytes()).hexdigest() != digest:
                bad.append(f"{script}: {name} differs from the manifest")
    unlisted = [p.name for p in sorted(results.glob("*.csv")) if p.name != LOG_NAME and p.name not in listed]
    observed = (f"{len(listed)} CSVs listed for {len(manifest)} experiments"
                + (f"; {'; '.join(bad)}" if bad else "; all present with the recorded sha256")
                + (f"; not in the manifest: {', '.join(unlisted)}" if unlisted else ""))
    return check, expected, observed, "FAIL" if bad else ("WARN" if unlisted else "PASS")


# ---------------------------------------------------------------- changes against the baseline commit
# Name parts (split at "_") that mark a timing or memory column: seconds, setup_time, time_per_iteration,
# seconds_fft, speedup, setup_s, peak_rss_mb, free_mem_mb_start, memory_MB_est, ... Whole parts only, so result
# columns such as cond_times_rtol, gs_gap_times_N4 and p1_second (second place) are compared.
TIMING_PARTS = {"time", "seconds", "speedup", "rss", "mem", "memory", "mb", "MB"}


def is_timing_or_memory(col):
    parts = col.split("_")
    return bool(TIMING_PARTS.intersection(parts)) or parts[-1] == "s"


def key_columns(df):
    text = [c for c in df.columns if c not in META and not is_numeric_dtype(df[c])]
    return (["N"] if "N" in df.columns else []) + [c for c in text if c not in RESULT_TEXT and "state" not in c]


def keyed(df, keys):
    """df indexed by (key columns as text, occurrence number within that key)."""
    k = df[keys].astype(object).fillna("").astype(str) if keys else pd.DataFrame(index=df.index)
    k["occurrence"] = k.groupby(keys).cumcount() if keys else np.arange(len(df))
    return df.set_index(pd.MultiIndex.from_frame(k))


def rel_change(old, new):
    old, new = old.astype(float), new.astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.abs(new - old) / np.abs(old)
    rel = np.where(old == new, 0.0, rel)
    rel = np.where(np.isnan(old) & np.isnan(new), 0.0, rel)
    rel = np.where(np.isnan(old) ^ np.isnan(new), np.inf, rel)
    return np.where(np.isnan(rel), np.inf, rel)


def where(label, keys):
    names = keys + ["occurrence"]
    return ", ".join(f"{k}={v}" for k, v in zip(names, label if isinstance(label, tuple) else (label,)))


def baseline_csv(baseline, name):
    p = subprocess.run(["git", "show", f"{baseline}:results/{name}.csv"], cwd=ROOT, capture_output=True, text=True)
    return pd.read_csv(io.StringIO(p.stdout)) if p.returncode == 0 else None


def baseline_csv_names(baseline):
    """Names of the CSVs committed under results/ at the baseline (the run log excluded)."""
    p = subprocess.run(["git", "ls-tree", "--name-only", f"{baseline}:results"], cwd=ROOT, capture_output=True,
                       text=True)
    return {n for n in p.stdout.split() if n.endswith(".csv") and n != LOG_NAME} if p.returncode == 0 else set()


def compare(results, baseline):
    """(table rows, notes, missing): table rows are (csv, column, rows compared, change, where, flagged); missing
    lists the baseline CSVs that are gone and the CSVs that lost rows."""
    table, notes = [], []
    missing = [f"{name}: whole CSV missing" for name in sorted(baseline_csv_names(baseline))
               if not (results / name).exists()]
    for path in sorted(results.glob("*.csv")):
        if path.name == LOG_NAME:
            continue
        new, old = pd.read_csv(path), baseline_csv(baseline, path.stem)
        if old is None:
            notes.append(f"{path.name}: new CSV (not at {baseline})")
            continue
        keys = key_columns(new)
        if keys != key_columns(old):
            notes.append(f"{path.name}: key columns differ (old {key_columns(old)}, new {keys}); rows by position")
            keys = []
        o, n = keyed(old, keys), keyed(new, keys)
        common = o.index.intersection(n.index, sort=False)
        if len(o) - len(common) or len(n) - len(common):
            notes.append(f"{path.name}: {len(n) - len(common)} rows added, {len(o) - len(common)} rows removed "
                         f"({len(common)} matched)")
        if len(o) - len(common):
            missing.append(f"{path.name}: {len(o) - len(common)} rows removed")
        added = [c for c in new.columns if c not in old.columns]
        removed = [c for c in old.columns if c not in new.columns]
        if added:
            notes.append(f"{path.name}: new columns {added}")
        if removed:
            notes.append(f"{path.name}: removed columns {removed}")
        for col in new.columns:
            if col in META or col in keys or col in added or is_timing_or_memory(col):
                continue
            a, b = o.loc[common, col], n.loc[common, col]
            numeric = all(is_numeric_dtype(s) for s in (old[col], new[col]))
            if numeric:
                rel = rel_change(a.to_numpy(), b.to_numpy())
                i = int(np.argmax(rel)) if len(rel) else 0
                worst = float(rel[i]) if len(rel) else 0.0
                table.append((path.name, col, len(common), f"{worst:.2e}", where(common[i], keys) if worst else "",
                              worst > TOLERANCE))
            else:
                differ = a.astype(object).fillna("").astype(str).to_numpy() != b.astype(object).fillna("").astype(str).to_numpy()
                first = where(common[int(np.argmax(differ))], keys) if differ.any() else ""
                table.append((path.name, col, len(common), f"{int(differ.sum())} rows differ (text)", first,
                              bool(differ.any())))
    return table, notes, missing


# ---------------------------------------------------------------- report
def md_table(header, rows):
    return ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + [
        "| " + " | ".join(str(x).replace("|", "/") for x in r) + " |" for r in rows]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", default="results")
    parser.add_argument("--baseline", default="ee2db14")
    args = parser.parse_args()
    results = pathlib.Path(args.results)
    commit, head = code_hash(), head_hash()

    checks = run_check_scripts(results)
    log = latest_log_rows(results)
    hashes = csv_hashes(results)
    table, notes, missing = compare(results, args.baseline)
    flagged = [r for r in table if r[5]]
    c11 = chunk11_rows(checks, log, hashes, commit, len(flagged), missing, args.baseline) + [manifest_row(results)]

    meta = metadata()
    try:
        ram = int(subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True).stdout) / 2**30
        meta["total_ram_gb"] = f"{ram:.0f}"
    except ValueError:
        pass
    for name in PACKAGES:
        try:
            meta[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            meta[name] = "not installed"
    for var in THREAD_VARS:
        meta[var] = os.environ.get(var, "unset")

    lines = ["# Chunk 11: final report", "",
             f"Results: `{results}`; code at git {commit}; HEAD {head}; generated {meta['timestamp']}.", "",
             "## Summary", ""]
    summary = []
    for chunk, name, code, found, _ in checks:
        counts = [sum(s == k for s, _ in found) for k in ("PASS", "WARN", "FAIL", "FLAG")]
        summary.append((chunk, name, *counts, code))
    summary.append(("c11", "check_all.py", *[sum(r[3] == k for r in c11) for k in ("PASS", "WARN", "FAIL")], 0, ""))
    lines += md_table(["Chunk", "Script", "PASS", "WARN", "FAIL", "FLAG", "Exit"], summary)
    lines += ["", "FLAG lines are the chunk specs' red-flag checks (not counted as FAIL).", "",
              "## Chunk 11 expected results", ""]
    lines += md_table(["Check", "Expected", "Observed", "Status"], c11)

    lines += ["", "## WARN, FAIL and FLAG lines", ""]
    listed = [(chunk, s, text) for chunk, _, _, found, _ in checks for s, text in found if s != "PASS"]
    lines += [f"- {chunk} **{s}** {text}" for chunk, s, text in listed] or ["None."]
    for chunk, name, code, found, err in checks:
        if code != 0 and not any(s == "FAIL" for s, _ in found):
            lines += ["", f"{name} exited {code} without FAIL lines; stderr:", "", "```", err, "```"]

    lines += ["", "## Run log", "", f"Last row per script from `{results / LOG_NAME}`.", ""]
    cols = ["script", "start", "end", "seconds", "exit_code", "peak_mb", "free_mem_mb_start", "quick", "repeats",
            "git_hash"]
    lines += (md_table(cols, log[cols].itertuples(index=False)) if len(log) else ["No run log."])

    lines += ["", "## Machine", ""] + [f"- {k}: {v}" for k, v in meta.items() if k not in ("git_hash", "timestamp")]

    lines += ["", f"## Changes against the previous run (git {args.baseline})", "",
              f"Each CSV in `{results}` against `git show {args.baseline}:results/<name>.csv`. Timings, memory, "
              "git_hash and timestamp are left out. Rows are matched by N, the text columns that name a row, and "
              "the occurrence number within that key. Numbers: largest |new - old| / |old|. Text and booleans: "
              f"rows that differ. Not judged here.", "", f"### Changed by more than {TOLERANCE:g}", ""]
    lines += (md_table(["CSV", "Column", "Rows", "Largest change", "Where"], [r[:5] for r in flagged])
              if flagged else ["None."])
    lines += ["", "### Rows, columns and CSVs added or removed", ""] + ([f"- {x}" for x in notes] or ["None."])
    lines += ["", "### Every compared column", ""]
    lines += md_table(["CSV", "Column", "Rows", "Largest change", "Where", "Changed"],
                      [(*r[:5], "**changed**" if r[5] else "") for r in table])
    lines.append("")

    report = results / "final_report.md"
    report.write_text("\n".join(lines))
    for c, _, o, s in c11:
        print(f"{s:4s}  {c}: {o}")
    print(f"{len(flagged)} columns changed by more than {TOLERANCE:g} against {args.baseline}")
    print(f"wrote {report}")
    return 1 if any(r[3] == "FAIL" for r in c11) else 0


if __name__ == "__main__":
    sys.exit(main())
