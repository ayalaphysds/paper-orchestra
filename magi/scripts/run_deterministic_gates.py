#!/usr/bin/env python3
"""Tier 1 Deterministic Hard-Veto Gate Runner for MAGI-EGM (paper-orchestra).

Reads a `paper_spec.yaml` contract and deterministically executes:
  1. Python certified interval / numerical audit scripts
  2. Pure-kernel Lean 4 projects (`lake build`, optional `lake exe`, 0-sorry/axiom audit)
  3. Upstream Physlib Lean 4 files (`lake env lean` inside `physics_verifier/physlib`)
  4. LaTeX / PDF structural gate (page limit, errors, undefined refs, overfulls)

Any mandatory gate failure produces `overall_status: "VETO_DETERMINISTIC"` and exit code 1.
No LLM vote in Tier 2 may override a Tier 1 deterministic veto.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml


REPO_ROOT = Path(__file__).resolve().parents[2]
PHYSLIB_DIR = REPO_ROOT / "physics_verifier" / "physlib"


def build_env() -> dict[str, str]:
    env = os.environ.copy()
    elan_bin = Path.home() / ".elan" / "bin"
    if elan_bin.exists():
        path_val = env.get("PATH", "")
        if str(elan_bin) not in path_val:
            env["PATH"] = f"{elan_bin}{os.pathsep}{path_val}"
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUTF8"] = "1"
    return env


def resolve_path(raw: str, base: Path) -> Path:
    p = Path(raw)
    return p if p.is_absolute() else (base / p).resolve()


def strip_lean_comments_and_strings(source: str) -> str:
    """Remove Lean 4 nested block comments, line comments, and string literals (preserving newlines)."""
    out: list[str] = []
    i = 0
    n = len(source)
    depth = 0
    in_string = False
    while i < n:
        ch = source[i]
        nxt = source[i + 1] if i + 1 < n else ""
        if depth == 0 and in_string:
            if ch == "\\" and i + 1 < n:
                out.append("  ")
                i += 2
                continue
            if ch == '"':
                in_string = False
                out.append(" ")
            elif ch == "\n":
                out.append("\n")
            else:
                out.append(" ")
            i += 1
            continue
        if depth == 0 and ch == '"':
            in_string = True
            out.append(" ")
            i += 1
            continue
        if ch == "/" and nxt == "-":
            depth += 1
            out.append("  ")
            i += 2
            continue
        if depth > 0 and ch == "-" and nxt == "/":
            depth -= 1
            out.append("  ")
            i += 2
            continue
        if depth == 0 and ch == "-" and nxt == "-":
            while i < n and source[i] != "\n":
                out.append(" ")
                i += 1
            continue
        if depth == 0:
            out.append(ch)
        elif ch == "\n":
            out.append("\n")
        else:
            out.append(" ")
        i += 1
    return "".join(out)


def scan_lean_files(
    lean_files: list[Path],
    forbid_sorry: bool,
    forbid_custom_axioms: bool,
) -> tuple[list[str], dict[str, Any]]:
    errors: list[str] = []
    sorry_hits: list[str] = []
    axiom_hits: list[str] = []
    for fpath in lean_files:
        text = fpath.read_text(encoding="utf-8", errors="replace")
        code = strip_lean_comments_and_strings(text)
        if forbid_sorry:
            for lineno, line in enumerate(code.splitlines(), start=1):
                if re.search(r"\b(sorry|admit)\b", line):
                    sorry_hits.append(f"{fpath.name}:{lineno}")
        if forbid_custom_axioms:
            for lineno, line in enumerate(code.splitlines(), start=1):
                if re.match(r"^\s*(?:private\s+|protected\s+)?axiom\b", line):
                    axiom_hits.append(f"{fpath.name}:{lineno}")
    if sorry_hits:
        errors.append(f"Forbidden sorry/admit detected in: {', '.join(sorry_hits)}")
    if axiom_hits:
        errors.append(f"Custom `axiom` declarations detected in: {', '.join(axiom_hits)}")
    return errors, {
        "files_scanned": len(lean_files),
        "sorry_count": len(sorry_hits),
        "custom_axiom_declarations": len(axiom_hits),
    }


def check_printed_axioms(output: str, allowed_axioms: set[str]) -> tuple[list[str], list[str]]:
    """Inspect `#print axioms` lines in Lean output against allowed standard axioms."""
    found_axioms: set[str] = set()
    disallowed: list[str] = []
    for match in re.finditer(r"'([^']+)'\s+depends on axioms:\s*\[([^\]]*)\]", output):
        thm = match.group(1)
        ax_list = [a.strip() for a in match.group(2).split(",") if a.strip()]
        for ax in ax_list:
            found_axioms.add(ax)
            if ax not in allowed_axioms:
                disallowed.append(f"{thm} -> {ax}")
    return sorted(found_axioms), disallowed


def run_cmd(
    cmd: list[str],
    cwd: Path,
    env: dict[str, str],
    timeout: int = 300,
) -> tuple[int, str, str, float]:
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(cwd),
            env=env,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
        )
        return proc.returncode, proc.stdout, proc.stderr, round(time.perf_counter() - t0, 2)
    except subprocess.TimeoutExpired as exc:
        return 124, str(exc.stdout or ""), f"TIMEOUT after {timeout}s", round(time.perf_counter() - t0, 2)
    except FileNotFoundError as exc:
        return 127, "", f"Executable not found: {exc}", round(time.perf_counter() - t0, 2)


def tail_text(text: str, max_lines: int = 25) -> str:
    lines = [ln for ln in text.splitlines() if ln.strip()]
    return "\n".join(lines[-max_lines:])


def run_python_gate(entry: dict[str, Any], project_dir: Path, env: dict[str, str]) -> dict[str, Any]:
    name = entry.get("name", "python_audit")
    script_path = resolve_path(entry["script"], project_dir)
    timeout = int(entry.get("timeout_seconds", 180))
    errors: list[str] = []
    metrics: dict[str, Any] = {"script": str(script_path)}

    if not script_path.exists():
        return {
            "category": "python_audit",
            "name": name,
            "passed": False,
            "duration_sec": 0.0,
            "metrics": metrics,
            "errors": [f"Python script not found: {script_path}"],
            "stdout_tail": "",
        }

    rc, stdout, stderr, dur = run_cmd([sys.executable, str(script_path)], script_path.parent, env, timeout)
    metrics["exit_code"] = rc
    if rc != 0:
        errors.append(f"Script exited with code {rc}: {tail_text(stderr or stdout, 8)}")

    expected_json_raw = entry.get("expected_json")
    if expected_json_raw:
        json_path = resolve_path(expected_json_raw, project_dir)
        metrics["expected_json"] = str(json_path)
        if not json_path.exists():
            errors.append(f"Expected JSON output not found: {json_path}")
        else:
            try:
                data = json.loads(json_path.read_text(encoding="utf-8"))
                for key in ("all_certified_intervals_passed", "all_passed", "passed"):
                    if key in data and isinstance(data[key], bool):
                        metrics[key] = data[key]
                        if not data[key]:
                            errors.append(f"JSON check `{key}` is False in {json_path.name}")
            except Exception as exc:
                errors.append(f"Invalid JSON in {json_path.name}: {exc}")

    return {
        "category": "python_audit",
        "name": name,
        "passed": len(errors) == 0,
        "duration_sec": dur,
        "metrics": metrics,
        "errors": errors,
        "stdout_tail": tail_text(stdout + ("\n" + stderr if stderr else "")),
    }


def run_lean_project_gate(
    entry: dict[str, Any],
    project_dir: Path,
    env: dict[str, str],
    allowed_axioms: set[str],
) -> dict[str, Any]:
    name = entry.get("name", "lean_project")
    lean_dir = resolve_path(entry["dir"], project_dir)
    forbid_sorry = bool(entry.get("forbid_sorry", True))
    forbid_custom_axioms = bool(entry.get("forbid_custom_axioms", True))
    timeout = int(entry.get("timeout_seconds", 300))
    errors: list[str] = []
    metrics: dict[str, Any] = {"dir": str(lean_dir)}
    combined_out: list[str] = []
    total_dur = 0.0

    if not lean_dir.exists():
        return {
            "category": "lean_project",
            "name": name,
            "passed": False,
            "duration_sec": 0.0,
            "metrics": metrics,
            "errors": [f"Lean project directory not found: {lean_dir}"],
            "stdout_tail": "",
        }

    lean_files = [
        p for p in lean_dir.rglob("*.lean") if ".lake" not in p.parts
    ]
    scan_errs, scan_metrics = scan_lean_files(lean_files, forbid_sorry, forbid_custom_axioms)
    errors.extend(scan_errs)
    metrics.update(scan_metrics)

    if entry.get("run_lake_build", True):
        rc, out, err, dur = run_cmd(["lake", "build"], lean_dir, env, timeout)
        total_dur += dur
        metrics["lake_build_exit"] = rc
        combined_out.append(out + ("\n" + err if err else ""))
        if rc != 0:
            errors.append(f"`lake build` failed with exit code {rc}")

    exe_name = (entry.get("executable") or "").strip()
    if exe_name and not errors:
        rc, out, err, dur = run_cmd(["lake", "exe", exe_name], lean_dir, env, timeout)
        total_dur += dur
        metrics["lake_exe_exit"] = rc
        combined_out.append(out + ("\n" + err if err else ""))
        if rc != 0:
            errors.append(f"`lake exe {exe_name}` failed with exit code {rc}")

    joined = "\n".join(combined_out)
    if forbid_sorry and "declaration uses 'sorry'" in joined:
        errors.append("Lean compiler reported `declaration uses 'sorry'`")
    printed_axioms, disallowed = check_printed_axioms(joined, allowed_axioms)
    if printed_axioms:
        metrics["printed_axioms"] = printed_axioms
    if disallowed:
        errors.append(f"Disallowed axioms reported by Lean: {', '.join(disallowed)}")

    return {
        "category": "lean_project",
        "name": name,
        "passed": len(errors) == 0,
        "duration_sec": round(total_dur, 2),
        "metrics": metrics,
        "errors": errors,
        "stdout_tail": tail_text(joined),
    }


def run_physlib_gate(
    entry: dict[str, Any],
    env: dict[str, str],
    allowed_axioms: set[str],
) -> dict[str, Any]:
    name = entry.get("name", "physlib_file")
    target_file = resolve_path(entry["file"], REPO_ROOT)
    forbid_sorry = bool(entry.get("forbid_sorry", True))
    forbid_custom_axioms = bool(entry.get("forbid_custom_axioms", True))
    timeout = int(entry.get("timeout_seconds", 300))
    errors: list[str] = []
    metrics: dict[str, Any] = {"file": str(target_file)}

    if not PHYSLIB_DIR.exists():
        return {
            "category": "physlib",
            "name": name,
            "passed": False,
            "duration_sec": 0.0,
            "metrics": metrics,
            "errors": [f"Physlib environment not found at: {PHYSLIB_DIR}"],
            "stdout_tail": "",
        }
    if not target_file.exists():
        return {
            "category": "physlib",
            "name": name,
            "passed": False,
            "duration_sec": 0.0,
            "metrics": metrics,
            "errors": [f"Physlib audit Lean file not found: {target_file}"],
            "stdout_tail": "",
        }

    scan_errs, scan_metrics = scan_lean_files([target_file], forbid_sorry, forbid_custom_axioms)
    errors.extend(scan_errs)
    metrics.update(scan_metrics)

    rc, out, err, dur = run_cmd(["lake", "env", "lean", str(target_file)], PHYSLIB_DIR, env, timeout)
    metrics["exit_code"] = rc
    joined = out + ("\n" + err if err else "")
    if rc != 0:
        errors.append(f"`lake env lean` failed with exit code {rc}")
    if forbid_sorry and "declaration uses 'sorry'" in joined:
        errors.append("Lean compiler reported `declaration uses 'sorry'` in Physlib bridge")

    printed_axioms, disallowed = check_printed_axioms(joined, allowed_axioms)
    if printed_axioms:
        metrics["printed_axioms"] = printed_axioms
    if disallowed:
        errors.append(f"Disallowed axioms in Physlib bridge: {', '.join(disallowed)}")

    return {
        "category": "physlib",
        "name": name,
        "passed": len(errors) == 0,
        "duration_sec": dur,
        "metrics": metrics,
        "errors": errors,
        "stdout_tail": tail_text(joined),
    }


def count_pdf_pages(pdf_path: Path) -> int | None:
    try:
        from pypdf import PdfReader  # type: ignore

        return len(PdfReader(str(pdf_path)).pages)
    except Exception:
        pass
    try:
        proc = subprocess.run(
            ["pdfinfo", str(pdf_path)],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=15,
        )
        m = re.search(r"Pages:\s+(\d+)", proc.stdout)
        if m:
            return int(m.group(1))
    except Exception:
        pass
    return None


def run_latex_gate(spec: dict[str, Any], project_dir: Path) -> dict[str, Any]:
    t0 = time.perf_counter()
    drafting = spec.get("drafting", {})
    constraints = spec.get("constraints", {})
    gate_cfg = spec.get("gates", {}).get("latex_gate", {})

    tex_path = resolve_path(drafting.get("manuscript_tex", "manuscript.tex"), project_dir)
    pdf_path = resolve_path(drafting.get("manuscript_pdf", "manuscript.pdf"), project_dir)
    log_raw = drafting.get("manuscript_log", "")
    log_path = resolve_path(log_raw, project_dir) if log_raw else tex_path.with_suffix(".log")

    errors: list[str] = []
    metrics: dict[str, Any] = {
        "tex_path": str(tex_path),
        "pdf_path": str(pdf_path),
        "log_path": str(log_path),
    }

    if not tex_path.exists():
        errors.append(f"Manuscript .tex not found: {tex_path}")
    else:
        tex_text = tex_path.read_text(encoding="utf-8", errors="replace")
        active_lines = [ln for ln in tex_text.splitlines() if not ln.lstrip().startswith("%")]
        active_tex = "\n".join(active_lines)
        fig_count = len(re.findall(r"\\begin\{figure\*?\}", active_tex))
        metrics["figure_environments"] = fig_count
        max_figs = constraints.get("max_figures")
        if max_figs is not None and gate_cfg.get("enforce_figure_limit", False) and fig_count > int(max_figs):
            errors.append(f"Figure count ({fig_count}) exceeds max_figures ({max_figs})")

    if not pdf_path.exists():
        errors.append(f"Compiled PDF not found: {pdf_path}")
    else:
        pages = count_pdf_pages(pdf_path)
        metrics["pdf_pages"] = pages
        max_pages = constraints.get("max_pages")
        if pages is None:
            errors.append(f"Unable to read page count from PDF: {pdf_path}")
        elif gate_cfg.get("enforce_page_limit", True) and max_pages is not None and pages > int(max_pages):
            errors.append(f"PDF page count ({pages}) exceeds constraints.max_pages ({max_pages})")

    if log_path.exists():
        log_text = log_path.read_text(encoding="utf-8", errors="replace")
        fatal_errors = [ln for ln in log_text.splitlines() if ln.startswith("! ")]
        undef_refs = re.findall(
            r"(?:LaTeX Warning: (?:Reference|Citation) .+ undefined|There were undefined references)",
            log_text,
        )
        overfulls = re.findall(r"Overfull \\hbox", log_text)

        metrics["latex_fatal_errors"] = len(fatal_errors)
        metrics["undefined_refs_or_cites"] = len(undef_refs)
        metrics["overfull_hbox_count"] = len(overfulls)

        if gate_cfg.get("enforce_zero_errors", True) and fatal_errors:
            errors.append(f"LaTeX log contains {len(fatal_errors)} fatal error(s): {fatal_errors[0]}")
        if gate_cfg.get("enforce_zero_undefined_refs", True) and undef_refs:
            errors.append(f"LaTeX log contains {len(undef_refs)} undefined reference/citation warning(s)")
        max_overfulls = constraints.get("max_latex_overfull_warnings")
        if gate_cfg.get("enforce_max_overfulls", True) and max_overfulls is not None and len(overfulls) > int(max_overfulls):
            errors.append(
                f"LaTeX overfull \\hbox count ({len(overfulls)}) exceeds max_latex_overfull_warnings ({max_overfulls})"
            )
    else:
        metrics["log_present"] = False

    return {
        "category": "latex_gate",
        "name": "latex_and_pdf_compliance",
        "passed": len(errors) == 0,
        "duration_sec": round(time.perf_counter() - t0, 2),
        "metrics": metrics,
        "errors": errors,
        "stdout_tail": "",
    }


def execute_tier1(spec_path: Path, skip_latex: bool = False, output_override: Path | None = None) -> tuple[dict[str, Any], Path]:
    spec = yaml.safe_load(spec_path.read_text(encoding="utf-8"))
    project_cfg = spec.get("project", {})
    project_dir = resolve_path(project_cfg["project_dir"], REPO_ROOT)
    reports_dir = resolve_path(project_cfg.get("reports_dir", "magi_reports"), project_dir)
    reports_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_override or (reports_dir / "tier1_gate_result.json")

    constraints = spec.get("constraints", {})
    allowed_axioms = set(
        constraints.get("allowed_lean_axioms", ["propext", "Classical.choice", "Quot.sound"])
    )
    gates_cfg = spec.get("gates", {})
    env = build_env()

    results: list[dict[str, Any]] = []

    for entry in gates_cfg.get("python_audits", []) or []:
        if entry.get("enabled", True):
            results.append(run_python_gate(entry, project_dir, env))

    for entry in gates_cfg.get("lean_projects", []) or []:
        if entry.get("enabled", True):
            results.append(run_lean_project_gate(entry, project_dir, env, allowed_axioms))

    for entry in gates_cfg.get("physlib_files", []) or []:
        if entry.get("enabled", True):
            results.append(run_physlib_gate(entry, env, allowed_axioms))

    latex_cfg = gates_cfg.get("latex_gate", {})
    if not skip_latex and latex_cfg.get("enabled", True):
        results.append(run_latex_gate(spec, project_dir))

    passed_count = sum(1 for r in results if r["passed"])
    failed_count = len(results) - passed_count
    all_ok = failed_count == 0 and len(results) > 0

    payload = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "spec_path": str(spec_path.resolve()),
        "project_id": project_cfg.get("id", "unknown"),
        "project_title": project_cfg.get("title", ""),
        "project_dir": str(project_dir),
        "skip_latex": skip_latex,
        "overall_status": "PASS" if all_ok else "VETO_DETERMINISTIC",
        "passed": all_ok,
        "summary": {
            "total_gates": len(results),
            "passed_gates": passed_count,
            "failed_gates": failed_count,
        },
        "gates": results,
    }

    if len(results) == 0:
        payload["overall_status"] = "VETO_DETERMINISTIC"
        payload["passed"] = False
        payload["error"] = "No deterministic gates were enabled in paper_spec.yaml."

    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return payload, out_path


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Ejecuta las compuertas deterministas Nivel 1 (Veto Absoluto) de MAGI-EGM."
    )
    parser.add_argument("--spec", required=True, help="Ruta a paper_spec.yaml.")
    parser.add_argument(
        "--skip-latex",
        action="store_true",
        help="Omite la compuerta LaTeX/PDF (útil en Fase 2 antes de redactar).",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Ruta opcional para el JSON de salida (default: <project_dir>/<reports_dir>/tier1_gate_result.json).",
    )
    args = parser.parse_args()

    spec_path = resolve_path(args.spec, REPO_ROOT)
    if not spec_path.exists():
        print(f"ERROR: Spec no encontrado: {spec_path}", file=sys.stderr)
        return 2

    out_override = Path(args.output).resolve() if args.output else None
    payload, out_path = execute_tier1(spec_path, skip_latex=args.skip_latex, output_override=out_override)

    print("=" * 72)
    print(f"MAGI TIER 1 DETERMINISTIC GATES — {payload['project_id']}")
    print("=" * 72)
    for g in payload["gates"]:
        tag = "PASS" if g["passed"] else "VETO"
        print(f"[{tag}] ({g['category']}) {g['name']} — {g['duration_sec']}s")
        for err in g.get("errors", []):
            print(f"       -> {err}")
    print("-" * 72)
    print(f"OVERALL STATUS: {payload['overall_status']} ({payload['summary']['passed_gates']}/{payload['summary']['total_gates']})")
    print(f"JSON REPORT:    {out_path}")
    return 0 if payload["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
