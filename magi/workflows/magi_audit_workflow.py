"""MAGI Hybrid 2-Tier Audit Workflow for Antigravity `run_workflow`.

Tier 1 (Deterministic Hard Veto):
  Executes `magi/scripts/run_deterministic_gates.py` (Lean 4, Physlib, Python
  certified intervals, LaTeX/PDF gate). If Tier 1 fails, no LLM vote can
  override it -> `VETO_DETERMINISTIC`.

Tier 2 (MAGI 3-Chamber Goldfish Council):
  Spawns MELCHIOR-1, BALTHASAR-2, and CASPER-3 concurrently in fresh, isolated,
  read-only contexts with strict JSON schema outputs, computes the hybrid
  verdict deterministically in Python, and writes `magi_audit_report.md`.
"""

import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


REPO_ROOT = Path(WORKSPACES[0]).resolve() if WORKSPACES else Path.cwd().resolve()
GATE_SCRIPT = REPO_ROOT / "magi" / "scripts" / "run_deterministic_gates.py"


def find_workspace_python() -> str:
    """Locate a Python interpreter that has the workspace dependencies (e.g. PyYAML)."""
    candidates: list[str] = []
    if os.environ.get("MAGI_PYTHON"):
        candidates.append(os.environ["MAGI_PYTHON"])
    for name in ("python", "python3"):
        found = shutil.which(name)
        if found:
            candidates.append(found)
    candidates.append(sys.executable)

    seen: set[str] = set()
    for cand in candidates:
        norm = str(Path(cand).resolve()) if Path(cand).exists() else cand
        if norm in seen:
            continue
        seen.add(norm)
        try:
            probe = subprocess.run(
                [cand, "-c", "import yaml; print('OK')"],
                capture_output=True,
                text=True,
                timeout=10,
            )
            if probe.returncode == 0 and "OK" in probe.stdout:
                return cand
        except Exception:
            continue
    raise RuntimeError(
        f"No Python interpreter with PyYAML found (checked: {list(seen)}). "
        "Set MAGI_PYTHON or install pyyaml."
    )


def utf8_env() -> dict[str, str]:
    env = os.environ.copy()
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUTF8"] = "1"
    return env


def load_yaml_via_python(py_exe: str, yaml_path: Path) -> dict:
    code = (
        "import json, pathlib, sys, yaml; "
        "data = yaml.safe_load(pathlib.Path(sys.argv[1]).read_text(encoding='utf-8')); "
        "sys.stdout.write(json.dumps(data, ensure_ascii=False))"
    )
    proc = subprocess.run(
        [py_exe, "-c", code, str(yaml_path)],
        env=utf8_env(),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=30,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Failed to parse YAML '{yaml_path}': {proc.stderr or proc.stdout}")
    return json.loads(proc.stdout)

CHAMBER_SCHEMA = {
    "type": "object",
    "properties": {
        "chamber": {"type": "string"},
        "vote": {"type": "string", "enum": ["APPROVE", "CONDITIONAL", "REJECT"]},
        "human_escalation_needed": {"type": "boolean"},
        "escalation_reason": {"type": "string"},
        "executive_summary": {"type": "string"},
        "drift_items": {
            "type": "array",
            "items": {"type": "string"},
        },
        "findings": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "severity": {"type": "string", "enum": ["BLOCKER", "MAJOR", "NIT"]},
                    "scope": {"type": "string"},
                    "issue": {"type": "string"},
                    "recommendation": {"type": "string"},
                },
                "required": ["severity", "scope", "issue", "recommendation"],
            },
        },
    },
    "required": [
        "chamber",
        "vote",
        "human_escalation_needed",
        "escalation_reason",
        "executive_summary",
        "drift_items",
        "findings",
    ],
}


def resolve_path(raw: str, base: Path) -> Path:
    p = Path(raw)
    return p if p.is_absolute() else (base / p).resolve()


def collect_artifact_paths(spec: dict, project_dir: Path) -> dict[str, list[str]]:
    drafting = spec.get("drafting", {})
    gates = spec.get("gates", {})
    magi_cfg = spec.get("magi", {})

    manuscript_files = []
    tex_raw = drafting.get("manuscript_tex")
    if tex_raw:
        tex_p = resolve_path(tex_raw, project_dir)
        manuscript_files.append(str(tex_p))
        bib_candidate = tex_p.parent / "references.bib"
        if bib_candidate.exists():
            manuscript_files.append(str(bib_candidate))

    lean_files = []
    for lp in gates.get("lean_projects", []) or []:
        if lp.get("enabled", True):
            ldir = resolve_path(lp["dir"], project_dir)
            if ldir.exists():
                for f in sorted(ldir.rglob("*.lean")):
                    if ".lake" not in f.parts:
                        lean_files.append(str(f))

    physlib_files = []
    for pf in gates.get("physlib_files", []) or []:
        if pf.get("enabled", True):
            physlib_files.append(str(resolve_path(pf["file"], REPO_ROOT)))

    python_and_json = []
    for pa in gates.get("python_audits", []) or []:
        if pa.get("enabled", True):
            python_and_json.append(str(resolve_path(pa["script"], project_dir)))
            if pa.get("expected_json"):
                python_and_json.append(str(resolve_path(pa["expected_json"], project_dir)))

    extra = []
    for raw in magi_cfg.get("extra_context_files", []) or []:
        cand = resolve_path(raw, project_dir)
        if not cand.exists():
            cand = resolve_path(raw, REPO_ROOT)
        extra.append(str(cand))

    return {
        "manuscript": manuscript_files,
        "lean": lean_files,
        "physlib": physlib_files,
        "python_and_json": python_and_json,
        "extra": extra,
    }


def compute_hybrid_verdict(tier1_passed: bool, chamber_results: list[dict]) -> tuple[str, dict]:
    total_blockers = 0
    total_majors = 0
    total_nits = 0
    approve_votes = 0
    conditional_votes = 0
    reject_votes = 0
    escalations = []

    normalized_votes = []
    for r in chamber_results:
        findings = r.get("findings", [])
        b = sum(1 for f in findings if f.get("severity") == "BLOCKER")
        m = sum(1 for f in findings if f.get("severity") == "MAJOR")
        n = sum(1 for f in findings if f.get("severity") == "NIT")
        total_blockers += b
        total_majors += m
        total_nits += n

        # Enforce consistent vote calibration deterministically
        raw_vote = r.get("vote", "REJECT")
        eff_vote = raw_vote
        if b > 0:
            eff_vote = "REJECT"
        elif m > 0 and raw_vote == "APPROVE":
            eff_vote = "CONDITIONAL"

        if eff_vote == "APPROVE":
            approve_votes += 1
        elif eff_vote == "CONDITIONAL":
            conditional_votes += 1
        else:
            reject_votes += 1

        if r.get("human_escalation_needed"):
            escalations.append(f"{r.get('chamber', 'UNKNOWN')}: {r.get('escalation_reason', '')}")

        normalized_votes.append({
            "chamber": r.get("chamber", "UNKNOWN"),
            "raw_vote": raw_vote,
            "effective_vote": eff_vote,
            "blockers": b,
            "majors": m,
            "nits": n,
            "human_escalation_needed": bool(r.get("human_escalation_needed", False)),
        })

    stats = {
        "approve_votes": approve_votes,
        "conditional_votes": conditional_votes,
        "reject_votes": reject_votes,
        "total_blockers": total_blockers,
        "total_majors": total_majors,
        "total_nits": total_nits,
        "escalations": escalations,
        "chamber_votes": normalized_votes,
    }

    if not tier1_passed:
        return "VETO_DETERMINISTIC", stats
    if reject_votes > 0 or total_blockers > 0 or approve_votes < 2:
        return "REJECTED_BY_MAGI", stats
    if escalations or (approve_votes == 2 and total_majors > 0):
        return "HUMAN_DECISION_REQUIRED", stats
    return "APPROVED_BY_MAGI", stats


def render_markdown_report(
    spec: dict,
    spec_path: Path,
    round_num: int,
    verdict: str,
    tier1: dict,
    tier1_json_path: Path,
    chamber_results: list[dict],
    stats: dict,
) -> str:
    proj = spec.get("project", {})
    lines = [
        f"# MAGI Hybrid Audit Report — {proj.get('title', proj.get('id', 'Project'))}",
        "",
        f"- **Fecha (UTC):** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}",
        f"- **Ronda de auditoría:** `{round_num}` (máx. `{spec.get('magi', {}).get('max_review_rounds', 2)}`)",
        f"- **Contrato:** `{spec_path}`",
        f"- **Veredicto Final MAGI:** **`{verdict}`**",
        "",
        "---",
        "",
        "## Nivel 1 — Compuertas Deterministas (Veto Absoluto)",
        "",
        f"- **Estado Nivel 1:** `{tier1['overall_status']}` ({tier1['summary']['passed_gates']}/{tier1['summary']['total_gates']} aprobadas)",
        f"- **Artefacto JSON:** `{tier1_json_path}`",
        "",
        "| Categoría | Compuerta | Estado | Duración (s) | Observaciones |",
        "| :--- | :--- | :--- | ---: | :--- |",
    ]

    for g in tier1.get("gates", []):
        st = "PASS" if g["passed"] else "VETO"
        obs = "; ".join(g.get("errors", [])) if g.get("errors") else "OK"
        if g["category"] == "latex_gate" and g["passed"]:
            m = g.get("metrics", {})
            obs = (
                f"pages={m.get('pdf_pages')}, figs={m.get('figure_environments')}, "
                f"overfull={m.get('overfull_hbox_count', 'n/a')}"
            )
        elif g["category"] in ("lean_project", "physlib") and g["passed"]:
            m = g.get("metrics", {})
            obs = (
                f"files={m.get('files_scanned')}, sorry={m.get('sorry_count')}, "
                f"custom_axioms={m.get('custom_axiom_declarations')}"
            )
        lines.append(f"| `{g['category']}` | `{g['name']}` | **{st}** | {g['duration_sec']} | {obs} |")

    lines.extend(["", "---", "", "## Nivel 2 — Consejo Adversarial Goldfish MAGI", ""])

    if not chamber_results:
        lines.append(
            "> Consejo Goldfish omitido por **Veto Determinista de Nivel 1** (`run_goldfish_on_veto=false`). "
            "Corrige las compuertas fallidas de Nivel 1 antes de lanzar una auditoría editorial/conceptual."
        )
        return "\n".join(lines) + "\n"

    lines.extend([
        "| Cámara | Voto Raw | Voto Efectivo | 🔴 Blocker | 🟡 Major | 🟢 Nit | Escalación Humana |",
        "| :--- | :--- | :--- | ---: | ---: | ---: | :--- |",
    ])
    for cv in stats["chamber_votes"]:
        esc = "SÍ" if cv["human_escalation_needed"] else "No"
        lines.append(
            f"| **{cv['chamber']}** | `{cv['raw_vote']}` | **`{cv['effective_vote']}`** | "
            f"{cv['blockers']} | {cv['majors']} | {cv['nits']} | {esc} |"
        )

    lines.extend(["", "### Síntesis por Cámara", ""])
    for r in chamber_results:
        lines.append(f"- **{r.get('chamber')} (`{r.get('vote')}`):** {r.get('executive_summary', '').strip()}")
        if r.get("human_escalation_needed") and r.get("escalation_reason"):
            lines.append(f"  - *Escalación humana:* {r['escalation_reason'].strip()}")

    drift_all = []
    for r in chamber_results:
        for d in r.get("drift_items", []) or []:
            if d and d.strip().lower() not in ("none", "no drift", "no drift detected", "no drift detected."):
                drift_all.append((r.get("chamber", "UNKNOWN"), d.strip()))

    lines.extend(["", "### Auditoría de Drift (`.tex` ↔ Código / Pruebas)", ""])
    if not drift_all:
        lines.append("No drift detected.")
    else:
        for ch, item in drift_all:
            lines.append(f"- **[{ch}]** {item}")

    sev_rank = {"BLOCKER": 0, "MAJOR": 1, "NIT": 2}
    sev_icon = {"BLOCKER": "🔴 BLOCKER", "MAJOR": "🟡 MAJOR", "NIT": "🟢 NIT"}
    flat_findings = []
    for r in chamber_results:
        ch = r.get("chamber", "UNKNOWN")
        for f in r.get("findings", []) or []:
            flat_findings.append((sev_rank.get(f.get("severity", "NIT"), 3), ch, f))
    flat_findings.sort(key=lambda x: x[0])

    lines.extend(["", "### Hallazgos Priorizados (Blocker → Major → Nit)", ""])
    if not flat_findings:
        lines.append("Sin hallazgos reportados.")
    else:
        for idx, (_, ch, f) in enumerate(flat_findings, start=1):
            sev = sev_icon.get(f.get("severity", "NIT"), f.get("severity", "NIT"))
            lines.extend([
                f"#### {idx}. {sev} — `{ch}` (`{f.get('scope', 'general')}`)",
                f"- **Hallazgo:** {f.get('issue', '').strip()}",
                f"- **Recomendación:** {f.get('recommendation', '').strip()}",
                "",
            ])

    return "\n".join(lines).rstrip() + "\n"


# ---------------- Main Workflow Execution ----------------

spec_raw = args.get("spec_path")
if not spec_raw:
    raise ValueError("Missing required workflow arg: `spec_path`")

round_num = int(args.get("round", 1))
run_goldfish_on_veto = bool(args.get("run_goldfish_on_veto", False))
skip_latex = bool(args.get("skip_latex", False))
chamber_model = args.get("chamber_model", "inherit")
chamber_agent_type = args.get("chamber_agent_type", "research")

spec_path = resolve_path(spec_raw, REPO_ROOT)
if not spec_path.exists():
    raise FileNotFoundError(f"Spec file not found: {spec_path}")

WORKSPACE_PYTHON = find_workspace_python()
log(f"Workspace Python resolved: {WORKSPACE_PYTHON}")

spec = load_yaml_via_python(WORKSPACE_PYTHON, spec_path)
proj_cfg = spec.get("project", {})
project_dir = resolve_path(proj_cfg["project_dir"], REPO_ROOT)
reports_dir = resolve_path(proj_cfg.get("reports_dir", "magi_reports"), project_dir)
reports_dir.mkdir(parents=True, exist_ok=True)
tier1_json_path = reports_dir / "tier1_gate_result.json"

phase("Tier 1: Deterministic Hard Gates")
log(f"Running deterministic gates for spec: {spec_path}")
cmd = [
    WORKSPACE_PYTHON,
    str(GATE_SCRIPT),
    "--spec",
    str(spec_path),
    "--output",
    str(tier1_json_path),
]
if skip_latex:
    cmd.append("--skip-latex")

proc = subprocess.run(
    cmd,
    cwd=str(REPO_ROOT),
    env=utf8_env(),
    capture_output=True,
    text=True,
    encoding="utf-8",
    errors="replace",
)
log(proc.stdout.strip())
if proc.stderr.strip():
    log("STDERR:", proc.stderr.strip())

if not tier1_json_path.exists():
    raise RuntimeError(f"Tier 1 gate script did not produce {tier1_json_path} (exit={proc.returncode})")

tier1 = json.loads(tier1_json_path.read_text(encoding="utf-8"))
tier1_passed = bool(tier1.get("passed", False))
log(f"Tier 1 status: {tier1.get('overall_status')} (passed={tier1_passed})")

chamber_results = []
if tier1_passed or run_goldfish_on_veto:
    phase("Tier 2: MAGI Goldfish Council (Parallel Read-Only)")
    magi_cfg = spec.get("magi", {})
    standard_path = resolve_path(
        magi_cfg.get("standard_file", "magi/standards/scientific_paper_standard.md"),
        REPO_ROOT,
    )
    artifacts = collect_artifact_paths(spec, project_dir)
    target_lang = spec.get("target", {}).get("language", "es")
    lang_label = "Spanish" if target_lang == "es" else "English"

    chambers = magi_cfg.get("chambers", [])
    if not chambers:
        raise ValueError("No chambers defined under `magi.chambers` in paper_spec.yaml")

    def build_chamber_prompt(ch: dict) -> str:
        persona_path = resolve_path(ch["persona_file"], REPO_ROOT)
        cid = ch["id"]
        focus = ch.get("focus", "")
        file_inventory = json.dumps(artifacts, indent=2, ensure_ascii=False)
        return (
            f"MAGI Goldfish Audit — Chamber {cid} ({focus})\n\n"
            f"You are operating in strict fresh-context, read-only Goldfish isolation.\n"
            f"1. Read your persona instructions first: `{persona_path}`\n"
            f"2. Read the scientific standard: `{standard_path}`\n"
            f"3. Read the project contract (`paper_spec.yaml`): `{spec_path}`\n"
            f"4. Read the Tier 1 deterministic gate result: `{tier1_json_path}`\n"
            f"5. Inspect the actual manuscript and verification files listed below directly from disk:\n"
            f"```json\n{file_inventory}\n```\n\n"
            f"Audit rules:\n"
            f"- Set `chamber` to exact string `\"{cid}\"`.\n"
            f"- Write `executive_summary`, `escalation_reason`, `drift_items`, `issue`, and `recommendation` in {lang_label}.\n"
            f"- Cite concrete file names, line numbers, equations, or theorem names you directly read.\n"
            f"- Strict vote calibration: >=1 BLOCKER => REJECT; 0 BLOCKER & >=1 MAJOR => CONDITIONAL; 0 BLOCKER & 0 MAJOR => APPROVE.\n"
            f"- Be rigorous, objective, and adversarial (no flattery or filler). Only flag real, verifiable issues.\n"
            f"- Finish by calling the `finish` tool with the exact JSON schema."
        )

    log(f"Dispatching {len(chambers)} fresh Goldfish chambers in parallel (type={chamber_agent_type})...")
    chamber_results = await parallel(
        chambers,
        lambda ch: agent(
            build_chamber_prompt(ch),
            schema=CHAMBER_SCHEMA,
            role=f"MAGI {ch['id']}",
            type_name=chamber_agent_type,
            model=chamber_model,
        ),
    )
    for res in chamber_results:
        log(f"Chamber {res.get('chamber')} -> vote={res.get('vote')}, findings={len(res.get('findings', []))}")
else:
    log("Skipping Tier 2 Goldfish Council due to Tier 1 Deterministic Veto.")

phase("MAGI Hybrid Verdict & Report")
verdict, stats = compute_hybrid_verdict(tier1_passed, chamber_results)

report_md = render_markdown_report(
    spec=spec,
    spec_path=spec_path,
    round_num=round_num,
    verdict=verdict,
    tier1=tier1,
    tier1_json_path=tier1_json_path,
    chamber_results=chamber_results,
    stats=stats,
)

round_report_path = reports_dir / f"magi_audit_report_r{round_num}.md"
latest_report_path = reports_dir / "magi_audit_report.md"
verdict_json_path = reports_dir / "magi_audit_verdict.json"

round_report_path.write_text(report_md, encoding="utf-8")
latest_report_path.write_text(report_md, encoding="utf-8")
verdict_json_path.write_text(
    json.dumps(
        {
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "round": round_num,
            "verdict": verdict,
            "tier1_passed": tier1_passed,
            "tier1_status": tier1.get("overall_status"),
            "stats": stats,
            "chambers": chamber_results,
            "report_path": str(latest_report_path),
        },
        indent=2,
        ensure_ascii=False,
    ),
    encoding="utf-8",
)

log(f"FINAL VERDICT: {verdict}")
log(f"Report written to: {latest_report_path}")

print(
    json.dumps(
        {
            "verdict": verdict,
            "tier1_status": tier1.get("overall_status"),
            "chamber_votes": stats["chamber_votes"],
            "total_blockers": stats["total_blockers"],
            "total_majors": stats["total_majors"],
            "total_nits": stats["total_nits"],
            "report_path": str(latest_report_path),
            "tier1_json_path": str(tier1_json_path),
            "verdict_json_path": str(verdict_json_path),
        },
        indent=2,
        ensure_ascii=False,
    )
)
