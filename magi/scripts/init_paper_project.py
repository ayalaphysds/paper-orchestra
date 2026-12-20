#!/usr/bin/env python3
"""Initialize a new MAGI-EGM paper project inside paper-orchestra.

Creates a self-contained project folder with:
  - paper_spec.yaml (the MAGI contract for idea + criteria + verification gates)
  - raw_materials/idea_sparse.md & experimental_log.md (bridge to paper_writing_cli.py)
  - lean/, scripts/, results/, magi_reports/
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
import yaml


REPO_ROOT = Path(__file__).resolve().parents[2]
TEMPLATE_PATH = REPO_ROOT / "magi" / "schemas" / "paper_spec.template.yaml"


def slugify(text: str) -> str:
    slug = re.sub(r"[^a-zA-Z0-9]+", "-", text.strip().lower()).strip("-")
    return slug or "paper-project"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Inicializa un proyecto de artículo listo para el flujo MAGI-EGM."
    )
    parser.add_argument(
        "--project_dir",
        required=True,
        help="Ruta del proyecto relativa a la raíz de paper-orchestra (o absoluta).",
    )
    parser.add_argument("--title", required=True, help="Título tentativo del artículo.")
    parser.add_argument("--venue", default="JOSA A", help="Revista objetivo (default: JOSA A).")
    parser.add_argument("--language", default="es", choices=["es", "en"], help="Idioma (es|en).")
    parser.add_argument("--max_pages", type=int, default=10, help="Límite de páginas (default: 10).")
    parser.add_argument("--max_figures", type=int, default=4, help="Máximo de figuras (default: 4).")
    parser.add_argument(
        "--engine",
        default="direct_latex",
        choices=["direct_latex", "paper_orchestra_cli"],
        help="Motor de redacción (default: direct_latex).",
    )
    parser.add_argument("--author", default="Autor Principal", help="Nombre del autor.")
    parser.add_argument(
        "--thesis",
        default="",
        help="Tesis central opcional para prellenar paper_spec.yaml.",
    )
    parser.add_argument("--force", action="store_true", help="Sobrescribe paper_spec.yaml si existe.")
    return parser


def main() -> int:
    args = build_parser().parse_args()

    raw_dir = Path(args.project_dir)
    project_path = raw_dir if raw_dir.is_absolute() else (REPO_ROOT / raw_dir)
    try:
        rel_project_dir = project_path.resolve().relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        rel_project_dir = project_path.resolve().as_posix()

    spec_path = project_path / "paper_spec.yaml"
    if spec_path.exists() and not args.force:
        print(f"ERROR: '{spec_path}' ya existe. Usa --force para sobrescribir.", file=sys.stderr)
        return 1

    if not TEMPLATE_PATH.exists():
        print(f"ERROR: Plantilla no encontrada en '{TEMPLATE_PATH}'.", file=sys.stderr)
        return 1

    with TEMPLATE_PATH.open("r", encoding="utf-8") as fh:
        spec = yaml.safe_load(fh)

    spec["project"]["id"] = slugify(args.title)
    spec["project"]["title"] = args.title
    spec["project"]["authors"] = [args.author]
    spec["project"]["project_dir"] = rel_project_dir

    if args.thesis.strip():
        spec["idea"]["central_thesis"] = args.thesis.strip()

    spec["target"]["venue"] = args.venue
    spec["target"]["language"] = args.language
    spec["constraints"]["max_pages"] = args.max_pages
    spec["constraints"]["max_figures"] = args.max_figures
    spec["drafting"]["engine"] = args.engine

    for sub in ("raw_materials", "scripts", "results", "lean", "magi_reports"):
        (project_path / sub).mkdir(parents=True, exist_ok=True)

    with spec_path.open("w", encoding="utf-8") as fh:
        yaml.safe_dump(spec, fh, sort_keys=False, allow_unicode=True)

    idea_md = project_path / "raw_materials" / "idea_sparse.md"
    if not idea_md.exists() or args.force:
        idea_md.write_text(
            f"# {args.title}\n\n"
            f"## Tesis Central\n{spec['idea']['central_thesis']}\n\n"
            "## Ecuaciones de Gobierno\n- [Completar]\n\n"
            "## Hipótesis Falsables\n- H1: [Completar]\n\n"
            "## Fuera de Alcance\n- [Completar]\n",
            encoding="utf-8",
        )

    exp_log_md = project_path / "raw_materials" / "experimental_log.md"
    if not exp_log_md.exists() or args.force:
        exp_log_md.write_text(
            f"# Registro Verificado de Resultados — {args.title}\n\n"
            "> [PENDIENTE DE CERTIFICACIÓN NIVEL 1]\n"
            "> Llena este archivo únicamente con resultados aprobados por\n"
            "> `python magi/scripts/run_deterministic_gates.py --spec paper_spec.yaml`.\n",
            encoding="utf-8",
        )

    print(f"Proyecto MAGI inicializado en: {project_path}")
    print(f"  - Contrato:        {spec_path}")
    print(f"  - Raw materials:   {project_path / 'raw_materials'}")
    print(f"  - Siguiente paso:  completa 'paper_spec.yaml' y ejecuta el skill magi-paper-orchestrator.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
