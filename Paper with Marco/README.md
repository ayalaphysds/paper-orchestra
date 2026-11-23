# Paper with Marco

Independent research paper project housed inside the `paper-orchestra` repository.

## Project Isolation

- All references, notes, raw materials, code, figures, and manuscript outputs for this project live strictly inside `Paper with Marco/`.
- This folder is completely separate from `Paper 5/` and does not modify PaperOrchestra's core pipeline (`methods/`, `autoraters/`, `utils/`, `frontend/`, `templates/`).

## Using PaperOrchestra with This Project

When ready to run the multi-agent pipeline from the repository root, point `--raw_materials_dir` and `--output_dir` inside this folder so all generated artifacts stay self-contained here:

```powershell
python paper_writing_cli.py `
  --raw_materials_dir "Paper with Marco/raw_materials" `
  --latex_template_dir "templates/iclr2025" `
  --output_dir "Paper with Marco/output" `
  --use_plotting true
```

*(By default, `paper_writing_cli.py` looks for `idea_sparse.md` and `experimental_log.md`—configurable via `--idea_filename` and `--experimental_log_filename`—inside `--raw_materials_dir`, and you may also point `--latex_template_dir` to any custom LaTeX template folder inside `Paper with Marco/`.)*
