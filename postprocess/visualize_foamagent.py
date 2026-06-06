#!/usr/bin/env python3
"""Render T and U fields for a case using Foam-Agent's OWN visualization code.

This invokes the same deterministic-first PyVista path as the foamagent MCP
`visualization` tool (generate_deterministic_pyvista_script + run_pyvista_script),
bypassing only the MCP transport. Honors the "use foamagent" requirement for the
field figures when the MCP server is not connected in-session.

Run with the FoamAgent env:
    source /home/kunny/.config/foamagent/env
    /home/kunny/.local/miniconda3/envs/FoamAgent/bin/python \
        postprocess/visualize_foamagent.py [case_dir]
"""
import sys
from pathlib import Path

sys.path.insert(0, "/home/kunny/Foam-Agent/src")
from services.visualization import (   # noqa: E402  (path set above)
    ensure_foam_file,
    generate_deterministic_pyvista_script,
    run_pyvista_script,
)

ROOT = Path(__file__).resolve().parent.parent


def main():
    case = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "cases" / "Ra1e6"
    case = case.resolve()
    foam = ensure_foam_file(str(case))
    for field, png in [("T", "T_field.png"), ("U", "U_field.png")]:
        script = generate_deterministic_pyvista_script(
            foam_file=foam, output_png=png, field_preference=field)
        ok, img, errs = run_pyvista_script(
            str(case), script, filename=f"viz_{field}.py", expected_png=png)
        print(f"{field}: {'OK ' + img if ok else 'FAIL ' + str(errs[:2])}")


if __name__ == "__main__":
    main()
