#!/usr/bin/env python3
"""Stitch the per-Ra ParaView tiles into multi-Ra comparison figures.

Consumes the pv_Ra1e?_{isotherms,streamlines}_panel.png tiles produced by
    pvbatch postprocess/paraview_figs.py cases/Ra1e?/Ra1e?.foam results --panel
and lays them out 1x4 (Ra=10^3..10^6) into the De Vahl Davis comparison
layout, writing:
    fig8_isotherm_panel.png      isotherms across Ra (shared T colour scale)
    fig9_streamline_panel.png    streamlines across Ra (per-Ra |U| scale)

Run with the FoamAgent conda env (matplotlib):
    /home/kunny/.local/miniconda3/envs/FoamAgent/bin/python postprocess/panel.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
RAS = [(3, "Ra1e3"), (4, "Ra1e4"), (5, "Ra1e5"), (6, "Ra1e6")]


def panel(kind, outname, title):
    tiles = [(e, RESULTS / f"pv_{tag}_{kind}_panel.png") for e, tag in RAS]
    tiles = [(e, p) for e, p in tiles if p.exists()]
    if not tiles:
        print(f"  ! no {kind} tiles found, skipping {outname}")
        return
    n = len(tiles)
    fig, axs = plt.subplots(1, n, figsize=(3.2 * n, 3.4))
    if n == 1:
        axs = [axs]
    for ax, (e, p) in zip(axs, tiles):
        ax.imshow(mpimg.imread(str(p)))
        ax.set_title(f"$Ra=10^{e}$", fontsize=13)
        ax.axis("off")
    fig.suptitle(title, fontsize=14, y=0.99)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(RESULTS / outname, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {RESULTS / outname}  ({n} tiles)")


def main():
    panel("isotherms", "fig8_isotherm_panel.png",
          "Isotherms (ParaView, z-midplane) — present vs. De Vahl Davis 1983")
    panel("streamlines", "fig9_streamline_panel.png",
          "Streamlines (ParaView, z-midplane) — flow structure vs. Ra")


if __name__ == "__main__":
    main()
