#!/usr/bin/env python3
"""
Figure of the MicroElec section (user_guide_microelec.rst).

Usage: python make_figure_microelec_tracks.py [output.png]
Default output: ../source/figures/microelec_tracks.png
"""

import sys
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import uproot
from matplotlib.collections import LineCollection

import opengate as gate

nm = gate.g4_units.nm
um = gate.g4_units.um
mm = gate.g4_units.mm
MeV = gate.g4_units.MeV

FOIL_THICKNESS = 100 * nm
HALF_VIEW = 400 * nm  # half width of the plotted window
N_PROTONS = 12
SCALE_BAR = 100 * nm

C_PROTON = "#00e5ee"
C_ELECTRON = "#ff2020"
C_OFF = "#c00000"
C_ON = "#007a4d"


def run(microelec, output_dir):
    sim = gate.Simulation()
    sim.random_seed = 4
    sim.output_dir = output_dir
    sim.world.size = [20 * um] * 3
    sim.world.material = "G4_Galactic"
    sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option4"

    foil = sim.add_volume("Box", "foil")
    foil.size = [FOIL_THICKNESS, 10 * um, 10 * um]
    foil.material = "G4_Al"
    if microelec:
        foil.set_microelec_em_physics()

    for i, y in enumerate(np.linspace(-0.6, 0.6, N_PROTONS) * HALF_VIEW):
        source = sim.add_source("GenericSource", f"proton_{i}")
        source.particle = "proton"
        source.energy.mono = 1 * MeV
        source.position.type = "point"
        source.position.translation = [-5 * um, y, 0]
        source.direction.type = "momentum"
        source.direction.momentum = [1, 0, 0]
        source.number_of_primaries = 1

    phsp = sim.add_actor("PhaseSpaceActor", "steps")
    phsp.attached_to = ["world", "foil"]
    phsp.steps_to_store = "all"
    phsp.attributes = ["PrePosition", "PostPosition", "ParticleName"]
    phsp.output_filename = "steps.root"

    sim.run(start_new_process=True)
    return uproot.open(Path(output_dir) / "steps.root")["steps"].arrays(library="np")


def panel(ax, steps, title, colour):
    ax.set_facecolor("black")
    ax.set_xlim(-HALF_VIEW / nm, HALF_VIEW / nm)
    ax.set_ylim(-HALF_VIEW / nm, HALF_VIEW / nm)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color(colour)
        spine.set_linewidth(3)

    pre = np.stack([steps["PrePosition_X"], steps["PrePosition_Y"]], axis=1) / (nm / mm)
    post = np.stack([steps["PostPosition_X"], steps["PostPosition_Y"]], axis=1) / (
        nm / mm
    )
    segments = np.stack([pre, post], axis=1)
    names = steps["ParticleName"]
    for particle, c, lw, z in (
        ("proton", C_PROTON, 1.2, 2),
        ("e-", C_ELECTRON, 0.8, 3),
    ):
        sel = names == particle
        ax.add_collection(
            LineCollection(segments[sel], colors=c, linewidths=lw, zorder=z)
        )

    for x in (-FOIL_THICKNESS / 2 / nm, FOIL_THICKNESS / 2 / nm):
        ax.axvline(x, color="white", lw=1, zorder=1)
    ax.text(0, HALF_VIEW / nm * 1.04, "aluminium", ha="center", va="bottom")

    for x in (-HALF_VIEW / 2 / nm, HALF_VIEW / 2 / nm):
        ax.text(
            x,
            -0.86 * HALF_VIEW / nm,
            "vacuum",
            color="#bbbbbb",
            style="italic",
            ha="center",
            va="center",
            fontsize=10,
            zorder=5,
        )

    # scale bar, top right
    x1 = 0.92 * HALF_VIEW / nm
    x0 = x1 - SCALE_BAR / nm
    y = 0.86 * HALF_VIEW / nm
    ax.plot([x0, x1], [y, y], color="white", lw=2.5, zorder=5)
    ax.text(
        (x0 + x1) / 2,
        y + 0.04 * HALF_VIEW / nm,
        f"{SCALE_BAR / nm:g} nm",
        color="white",
        ha="center",
        va="bottom",
        fontsize=9,
        zorder=5,
    )
    ax.set_xlabel(title, color=colour, fontsize=13, fontweight="bold", labelpad=8)


def main():
    out = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else (
            Path(__file__).resolve().parent.parent
            / "source"
            / "figures"
            / "microelec_tracks.png"
        )
    )
    with tempfile.TemporaryDirectory() as tmp:
        off = run(False, Path(tmp) / "off")
        on = run(True, Path(tmp) / "on")

    fig, axes = plt.subplots(1, 2, figsize=(8, 4.4))
    panel(axes[0], off, "MicroElec disabled", C_OFF)
    panel(axes[1], on, "MicroElec enabled", C_ON)
    for ax in axes:
        ax.text(
            0.03,
            0.97,
            "protons",
            color=C_PROTON,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=11,
            zorder=5,
        )
    axes[1].text(
        0.03,
        0.90,
        "electrons",
        color=C_ELECTRON,
        transform=axes[1].transAxes,
        ha="left",
        va="top",
        fontsize=11,
        zorder=5,
    )
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"Figure saved to {out}")


if __name__ == "__main__":
    main()
