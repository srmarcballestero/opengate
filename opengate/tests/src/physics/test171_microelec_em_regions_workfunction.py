#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Surface work function of a material without MicroElec data (brass).
#
# GATE writes the work function set by the user into a temporary copy of the
# MicroElec data (the overlay), and G4MicroElecSurface reads it from there.
#
# Cases:
#   1. The overlay has the files for brass with the right work function, and
#      links to the rest of G4LEDATA.
#   2. 50 eV electrons go from a thin Cu slab (work function 4.2 eV) into brass.
#      Electrons lose the work function difference at the boundary, and this
#      energy is not deposited. With brass at 4.2 eV there is no difference and
#      almost all the energy is deposited. With brass at 0.02 eV, about 4 eV per
#      electron should be missing.
#   3. The Geant4 data folder and G4LEDATA are the same before and after the run.

import os
import tempfile
from pathlib import Path

import itk

import opengate as gate
import opengate_core as g4
from opengate.engines import create_microelec_data_overlay
from opengate.tests import utility

paths = utility.get_default_test_paths(__file__, output_folder="test171_microelec_wf")

E0 = 50.0  # eV
N_PRIMARIES = 500
WF_CU = 4.2  # eV


def read_work_function(structure_file):
    """WorkFunction value (eV) of a MicroElec structure file."""
    for line in structure_file.read_text().splitlines():
        tokens = line.split()
        if len(tokens) >= 4 and tokens[1:3] == ["WorkFunction", "eV"]:
            return float(tokens[3])
    return None


def test_overlay(g4ledata):
    with tempfile.TemporaryDirectory() as directory:
        overlay = create_microelec_data_overlay(
            g4ledata, {"Brass": WF_CU * gate.g4_units.eV}, directory
        )
        microelec = overlay / "microelec"

        # G4MicroElecSurface reads Structure/Data_Brass.dat
        surface_file = microelec / "Structure" / "Data_Brass.dat"
        wf = read_work_function(surface_file)
        is_ok = utility.print_test(
            not surface_file.is_symlink() and wf == WF_CU,
            f"overlay Data_Brass.dat: WorkFunction = {wf} eV (expected {WF_CU} eV)",
        )

        # the MicroElec models read the files of the material name without its
        # first three characters ("Brass" -> "ss")
        model_files = [
            microelec / "Structure" / "Data_ss.dat",
            microelec / "sigma_elastic_e_ss.dat",
            microelec / "Elastic" / "elsepa_elastic_cross_e_ss.dat",
        ]
        b = all(f.exists() for f in model_files)
        is_ok = utility.print_test(b, "overlay has the model files of 'ss'") and is_ok

        b = (overlay / "livermore").resolve() == (g4ledata / "livermore").resolve()
        is_ok = (
            utility.print_test(b, "overlay links the other G4LEDATA folders") and is_ok
        )
    return is_ok


def add_cu_in_brass(sim, brass_material, x):
    """Add a Cu slab in a brass volume, and a 50 eV electron source above it."""
    nm = gate.g4_units.nm
    brass = sim.add_volume("Box", brass_material)
    brass.size = [400 * nm] * 3
    brass.translation = [x, 0, 0]
    brass.material = brass_material
    cu = sim.add_volume("Box", f"cu_in_{brass_material}")
    cu.mother = brass
    cu.size = [200 * nm, 200 * nm, 10 * nm]
    cu.material = "G4_Cu"
    cu.set_microelec_em_physics()

    source = sim.add_source("GenericSource", f"electrons_{brass_material}")
    source.particle = "e-"
    source.energy.mono = E0 * gate.g4_units.eV
    source.position.type = "box"
    source.position.size = [50 * nm, 50 * nm, 0.5 * nm]
    source.position.translation = [x, 0, 4.5 * nm]
    source.direction.type = "momentum"
    source.direction.momentum = [0, 0, 1]
    source.number_of_primaries = N_PRIMARIES


def test_effect():
    um = gate.g4_units.um
    eV = gate.g4_units.eV

    sim = gate.Simulation()
    sim.random_seed = 20260707
    sim.progress_bar = False
    sim.output_dir = paths.output
    sim.volume_manager.add_material_database(paths.data / "GateMaterials.db")
    sim.world.size = [2 * um, 1 * um, 1 * um]
    sim.world.material = "Vacuum"
    sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option4"

    for brass, work_function in (("Brass", WF_CU), ("BrassLowWF", 0.02)):
        sim.volume_manager.material_database.add_material_weights(
            brass, ["Cu", "Zn"], [0.7, 0.3], 8.55 * gate.g4_units.g_cm3
        )
        sim.physics_manager.material_ionisation_potential[brass] = 324.4 * eV
        sim.physics_manager.set_microelec_surface_work_function(
            brass, work_function * eV
        )
    add_cu_in_brass(sim, "Brass", -0.5 * um)
    add_cu_in_brass(sim, "BrassLowWF", 0.5 * um)

    dose = sim.add_actor("DoseActor", "edep")
    dose.attached_to = "world"
    dose.size = [2, 1, 1]
    dose.spacing = [1 * um, 1 * um, 1 * um]
    dose.output_filename = "edep.mhd"

    sim.run(start_new_process=False)

    image = itk.imread(str(dose.edep.get_output_path()))
    edep_no_barrier, edep_barrier = itk.array_from_image(image)[0, 0] / N_PRIMARIES / eV

    is_ok = utility.print_test(
        edep_no_barrier > 49.0,
        f"no barrier: {edep_no_barrier:.2f} eV deposited (expected > 49 of {E0} eV)",
    )
    drop = edep_no_barrier - edep_barrier
    return (
        utility.print_test(
            drop > 1.0,
            f"barrier: {edep_barrier:.2f} eV deposited, {drop:.2f} eV less "
            f"(expected > 1 eV less)",
        )
        and is_ok
    )


if __name__ == "__main__":
    g4ledata_env = os.environ.get("G4LEDATA")
    g4ledata = Path(g4ledata_env or g4.get_g4_data_paths()["G4LEDATA"]).resolve()
    microelec_files = sorted((g4ledata / "microelec").rglob("*"))

    is_ok = test_overlay(g4ledata)
    is_ok = test_effect() and is_ok

    b = sorted((g4ledata / "microelec").rglob("*")) == microelec_files
    is_ok = utility.print_test(b, "Geant4 microelec data folder unchanged") and is_ok
    b = os.environ.get("G4LEDATA") == g4ledata_env
    is_ok = utility.print_test(b, "G4LEDATA restored") and is_ok
    utility.test_ok(is_ok)
