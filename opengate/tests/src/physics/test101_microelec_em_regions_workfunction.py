#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Surface work-function override: a custom "Brass" world (no MicroElec data,
# Cu 0.7 / Zn 0.3, 8.55 g/cm3, I = 324.4 eV) around a G4_Cu MicroElec region,
# with the Brass work function set to Cu's. The G4LEDATA overlay holds
# Data_Brass.dat with the supplied work function, the simulation initializes,
# and the Geant4 data folder and G4LEDATA are unchanged afterwards.

import os
import tempfile
from pathlib import Path

import opengate as gate
import opengate_core as g4
from opengate.engines import create_microelec_data_overlay
from opengate.tests import utility

TARGET_NAME = "target"
BULK_MATERIAL = "Brass"  # custom-named, dense (8.55 g/cm3), no MicroElec data
SKIN_MATERIAL = "G4_Cu"  # database material, in the MicroElec region
WORK_FUNCTION_EV = 4.2  # Cu work function (eV): makes the Cu/Brass step zero

# The MicroElec models read the files of "ss" (first three characters erased),
# G4MicroElecSurface the structure file of "Brass".
BULK_TOKEN_MODELS = BULK_MATERIAL[3:]
BULK_TOKEN_SURFACE = BULK_MATERIAL


def build_sim(with_override):
    sim = gate.Simulation()
    sim.visu = False
    sim.random_engine = "MersenneTwister"
    sim.random_seed = 123456

    cm = gate.g4_units.cm
    mm = gate.g4_units.mm
    nm = gate.g4_units.nm
    eV = gate.g4_units.eV
    gcm3 = gate.g4_units.g_cm3
    MeV = gate.g4_units.MeV

    sim.volume_manager.material_database.add_material_weights(
        BULK_MATERIAL, ["Cu", "Zn"], [0.7, 0.3], 8.550 * gcm3
    )
    sim.physics_manager.material_ionisation_potential[BULK_MATERIAL] = 324.4 * eV

    sim.world.size = [10 * cm, 10 * cm, 10 * cm]
    sim.world.material = BULK_MATERIAL

    target = sim.add_volume("Box", TARGET_NAME)
    target.size = [5 * cm, 5 * cm, 1 * mm]
    target.material = SKIN_MATERIAL

    sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option4"
    sim.physics_manager.set_microelec_em_physics(TARGET_NAME)

    if with_override:
        sim.physics_manager.set_microelec_surface_work_function(
            BULK_MATERIAL, WORK_FUNCTION_EV * eV
        )

    region = sim.physics_manager.regions[f"{TARGET_NAME}_region"]
    region.production_cuts.electron = 1e3 * nm
    region.production_cuts.gamma = 1e3 * nm
    region.production_cuts.positron = 1e3 * nm
    region.production_cuts.proton = 1e3 * nm

    source = sim.add_source("GenericSource", "source")
    source.particle = "proton"
    source.energy.mono = 70 * MeV
    source.position.type = "point"
    source.position.translation = [0, 0, -4 * cm]
    source.direction.type = "momentum"
    source.direction.momentum = [0, 0, 1]
    source.number_of_primaries = 1

    sim.add_actor("SimulationStatisticsActor", "stats")
    return sim


def read_work_function_ev(structure_file):
    """Return the WorkFunction value (in eV) stored in a MicroElec structure file."""
    for line in structure_file.read_text().splitlines():
        tokens = line.split()
        if len(tokens) >= 4 and tokens[1] == "WorkFunction" and tokens[2] == "eV":
            return float(tokens[3])
    return None


def list_tree(folder):
    return sorted(
        (str(p.relative_to(folder)), os.path.islink(p)) for p in folder.rglob("*")
    )


def check_overlay(g4ledata):
    eV = gate.g4_units.eV
    with tempfile.TemporaryDirectory() as directory:
        overlay = create_microelec_data_overlay(
            g4ledata, {BULK_MATERIAL: WORK_FUNCTION_EV * eV}, directory
        )
        microelec = overlay / "microelec"
        surface_file = microelec / "Structure" / f"Data_{BULK_TOKEN_SURFACE}.dat"
        value = read_work_function_ev(surface_file)
        ok = (
            not surface_file.is_symlink()
            and value is not None
            and abs(value - WORK_FUNCTION_EV) < 1e-6
        )
        utility.print_test(
            ok,
            f"overlay Data_{BULK_TOKEN_SURFACE}.dat WorkFunction = {value} eV "
            f"(expected {WORK_FUNCTION_EV} eV)",
        )
        model_files = [
            microelec / "Structure" / f"Data_{BULK_TOKEN_MODELS}.dat",
            microelec / f"sigma_elastic_e_{BULK_TOKEN_MODELS}.dat",
            microelec / "Elastic" / f"elsepa_elastic_cross_e_{BULK_TOKEN_MODELS}.dat",
        ]
        b = all(f.exists() for f in model_files)
        utility.print_test(b, f"overlay has the model files of '{BULK_TOKEN_MODELS}'")
        ok = ok and b
        b = (overlay / "livermore").resolve() == (g4ledata / "livermore").resolve()
        utility.print_test(b, "overlay links the other G4LEDATA folders")
        ok = ok and b
    return ok


if __name__ == "__main__":
    g4ledata = Path(
        os.environ.get("G4LEDATA") or g4.get_g4_data_paths()["G4LEDATA"]
    ).resolve()
    g4ledata_env = os.environ.get("G4LEDATA")
    microelec_before = list_tree(g4ledata / "microelec")

    overlay_ok = check_overlay(g4ledata)

    init_ok = False
    sim = build_sim(with_override=True)
    try:
        sim.run(start_new_process=False)
        init_ok = True
        print(f"  [PASS] {BULK_MATERIAL} accepted with an explicit work function")
    except Exception as e:
        print(f"  [FAIL] override run did not initialize: {e}")

    data_ok = list_tree(g4ledata / "microelec") == microelec_before
    utility.print_test(data_ok, "Geant4 microelec data folder unchanged")
    env_ok = os.environ.get("G4LEDATA") == g4ledata_env
    utility.print_test(env_ok, f"G4LEDATA restored: {os.environ.get('G4LEDATA')}")

    utility.test_ok(overlay_ok and init_ok and data_ok and env_ok)
