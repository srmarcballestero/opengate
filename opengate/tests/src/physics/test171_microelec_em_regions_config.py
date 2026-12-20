#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Configuration of MicroElec regions: configuration options and validation.

import opengate as gate
from opengate.tests import utility

paths = utility.get_default_test_paths(__file__)


def build_sim(world_material="Vacuum"):
    """An aluminium target in a MicroElec region, in a world of vacuum."""
    sim = gate.Simulation()
    sim.volume_manager.add_material_database(paths.data / "GateMaterials.db")
    sim.world.size = [10 * gate.g4_units.cm] * 3
    sim.world.material = world_material

    target = sim.add_volume("Box", "target")
    target.size = [2 * gate.g4_units.cm, 2 * gate.g4_units.cm, 1 * gate.g4_units.mm]
    target.material = "G4_Al"
    sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option4"
    sim.physics_manager.set_microelec_em_physics("target")

    source = sim.add_source("GenericSource", "source")
    source.particle = "proton"
    source.energy.mono = 1 * gate.g4_units.MeV
    source.number_of_primaries = 1
    return sim


def expect_ok(label, action):
    try:
        action()
        return utility.print_test(True, f"{label}: accepted")
    except Exception as e:
        return utility.print_test(False, f"{label}: rejected ({e})")


def expect_error(label, action, message):
    """``action`` must raise an error whose text contains ``message``."""
    try:
        action()
    except Exception as e:  # GATE's fatal() raises a plain Exception
        return utility.print_test(message in str(e), f"{label}: rejected ({e})")
    return utility.print_test(False, f"{label}: accepted")


def test_daughter_materials():
    """Every volume of a MicroElec region needs MicroElec data, unless it is
    the root of another region."""
    sim = build_sim()
    water = sim.add_volume("Box", "water")
    water.mother = "target"
    water.size = [1 * gate.g4_units.mm] * 3
    water.material = "G4_WATER"
    is_ok = expect_error(
        "G4_WATER daughter in the MicroElec region",
        sim.resolve_and_validate_config,
        "'water' is in the MicroElec region",
    )
    sim.physics_manager.set_production_cut("water", "electron", 1 * gate.g4_units.mm)
    return (
        expect_ok(
            "G4_WATER daughter in its own region", sim.resolve_and_validate_config
        )
        and is_ok
    )


def test_options():
    sim = build_sim()
    region = sim.physics_manager.regions["target_region"]

    region.microelec_base_list = "OPT4"
    is_ok = utility.print_test(
        region.microelec_base_list == "opt4",
        f"base_list 'OPT4' stored as {region.microelec_base_list!r}",
    )

    region.microelec_electron_threshold = -1 * gate.g4_units.keV
    is_ok = (
        expect_error(
            "negative electron threshold",
            sim.resolve_and_validate_config,
            "must be a positive energy",
        )
        and is_ok
    )
    region.microelec_electron_threshold = 1 * gate.g4_units.keV

    sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option3"
    region.microelec_base_list = "opt3"
    region.microelec_low_energy_ionisation = "penelope"
    return (
        expect_error(
            "opt3 with low_energy_ionisation='penelope'",
            sim.resolve_and_validate_config,
            "not consistent with base_list='opt3'",
        )
        and is_ok
    )


def test_dna_and_microelec():
    """A region has one track-structure physics and a later setting replaces
    it. Actors cannot request MicroElec."""
    sim = build_sim()
    pm = sim.physics_manager
    dna = sim.add_volume("Box", "dna")
    dna.size = [1 * gate.g4_units.mm] * 3
    dna.translation = [0, 0, 2 * gate.g4_units.cm]
    dna.material = "G4_WATER"
    pm.set_track_structure_em_physics("dna", "G4EmDNAPhysics_option2")

    is_ok = expect_ok(
        "MicroElec -> DNA",
        lambda: pm.set_track_structure_em_physics("target", "G4EmDNAPhysics_option4"),
    )
    is_ok = (
        expect_ok("DNA -> MicroElec", lambda: pm.set_microelec_em_physics("dna"))
        and is_ok
    )

    actor = sim.add_actor("SimulationStatisticsActor", "requesting_actor")
    actor.attached_to = "dna"

    def request_microelec():
        actor.track_structure_em_physics = "MicroElec"

    return (
        expect_error(
            "MicroElec requested by an actor", request_microelec, "illegal value"
        )
        and is_ok
    )


def test_dense_world_without_work_function():
    """A dense material without MicroElec data needs a surface work function."""
    sim = build_sim(world_material="G4_WATER")
    return expect_error(
        "G4_WATER world without a work function",
        lambda: sim.run(start_new_process=False),
        "not vacuum-like",
    )


if __name__ == "__main__":
    is_ok = test_daughter_materials()
    is_ok = test_options() and is_ok
    is_ok = test_dna_and_microelec() and is_ok
    is_ok = test_dense_world_without_work_function() and is_ok
    utility.test_ok(is_ok)
