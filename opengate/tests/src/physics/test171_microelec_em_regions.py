#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Models and EM parameters of MicroElec regions.
#
# After each run, the test checks which model a process selects in a volume
# at a given energy (check_em_model_in_volume)
#
# Cases:
#   1. opt4 with three slabs: "on" (all MicroElec models), "off" (MicroElec for
#      electrons only, no Penelope) and "standard" (no MicroElec). Also checks
#      the global EM parameters and the de-excitation of each region.
#   2. opt3 with one slab, MicroElec for electrons only. The p, alpha and ion
#      MicroElec processes should not exist.

import functools

import opengate as gate
import opengate_core as g4
from opengate.tests import utility

paths = utility.get_default_test_paths(__file__)

keV = 1e3
MeV = 1e6


def build_sim(physics_list):
    """World of vacuum with a 70 MeV proton source (one event)."""
    sim = gate.Simulation()
    sim.random_seed = 123456
    sim.volume_manager.add_material_database(paths.data / "GateMaterials.db")
    sim.world.size = [10 * gate.g4_units.cm] * 3
    sim.world.material = "Vacuum"
    sim.physics_manager.physics_list_name = physics_list

    source = sim.add_source("GenericSource", "source")
    source.particle = "proton"
    source.energy.mono = 70 * gate.g4_units.MeV
    source.position.translation = [0, 0, -4 * gate.g4_units.cm]
    source.direction.type = "momentum"
    source.direction.momentum = [0, 0, 1]
    source.number_of_primaries = 1
    return sim


def add_slab(sim, name, material, z):
    mm = gate.g4_units.mm
    slab = sim.add_volume("Box", name)
    slab.size = [20 * mm, 20 * mm, 1 * mm]
    slab.material = material
    slab.translation = [0, 0, z * mm]
    return slab


def after_run(probes, simulation_engine):
    """Store the model of each probe, and the EM parameters."""
    eV = g4.G4UnitDefinition.GetValueOf("eV")
    volumes = simulation_engine.simulation.volume_manager.volumes
    simulation_engine.user_hook_log["models"] = [
        g4.check_em_model_in_volume(
            volumes[volume].g4_logical_volume, particle, process, energy * eV
        )
        for volume, particle, process, energy, _ in probes
    ]

    params = g4.G4EmParameters.Instance()
    em = {
        "fluo": params.Fluo(),
        "auger": params.Auger(),
        "min_kin_energy": params.MinKinEnergy(),
        "lowest_electron_energy": params.LowestElectronEnergy(),
        # (deex, auger) per region
        "world": g4.check_active_region("DefaultRegionForTheWorld"),
    }
    for region in simulation_engine.simulation.physics_manager.regions.values():
        em[region.name] = g4.check_active_region(region.name)
    simulation_engine.user_hook_log["em_parameters"] = em


def model_matches(model, expected):
    if expected is None:
        return model is None
    if expected.startswith("not "):
        return model is not None and expected[4:] not in str(model)
    return model is not None and expected in str(model)


def run(sim, probes):
    # functools.partial is picklable, as needed by start_new_process=True
    sim.user_hook_after_run = functools.partial(after_run, probes)
    sim.run(start_new_process=True)
    return sim.user_hook_log["models"], sim.user_hook_log["em_parameters"]


def check_models(probes, models, label):
    is_ok = True
    for (volume, particle, process, energy, expected), model in zip(probes, models):
        b = model_matches(model, expected)
        utility.print_test(
            b,
            f"[{label}] {volume}: {particle} {process} at {energy / keV:g} keV "
            f"-> {model} (expected: {expected})",
        )
        is_ok = is_ok and b
    return is_ok


def check_em_parameters(em, expected):
    is_ok = True
    for key, want in expected.items():
        value = tuple(em[key]) if isinstance(want, tuple) else em[key]
        b = value == want
        utility.print_test(b, f"[EM parameters] {key} = {value} (expected: {want})")
        is_ok = is_ok and b
    return is_ok


def test_opt4():
    sim = build_sim("G4EmStandardPhysics_option4")
    add_slab(sim, "on", "G4_Al", -10)
    off = add_slab(sim, "off", "G4_Si", 0)
    add_slab(sim, "standard", "G4_Al", 10)

    sim.physics_manager.set_microelec_em_physics(
        "on", proton_threshold=0.5 * gate.g4_units.MeV
    )
    off.set_microelec_em_physics(
        low_energy_ionisation="none",
        activate_proton_models=False,
        activate_alpha_models=False,
        activate_ion_models=False,
    )
    switches = sim.physics_manager.regions["off_region"].em_switches
    switches.deex = True
    switches.auger = False
    switches.pixe = False
    sim.physics_manager.set_production_cut("standard", "electron", 1 * gate.g4_units.mm)

    probes = [
        # outside the MicroElec regions: opt4, MicroElec inactive
        ("world", "e-", "eIoni", 50 * keV, "PenIoni"),
        ("world", "e-", "e-_G4MicroElecElastic", 1 * keV, "not MicroElec"),
        ("standard", "e-", "e-_G4MicroElecInelastic", 1 * keV, "not MicroElec"),
        # e-: MicroElec in both regions, opt4 above the threshold
        ("on", "e-", "e-_G4MicroElecElastic", 500, "MicroElec"),
        ("on", "e-", "e-_G4MicroElecInelastic", 500, "MicroElec"),
        ("off", "e-", "e-_G4MicroElecInelastic", 500, "MicroElec"),
        ("on", "e-", "eIoni", 50 * keV, "PenIoni"),
        ("on", "e-", "eIoni", 500 * keV, "MollerBhabha"),
        ("off", "e-", "eIoni", 50 * keV, "MollerBhabha"),
        # protons: MicroElec below 0.5 MeV in "on", Bragg / BetheBloch above
        ("on", "proton", "p_G4MicroElecInelastic", 0.1 * MeV, "MicroElec"),
        ("on", "proton", "hIoni", 1 * MeV, "Bragg"),
        ("on", "proton", "hIoni", 5 * MeV, "BetheBloch"),
        ("off", "proton", "p_G4MicroElecInelastic", 0.1 * MeV, "not MicroElec"),
        ("off", "proton", "hIoni", 1 * MeV, "Bragg"),
        # alphas and ions: MicroElec in "on" only
        ("on", "alpha", "alpha_G4MicroElecInelastic", 1 * MeV, "MicroElec"),
        ("off", "alpha", "alpha_G4MicroElecInelastic", 1 * MeV, "not MicroElec"),
        ("on", "GenericIon", "ion_G4MicroElecInelastic", 1 * MeV, "MicroElec"),
        ("off", "GenericIon", "ion_G4MicroElecInelastic", 1 * MeV, "not MicroElec"),
    ]
    models, em = run(sim, probes)

    eV = gate.g4_units.eV
    expected_em = {
        # global values of opt4
        "fluo": True,
        "auger": False,
        "min_kin_energy": 100 * eV,
        "lowest_electron_energy": 100 * eV,
        # (deex, auger): on in "on" (no em_switches), em_switches in "off"
        "world": (True, False),
        "on_region": (True, True),
        "off_region": (True, False),
        "standard_region": (True, False),
    }
    is_ok = check_models(probes, models, "opt4")
    return check_em_parameters(em, expected_em) and is_ok


def test_opt3():
    sim = build_sim("QGSP_BIC_EMY")
    add_slab(sim, "target", "G4_Al", 0)
    sim.physics_manager.set_microelec_em_physics(
        "target",
        base_list="opt3",
        activate_proton_models=False,
        activate_alpha_models=False,
        activate_ion_models=False,
    )

    probes = [
        ("world", "e-", "eIoni", 50 * keV, "MollerBhabha"),
        ("target", "e-", "e-_G4MicroElecInelastic", 500, "MicroElec"),
        ("target", "e-", "eIoni", 50 * keV, "MollerBhabha"),
        # no heavy species: their MicroElec processes are not registered
        ("target", "proton", "p_G4MicroElecInelastic", 1 * MeV, None),
        ("target", "alpha", "alpha_G4MicroElecInelastic", 1 * MeV, None),
        ("target", "GenericIon", "ion_G4MicroElecInelastic", 1 * MeV, None),
    ]
    models, _ = run(sim, probes)
    return check_models(probes, models, "opt3")


if __name__ == "__main__":
    is_ok = test_opt4()
    is_ok = test_opt3() and is_ok
    utility.test_ok(is_ok)
