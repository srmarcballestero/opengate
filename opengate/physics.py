from xml.etree import ElementTree as ET

from box import Box

from enum import Enum
import warnings
import xml.etree.ElementTree as ET

import opengate_core as g4

from .exception import warning, fatal, GateImplementationError
from .logger import logger
from .definitions import FLOAT_MAX
from .decorators import requires_fatal
from .base import GateObject, process_cls

from .utility import g4_units, get_material_name_variants

# names for particle cuts
cut_particle_names = {
    "gamma": "gamma",
    "electron": "e-",
    "positron": "e+",
    "proton": "proton",
}


# translation from particle names used in Gate
# to particles names used in Geant4
def translate_particle_name_gate_to_geant4(name):
    """Convenience function to translate from names
    used in Gate to those in G4, if necessary.
    Concerns e.g. 'electron' -> 'e-'
    """
    try:
        return cut_particle_names[name]
    except KeyError:
        return name


def retrieve_g4_physics_constructor_class(g4_physics_constructor_class_name):
    """
    Dynamically retrieve the requested Geant4 physics-constructor class.
    """
    try:
        g4_class = getattr(g4, g4_physics_constructor_class_name)
        assert g4_physics_constructor_class_name == g4_class.__name__
        return g4_class
    except AttributeError:
        fatal(
            f"Cannot find the class {g4_physics_constructor_class_name} in opengate_core"
        )


def create_modular_physics_list_class(g4_physics_constructor_class_name):
    """
    Create a class (not an object) which:
    - inherits from g4.G4VModularPhysicsList
    - registers a single G4 PhysicsConstructor
    - has the same name as this PhysicsConstructor
    """
    physics_constructor_class = retrieve_g4_physics_constructor_class(
        g4_physics_constructor_class_name
    )

    class ModularPhysicsList(g4.G4VModularPhysicsList):
        g4_physics_constructor_class = physics_constructor_class

        def __init__(self, verbosity):
            g4.G4VModularPhysicsList.__init__(self)
            self.g4_physics_constructor = self.g4_physics_constructor_class(verbosity)
            self.RegisterPhysics(self.g4_physics_constructor)

    ModularPhysicsList.__name__ = g4_physics_constructor_class_name
    ModularPhysicsList.__qualname__ = g4_physics_constructor_class_name
    return ModularPhysicsList


def create_augmented_physics_list_class(physics_list_class):
    """
    Create an augmented physics list class.

    The augmented class remains a Geant4 physics list, while optionally
    forwarding part of the initialization lifecycle to a chemistry list.
    """

    class AugmentedPhysicsList(physics_list_class):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.chemistry_list = None

        def set_chemistry_list(self, chemistry_list):
            self.chemistry_list = chemistry_list

        def close(self):
            self.chemistry_list = None

        def ConstructParticle(self):
            super().ConstructParticle()
            if self.chemistry_list is not None:
                self.chemistry_list.ConstructParticle()

        def ConstructProcess(self):
            super().ConstructProcess()
            if self.chemistry_list is not None:
                self.chemistry_list.ConstructProcess()

    AugmentedPhysicsList.__name__ = f"{physics_list_class.__name__}Augmented"
    AugmentedPhysicsList.__qualname__ = AugmentedPhysicsList.__name__
    return AugmentedPhysicsList


reference_physics_list_base_class_names = (
    "FTFP_BERT",
    "FTFP_BERT_ATL",
    "FTFP_BERT_HP",
    "FTFP_BERT_TRV",
    "FTFQGSP_BERT",
    "FTFP_INCLXX",
    "FTFP_INCLXX_HP",
    "FTF_BIC",
    "LBE",
    "NuBeam",
    "QBBC",
    "QGSP_BERT",
    "QGSP_BERT_HP",
    "QGSP_BIC",
    "QGSP_BIC_HP",
    "QGSP_BIC_AllHP",
    "QGSP_BIC_HPT",
    "QGSP_FTFP_BERT",
    "QGSP_INCLXX",
    "QGSP_INCLXX_HP",
    "QGS_BIC",
    "Shielding",
    "ShieldingLEND",
)

reference_physics_list_em_extensions = {
    "_EM0": None,
    "_EMV": "G4EmStandardPhysics_option1",
    "_EMX": "G4EmStandardPhysics_option2",
    "_EMY": "G4EmStandardPhysics_option3",
    "_EMZ": "G4EmStandardPhysics_option4",
    "_LIV": "G4EmLivermorePhysics",
    "_PEN": "G4EmPenelopePhysics",
    "__GS": "G4EmStandardPhysicsGS",
    "__SS": "G4EmStandardPhysicsSS",
    "_WVI": "G4EmStandardPhysicsWVI",
    "__LE": "G4EmLowEPPhysics",
}

reference_physics_list_em_extension_aliases = {
    "_GS": "__GS",
    "_LE": "__LE",
}

reference_physics_list_special_builders = {
    "Shielding_HP": {"base": "Shielding"},
    "ShieldingM": {"base": "Shielding", "ctor_args": ("HP", "M", False)},
    "ShieldingM_HP": {"base": "Shielding", "ctor_args": ("HP", "M", False)},
    "ShieldingLIQMD": {"base": "Shielding", "ctor_args": ("HP", "", True)},
    "ShieldingLIQMD_HP": {"base": "Shielding", "ctor_args": ("HP", "", True)},
    "FTFP_BERT_HPT": {"base": "FTFP_BERT_HP", "add_thermal_neutrons": True},
    "FTFP_INCLXX_HPT": {"base": "FTFP_INCLXX_HP", "add_thermal_neutrons": True},
    "QGSP_BERT_HPT": {"base": "QGSP_BERT_HP", "add_thermal_neutrons": True},
    "QGSP_BIC_AllHPT": {"base": "QGSP_BIC_AllHP", "add_thermal_neutrons": True},
    "QGSP_INCLXX_HPT": {"base": "QGSP_INCLXX_HP", "add_thermal_neutrons": True},
    "Shielding_HPT": {"base": "Shielding", "add_thermal_neutrons": True},
    "ShieldingLIQMD_HPT": {
        "base": "Shielding",
        "ctor_args": ("HP", "", True),
        "add_thermal_neutrons": True,
    },
    "ShieldingM_HPT": {
        "base": "Shielding",
        "ctor_args": ("HP", "M", False),
        "add_thermal_neutrons": True,
    },
}


def _build_available_reference_physics_list_names():
    available_names = []
    em_suffixes = tuple(reference_physics_list_em_extensions.keys())

    for base_name in (
        *reference_physics_list_base_class_names,
        *reference_physics_list_special_builders,
    ):
        available_names.append(base_name)
        for suffix in em_suffixes:
            if suffix is not None:
                available_names.append(f"{base_name}{suffix}")

    return available_names


def _split_reference_physics_list_name(physics_list_name):
    known_suffixes = tuple(reference_physics_list_em_extensions.keys()) + tuple(
        reference_physics_list_em_extension_aliases.keys()
    )
    for suffix in sorted(known_suffixes, key=len, reverse=True):
        if suffix and physics_list_name.endswith(suffix):
            canonical_suffix = reference_physics_list_em_extension_aliases.get(
                suffix, suffix
            )
            return physics_list_name[: -len(suffix)], canonical_suffix
    return physics_list_name, None


def create_reference_physics_list_class(physics_list_name):
    base_name, em_suffix = _split_reference_physics_list_name(physics_list_name)
    em_constructor_name = reference_physics_list_em_extensions.get(em_suffix)

    special_builder = reference_physics_list_special_builders.get(base_name)
    if special_builder is not None:
        bound_base_name = special_builder["base"]
    else:
        bound_base_name = base_name

    try:
        bound_base_class = getattr(g4, bound_base_name)
    except AttributeError:
        fatal(
            f"Cannot construct the reference physics list {physics_list_name}. "
            f"Missing bound base class {bound_base_name} in opengate_core."
        )

    def __init__(self, verbosity):
        if bound_base_name == "LBE":
            bound_base_class.__init__(self)
        elif special_builder is not None and "ctor_args" in special_builder:
            model, variant, use_liqmd = special_builder["ctor_args"]
            bound_base_class.__init__(self, verbosity, model, variant, use_liqmd)
        else:
            bound_base_class.__init__(self, verbosity)

        if special_builder is not None and special_builder.get("add_thermal_neutrons"):
            self.RegisterPhysics(g4.G4ThermalNeutrons(verbosity))

        if em_constructor_name is not None:
            self.ReplacePhysics(
                retrieve_g4_physics_constructor_class(em_constructor_name)(verbosity)
            )

    cls = type(physics_list_name, (bound_base_class,), {"__init__": __init__})
    cls.__qualname__ = physics_list_name
    return cls


class PhysicsListBuilder(GateObject):
    available_g4_physics_constructors = [
        "G4EmStandardPhysics",
        "G4EmStandardPhysics_option1",
        "G4EmStandardPhysics_option2",
        "G4EmStandardPhysics_option3",
        "G4EmStandardPhysics_option4",
        "G4EmStandardPhysicsGS",
        "G4EmStandardPhysicsSS",
        "G4EmStandardPhysicsWVI",
        "G4EmLowEPPhysics",
        "G4EmLivermorePhysics",
        "G4EmLivermorePolarizedPhysics",
        "G4EmPenelopePhysics",
        "G4OpticalPhysics",
    ]

    available_g4_reference_physics_lists = (
        _build_available_reference_physics_list_names()
    )

    special_physics_constructor_classes = {
        "G4DecayPhysics": g4.G4DecayPhysics,
        "G4RadioactiveDecayPhysics": g4.G4RadioactiveDecayPhysics,
        "G4OpticalPhysics": g4.G4OpticalPhysics,
    }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.created_physics_list_classes = self.create_physics_list_classes()
        self.particle_with_biased_process_dictionary = {}

    @property
    def physics_manager(self):
        if self.simulation is not None:
            return self.simulation.physics_manager
        else:
            return None

    def __getstate__(self):
        raise GateImplementationError(
            f"It seems like {self.type_name} is getting pickled, "
            f"while this should never happen because the PhysicsManager should "
            f"remove it from its state dictionary. In fact, {self.type_name} "
            f"is not compatible with pickling. "
        )

    def __setstate__(self, d):
        self.__dict__ = d
        self.created_physics_list_classes = self.create_physics_list_classes()

    def create_physics_list_classes(self):
        created_physics_list_classes = {}
        for g4pc_name in self.available_g4_physics_constructors:
            physics_list_class = create_modular_physics_list_class(g4pc_name)
            created_physics_list_classes[g4pc_name] = (
                create_augmented_physics_list_class(physics_list_class)
            )
        for reference_name in self.available_g4_reference_physics_lists:
            reference_class = create_reference_physics_list_class(reference_name)
            created_physics_list_classes[reference_name] = (
                create_augmented_physics_list_class(reference_class)
            )
        return created_physics_list_classes

    @classmethod
    def check_reference_physics_list_registry(cls, *, emit_warning=True):
        """Compare the registry with the linked Geant4 without constructing lists.

        Return nonempty mismatch categories. Unsupported Geant4 EM options are
        reported separately, rather than expanding every missing combination.
        """
        factory = g4.G4PhysListFactory()
        factory_bases = {str(name) for name in factory.AvailablePhysLists()}
        factory_suffixes = {str(name) for name in factory.AvailablePhysListsEM()} - {""}
        gate_suffixes = set(reference_physics_list_em_extensions)
        names = cls.available_g4_reference_physics_lists
        registered_names = set(names)
        expected_names = {
            f"{base}{suffix}"
            for base in factory_bases
            for suffix in {""} | (factory_suffixes & gate_suffixes)
        }
        required_bindings = (
            set(reference_physics_list_base_class_names)
            | {
                builder["base"]
                for builder in reference_physics_list_special_builders.values()
            }
            | {name for name in reference_physics_list_em_extensions.values() if name}
        )
        mismatches = {
            "missing registry names": sorted(expected_names - registered_names),
            "names unrecognized by Geant4": sorted(
                name
                for name in registered_names
                if not factory.IsReferencePhysList(name)
            ),
            "Geant4 EM options unsupported by GATE": sorted(
                factory_suffixes - gate_suffixes
            ),
            "GATE EM options unrecognized by Geant4": sorted(
                gate_suffixes - factory_suffixes
            ),
            "missing C++ bindings": sorted(
                name for name in required_bindings if not hasattr(g4, name)
            ),
            "duplicate registry names": sorted(
                name for name in registered_names if names.count(name) > 1
            ),
        }
        mismatches = {label: values for label, values in mismatches.items() if values}
        if mismatches and emit_warning:
            details = "\n".join(
                f"* {label}: {', '.join(values)}"
                for label, values in mismatches.items()
            )
            # GATE's logger has no output handler yet during module import.
            warnings.warn(
                "GATE PhysicsListBuilder registry differs from the linked Geant4:\n"
                f"{details}\n"
                "Accepted physics-list names are determined by PhysicsListBuilder. "
                "Use sim.physics_manager.dump_info_physics_lists() to list them.",
                RuntimeWarning,
                stacklevel=2,
            )
        return mismatches

    @requires_fatal("simulation")
    def create_physics_list(self, physics_list_name):
        if physics_list_name in self.created_physics_list_classes:
            physics_list = self.created_physics_list_classes[physics_list_name](
                self.simulation.g4_verbose_level
            )
        else:
            s = (
                f"Unknown physics list: {physics_list_name}\n"
                f"{self.dump_info_physics_lists()}"
                f"Default is {self.physics_manager.user_info_defaults['physics_list_name'][0]}\n"
                f"Help : https://geant4-userdoc.web.cern.ch/UsersGuides/PhysicsListGuide/html/physicslistguide.html"
            )
            fatal(s)
        for (
            spc,
            switch,
        ) in self.simulation.physics_manager.special_physics_constructors.items():
            if switch is True:
                try:
                    physics_list.ReplacePhysics(
                        self.special_physics_constructor_classes[spc](
                            self.physics_manager.simulation.g4_verbose_level
                        )
                    )
                except KeyError:
                    fatal(
                        f"Special physics constructor named '{spc}' not found. Available constructors are: {self.special_physics_constructor_classes.keys()}."
                    )
        return physics_list

    def dump_info_physics_lists(self):
        names = "\n".join(sorted(self.created_physics_list_classes))
        s = (
            "\n**** INFO about GATE physics lists ****\n"
            "Physics-list names accepted by PhysicsListBuilder:\n"
            f"{names}\n"
            "**** ----------------------------- ****\n\n"
        )
        return s


# Materials with MicroElec data in G4EMLOW/microelec, without the "G4_" prefix.
microelec_supported_material_stems = frozenset(
    [
        "Al",
        "ALUMINUM_OXIDE",
        "Ag",
        "Au",
        "BORON_NITRIDE",
        "Be",
        "C",
        "Cu",
        "Fe",
        "Ge",
        "KAPTON",
        "Ni",
        "Si",
        "SILICON_DIOXIDE",
        "Ti",
        "TITANIUM_NITRIDE",
        "W",
    ]
)


# Default e- production cut, and final range, in MicroElec regions.
microelec_electron_cut = 1 * g4_units.nm


def microelec_material_stem(material_name):
    """``material_name`` without a leading "G4_"."""
    return material_name[3:] if material_name.startswith("G4_") else material_name


def physics_list_em_constructor_name(physics_list_name):
    """Name of the EM constructor used by a GATE physics list."""
    if physics_list_name in PhysicsListBuilder.available_g4_physics_constructors:
        return physics_list_name
    _, suffix = _split_reference_physics_list_name(physics_list_name)
    # No suffix or "_EM0": default EM (opt0).
    return reference_physics_list_em_extensions.get(suffix) or "G4EmStandardPhysics"


def _setter_hook_lowercase(self, value):
    return value.lower() if isinstance(value, str) else value


def _setter_hook_track_structure_em_physics(self, track_structure_em_physics):
    current = self.user_info["track_structure_em_physics"]
    if (
        current is not None
        and track_structure_em_physics is not None
        and (current == "MicroElec") != (track_structure_em_physics == "MicroElec")
    ):
        fatal(
            f"Region '{self.name}' uses track-structure EM physics '{current}' and "
            f"cannot be switched to '{track_structure_em_physics}': DNA and "
            f"MicroElec cannot be combined in a region. Set "
            f"track_structure_em_physics to None first to replace it."
        )
    return track_structure_em_physics


class Region(GateObject):
    """FIXME: Documentation of the Region class."""

    available_dna_em_physics = (
        "G4EmDNAPhysics",
        "G4EmDNAPhysics_option2",
        "G4EmDNAPhysics_option4",
        "G4EmDNAPhysics_option6",
        "G4EmDNAPhysics_option7",
        "G4EmDNAPhysics_option8",
    )
    available_track_structure_em_physics = available_dna_em_physics + ("MicroElec",)
    available_microelec_base_lists = ("opt3", "opt4")
    available_microelec_low_energy_ionisation = ("penelope", "none")
    # MicroElec data limits: (threshold attribute, model, limit, display unit).
    _microelec_data_limits = (
        ("microelec_electron_threshold", "e- inelastic", 10 * g4_units.keV, "keV"),
        ("microelec_electron_threshold", "e- elastic", 500 * g4_units.keV, "keV"),
        ("microelec_proton_threshold", "proton inelastic", 10 * g4_units.MeV, "MeV"),
    )
    # EM constructor matching each MicroElec base list.
    _microelec_base_list_em_constructors = {
        "opt3": "G4EmStandardPhysics_option3",
        "opt4": "G4EmStandardPhysics_option4",
    }

    user_info_defaults = {}
    user_info_defaults["user_limits"] = (
        Box(
            {
                "max_step_size": None,
                "max_track_length": None,
                "min_ekine": None,
                "max_time": None,
                "min_range": None,
            }
        ),
        {
            "doc": "\tUser limits to be applied during tracking. \n"
            + "\tFIXME: Will be applied to all particles specified in the \n"
            + "\tlist under the `particles` keyword, if eligible.\n"
            + "\tUse `all` to apply tracking limits to all eligible particles.\n"
            + "\tThe following limits can be set:\n"
            + "\t* max_step_size\n"
            + "\t* max_track_length\n"
            + "\t* min_ekine\n"
            + "\t* max_time\n"
            + "\t* min_range\n",
            # expose_items=True means that the user_limits are also accessible directly
            # via Region.max_step_size, not only via Region.user_limits.max_step_size
            # that's more convenient for the user
            "expose_items": True,
        },
    )
    user_info_defaults["production_cuts"] = (
        Box(dict([(p, None) for p in cut_particle_names.keys()])),
        {
            "doc": "\tProduction cut per particle to be applied in volumes associated with this region.\n"
            + "\tShould be provided as key:value pair as: `particle_name` (string) : `cut_value` (numerical)\n"
            + "\tThe following particle names are allowed:\n"
            + "".join([f"\t* {p}\n" for p in cut_particle_names])
        },
    )
    user_info_defaults["em_switches"] = (
        Box([("deex", None), ("auger", None), ("pixe", None)]),
        {
            "doc": "Switch on/off EM parameters in this region. "
            "If None, the corresponding value from the world region is used.",
            "expose_items": True,
        },
    )
    user_info_defaults["track_structure_em_physics"] = (
        None,
        {
            "doc": "Track-structure EM physics option to activate in this region. "
            "Use the full Geant4 constructor names where they exist, for example "
            "`G4EmDNAPhysics_option2`, `G4EmDNAPhysics_option4`, "
            "`G4EmDNAPhysics_option6`, `G4EmDNAPhysics_option7`, and "
            "`G4EmDNAPhysics_option8`. "
            "GATE maps these values internally to the shorter Geant4 region-activation "
            "identifiers required by `G4EmParameters::AddDNA(...)`. "
            "`MicroElec` selects the Geant4 MicroElec models, configured with "
            "the `microelec_*` attributes or "
            "`PhysicsManager.set_microelec_em_physics(...)`. "
            "A DNA region cannot be switched to MicroElec or vice versa without "
            "resetting it to None first.",
            "allowed_values": available_track_structure_em_physics + (None,),
            "setter_hook": _setter_hook_track_structure_em_physics,
        },
    )
    # --- MicroElec (track_structure_em_physics == "MicroElec") ---------------
    user_info_defaults["microelec_electron_threshold"] = (
        1.0 * g4_units.keV,
        {
            "doc": "Energy below which e- use the MicroElec models and above it, "
            "the base-list models. Each MicroElec e- model ends at the lower "
            "of this value and its data limit (inelastic 10 keV, elastic "
            "500 keV).",
        },
    )
    user_info_defaults["microelec_proton_threshold"] = (
        2.0 * g4_units.MeV,
        {
            "doc": "Energy below which protons use the MicroElec model, and above "
            "it, the base-list models (Bragg/BetheBloch). Capped at 10 MeV.",
        },
    )
    user_info_defaults["microelec_base_list"] = (
        "opt4",
        {
            "doc": "Models used above the MicroElec thresholds in the region: "
            "'opt3' (those of G4EmStandardPhysics_option3) or 'opt4' (those of "
            "G4EmStandardPhysics_option4). Use the option of physics_list_name, "
            "e.g. 'opt4' with G4EmStandardPhysics_option4 or QGSP_BIC_EMZ; "
            "otherwise the models change at the region boundary (warning).",
            "allowed_values": available_microelec_base_lists,
            "setter_hook": _setter_hook_lowercase,
        },
    )
    user_info_defaults["microelec_low_energy_ionisation"] = (
        None,
        {
            "doc": "e- ionisation model between the electron threshold and "
            "100 keV: 'penelope' or 'none' (MollerBhabha only). None: penelope "
            "for opt4, none for opt3. opt3 accepts only 'none'.",
            "allowed_values": available_microelec_low_energy_ionisation + (None,),
            "setter_hook": _setter_hook_lowercase,
        },
    )
    user_info_defaults["microelec_activate_proton_models"] = (
        True,
        {
            "doc": "Use the MicroElec model for protons. If False, protons keep "
            "the base-list models in the region.",
        },
    )
    user_info_defaults["microelec_activate_alpha_models"] = (
        True,
        {
            "doc": "Use the MicroElec model for alphas. If False, alphas keep "
            "the base-list models in the region.",
        },
    )
    user_info_defaults["microelec_activate_ion_models"] = (
        True,
        {
            "doc": "Use the MicroElec model for generic ions. If False, ions "
            "keep the base-list models in the region.",
        },
    )

    def __init__(self, *args, **kwargs) -> None:
        # references to upper hierarchy level
        super().__init__(*args, **kwargs)

        self.physics_engine = None

        # dictionaries to hold volumes to which this region is associated
        # self.volumes = {}
        self.root_logical_volumes = {}

        # g4_objects; will be created by resp. initialize_XXX() methods
        self.g4_region = None
        self.g4_user_limits = None
        self.g4_production_cuts = None

        # flags for private use
        self._g4_region_initialized = False
        self._g4_user_limits_initialized = False
        self._g4_production_cuts_initialized = False

    @property
    def physics_manager(self):
        return self.simulation.physics_manager

    def reset(self):
        super().__init__(name=self.name, simulation=self.simulation)
        self.root_logical_volumes = {}

    def close(self):
        self.release_g4_references()
        self.physics_engine = None

    def release_g4_references(self):
        self.g4_region = None
        self.g4_user_limits = None
        self.g4_production_cuts = None

    def to_dictionary(self):
        d = super().to_dictionary()
        d["root_logical_volumes_names"] = list(self.root_logical_volumes.keys())
        return d

    def from_dictionary(self, d):
        self.reset()
        super().from_dictionary(d)
        for vname in d["root_logical_volumes_names"]:
            self.associate_volume(vname)

    def need_step_limiter(self):
        if self.user_info["user_limits"]["max_step_size"] is not None:
            return True
        else:
            return False

    def need_user_special_cut(self):
        if (
            self.user_info["user_limits"]["max_track_length"] is not None
            or self.user_info["user_limits"]["min_ekine"] is not None
            or self.user_info["user_limits"]["max_time"] is not None
            or self.user_info["user_limits"]["min_range"] is not None
        ):
            return True
        else:
            return False

    @requires_fatal("physics_manager")
    def associate_volume(self, volume):
        # Allow volume object to be passed and retrieve its name in that case
        try:
            volume_name = volume.name
        except AttributeError:
            volume_name = volume

        if volume_name in self.root_logical_volumes:
            fatal(f"This volume {volume_name} is already associated with this region.")
        # Only the name is stored here: the volume may not exist yet (or the
        # region may be deserialized before the volumes). The volume object is
        # resolved later, in resolve_root_logical_volumes() (config phase).
        self.root_logical_volumes[volume_name] = None
        self.physics_manager.volumes_regions_lut[volume_name] = self

    def resolve_and_validate_config(self, context=None):
        if len(self.root_logical_volumes) == 0:
            fatal(
                f"Region '{self.name}' exists in the PhysicsManager but is not "
                f"associated with any root logical volume. Associate at least one "
                f"volume with region.associate_volume(...) or remove the region."
            )
        # Resolve associated volumes early against the simulation-side volume
        # registry so invalid region-volume links fail during config handling
        # rather than later during runmanager initialization. These are the same
        # Python volume objects that will later receive their G4 logical volumes
        # during geometry construction.
        self.resolve_root_logical_volumes()
        self.check_root_logical_volumes_not_parameterised()
        if self.track_structure_em_physics == "MicroElec":
            self._validate_microelec_config()

    def check_root_logical_volumes_not_parameterised(self):
        """A region cannot start at a volume placed by a parameterisation
        (RepeatParametrisedVolume), see #1275.

        When Geant4 scans the regions, it goes down into a parameterised
        daughter without checking whether its logical volume is the root of
        another region: the region of the mother takes it over. The region is
        then not part of the world, it gets no material-cuts couple, and the
        first step in the volume crashes (segmentation fault). Setting the
        region on the mother volume works.
        """
        # local import: avoid a circular import (geometry imports physics)
        from .geometry.volumes import RepeatParametrisedVolume

        for vol in self.simulation.volume_manager.volumes.values():
            if not isinstance(vol, RepeatParametrisedVolume):
                continue
            repeated = vol.user_info["repeated_volume_name"]
            if vol.name in self.root_logical_volumes:
                fatal(
                    f"Region '{self.name}' (production cuts, user limits or "
                    f"EM switches) cannot be set on the volume '{vol.name}': "
                    f"it is a RepeatParametrisedVolume and it has no logical "
                    f"volume of its own. Set it on the mother volume "
                    f"'{vol.mother}' instead: it then applies to all the "
                    f"repeated volumes '{repeated}' (and to the other "
                    f"daughters of '{vol.mother}')."
                )
            if repeated in self.root_logical_volumes:
                fatal(
                    f"Region '{self.name}' (production cuts, user limits or "
                    f"EM switches) cannot be set on the volume '{repeated}': "
                    f"this volume is repeated by the RepeatParametrisedVolume "
                    f"'{vol.name}', and Geant4 does not support a region that "
                    f"starts at a parameterised volume (the region is lost "
                    f"and the simulation crashes). Set it on the mother volume "
                    f"'{vol.mother}' instead: it then applies to all the "
                    f"repeated volumes '{repeated}' (and to the other "
                    f"daughters of '{vol.mother}')."
                )

    def _validate_microelec_config(self):
        for name in ("microelec_electron_threshold", "microelec_proton_threshold"):
            value = getattr(self, name)
            if not isinstance(value, (int, float)) or value <= 0:
                fatal(
                    f"Region '{self.name}': {name} must be a positive energy "
                    f"(in Geant4 units), got {value!r}."
                )
        for name, model, limit, unit in self._microelec_data_limits:
            value = getattr(self, name)
            if value > limit:
                u = g4_units[unit]
                warning(
                    f"Region '{self.name}': {name}={value / u:g} {unit} exceeds "
                    f"the MicroElec {model} data limit ({limit / u:g} {unit}), "
                    f"the MicroElec {model} model ends at {limit / u:g} {unit} "
                    f"and the base-list model is used above."
                )

        base_list = self.microelec_base_list
        lei = self.microelec_low_energy_ionisation
        if base_list == "opt3" and lei not in (None, "none"):
            fatal(
                f"MicroElec region '{self.name}': low_energy_ionisation='{lei}' "
                f"is not consistent with base_list='opt3', which uses MollerBhabha "
                f"over the whole range. Use low_energy_ionisation='none' (or leave "
                f"it unset) with opt3."
            )
        physics_list_name = self.physics_manager.physics_list_name
        expected = self._microelec_base_list_em_constructors[base_list]
        actual = physics_list_em_constructor_name(physics_list_name)
        if actual != expected:
            warning(
                f"MicroElec region '{self.name}' uses base_list='{base_list}', "
                f"which reproduces {expected} above the MicroElec thresholds, but "
                f"the physics list '{physics_list_name}' uses {actual} as EM "
                f"constructor. The models inside and outside the region will be "
                f"inconsistent."
            )

        for volume_name, volume in self.volumes_in_region().items():
            material = getattr(volume, "material", None)
            if (
                material is not None
                and microelec_material_stem(material)
                not in microelec_supported_material_stems
            ):
                supported = ", ".join(sorted(microelec_supported_material_stems))
                fatal(
                    f"Volume '{volume_name}' is in the MicroElec region "
                    f"'{self.name}' and uses material '{material}', which is not "
                    f"supported by the MicroElec physics models. MicroElec data "
                    f"files are only available for: {supported}. Use one of "
                    f"these materials, or make the volume the root of another "
                    f"region."
                )

    def volumes_in_region(self):
        """Volumes in the region, by name: the root volumes and their daughters,
        down to the root volumes of other regions."""
        daughters = {}
        for vol in self.simulation.volume_manager.volumes.values():
            daughters.setdefault(vol.mother, []).append(vol)
        regions_lut = self.physics_manager.volumes_regions_lut
        volumes = {}
        stack = list(self.root_logical_volumes.values())
        while stack:
            vol = stack.pop()
            volumes[vol.name] = vol
            stack.extend(
                d
                for d in daughters.get(vol.name, [])
                if regions_lut.get(d.name, self) is self
            )
        return volumes

    def dump_production_cuts(self):
        s = ""
        for pname, cut in self.production_cuts.items():
            if cut is not None:
                s += f"{pname}: {cut}\n"
        return s

    def initialize_root_logical_volume(self, volume):
        if volume.g4_logical_volume is None:
            fatal(
                f"Cannot attach region '{self.name}' to volume "
                f"'{getattr(volume, 'name', volume)}' because its "
                f"G4LogicalVolume is not available yet."
            )

        if self.g4_region is None:
            rs = g4.G4RegionStore.GetInstance()
            self.g4_region = rs.FindOrCreateRegion(self.user_info.name)
        self.g4_region.AddRootLogicalVolume(volume.g4_logical_volume, True)
        volume.g4_logical_volume.SetRegion(self.g4_region)

    @requires_fatal("physics_engine")
    def initialize_after_runmanager(self):
        """Finalize region-related G4 objects after G4RunManager.Initialize()."""
        self.initialize_g4_production_cuts()
        self.initialize_g4_user_limits()

    # Resolve region-attached volume names into Python volume objects during
    # the config phase. Their G4 counterparts are created later during geometry
    # construction, so only the Python-side references are established here.
    def resolve_root_logical_volumes(self):
        for vname in self.root_logical_volumes.keys():
            self.root_logical_volumes[vname] = (
                self.simulation.volume_manager.get_volume(vname)
            )

    def initialize_g4_production_cuts(self):
        if self.g4_region is None:
            fatal(
                f"Unable to initialize production cuts in region {self.name}."
                "The associated G4Region object is missing. "
            )

        self.user_info = Box(self.user_info)

        if self._g4_production_cuts_initialized is True:
            return
        self.g4_production_cuts = g4.G4ProductionCuts()

        # 'all' overrides individual cuts per particle
        try:
            cut_for_all = self.user_info["production_cuts"]["all"]
        except KeyError:
            cut_for_all = None
        if cut_for_all is not None:
            for pname in self.user_info["production_cuts"].keys():
                if pname == "all":
                    continue
                g4_pname = translate_particle_name_gate_to_geant4(pname)
                self.g4_production_cuts.SetProductionCut(cut_for_all, g4_pname)
        else:
            for pname, cut in self.user_info["production_cuts"].items():
                if pname == "all":
                    continue
                # translate to G4 names, e.g. electron -> e+
                g4_pname = translate_particle_name_gate_to_geant4(pname)
                if cut is not None:
                    self.g4_production_cuts.SetProductionCut(cut, g4_pname)
                # If no cut is specified by user for this particle,
                # set it to the value specified for the world region
                else:
                    global_cut = (
                        self.physics_engine.g4_augmented_physics_list.GetCutValue(
                            g4_pname
                        )
                    )
                    self.g4_production_cuts.SetProductionCut(global_cut, g4_pname)

        if self.track_structure_em_physics == "MicroElec":
            self._set_microelec_electron_cut()

        self.g4_region.SetProductionCuts(self.g4_production_cuts)
        self._g4_production_cuts_initialized = True

    def _set_microelec_electron_cut(self):
        """Set the e- cut of a MicroElec region to ``microelec_electron_cut``
        unless the user set one."""
        cuts = self.user_info["production_cuts"]
        user_cut = cuts.get("all")
        if user_cut is None:
            user_cut = cuts.get("electron")
        nm = g4_units.nm
        if user_cut is None:
            self.g4_production_cuts.SetProductionCut(microelec_electron_cut, "e-")
            logger.info(
                f"MicroElec region '{self.name}': e- production cut set to "
                f"{microelec_electron_cut / nm:g} nm."
            )
        elif user_cut > microelec_electron_cut:
            warning(
                f"MicroElec region '{self.name}': the e- production cut "
                f"({user_cut / nm:g} nm) is also the final range of the "
                f"energy-loss steps. Electrons above the MicroElec threshold "
                f"with a range below it can be stopped in one step without "
                f"reaching the MicroElec models. Leave the e- cut unset to get "
                f"{microelec_electron_cut / nm:g} nm."
            )

    def initialize_g4_user_limits(self):
        if self.g4_region is None:
            fatal(
                f"Unable to initialize user limits in region {self.name}."
                "The associated G4Region object is missing. "
            )

        if self._g4_user_limits_initialized is True:
            return

        # check if any user limits have been set
        # if not, it is not necessary to create g4 objects
        if all([(ul is None) for ul in self.user_info["user_limits"].values()]) is True:
            self._g4_user_limits_initialized = True
            return

        self.g4_user_limits = g4.G4UserLimits()

        if self.user_info["user_limits"]["max_step_size"] is None:
            self.g4_user_limits.SetMaxAllowedStep(FLOAT_MAX)
        else:
            self.g4_user_limits.SetMaxAllowedStep(
                self.user_info["user_limits"]["max_step_size"]
            )

        if self.user_info["user_limits"]["max_track_length"] is None:
            self.g4_user_limits.SetUserMaxTrackLength(FLOAT_MAX)
        else:
            self.g4_user_limits.SetUserMaxTrackLength(
                self.user_info["user_limits"]["max_track_length"]
            )

        if self.user_info["user_limits"]["max_time"] is None:
            self.g4_user_limits.SetUserMaxTime(FLOAT_MAX)
        else:
            self.g4_user_limits.SetUserMaxTime(
                self.user_info["user_limits"]["max_time"]
            )

        if self.user_info["user_limits"]["min_ekine"] is None:
            self.g4_user_limits.SetUserMinEkine(0.0)
        else:
            self.g4_user_limits.SetUserMinEkine(
                self.user_info["user_limits"]["min_ekine"]
            )

        if self.user_info["user_limits"]["min_range"] is None:
            self.g4_user_limits.SetUserMinRange(0.0)
        else:
            self.g4_user_limits.SetUserMinRange(
                self.user_info["user_limits"]["min_range"]
            )

        self.g4_region.SetUserLimits(self.g4_user_limits)
        self._g4_user_limits_initialized = True

    def initialize_em_switches(self):
        # if all switches are None, nothing is to be set
        if any([v is not None for v in self.em_switches.values()]):
            values_to_set = {}
            for k, v in self.em_switches.items():
                if v is None:  # try to recover switch from world
                    values_to_set[k] = self.physics_manager.em_switches_world[k]
                    if values_to_set[k] is None:
                        fatal(
                            f"No value (True/False) provided for em_switch {k} in region {self.name} and no corresponding value set for the world either."
                        )
                else:
                    values_to_set[k] = v
            self.physics_engine.g4_em_parameters.SetDeexActiveRegion(
                self.name,
                values_to_set["deex"],
                values_to_set["auger"],
                values_to_set["pixe"],
            )


def get_enum_values(enum_class):
    # Filter out special Python attributes, methods, and pybind11 specific attributes
    return list(enum_class.__members__.keys())
    # return [
    #     attr
    #     for attr in dir(enum_class)
    #     if not attr.startswith("__")
    #        and not callable(getattr(enum_class, attr))
    #        and attr not in ["name", "value"]
    # ]


def load_optical_surface_properties_from_xml(surface_properties_file, surface_name):
    """
    This function extracts the information related to multiple surfaces
    from SurfaceProperties.xml
    """

    try:
        xml_tree = ET.parse(surface_properties_file)
    except FileNotFoundError:
        fatal(
            f"Could not find the surface_optical_properties_file {surface_properties_file}."
        )
    xml_root = xml_tree.getroot()

    found_surface_names = set()
    surface_properties = None
    for m in xml_root.findall("surface"):
        if m.get("name") == surface_name:
            surface_properties = {
                "base_properties": {
                    "surface_model": m.get("model"),
                    "surface_name": surface_name,
                    "surface_type": m.get("type"),
                    "surface_finish": m.get("finish"),
                    "surface_sigma_alpha": m.get("sigmaalpha"),
                },
                "constant_properties": {},
                "vector_properties": {},
            }

            # Handle propertyvector elements for UNIFIED Model
            for ptable in m.findall("propertiestable"):
                for prop_vector in ptable.findall("propertyvector"):
                    prop_vector_name = prop_vector.get("name")
                    prop_vector_value_unit = prop_vector.get("unit")
                    prop_vector_energy_unit = prop_vector.get("energyunit")

                    if prop_vector_value_unit is not None:
                        value_unit = g4_units[prop_vector_value_unit]
                    else:
                        value_unit = 1.0

                    if prop_vector_energy_unit is not None:
                        energy_unit = g4_units[prop_vector_energy_unit]
                    else:
                        energy_unit = 1.0

                    # Handle ve elements inside propertyvector
                    ve_energy_list = []
                    ve_value_list = []

                    for ve in prop_vector.findall("ve"):
                        ve_energy_list.append(float(ve.get("energy")) * energy_unit)
                        ve_value_list.append(float(ve.get("value")) * value_unit)

                    surface_properties["vector_properties"][prop_vector_name] = {
                        "prop_vector_value_unit": prop_vector_value_unit,
                        "prop_vector_energy_unit": prop_vector_energy_unit,
                        "ve_energy_list": ve_energy_list,
                        "ve_value_list": ve_value_list,
                    }

    if surface_properties is not None:
        return surface_properties
    else:
        fatal(
            f"No surface named {surface_name} not found in the XML file {surface_properties_file}"
        )


def load_optical_properties_from_xml(optical_properties_file, material_name):
    """This function parses an xml file containing optical material properties.
    Fetches property elements and property vector elements.

    Returns a dictionary with the properties or None if the material is not found in the file.
    """
    try:
        xml_tree = ET.parse(optical_properties_file)
    except FileNotFoundError:
        fatal(f"Could not find the optical_properties_file {optical_properties_file}.")
    xml_root = xml_tree.getroot()

    xml_entry_material = None
    for m in xml_root.findall("material"):
        # FIXME: some names might follow different conventions, e.g. 'Water' vs. 'G4_WATER'
        # using variants of the name is a possible solution, but this should be reviewed
        if str(m.get("name")) in get_material_name_variants(material_name):
            xml_entry_material = m
            break
    if xml_entry_material is None:
        warning(
            f"Could not find any optical material properties for material {material_name} "
            f"in file {optical_properties_file}."
        )
        return

    material_properties = {"constant_properties": {}, "vector_properties": {}}

    for ptable in xml_entry_material.findall("propertiestable"):
        # Handle property elements in XML document
        for prop in ptable.findall("property"):
            property_name = prop.get("name")
            property_value = float(prop.get("value"))
            property_unit = prop.get("unit")

            # apply unit if applicable
            if property_unit is not None:
                if len(property_unit.split("/")) == 2:
                    unit = property_unit.split("/")[1]
                else:
                    unit = property_unit
                property_value *= g4_units[unit]

            material_properties["constant_properties"][property_name] = {
                "property_value": property_value,
                "property_unit": property_unit,
            }

        # Handle propertyvector elements
        for prop_vector in ptable.findall("propertyvector"):
            prop_vector_name = prop_vector.get("name")
            prop_vector_value_unit = prop_vector.get("unit")
            prop_vector_energy_unit = prop_vector.get("energyunit")

            if prop_vector_value_unit is not None:
                value_unit = g4_units[prop_vector_value_unit]
            else:
                value_unit = 1.0

            if prop_vector_energy_unit is not None:
                energy_unit = g4_units[prop_vector.get("energyunit")]
            else:
                energy_unit = 1.0

            # Handle ve elements inside propertyvector
            ve_energy_list = []
            ve_value_list = []
            for ve in prop_vector.findall("ve"):
                ve_energy_list.append(float(ve.get("energy")) * energy_unit)
                ve_value_list.append(float(ve.get("value")) * value_unit)

            material_properties["vector_properties"][prop_vector_name] = {
                "prop_vector_value_unit": prop_vector_value_unit,
                "prop_vector_energy_unit": prop_vector_energy_unit,
                "ve_energy_list": ve_energy_list,
                "ve_value_list": ve_value_list,
            }

    return material_properties


def create_g4_optical_properties_table(material_properties_dictionary):
    """Creates and fills a G4MaterialPropertiesTable with values from a dictionary created by a parsing function,
    e.g. from an xml file.
    Returns G4MaterialPropertiesTable.
    """

    g4_material_table = g4.G4MaterialPropertiesTable()

    for property_name, data in material_properties_dictionary[
        "constant_properties"
    ].items():
        # check whether the property is already present
        create_new_key = (
            property_name not in g4_material_table.GetMaterialConstPropertyNames()
        )
        if create_new_key is True:
            warning(
                f"Found property {property_name} in optical properties file which is not known to Geant4. "
                f"I will create the property for you, but you should verify whether physics are correctly modeled."
            )
        g4_material_table.AddConstProperty(
            g4.G4String(property_name), data["property_value"], create_new_key
        )

    for property_name, data in material_properties_dictionary[
        "vector_properties"
    ].items():
        # check whether the property is already present
        create_new_key = (
            property_name not in g4_material_table.GetMaterialPropertyNames()
        )
        if create_new_key is True:
            warning(
                f"Found property {property_name} in optical properties file which is not known to Geant4. "
                f"I will create the property for you, but you should verify whether physics are correctly modeled."
            )
        g4_material_table.AddProperty(
            g4.G4String(property_name),
            data["ve_energy_list"],
            data["ve_value_list"],
            create_new_key,
            False,
        )

    return g4_material_table


class OpticalSurface(GateObject):
    """
    Class used to create an Optical Surface between two volumes

    G4OpticalSurface is used to create an optical surface

    G4LogicalBorderSurface is used to assign the optical surface
    between two volumes.
    """

    user_info_defaults = {
        "volume_from": (
            None,
            {
                "doc": "The volume from which photons propagate through the optical surface. "
            },
        ),
        "volume_to": (
            None,
            {
                "doc": "The volume into which the photons propagate coming from the surface. "
            },
        ),
        "g4_surface_name": (
            None,
            {
                "doc": "Name of the Geant4 surface to be created between volume_from and volume_to"
            },
        ),
    }

    def __init__(self, *args, **kwargs) -> None:
        super().__init__(*args, **kwargs)

        self.physics_engine = None

        # dictionary holding optical surface properties
        # populate from information stored in an external file
        # whose location is specified via physics_manager.surface_properties_file
        self.optical_surface_properties_dict = None

        # Store Geant4 Optical Surface object
        self.g4_optical_surface = None
        # Store Geant4 Logical Border Surface object
        self.g4_logical_border_surface = None
        # Store Geant4 object for material properties table
        self.g4_optical_surface_table = None
        # Temporary cache set by PhysicsEngine.initialize_optical_surfaces()
        # before calling initialize(). Deleted again after initialize() returns.
        self.g4_optical_surface_cache = None

    # shortcut for convenience
    @property
    def physics_manager(self):
        if self.simulation is not None:
            return self.simulation.physics_manager
        else:
            return None

    def release_g4_references(self):
        self.g4_optical_surface = None
        self.g4_logical_border_surface = None
        self.g4_optical_surface_table = None

    def close(self):
        self.release_g4_references()
        self.physics_engine = None
        super().close()

    def reset(self):
        self.__init__(name=self.name, physics_manager=self.physics_manager)

    def __getstate__(self):
        return_dict = super().__getstate__()
        return_dict["g4_optical_surface"] = None
        return_dict["g4_logical_border_surface"] = None
        return_dict["g4_optical_surface_table"] = None
        return return_dict

    @requires_fatal("physics_engine")
    def initialize(self):
        """Initialize this optical border surface.

        G4OpticalSurface objects are shared across all border surfaces that use
        the same surface name: the XML is parsed once and only one G4OpticalSurface
        C++ object is created per unique surface name.  The shared cache is passed
        in via the temporary attribute self.g4_optical_surface_cache, set by
        PhysicsEngine.initialize_optical_surfaces() before calling this method.
        G4LogicalBorderSurface is always created fresh (unique per volume pair).
        """

        g4_optical_surface_cache = self.g4_optical_surface_cache

        if (
            g4_optical_surface_cache is not None
            and self.g4_surface_name in g4_optical_surface_cache
        ):
            # Cache hit: reuse the already-built G4OpticalSurface object.
            (
                self.optical_surface_properties_dict,
                self.g4_optical_surface,
                self.g4_optical_surface_table,
            ) = g4_optical_surface_cache[self.g4_surface_name]
        else:
            # Cache miss: build everything from scratch.

            self.optical_surface_properties_dict = (
                load_optical_surface_properties_from_xml(
                    self.physics_manager.get_surface_properties_file(),
                    self.g4_surface_name,
                )
            )

            # Set properties to create G4 Optical Surface object
            surface_base_properties = self.optical_surface_properties_dict[
                "base_properties"
            ]

            # Create object of Geant4 Optical Surface
            self.g4_optical_surface = g4.G4OpticalSurface(
                g4.G4String(self.g4_surface_name)
            )

            # Set model (eg. Unified, LUT_Davis)
            model_name = surface_base_properties["surface_model"]
            try:
                model = getattr(g4.G4OpticalSurfaceModel, model_name)
                self.g4_optical_surface.SetModel(model)
            except AttributeError:
                fatal(
                    f"Unknown Model - {model_name} \n"
                    f"Available models are {get_enum_values(g4.G4OpticalSurfaceModel)}"
                )

            # Set surface type
            surface_type_name = surface_base_properties["surface_type"]
            try:
                surface_type = getattr(g4.G4SurfaceType, surface_type_name)
                self.g4_optical_surface.SetType(surface_type)
            except AttributeError:
                fatal(
                    f"Unknown Surface Type - {surface_type_name} \n"
                    f"Available Surface Types are {get_enum_values(g4.G4SurfaceType)}"
                )

            # Set finish
            surface_finish_name = surface_base_properties["surface_finish"]
            try:
                surface_finish = getattr(
                    g4.G4OpticalSurfaceFinish, surface_finish_name, None
                )
                self.g4_optical_surface.SetFinish(surface_finish)
            except AttributeError:
                fatal(
                    f"Unknown Surface Finish - {surface_finish_name} \n"
                    f"Available Surface Finishes are {get_enum_values(g4.G4OpticalSurfaceFinish)}"
                )

            # Set sigma alpha
            surface_sigma_alpha = surface_base_properties["surface_sigma_alpha"]

            if surface_sigma_alpha is not None:
                self.g4_optical_surface.SetSigmaAlpha(
                    float(surface_sigma_alpha) * g4_units.deg
                )

            # Set surface properties table
            self.g4_optical_surface_table = create_g4_optical_properties_table(
                self.optical_surface_properties_dict
            )

            self.g4_optical_surface.SetMaterialPropertiesTable(
                self.g4_optical_surface_table
            )

            # Store in cache for all subsequent border surfaces with the same name.
            if g4_optical_surface_cache is not None:
                g4_optical_surface_cache[self.g4_surface_name] = (
                    self.optical_surface_properties_dict,
                    self.g4_optical_surface,
                    self.g4_optical_surface_table,
                )

        # Clean up the temporary cache attribute.
        self.g4_optical_surface_cache = None

        # Set the Optical Surface between two volumes.
        # G4LogicalBorderSurface must always be unique per (volume_from, volume_to)
        # pair, so it is never cached.
        # g4_physical_volumes (local variables are OK because
        # permanent references are stored inside the respective python Volume instances)
        g4_physical_volume_from = (
            self.physics_engine.simulation_engine.volume_engine.get_volume(
                self.volume_from
            ).get_g4_physical_volume(0)
        )

        g4_physical_volume_to = (
            self.physics_engine.simulation_engine.volume_engine.get_volume(
                self.volume_to
            ).get_g4_physical_volume(0)
        )

        self.g4_logical_border_surface = g4.G4LogicalBorderSurface(
            g4.G4String(self.g4_surface_name),
            g4_physical_volume_from,
            g4_physical_volume_to,
            self.g4_optical_surface,
        )


process_cls(PhysicsListBuilder)
PhysicsListBuilder.check_reference_physics_list_registry()
process_cls(Region)
process_cls(OpticalSurface)
