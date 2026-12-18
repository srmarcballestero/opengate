How to: MicroElec track-structure physics
=========================================

MicroElec is the Geant4 package for track-structure simulation of electrons, protons and ions in materials used in micro- and nanoelectronics (silicon, metals, oxides, polymers). Below a few keV, electrons are followed interaction by interaction down to a few eV, including elastic scattering, ionisation and excitation of the electron gas, LO-phonon scattering and the surface potential barrier at material boundaries. Typical applications are secondary-electron emission, charge deposition in thin layers and single-event effects in electronic devices.

In GATE, MicroElec is set per region, in the same way as the Geant4-DNA track-structure physics (see :doc:`user_guide_chemistry`). The rest of the geometry keeps the standard EM physics of the physics list. Inside a MicroElec region, MicroElec models are used below a user-defined energy threshold, and the models of a standard EM list (``opt3`` or ``opt4``) above it.

.. image:: ../figures/microelec_tracks.png
   :target: ../_images/microelec_tracks.png
   :alt: Tracks of 1 MeV protons crossing a 100 nm aluminium foil, without and with MicroElec (click to enlarge)

**Figure 1.** Twelve 1 MeV protons (cyan) crossing a 100 nm aluminium foil in vacuum, with ``G4EmStandardPhysics_option4``. The protons start at the same positions in both panels. Left: standard physics only, with the default production cuts. Right: MicroElec active in the foil. The protons produce low-energy electrons (red), which are tracked down to a few eV in the foil, and some of which escape into the vacuum. Script: ``docs/figures_scripts/make_figure_microelec_tracks.py``.

Quick example
-------------

.. code-block:: python

   import opengate as gate

   sim = gate.Simulation()
   um = gate.g4_units.um
   keV = gate.g4_units.keV

   sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option4"
   sim.world.material = "G4_Galactic"

   target = sim.add_volume("Box", "target")
   target.size = [100 * um, 100 * um, 10 * um]
   target.material = "G4_Si"

   target.set_microelec_em_physics(electron_threshold=1 * keV)

This creates (or reuses) the region of ``target`` and activates MicroElec in it. The same can be done through the physics manager, with the name of a volume or of an existing region:

.. code-block:: python

   sim.physics_manager.set_microelec_em_physics("target")

   region = sim.physics_manager.add_region("microelec_region")
   region.associate_volume(target)
   sim.physics_manager.set_microelec_em_physics_in_region("microelec_region")


Region options
--------------

All arguments of ``set_microelec_em_physics()`` are optional. Arguments left to ``None`` keep the current values of the region, which start at the defaults below. The same options are available as attributes of the region, prefixed with ``microelec_`` (e.g. ``region.microelec_electron_threshold``).

.. list-table::
   :header-rows: 1
   :widths: 28 12 60

   * - Argument
     - Default
     - Description
   * - ``electron_threshold``
     - 1 keV
     - Energy below which electrons use the MicroElec models. Each MicroElec electron model ends at the lower of this value and its data limit (inelastic 10 keV, elastic 500 keV).
   * - ``proton_threshold``
     - 2 MeV
     - Energy below which protons use the MicroElec model. Capped at 10 MeV.
   * - ``base_list``
     - ``"opt4"``
     - Models used in the region above the thresholds: ``"opt3"`` (those of ``G4EmStandardPhysics_option3``) or ``"opt4"`` (those of ``G4EmStandardPhysics_option4``). See :ref:`microelec-base-list`.
   * - ``low_energy_ionisation``
     - ``None``
     - Electron ionisation model between the electron threshold and 100 keV: ``"penelope"`` or ``"none"`` (Møller-Bhabha only). ``None`` selects ``"penelope"`` for ``opt4`` and ``"none"`` for ``opt3``. ``opt3`` accepts only ``"none"``.
   * - ``activate_proton_models``
     - ``True``
     - Use the MicroElec model for protons. If ``False``, protons keep the base-list models in the region.
   * - ``activate_alpha_models``
     - ``True``
     - Same, for alphas.
   * - ``activate_ion_models``
     - ``True``
     - Same, for generic ions.

Example with all the options:

.. code-block:: python

   keV = gate.g4_units.keV
   MeV = gate.g4_units.MeV

   target.set_microelec_em_physics(
       electron_threshold=5 * keV,
       proton_threshold=5 * MeV,
       base_list="opt4",
       low_energy_ionisation="penelope",
       activate_proton_models=True,
       activate_alpha_models=False,
       activate_ion_models=False,
   )

**One kind of track-structure physics per region.** A region cannot use DNA and MicroElec at the same time. To replace one by the other, set ``track_structure_em_physics`` of the region to ``None`` first.

Models in a MicroElec region
----------------------------

The table below lists the models used in a MicroElec region, with the default thresholds and ``base_list="opt4"``. Outside the MicroElec regions, the MicroElec processes are inactive and the base physics list is unchanged.

.. list-table::
   :header-rows: 1
   :widths: 18 22 60

   * - Particle
     - Process
     - Models
   * - e-
     - elastic / msc
     - MicroElec elastic below the electron threshold (at most 500 keV). Above: base-list multiple scattering (``opt4``: Goudsmit-Saunderson up to 100 MeV, WentzelVI above; ``opt3``: Urban).
   * - e-
     - ionisation
     - MicroElec inelastic below the electron threshold (at most 10 keV). Above: Penelope up to 100 keV and Møller-Bhabha above (``low_energy_ionisation="penelope"``), or Møller-Bhabha only (``"none"``).
   * - e-
     - LO-phonon
     - MicroElec LO-phonon scattering, 0.1 eV to 10 MeV.
   * - e-
     - surface
     - ``G4MicroElecSurface`` at material boundaries (see :ref:`microelec-work-functions`).
   * - proton
     - ionisation
     - MicroElec inelastic from 100 eV to the proton threshold. Above: Bragg up to 2 MeV, Bethe-Bloch above.
   * - alpha
     - ionisation
     - MicroElec inelastic from 100 eV × m\ :sub:`α`/m\ :sub:`p` (about 400 eV) to 7.9452 MeV. Above: Bethe-Bloch.
   * - generic ion
     - ionisation
     - MicroElec inelastic from 100 eV to 10 MeV. Above: Lindhard-Sørensen.

Protons, alphas and ions below the lower limit of the MicroElec model are stopped in the region, and their kinetic energy is deposited locally. Multiple scattering of protons, alphas and ions is not modified.

.. _microelec-base-list:

Base list
~~~~~~~~~

GATE builds the models above the MicroElec thresholds itself, following the standard EM list given by ``base_list``. Choose the option of the physics list, so that the models do not change at the boundary of the region:

- ``base_list="opt4"`` with ``G4EmStandardPhysics_option4`` or a reference list ending in ``_EMZ`` (e.g. ``QGSP_BIC_EMZ``);
- ``base_list="opt3"`` with ``G4EmStandardPhysics_option3`` or a reference list ending in ``_EMY`` (e.g. ``QGSP_BIC_EMY``).

GATE prints a warning if the two do not match.


Materials
---------

MicroElec provides data for the following materials (with or without the ``G4_`` prefix): ``Al``, ``Ag``, ``Au``, ``Be``, ``C``, ``Cu``, ``Fe``, ``Ge``, ``Ni``, ``Si``, ``Ti``, ``W``, ``ALUMINUM_OXIDE``, ``BORON_NITRIDE``, ``KAPTON``, ``SILICON_DIOXIDE`` and ``TITANIUM_NITRIDE``.

Every volume in a MicroElec region must use one of these materials. This includes the daughters of the region volume, unless a daughter is the root volume of another region. GATE stops with an error otherwise.

.. _microelec-work-functions:

Surface work functions
~~~~~~~~~~~~~~~~~~~~~~

``G4MicroElecSurface`` uses the work-function difference between the two materials at a boundary as the surface potential barrier: depending on its energy and direction, an electron crossing the boundary is transmitted (its kinetic energy changes by the work-function difference) or reflected. In particular, an electron leaving a MicroElec material into vacuum must overcome its work function to escape.

This process acts at every material boundary of the geometry, also outside the MicroElec regions, so Geant4 needs a work function for every material. The MicroElec materials have tabulated values. For the other materials, GATE provides the data at initialisation, without modifying your Geant4 data folder:

- **Vacuum-like materials** (density below 0.01 g/cm³, e.g. ``G4_Galactic`` or air) get a work function of 0, i.e. they are treated as vacuum.
- **Dense materials** must be given a work function explicitly. Otherwise, GATE stops with an error.

.. code-block:: python

   eV = gate.g4_units.eV

   sim.physics_manager.set_microelec_surface_work_function("Brass", 4.2 * eV)
   # equivalent:
   sim.physics_manager.microelec_surface_work_functions["Brass"] = 4.2 * eV

The material name is the Geant4 name, including any ``G4_`` prefix. Values given for MicroElec materials are ignored, with a warning.

.. note::

   Only the work function of a material without MicroElec data is used. Its cross sections are never needed, since the MicroElec processes are inactive outside the MicroElec regions.


Production cuts and stepping
----------------------------

GATE adjusts a few settings when a MicroElec region exists. Each change is reported in the log.

**Electron production cut.** If you do not set the electron cut of a MicroElec region, GATE sets it to 1 nm. The cut table of Geant4 starts at 990 eV, so this sets the electron production threshold to its lowest possible value.

**Final range.** GATE turns on ``UseCutAsFinalRange``: the final range of the continuous energy loss is limited to the electron production cut. Without it, an electron above the MicroElec threshold whose range is below the final range of the base list would be stopped in a single step, without ever reaching the MicroElec models. With a larger electron cut in the MicroElec region, this can still happen, and GATE prints a warning.

.. warning::

   ``UseCutAsFinalRange`` is a global Geant4 parameter: it applies to every region. In regions whose electron cut is below the final range of the base list (10 µm for ``opt4``, 100 µm for ``opt3``), the steps of the energy-loss processes are shortened.

**apply_cuts.** By default, GATE turns off ``sim.physics_manager.apply_cuts`` when a MicroElec region exists. The MicroElec processes produce secondary electrons far below the production threshold, and with ``apply_cuts`` on, Geant4 would kill them and deposit their energy locally, i.e. there would be no low-energy cascade. If you set ``apply_cuts = True`` explicitly, GATE keeps it and prints a warning.

**De-excitation.** Fluorescence, Auger emission and PIXE are on in the MicroElec regions, unless you set their ``em_switches``. The other regions keep the de-excitation settings of the physics list.


.. Examples
.. --------

.. The MicroElec implementation is covered by the ``test171_microelec_em_regions*`` tests in ``opengate/tests/src/physics/``:

.. - ``test171_microelec_em_regions`` -- MicroElec models active in the region volume, inactive in the world.
.. - ``test171_microelec_em_regions_baselist`` -- Standard models selected above the thresholds, for ``opt3`` and ``opt4``.
.. - ``test171_microelec_em_regions_options`` -- ``low_energy_ionisation`` and ``activate_{proton,alpha,ion}_models``.
.. - ``test171_microelec_em_regions_materials`` -- Rejection of dense materials without work function, and of non-MicroElec materials inside a region.
.. - ``test171_microelec_em_regions_workfunction`` -- Work function of a material without MicroElec data.
.. - ``test171_microelec_em_regions_workfunction_effect`` -- Effect of the work function on the deposited energy.
.. - ``test171_microelec_em_regions_mt`` -- Multithreaded run with protons stopping in silicon.


Reference
---------

.. automethod:: opengate.managers.PhysicsManager.set_microelec_em_physics

.. automethod:: opengate.managers.PhysicsManager.set_microelec_em_physics_in_region

.. automethod:: opengate.managers.PhysicsManager.set_microelec_surface_work_function

.. automethod:: opengate.geometry.volumes.VolumeBase.set_microelec_em_physics
