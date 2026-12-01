# -------------------------------------------------------------------------------------
# IMPORTS
# -------------------------------------------------------------------------------------

import yaml
import numpy as np
import cantera as ct
from ase.db import connect

from ase_cantera_microkinetics import units
from ase_cantera_microkinetics.cantera_utilities import reactions_from_cat_ts
from ase_cantera_microkinetics.reaction_mechanism import (
    get_spec_NasaPoly2,
    get_surf_reactions_from_g0_act_dict_fixed_T,
)

# -------------------------------------------------------------------------------------
# GET ATOMS LIST FROM DB
# -------------------------------------------------------------------------------------

def get_atoms_list_from_db(
    db_ase: object,
    selection: str = "",
    **kwargs,
) -> list:
    """
    Get list of ase Atoms from ase database.
    """
    atoms_list = []
    for id in [aa.id for aa in db_ase.select(selection=selection, **kwargs)]:
        atoms_row = db_ase.get(id=id)
        atoms = atoms_row.toatoms()
        atoms.info = atoms_row.data
        atoms.info.update(atoms_row.key_value_pairs)
        atoms_list.append(atoms)
    return atoms_list

# -------------------------------------------------------------------------------------
# WRITE ATOMS LIST TO DB
# -------------------------------------------------------------------------------------

def write_atoms_list_to_db(
    db_name: str,
    atoms_list: list,
    append: bool = False,
    **kwargs: dict,
) -> None:
    """
    Write atoms list to ASE database.
    """
    with connect(db_name, append=append) as db_ase:
        for atoms in atoms_list:
            db_ase.write(atoms=atoms, data=atoms.info, **kwargs)

# -------------------------------------------------------------------------------------
# GET E FORM FROM ASE ATOMS
# -------------------------------------------------------------------------------------

def get_e_form_from_ase_atoms(
    atoms_ads_list: list,
    atoms_ts_list: list,
    free_sites: list,
    yaml_file: str = None,
    names_ads_list: list = [],
    names_ts_list: list = [],
    e_form_key: str = "E_form",
    e_index: int = None,
    species_key: str = "species_cantera",
    e_form_missing: float = 2.,
    verbose: bool = True,
) -> dict:
    """
    Get formation energies from ASE Atoms list.
    """
    # Read the reaction mechanism.
    if yaml_file is not None:
        names_ads_list, names_ts_list = get_names_list_from_yaml(yaml_file=yaml_file)
    # Get formation energies.
    e_form_dict = {site: 0. for site in free_sites}
    for species_name in [name for name in names_ads_list if name not in free_sites]:
        atoms_list = [
            atoms for atoms in atoms_ads_list
            if atoms.info[species_key] == species_name
        ]
        e_form_list = [
            atoms.info[e_form_key] 
            if e_index is None else atoms.info[e_form_key][e_index]
            for atoms in atoms_list
        ]
        if len(e_form_list) > 0:
            e_form_dict[species_name] = np.min(e_form_list)
        else:
            if verbose is True:
                print(f"Missing: {species_name}")
            e_form_dict[species_name] = e_form_missing
    for species_name in names_ts_list:
        atoms_list = [
            atoms for atoms in atoms_ts_list
            if atoms.info[species_key] == species_name
        ]
        e_form_list = [
            atoms.info[e_form_key] 
            if e_index is None else atoms.info[e_form_key][e_index]
            for atoms in atoms_list
        ]
        if len(e_form_list) > 0:
            e_form_dict[species_name] = np.min(e_form_list)
        else:
            if verbose is True:
                print(f"Missing: {species_name}")
            e_form_dict[species_name] = e_form_missing
    # Return formation energies.
    return e_form_dict

# -------------------------------------------------------------------------------------
# GET NAMES LIST FROM YAML
# -------------------------------------------------------------------------------------

def get_names_list_from_yaml(
    yaml_file: str = "mechanism.yaml",
    exclude_sticking: bool = True,
) -> list:
    with open(yaml_file, "r") as fileobj:
        mechanism = yaml.safe_load(fileobj)
    # Get names lists.
    names_ads_list = [species["name"] for species in mechanism["species-adsorbates"]]
    names_ts_list = [
        species["name"] for species in mechanism["species-reactions"]
        if not species["thermo"].get("sticking", False) or not exclude_sticking
    ]
    # Return names lists.
    return names_ads_list, names_ts_list

# -------------------------------------------------------------------------------------
# GET SPECIES FROM YAML NASA7
# -------------------------------------------------------------------------------------

def get_species_from_yaml_NASA7(
    species_list: list,
    e_form_dict: dict = {},
    units_energy: float = units.eV / units.molecule,
):
    """
    Get species from YAML dictionary.
    """
    species_cantera = []
    for species_dict in species_list:
        T_list = species_dict["thermo"]["temperature-ranges"]
        species = get_spec_NasaPoly2(
            name=species_dict["name"],
            composition=species_dict["composition"],
            size=species_dict.get("size", None),
            e_form=e_form_dict.get(species_dict["name"], None),
            coeffs_NASA=np.concatenate(species_dict["thermo"]["data"]),
            units_energy=units_energy,
            T_low=T_list[0],
            T_mid=T_list[1] if len(T_list) == 3 else np.mean(T_list),
            T_high=T_list[-1],
        )
        species_cantera.append(species)
    return species_cantera

# -------------------------------------------------------------------------------------
# GET MECHANISM FROM YAML
# -------------------------------------------------------------------------------------

def get_mechanism_from_yaml(
    yaml_file: str = "mechanism.yaml",
    e_form_dict: dict = None,
    site_density: float = 1e-8,
    temperature: float = 298.15,
    pressure: float = 1 * units.atm,
    units_energy: float = units.eV / units.molecule,
):
    """
    Get Cantera gas and catalyst phases from YAML reaction mechanism.
    """
    # Read the reaction mechanism.
    with open(yaml_file, "r") as fileobj:
        mechanism = yaml.safe_load(fileobj)
    # Get gas species.
    gas_species = get_species_from_yaml_NASA7(
        species_list=mechanism["species-gas"],
        e_form_dict=e_form_dict,
        units_energy=units_energy,
    )
    # Get adsorbates species.
    ads_species = get_species_from_yaml_NASA7(
        species_list=mechanism["species-adsorbates"],
        e_form_dict=e_form_dict,
        units_energy=units_energy,
    )
    # Get transition state species.
    ts_species = get_species_from_yaml_NASA7(
        species_list=mechanism["species-reactions"],
        e_form_dict=e_form_dict,
        units_energy=units_energy,
    )
    # Get sticking reactions.
    sticking_reactions = [
        species["name"] for species in mechanism["species-reactions"]
        if species["thermo"].get("sticking", False)
    ]
    # Initialize gas phase.
    gas = ct.Solution(
        name="gas",
        species=gas_species,
        thermo="ideal-gas",
        transport="Mix",
    )
    # Initialize surface reactions.
    surf_reactions = get_surf_reactions_from_g0_act_dict_fixed_T(
        gas=gas,
        g0_act_dict={spec.name: 0. for spec in ts_species},
        temperature_fixed=temperature,
        site_density=site_density,
        sticking_reactions=sticking_reactions,
    )
    # Initialize catalyst phase (adsorbates).
    cat = ct.Interface(
        name="cat",
        species=ads_species,
        reactions=surf_reactions,
        thermo="ideal-surface",
        kinetics="surface",
        adjacent=[gas],
    )
    # Initialize catalyst phase (transition states).
    cat_ts = ct.Interface(
        name="cat_ts",
        species=ts_species,
        thermo="ideal-surface",
        kinetics="surface",
        adjacent=[gas],
    )
    # Set initial conditions.
    gas.TP = temperature, pressure
    cat.TP = temperature, pressure
    cat.site_density = site_density
    cat_ts.TP = temperature, pressure
    cat_ts.site_density = site_density
    # Add reactions from transition states.
    reactions_from_cat_ts(gas=gas, cat=cat, cat_ts=cat_ts)
    # Return the gas and catalyst phases.
    return gas, cat, cat_ts

# -------------------------------------------------------------------------------------
# END
# -------------------------------------------------------------------------------------