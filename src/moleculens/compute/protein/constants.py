"""Biochemical constants, amino acid chemistry metadata, and radii tables.

These deterministic tables power both structural analysis on the server and
client-side interactive lenses (e.g., Learn Mode Ochem Cards and real-time
Henderson-Hasselbalch pH charge coloring in Web and native Swift clients).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

ChemClass = Literal[
    "acidic",
    "basic",
    "polar_uncharged",
    "hydrophobic_aliphatic",
    "aromatic",
    "sulfur",
    "special_backbone",
    "nucleic",
    "ligand",
    "ion",
    "water",
    "other",
]

IonizableKind = Literal["acid", "base", "none"]


@dataclass(frozen=True)
class AminoAcidInfo:
    """Reference chemistry metadata for a canonical amino acid residue."""

    res_name: str
    one_letter: str
    full_name: str
    chem_class: ChemClass
    functional_group: str
    hydropathy: float  # Kyte-Doolittle scale (-4.5 to +4.5)
    pka_sidechain: float | None
    ionizable_kind: IonizableKind
    formal_charge_ph74: float
    hbond_donors: frozenset[str]
    hbond_acceptors: frozenset[str]
    aromatic_rings: tuple[tuple[str, ...], ...] = ()
    positive_atoms: frozenset[str] = frozenset()
    negative_atoms: frozenset[str] = frozenset()


# Canonical 20 amino acids (+ common protonation/modified aliases mapped below)
AMINO_ACIDS: dict[str, AminoAcidInfo] = {
    "ALA": AminoAcidInfo(
        res_name="ALA",
        one_letter="A",
        full_name="Alanine",
        chem_class="hydrophobic_aliphatic",
        functional_group="Methyl (aliphatic)",
        hydropathy=1.8,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
    ),
    "ARG": AminoAcidInfo(
        res_name="ARG",
        one_letter="R",
        full_name="Arginine",
        chem_class="basic",
        functional_group="Guanidinium",
        hydropathy=-4.5,
        pka_sidechain=12.48,
        ionizable_kind="base",
        formal_charge_ph74=1.0,
        hbond_donors=frozenset({"N", "NE", "NH1", "NH2"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
        positive_atoms=frozenset({"CZ", "NE", "NH1", "NH2"}),
    ),
    "ASN": AminoAcidInfo(
        res_name="ASN",
        one_letter="N",
        full_name="Asparagine",
        chem_class="polar_uncharged",
        functional_group="Carboxamide",
        hydropathy=-3.5,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N", "ND2"}),
        hbond_acceptors=frozenset({"O", "OXT", "OD1"}),
    ),
    "ASP": AminoAcidInfo(
        res_name="ASP",
        one_letter="D",
        full_name="Aspartate",
        chem_class="acidic",
        functional_group="Carboxylate",
        hydropathy=-3.5,
        pka_sidechain=3.65,
        ionizable_kind="acid",
        formal_charge_ph74=-1.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT", "OD1", "OD2"}),
        negative_atoms=frozenset({"CG", "OD1", "OD2"}),
    ),
    "CYS": AminoAcidInfo(
        res_name="CYS",
        one_letter="C",
        full_name="Cysteine",
        chem_class="sulfur",
        functional_group="Thiol",
        hydropathy=2.5,
        pka_sidechain=8.18,
        ionizable_kind="acid",
        formal_charge_ph74=-0.14,
        hbond_donors=frozenset({"N", "SG"}),
        hbond_acceptors=frozenset({"O", "OXT", "SG"}),
    ),
    "GLN": AminoAcidInfo(
        res_name="GLN",
        one_letter="Q",
        full_name="Glutamine",
        chem_class="polar_uncharged",
        functional_group="Carboxamide",
        hydropathy=-3.5,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N", "NE2"}),
        hbond_acceptors=frozenset({"O", "OXT", "OE1"}),
    ),
    "GLU": AminoAcidInfo(
        res_name="GLU",
        one_letter="E",
        full_name="Glutamate",
        chem_class="acidic",
        functional_group="Carboxylate",
        hydropathy=-3.5,
        pka_sidechain=4.25,
        ionizable_kind="acid",
        formal_charge_ph74=-1.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT", "OE1", "OE2"}),
        negative_atoms=frozenset({"CD", "OE1", "OE2"}),
    ),
    "GLY": AminoAcidInfo(
        res_name="GLY",
        one_letter="G",
        full_name="Glycine",
        chem_class="special_backbone",
        functional_group="Hydrogen (achiral, high flexibility)",
        hydropathy=-0.4,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
    ),
    "HIS": AminoAcidInfo(
        res_name="HIS",
        one_letter="H",
        full_name="Histidine",
        chem_class="basic",
        functional_group="Imidazole (aromatic ampholyte)",
        hydropathy=-3.2,
        pka_sidechain=6.00,
        ionizable_kind="base",
        formal_charge_ph74=0.04,
        hbond_donors=frozenset({"N", "ND1", "NE2"}),
        hbond_acceptors=frozenset({"O", "OXT", "ND1", "NE2"}),
        aromatic_rings=(("CG", "ND1", "CE1", "NE2", "CD2"),),
        positive_atoms=frozenset({"ND1", "NE2", "CE1"}),
    ),
    "ILE": AminoAcidInfo(
        res_name="ILE",
        one_letter="I",
        full_name="Isoleucine",
        chem_class="hydrophobic_aliphatic",
        functional_group="sec-Butyl (aliphatic)",
        hydropathy=4.5,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
    ),
    "LEU": AminoAcidInfo(
        res_name="LEU",
        one_letter="L",
        full_name="Leucine",
        chem_class="hydrophobic_aliphatic",
        functional_group="Isobutyl (aliphatic)",
        hydropathy=3.8,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
    ),
    "LYS": AminoAcidInfo(
        res_name="LYS",
        one_letter="K",
        full_name="Lysine",
        chem_class="basic",
        functional_group="Primary ammonium",
        hydropathy=-3.9,
        pka_sidechain=10.53,
        ionizable_kind="base",
        formal_charge_ph74=1.0,
        hbond_donors=frozenset({"N", "NZ"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
        positive_atoms=frozenset({"NZ"}),
    ),
    "MET": AminoAcidInfo(
        res_name="MET",
        one_letter="M",
        full_name="Methionine",
        chem_class="sulfur",
        functional_group="Thioether",
        hydropathy=1.9,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT", "SD"}),
    ),
    "PHE": AminoAcidInfo(
        res_name="PHE",
        one_letter="F",
        full_name="Phenylalanine",
        chem_class="aromatic",
        functional_group="Phenyl (aromatic)",
        hydropathy=2.8,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
        aromatic_rings=(("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),),
    ),
    "PRO": AminoAcidInfo(
        res_name="PRO",
        one_letter="P",
        full_name="Proline",
        chem_class="special_backbone",
        functional_group="Pyrrolidine (cyclic imino acid)",
        hydropathy=-1.6,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset(),  # Backbone N has no amide H in internal Pro
        hbond_acceptors=frozenset({"O", "OXT"}),
    ),
    "SER": AminoAcidInfo(
        res_name="SER",
        one_letter="S",
        full_name="Serine",
        chem_class="polar_uncharged",
        functional_group="Primary alcohol (hydroxyl)",
        hydropathy=-0.8,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N", "OG"}),
        hbond_acceptors=frozenset({"O", "OXT", "OG"}),
    ),
    "THR": AminoAcidInfo(
        res_name="THR",
        one_letter="T",
        full_name="Threonine",
        chem_class="polar_uncharged",
        functional_group="Secondary alcohol (hydroxyl)",
        hydropathy=-0.7,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N", "OG1"}),
        hbond_acceptors=frozenset({"O", "OXT", "OG1"}),
    ),
    "TRP": AminoAcidInfo(
        res_name="TRP",
        one_letter="W",
        full_name="Tryptophan",
        chem_class="aromatic",
        functional_group="Indole (bicyclic aromatic)",
        hydropathy=-0.9,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N", "NE1"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
        aromatic_rings=(
            ("CG", "CD1", "NE1", "CE2", "CD2"),
            ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"),
        ),
    ),
    "TYR": AminoAcidInfo(
        res_name="TYR",
        one_letter="Y",
        full_name="Tyrosine",
        chem_class="aromatic",
        functional_group="Phenol (aromatic hydroxyl)",
        hydropathy=-1.3,
        pka_sidechain=10.07,
        ionizable_kind="acid",
        formal_charge_ph74=-0.002,
        hbond_donors=frozenset({"N", "OH"}),
        hbond_acceptors=frozenset({"O", "OXT", "OH"}),
        aromatic_rings=(("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),),
    ),
    "VAL": AminoAcidInfo(
        res_name="VAL",
        one_letter="V",
        full_name="Valine",
        chem_class="hydrophobic_aliphatic",
        functional_group="Isopropyl (aliphatic)",
        hydropathy=4.2,
        pka_sidechain=None,
        ionizable_kind="none",
        formal_charge_ph74=0.0,
        hbond_donors=frozenset({"N"}),
        hbond_acceptors=frozenset({"O", "OXT"}),
    ),
}

# Common modified / protonation-specific residue names mapped to canonical parents
RESIDUE_ALIASES: dict[str, str] = {
    "HID": "HIS",
    "HIE": "HIS",
    "HIP": "HIS",
    "HSD": "HIS",
    "HSE": "HIS",
    "HSP": "HIS",
    "CYX": "CYS",
    "CYM": "CYS",
    "ASH": "ASP",
    "GLH": "GLU",
    "LYN": "LYS",
    "MSE": "MET",  # Selenomethionine
    "SEP": "SER",  # Phosphoserine
    "TPO": "THR",  # Phosphothreonine
    "PTR": "TYR",  # Phosphotyrosine
    "SEC": "CYS",  # Selenocysteine
    "PYL": "LYS",  # Pyrrolysine
}

WATER_RESNAMES: frozenset[str] = frozenset({"HOH", "WAT", "DOD", "H2O", "SOL", "TIP", "TIP3"})

NUCLEIC_RESNAMES: frozenset[str] = frozenset(
    {"A", "C", "G", "U", "I", "DA", "DC", "DG", "DT", "DI", "ADE", "CYT", "GUA", "URA", "THY"}
)

BACKBONE_ATOM_NAMES: frozenset[str] = frozenset({"N", "CA", "C", "O", "OXT", "H", "HN", "HA"})

# Biologically common metal ions and their typical max coordination bond length (Angstrom)
METAL_COORDINATION_CUTOFFS: dict[str, float] = {
    "ZN": 2.65,
    "MG": 2.65,
    "FE": 2.75,
    "CA": 2.85,
    "MN": 2.75,
    "CU": 2.65,
    "CO": 2.65,
    "NI": 2.65,
    "NA": 2.90,
    "K": 3.15,
    "MO": 2.85,
    "W": 2.85,
    "CD": 2.85,
    "HG": 2.85,
}

METAL_ELEMENTS: frozenset[str] = frozenset(METAL_COORDINATION_CUTOFFS)
HALOGEN_ELEMENTS: frozenset[str] = frozenset({"CL", "BR", "I"})
POLAR_ELEMENTS: frozenset[str] = frozenset({"N", "O", "S", "F", "P", "SE"})

# Covalent radii (Angstrom) for deterministic bond inference
COVALENT_RADII: dict[str, float] = {
    "H": 0.31,
    "C": 0.76,
    "N": 0.71,
    "O": 0.66,
    "F": 0.57,
    "P": 1.07,
    "S": 1.05,
    "CL": 1.02,
    "SE": 1.20,
    "BR": 1.20,
    "I": 1.39,
    "B": 0.84,
    "SI": 1.11,
}

# Van der Waals radii (Angstrom) for halogen-bond / clash geometry
VDW_RADII: dict[str, float] = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "F": 1.47,
    "P": 1.80,
    "S": 1.80,
    "CL": 1.75,
    "SE": 1.90,
    "BR": 1.85,
    "I": 1.98,
    "ZN": 1.39,
    "MG": 1.73,
    "FE": 2.04,
    "CA": 2.31,
    "MN": 2.05,
    "CU": 1.40,
    "NA": 2.27,
    "K": 2.75,
}

# Standard heavy-atom bond pairs per amino acid residue for deterministic intra-residue connectivity
AMINO_ACID_BONDS: dict[str, tuple[tuple[str, str], ...]] = {
    "ALA": (("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB")),
    "ARG": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD"),
        ("CD", "NE"),
        ("NE", "CZ"),
        ("CZ", "NH1"),
        ("CZ", "NH2"),
    ),
    "ASN": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "OD1"),
        ("CG", "ND2"),
    ),
    "ASP": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "OD1"),
        ("CG", "OD2"),
    ),
    "CYS": (("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "SG")),
    "GLN": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD"),
        ("CD", "OE1"),
        ("CD", "NE2"),
    ),
    "GLU": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD"),
        ("CD", "OE1"),
        ("CD", "OE2"),
    ),
    "GLY": (("N", "CA"), ("CA", "C"), ("C", "O")),
    "HIS": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "ND1"),
        ("ND1", "CE1"),
        ("CE1", "NE2"),
        ("NE2", "CD2"),
        ("CD2", "CG"),
    ),
    "ILE": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG1"),
        ("CB", "CG2"),
        ("CG1", "CD1"),
    ),
    "LEU": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD1"),
        ("CG", "CD2"),
    ),
    "LYS": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD"),
        ("CD", "CE"),
        ("CE", "NZ"),
    ),
    "MET": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "SD"),
        ("SD", "CE"),
    ),
    "PHE": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD1"),
        ("CD1", "CE1"),
        ("CE1", "CZ"),
        ("CZ", "CE2"),
        ("CE2", "CD2"),
        ("CD2", "CG"),
    ),
    "PRO": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD"),
        ("CD", "N"),
    ),
    "SER": (("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "OG")),
    "THR": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "OG1"),
        ("CB", "CG2"),
    ),
    "TRP": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD1"),
        ("CD1", "NE1"),
        ("NE1", "CE2"),
        ("CE2", "CD2"),
        ("CD2", "CG"),
        ("CE2", "CZ2"),
        ("CZ2", "CH2"),
        ("CH2", "CZ3"),
        ("CZ3", "CE3"),
        ("CE3", "CD2"),
    ),
    "TYR": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG"),
        ("CG", "CD1"),
        ("CD1", "CE1"),
        ("CE1", "CZ"),
        ("CZ", "CE2"),
        ("CE2", "CD2"),
        ("CD2", "CG"),
        ("CZ", "OH"),
    ),
    "VAL": (
        ("N", "CA"),
        ("CA", "C"),
        ("C", "O"),
        ("CA", "CB"),
        ("CB", "CG1"),
        ("CB", "CG2"),
    ),
}


def resolve_amino_acid(res_name: str) -> AminoAcidInfo | None:
    """Resolve a 3-letter residue name (including common protonation aliases)."""
    key = res_name.strip().upper()
    canonical = RESIDUE_ALIASES.get(key, key)
    return AMINO_ACIDS.get(canonical)


def charge_at_ph(info: AminoAcidInfo | None, ph: float) -> float:
    """Compute fractional sidechain charge at the given pH via Henderson-Hasselbalch."""
    if info is None or info.pka_sidechain is None or info.ionizable_kind == "none":
        return 0.0
    if info.ionizable_kind == "acid":
        return float(-1.0 / (1.0 + 10.0 ** (info.pka_sidechain - ph)))
    # base
    return float(1.0 / (1.0 + 10.0 ** (ph - info.pka_sidechain)))
