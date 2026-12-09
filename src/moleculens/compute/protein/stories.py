"""Portable guided mechanism & structural biology story engine.

Provides curated biochem/ochem + structural biology curriculum stories and a
deterministic resolver that maps portable residue selectors onto any loaded
PDB/mmCIF structure, computing exact 0-based residue/atom indices, matching
non-covalent contact IDs, QM Zoom targets, and renderer-agnostic camera poses
usable 1:1 by both Web (3Dmol.js) and native Swift (SwiftUI + Metal/RealityKit).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from moleculens.compute.protein.analyzer import ProteinAnalysisResult, analyze_protein
from moleculens.compute.protein.contacts import ContactKind
from moleculens.compute.protein.geometry import CameraPose, Vec3, compute_camera_pose
from moleculens.compute.protein.parser import (
    ParsedResidue,
    ProteinAnalysisError,
    unpack_float32_b64,
)
from moleculens.compute.protein.qm_zoom import QMZoomResidueScope, QMZoomTargetKind

StoryMode = Literal["learn", "inspect"]
StoryDifficulty = Literal["intro_ochem", "biochem", "structural_bio"]
StoryColorLens = Literal[
    "secondary_structure",
    "sidechain_chemistry",
    "hydrophobicity",
    "charge_at_ph",
    "plddt",
    "bfactor",
    "chain",
]
SelectorRole = Literal[
    "catalytic",
    "ligand",
    "metal",
    "pocket",
    "domain",
    "mutation",
    "backbone",
]


@dataclass(frozen=True)
class ResidueSelector:
    """Portable structural selector resolved against a loaded PDB/mmCIF model."""

    role: SelectorRole
    label: str
    chain_id: str | None = None
    res_seq_start: int | None = None
    res_seq_end: int | None = None
    res_name: str | None = None


@dataclass(frozen=True)
class StoryQMZoomPreset:
    """One-tap QM Zoom trigger attached to a mechanism story step."""

    target_kind: QMZoomTargetKind
    residue_scope: QMZoomResidueScope
    selectors: tuple[ResidueSelector, ...]
    caption: str


@dataclass(frozen=True)
class StoryQuizItem:
    """Optional check-your-understanding prompt for biochem/ochem learners."""

    prompt: str
    choices: tuple[str, ...]
    correct_index: int
    explanation: str


@dataclass(frozen=True)
class GuidedStoryStep:
    """Declarative single step in a portable structural story."""

    step_index: int
    title: str
    narration: str
    ochem_takeaway: str
    structural_note: str
    mode: StoryMode
    color_lens: StoryColorLens
    ph: float
    focus_selectors: tuple[ResidueSelector, ...]
    pocket_radius_angstrom: float | None
    visible_contact_kinds: tuple[ContactKind, ...]
    show_backbone_hbonds: bool
    slab_half_width_angstrom: float | None
    qm_zoom_preset: StoryQMZoomPreset | None = None
    quiz: StoryQuizItem | None = None


@dataclass(frozen=True)
class GuidedStory:
    """Full portable interactive curriculum story."""

    id: str
    title: str
    subtitle: str
    pdb_id: str
    uniprot_accession: str
    difficulty: StoryDifficulty
    audience_tags: tuple[str, ...]
    learning_objectives: tuple[str, ...]
    estimated_minutes: int
    recommended_ph: float
    steps: tuple[GuidedStoryStep, ...]


@dataclass(frozen=True)
class ResolvedStoryStep:
    """Story step bound to concrete indices, contacts, and camera pose for a loaded structure."""

    step: GuidedStoryStep
    focus_residue_indices: tuple[int, ...]
    focus_atom_indices: tuple[int, ...]
    pocket_residue_indices: tuple[int, ...]
    visible_contact_ids: tuple[str, ...]
    qm_zoom_residue_indices: tuple[int, ...]
    camera: CameraPose
    matched_selector_count: int
    total_selector_count: int


@dataclass(frozen=True)
class ResolvedStory:
    """Complete story resolved against a specific PDB/mmCIF structure."""

    story: GuidedStory
    structure_sha256: str
    resolved_steps: tuple[ResolvedStoryStep, ...]


# =============================================================================
# Curated Flagship Curriculum Decks
# =============================================================================

_CURATED_STORIES: tuple[GuidedStory, ...] = (
    GuidedStory(
        id="chymotrypsin-catalytic-triad",
        title="Chymotrypsin: The Serine Protease Catalytic Triad",
        subtitle="How an acid-base relay turns an ordinary alcohol into a potent nucleophile",
        pdb_id="4CHA",
        uniprot_accession="P00766",
        difficulty="biochem",
        audience_tags=("ochem", "biochem", "enzymes", "catalysis"),
        learning_objectives=(
            "Connect sidechain pKa and H-bond networks to nucleophilic activation of Ser195.",
            "Locate the oxyanion hole and explain tetrahedral intermediate stabilization.",
            "Relate the hydrophobic S1 pocket to aromatic substrate specificity.",
        ),
        estimated_minutes=8,
        recommended_ph=7.4,
        steps=(
            GuidedStoryStep(
                step_index=0,
                title="Two Beta-Barrel Domains Form the Active-Site Cleft",
                narration=(
                    "Chymotrypsin folds into two six-stranded beta-barrels. The catalytic residues "
                    "are far apart in primary sequence (His57, Asp102, Ser195), yet folding brings "
                    "them together right in the crevice between the two barrels."
                ),
                ochem_takeaway="3D folding creates a pre-organized microenvironment that lowers activation entropy.",
                structural_note="Antiparallel beta-barrels provide a rigid scaffold while surface loops tune substrate specificity.",
                mode="learn",
                color_lens="secondary_structure",
                ph=7.4,
                focus_selectors=(),
                pocket_radius_angstrom=None,
                visible_contact_kinds=("disulfide",),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
            ),
            GuidedStoryStep(
                step_index=1,
                title="The Asp102-His57-Ser195 Charge-Relay Triad",
                narration=(
                    "Normally a serine alcohol (-CH2OH, pKa ~ 16) is a weak nucleophile. Here, "
                    "His57 acts as a general base to deprotonate Ser195, while buried Asp102 "
                    "electrostatically stabilizes the resulting positively charged imidazolium ring."
                ),
                ochem_takeaway="General base catalysis + electrostatic stabilization of a conjugate acid boosts nucleophilicity.",
                structural_note="Asp102 sits in a low-dielectric, solvent-shielded pocket that strengthens its H-bond to His57.",
                mode="learn",
                color_lens="sidechain_chemistry",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(
                        role="catalytic",
                        label="Asp102",
                        res_seq_start=102,
                        res_seq_end=102,
                        res_name="ASP",
                    ),
                    ResidueSelector(
                        role="catalytic",
                        label="His57",
                        res_seq_start=57,
                        res_seq_end=57,
                        res_name="HIS",
                    ),
                    ResidueSelector(
                        role="catalytic",
                        label="Ser195",
                        res_seq_start=195,
                        res_seq_end=195,
                        res_name="SER",
                    ),
                ),
                pocket_radius_angstrom=5.0,
                visible_contact_kinds=("hydrogen_bond", "salt_bridge"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
                qm_zoom_preset=StoryQMZoomPreset(
                    target_kind="electrostatics",
                    residue_scope="sidechain_cap",
                    selectors=(
                        ResidueSelector(
                            role="catalytic",
                            label="Asp102",
                            res_seq_start=102,
                            res_seq_end=102,
                            res_name="ASP",
                        ),
                        ResidueSelector(
                            role="catalytic",
                            label="His57",
                            res_seq_start=57,
                            res_seq_end=57,
                            res_name="HIS",
                        ),
                        ResidueSelector(
                            role="catalytic",
                            label="Ser195",
                            res_seq_start=195,
                            res_seq_end=195,
                            res_name="SER",
                        ),
                    ),
                    caption="Inspect xTB electrostatic complementarity across the Asp102-His57-Ser195 triad.",
                ),
                quiz=StoryQuizItem(
                    prompt="Why is Histidine (pKa ~ 6.0) uniquely suited for the middle role in the catalytic triad at pH 7.4?",
                    choices=(
                        "Its imidazole ring can readily act as both a proton acceptor (base) and proton donor (acid) near physiological pH.",
                        "It forms a permanent covalent amide bond with the peptide substrate.",
                        "It has the highest Kyte-Doolittle hydropathy of all amino acids.",
                    ),
                    correct_index=0,
                    explanation="Because His has a sidechain pKa close to physiological pH, it easily toggles between neutral base and protonated imidazolium acid during catalysis.",
                ),
            ),
            GuidedStoryStep(
                step_index=2,
                title="The Oxyanion Hole Stabilizes the Tetrahedral Intermediate",
                narration=(
                    "When Ser195 attacks the planar substrate amide carbonyl, the carbonyl oxygen "
                    "develops a full negative charge (oxyanion). Two backbone amide N-H donors from "
                    "Gly193 and Ser195 point directly into this cavity to H-bond the oxyanion."
                ),
                ochem_takeaway="Transition-state stabilization lowers ΔG‡ preferentially over the ground-state planar amide.",
                structural_note="The oxyanion hole uses main-chain amide dipoles rather than sidechains, keeping geometry tightly conserved.",
                mode="learn",
                color_lens="charge_at_ph",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(
                        role="backbone",
                        label="Gly193",
                        res_seq_start=193,
                        res_seq_end=193,
                        res_name="GLY",
                    ),
                    ResidueSelector(
                        role="catalytic",
                        label="Ser195",
                        res_seq_start=195,
                        res_seq_end=195,
                        res_name="SER",
                    ),
                ),
                pocket_radius_angstrom=4.5,
                visible_contact_kinds=("hydrogen_bond",),
                show_backbone_hbonds=True,
                slab_half_width_angstrom=None,
            ),
            GuidedStoryStep(
                step_index=3,
                title="The S1 Hydrophobic Specificity Pocket",
                narration=(
                    "Chymotrypsin selectively cleaves after bulky aromatic residues (Phe, Tyr, Trp). "
                    "Its deep, nonpolar S1 pocket lined by Gly216 and Gly226 accommodates flat aromatic rings, "
                    "whereas trypsin swaps Ser189 for negatively charged Asp189 to bind Lys/Arg."
                ),
                ochem_takeaway="Noncovalent hydrophobic and van der Waals complementarity governs substrate selectivity.",
                structural_note="Compare Ser189 with a virtual Ser189->Asp mutation preview to see trypsin's selectivity switch.",
                mode="inspect",
                color_lens="hydrophobicity",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(
                        role="pocket",
                        label="Ser189",
                        res_seq_start=189,
                        res_seq_end=189,
                        res_name="SER",
                    ),
                    ResidueSelector(
                        role="pocket",
                        label="Gly216",
                        res_seq_start=216,
                        res_seq_end=216,
                        res_name="GLY",
                    ),
                    ResidueSelector(
                        role="pocket",
                        label="Gly226",
                        res_seq_start=226,
                        res_seq_end=226,
                        res_name="GLY",
                    ),
                ),
                pocket_radius_angstrom=5.5,
                visible_contact_kinds=("hydrophobic", "pi_stacking"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=7.0,
            ),
        ),
    ),
    GuidedStory(
        id="carbonic-anhydrase-zinc",
        title="Carbonic Anhydrase II: Metalloenzyme Lewis Acid Catalysis",
        subtitle="How a coordinated Zn2+ ion turns water into hydroxide at neutral pH",
        pdb_id="1CA2",
        uniprot_accession="P00918",
        difficulty="biochem",
        audience_tags=("ochem", "biochem", "metalloenzymes", "acid_base"),
        learning_objectives=(
            "Inspect tetrahedral Zn2+ coordination by three conserved histidines.",
            "Explain how metal Lewis acidity depresses the pKa of bound water from 15.7 to ~7.",
            "Trace the His64 proton shuttle connecting the active site to bulk solvent.",
        ),
        estimated_minutes=6,
        recommended_ph=7.4,
        steps=(
            GuidedStoryStep(
                step_index=0,
                title="A Deep Conical Active-Site Cavity",
                narration=(
                    "Carbonic anhydrase II is one of nature's fastest enzymes (~10^6 s^-1). "
                    "A deep amphiphilic cleft leads straight to a catalytic Zn2+ ion at the bottom of the funnel."
                ),
                ochem_takeaway="One wall of the pocket is hydrophobic to position nonpolar CO2; the opposite wall is polar for proton transfer.",
                structural_note="A central 10-stranded twisted beta-sheet spans the entire monomer core.",
                mode="learn",
                color_lens="hydrophobicity",
                ph=7.4,
                focus_selectors=(ResidueSelector(role="metal", label="Zn2+", res_name="ZN"),),
                pocket_radius_angstrom=6.5,
                visible_contact_kinds=("metal_coordination",),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=8.0,
            ),
            GuidedStoryStep(
                step_index=1,
                title="Tetrahedral Zn2+ Coordination & Water pKa Depression",
                narration=(
                    "His94, His96, and His119 coordinate Zn2+ as three vertices of a tetrahedron, leaving "
                    "the fourth site for water. Electron withdrawal by Zn2+ lowers the bound water's pKa from "
                    "15.7 down to ~6.8, generating a potent Zn-OH- nucleophile right at physiological pH."
                ),
                ochem_takeaway="Lewis acid coordination polarizes the O-H bond, stabilizing the conjugate base (hydroxide).",
                structural_note="Notice His94 and His96 coordinate via NE2 while His119 coordinates via ND1.",
                mode="learn",
                color_lens="sidechain_chemistry",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(role="metal", label="Zn2+", res_name="ZN"),
                    ResidueSelector(
                        role="catalytic",
                        label="His94",
                        res_seq_start=94,
                        res_seq_end=94,
                        res_name="HIS",
                    ),
                    ResidueSelector(
                        role="catalytic",
                        label="His96",
                        res_seq_start=96,
                        res_seq_end=96,
                        res_name="HIS",
                    ),
                    ResidueSelector(
                        role="catalytic",
                        label="His119",
                        res_seq_start=119,
                        res_seq_end=119,
                        res_name="HIS",
                    ),
                ),
                pocket_radius_angstrom=5.0,
                visible_contact_kinds=("metal_coordination", "hydrogen_bond"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
                quiz=StoryQuizItem(
                    prompt="What is the primary chemical role of Zn2+ in carbonic anhydrase?",
                    choices=(
                        "Redox electron carrier switching between Zn(0) and Zn(II).",
                        "Lewis acid that lowers the pKa of coordinated water to form a Zn-bound OH- nucleophile.",
                        "Covalent cofactor that forms a Schiff base with bicarbonate.",
                    ),
                    correct_index=1,
                    explanation="Zn2+ has a filled d10 shell (not redox-active); its dicationic charge acts as a strong Lewis acid to polarize H2O and stabilize OH-.",
                ),
            ),
            GuidedStoryStep(
                step_index=2,
                title="His64 Proton Shuttle to Bulk Solvent",
                narration=(
                    "To regenerate the active Zn-OH- after bicarbonate leaves, a proton must exit "
                    "rapidly. Flexible His64 swings between 'in' and 'out' rotamers to shuttle H+ to buffer."
                ),
                ochem_takeaway="Try dragging the pH slider between pH 5.5 and 8.0 to watch His64 shift protonation state.",
                structural_note="High-resolution crystal structures often reveal dual altloc conformations for His64.",
                mode="inspect",
                color_lens="charge_at_ph",
                ph=7.0,
                focus_selectors=(
                    ResidueSelector(
                        role="catalytic",
                        label="His64",
                        res_seq_start=64,
                        res_seq_end=64,
                        res_name="HIS",
                    ),
                    ResidueSelector(role="metal", label="Zn2+", res_name="ZN"),
                ),
                pocket_radius_angstrom=6.0,
                visible_contact_kinds=("hydrogen_bond", "metal_coordination"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
            ),
        ),
    ),
    GuidedStory(
        id="hemoglobin-cooperativity",
        title="Hemoglobin: Heme Coordination & Allosteric Interfaces",
        subtitle="Connecting Fe2+ porphyrin chemistry to quaternary cooperativity",
        pdb_id="1HHO",
        uniprot_accession="P69905",
        difficulty="biochem",
        audience_tags=("biochem", "structural_bio", "allostery", "metalloproteins"),
        learning_objectives=(
            "Inspect the α/β subunit interface driving T-to-R allosteric transitions.",
            "Distinguish proximal His87 coordination from distal His58 steric H-bonding.",
            "Explain how steric crowding discriminates bent O2 from linear CO.",
        ),
        estimated_minutes=7,
        recommended_ph=7.4,
        steps=(
            GuidedStoryStep(
                step_index=0,
                title="All-Alpha Globin Fold & Subunit Interface",
                narration=(
                    "Each hemoglobin subunit consists of eight α-helices (the globin fold) cradling "
                    "a hydrophobic heme pocket. Cooperative oxygen binding arises from rigid-body "
                    "sliding across the α1β2 subunit interface."
                ),
                ochem_takeaway="Hydrophobic packing buries the porphyrin macrocycle to prevent irreversible Fe2+ -> Fe3+ oxidation.",
                structural_note="Toggle chain coloring to inspect inter-subunit salt bridges and H-bonds at the α/β interface.",
                mode="inspect",
                color_lens="chain",
                ph=7.4,
                focus_selectors=(),
                pocket_radius_angstrom=None,
                visible_contact_kinds=("salt_bridge", "hydrogen_bond"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
            ),
            GuidedStoryStep(
                step_index=1,
                title="Heme Protoporphyrin IX & Proximal His87",
                narration=(
                    "Proximal His87 coordinates the heme iron from below. Upon O2 binding, Fe2+ "
                    "transitions from high-spin to smaller low-spin and snaps into the porphyrin plane, "
                    "pulling His87 and the F-helix ~0.4 Å to trigger the T -> R quaternary shift."
                ),
                ochem_takeaway="d-orbital spin pairing shrinks the ionic radius of Fe2+, converting electronic structure into mechanical force.",
                structural_note="The heme propionate chains point outward toward solvent, forming salt bridges with surface Arg/His residues.",
                mode="learn",
                color_lens="sidechain_chemistry",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(role="ligand", label="Heme", res_name="HEM"),
                    ResidueSelector(
                        role="catalytic",
                        label="Proximal His87",
                        chain_id="A",
                        res_seq_start=87,
                        res_seq_end=87,
                        res_name="HIS",
                    ),
                ),
                pocket_radius_angstrom=5.0,
                visible_contact_kinds=("metal_coordination", "hydrophobic", "salt_bridge"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
            ),
            GuidedStoryStep(
                step_index=2,
                title="Distal His58: Bent O2 vs. Linear CO Selectivity",
                narration=(
                    "On the opposite face of heme, distal His58 does not coordinate Fe2+. Instead, "
                    "it forms a stabilizing H-bond with bent Fe-O-O (~115°) while sterically hindering "
                    "carbon monoxide's preferred linear Fe-C≡O (180°) geometry."
                ),
                ochem_takeaway="H-bond geometry + steric hindrance reduces CO affinity ~100-fold compared to free heme.",
                structural_note="Inspect the distance between His58 NE2 and bound dioxygen.",
                mode="learn",
                color_lens="sidechain_chemistry",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(role="ligand", label="Heme", res_name="HEM"),
                    ResidueSelector(
                        role="catalytic",
                        label="Distal His58",
                        chain_id="A",
                        res_seq_start=58,
                        res_seq_end=58,
                        res_name="HIS",
                    ),
                ),
                pocket_radius_angstrom=4.5,
                visible_contact_kinds=("hydrogen_bond", "metal_coordination"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
                quiz=StoryQuizItem(
                    prompt="How does distal His58 protect hemoglobin from fatal CO binding?",
                    choices=(
                        "It covalently oxidizes CO to CO2.",
                        "It H-bonds favorably to bent O2 while sterically blocking linear Fe-C≡O geometry.",
                        "It prevents Fe2+ from binding the porphyrin nitrogen atoms.",
                    ),
                    correct_index=1,
                    explanation="Free heme binds CO ~20,000x tighter than O2; distal His58 both clashes with linear CO and donates a selective H-bond to bent O2.",
                ),
            ),
        ),
    ),
    GuidedStory(
        id="abl-kinase-imatinib",
        title="BCR-ABL Kinase & Imatinib: Rational Drug Design & Resistance",
        subtitle="Non-covalent drug recognition, QM Zoom ESP, and the T315I gatekeeper mutation",
        pdb_id="1IEP",
        uniprot_accession="P00519",
        difficulty="structural_bio",
        audience_tags=("ochem", "drug_discovery", "structural_bio", "mutations"),
        learning_objectives=(
            "Map the hinge H-bonds, aromatic stacking, and hydrophobic pocket contacts of imatinib.",
            "Use QM Zoom to inspect imatinib's bound-pose electrostatic complementarity.",
            "Explain T315I drug resistance through H-bond loss and steric clash preview.",
        ),
        estimated_minutes=9,
        recommended_ph=7.4,
        steps=(
            GuidedStoryStep(
                step_index=0,
                title="Kinase Bilobal Architecture & Imatinib Binding Cleft",
                narration=(
                    "Imatinib (Gleevec) revolutionized targeted cancer therapy by locking the ABL "
                    "tyrosine kinase in its inactive 'DFG-out' conformation, occupying both the ATP "
                    "site and an adjacent hydrophobic allosteric pocket."
                ),
                ochem_takeaway="Conformational selectivity lets a drug discriminate closely related enzyme active sites.",
                structural_note="The N-lobe is beta-sheet rich (containing the P-loop) while the C-lobe is predominantly alpha-helical.",
                mode="inspect",
                color_lens="secondary_structure",
                ph=7.4,
                focus_selectors=(ResidueSelector(role="ligand", label="Imatinib", res_name="STI"),),
                pocket_radius_angstrom=5.5,
                visible_contact_kinds=("hydrogen_bond", "pi_stacking", "hydrophobic"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
            ),
            GuidedStoryStep(
                step_index=1,
                title="Hinge H-Bonds, π-Stacking & QM Zoom on Imatinib",
                narration=(
                    "Imatinib anchors via key H-bonds to the kinase hinge (Met318), gatekeeper "
                    "Thr315, and Asp381/Glu286, complemented by aromatic π-stacking and hydrophobic "
                    "packing. Launch QM Zoom to inspect the drug's xTB electrostatic potential in place."
                ),
                ochem_takeaway="Amide/pyridine H-bond donor-acceptor motifs align directly with complementary pocket electrostatics.",
                structural_note="Multiple distributed weak non-covalent interactions sum to nanomolar binding affinity.",
                mode="learn",
                color_lens="sidechain_chemistry",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(role="ligand", label="Imatinib", res_name="STI"),
                    ResidueSelector(
                        role="pocket",
                        label="Met318",
                        res_seq_start=318,
                        res_seq_end=318,
                        res_name="MET",
                    ),
                    ResidueSelector(
                        role="pocket",
                        label="Glu286",
                        res_seq_start=286,
                        res_seq_end=286,
                        res_name="GLU",
                    ),
                    ResidueSelector(
                        role="pocket",
                        label="Asp381",
                        res_seq_start=381,
                        res_seq_end=381,
                        res_name="ASP",
                    ),
                ),
                pocket_radius_angstrom=5.0,
                visible_contact_kinds=(
                    "hydrogen_bond",
                    "pi_stacking",
                    "salt_bridge",
                    "hydrophobic",
                ),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
                qm_zoom_preset=StoryQMZoomPreset(
                    target_kind="electrostatics",
                    residue_scope="sidechain_cap",
                    selectors=(ResidueSelector(role="ligand", label="Imatinib", res_name="STI"),),
                    caption="Compute xTB-GFN2 ESP surface directly on bound imatinib inside the ABL pocket.",
                ),
            ),
            GuidedStoryStep(
                step_index=2,
                title="The Clinical Gatekeeper Resistance Mutation (Thr315 -> Ile)",
                narration=(
                    "Patients frequently relapse via a single point mutation: Thr315Ile. Swapping "
                    "threonine for bulky, nonpolar isoleucine simultaneously deletes a crucial H-bond "
                    "to imatinib AND creates a severe van der Waals steric clash."
                ),
                ochem_takeaway="Replacing a polar secondary alcohol (-CH(OH)CH3) with a branched sec-butyl group breaks both H-bonding and steric fit.",
                structural_note="Open Point Mutation Preview on Thr315 -> ILE to inspect the exact vdW overlap clashes.",
                mode="inspect",
                color_lens="sidechain_chemistry",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(
                        role="mutation",
                        label="Thr315 (Gatekeeper)",
                        res_seq_start=315,
                        res_seq_end=315,
                        res_name="THR",
                    ),
                    ResidueSelector(role="ligand", label="Imatinib", res_name="STI"),
                ),
                pocket_radius_angstrom=4.5,
                visible_contact_kinds=("hydrogen_bond", "hydrophobic"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=None,
            ),
        ),
    ),
    GuidedStory(
        id="ubiquitin-folding-lab",
        title="Ubiquitin: Protein Folding, H-Bond Ladders & Hydrophobic Core",
        subtitle="Visualizing why alpha-helices, beta-sheets, and globular cores self-assemble",
        pdb_id="1UBQ",
        uniprot_accession="P0CG48",
        difficulty="intro_ochem",
        audience_tags=("ochem", "biochem", "folding", "secondary_structure"),
        learning_objectives=(
            "Visualize the i -> i+4 backbone H-bond ladder stabilizing an alpha-helix.",
            "Compare parallel and antiparallel beta-sheet H-bond geometries.",
            "Slice through the protein core to see the hydrophobic effect in 3D.",
        ),
        estimated_minutes=6,
        recommended_ph=7.4,
        steps=(
            GuidedStoryStep(
                step_index=0,
                title="The Alpha-Helix i -> i+4 Backbone H-Bond Ladder",
                narration=(
                    "In ubiquitin's main alpha-helix (residues 23-34), every backbone carbonyl C=O "
                    "at position i forms a near-linear H-bond with the backbone amide N-H four "
                    "residues ahead (i+4), aligning peptide dipoles along the helix axis."
                ),
                ochem_takeaway="Amide resonance enforces planar peptide bonds (ω ≈ 180°), leaving φ and ψ as the folding degrees of freedom.",
                structural_note="All sidechains project radially outward from the helix barrel, avoiding steric clash with the backbone.",
                mode="learn",
                color_lens="secondary_structure",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(
                        role="backbone",
                        label="Alpha-helix (23-34)",
                        res_seq_start=23,
                        res_seq_end=34,
                    ),
                ),
                pocket_radius_angstrom=None,
                visible_contact_kinds=("hydrogen_bond",),
                show_backbone_hbonds=True,
                slab_half_width_angstrom=None,
            ),
            GuidedStoryStep(
                step_index=1,
                title="Mixed Parallel & Antiparallel Beta-Sheet",
                narration=(
                    "Ubiquitin's 5-stranded beta-sheet contains both antiparallel pairs (straight, "
                    "alternating close/wide H-bond rings) and parallel pairs (slanted H-bonds)."
                ),
                ochem_takeaway="Extended phi ≈ -135°, psi ≈ +135° angles expose backbone H-bond donors/acceptors laterally to partner strands.",
                structural_note="Notice how the sheet carries a subtle right-handed twist across the strands.",
                mode="learn",
                color_lens="secondary_structure",
                ph=7.4,
                focus_selectors=(
                    ResidueSelector(
                        role="backbone", label="Beta-strands 1-2", res_seq_start=1, res_seq_end=17
                    ),
                ),
                pocket_radius_angstrom=None,
                visible_contact_kinds=("hydrogen_bond",),
                show_backbone_hbonds=True,
                slab_half_width_angstrom=None,
            ),
            GuidedStoryStep(
                step_index=2,
                title="Slice Through the Hydrophobic Core",
                narration=(
                    "Turning on hydrophobicity coloring and slicing through the middle reveals the "
                    "primary thermodynamic driver of folding: aliphatic/aromatic sidechains (Leu, Ile, "
                    "Val, Phe) pack tightly inside while charged Lys/Arg/Glu/Asp coat the water-exposed shell."
                ),
                ochem_takeaway="Burying nonpolar sidechains releases ordered clathrate water cages, producing a large favorable +ΔS_solvent.",
                structural_note="Inspect the buried hydrophobic cluster around Ile3, Val17, Ile23, Leu43, and Leu67.",
                mode="learn",
                color_lens="hydrophobicity",
                ph=7.4,
                focus_selectors=(),
                pocket_radius_angstrom=None,
                visible_contact_kinds=("hydrophobic", "salt_bridge"),
                show_backbone_hbonds=False,
                slab_half_width_angstrom=6.5,
                quiz=StoryQuizItem(
                    prompt="What is the dominant thermodynamic driving force burying nonpolar sidechains inside globular proteins?",
                    choices=(
                        "Strong covalent carbon-carbon bonds forming between adjacent leucine sidechains.",
                        "Favorable entropy increase of surrounding water molecules released from ordered hydration shells.",
                        "Repulsion between backbone carbonyl oxygens and water.",
                    ),
                    correct_index=1,
                    explanation="The hydrophobic effect is primarily entropically driven at room temperature: minimizing nonpolar solvent-accessible area frees ordered water molecules.",
                ),
            ),
        ),
    ),
)

_STORY_BY_ID: dict[str, GuidedStory] = {s.id: s for s in _CURATED_STORIES}


def list_guided_stories() -> tuple[GuidedStory, ...]:
    """Return all curated portable guided mechanism & structure stories."""
    return _CURATED_STORIES


def get_guided_story(story_id: str) -> GuidedStory:
    """Fetch a single curated story by ID or raise typed 422 error."""
    story = _STORY_BY_ID.get(story_id.strip())
    if story is None:
        raise ProteinAnalysisError(
            f"Unknown guided story ID {story_id!r} (available: {sorted(_STORY_BY_ID)})",
            "story_not_found",
        )
    return story


def _match_selector(
    selector: ResidueSelector,
    analysis: ProteinAnalysisResult,
) -> list[int]:
    """Match a portable selector against parsed residues (with chain fallback)."""

    def _matches(res: ParsedResidue, check_chain: bool) -> bool:
        if check_chain and selector.chain_id is not None and res.chain_id != selector.chain_id:
            return False
        if selector.res_name is not None and res.res_name != selector.res_name.upper():
            return False
        if selector.res_seq_start is not None and res.res_seq < selector.res_seq_start:
            return False
        return not (selector.res_seq_end is not None and res.res_seq > selector.res_seq_end)

    exact = [r.index for r in analysis.residues if _matches(r, check_chain=True)]
    if exact or selector.chain_id is None:
        return exact
    # Graceful fallback if user loaded a single-chain or re-chained structure
    return [r.index for r in analysis.residues if _matches(r, check_chain=False)]


def resolve_story_for_structure(
    story_id: str,
    structure_content: str,
    *,
    format_hint: str | None = None,
    model_index: int = 0,
    assembly_id: str | None = None,
    prefer_gemmi: bool = True,
) -> ResolvedStory:
    """Resolve a curated story onto a specific PDB/mmCIF structure's exact indices and cameras."""
    story = get_guided_story(story_id)
    analysis = analyze_protein(
        structure_content,
        format_hint=format_hint,
        model_index=model_index,
        assembly_id=assembly_id,
        ph=story.recommended_ph,
        prefer_gemmi=prefer_gemmi,
    )

    flat_coords = unpack_float32_b64(analysis.buffers.coords_b64)

    def _atom_coord(a_idx: int) -> Vec3:
        base = 3 * a_idx
        return (flat_coords[base], flat_coords[base + 1], flat_coords[base + 2])

    resolved_steps: list[ResolvedStoryStep] = []
    for step in story.steps:
        focus_res_set: set[int] = set()
        matched_sel = 0
        for sel in step.focus_selectors:
            hits = _match_selector(sel, analysis)
            if hits:
                matched_sel += 1
                focus_res_set.update(hits)

        focus_res = tuple(sorted(focus_res_set))
        focus_atoms = tuple(
            a_idx for r_idx in focus_res for a_idx in analysis.residues[r_idx].atom_indices
        )

        # Pocket neighbors within pocket_radius_angstrom around focus atoms
        pocket_res_set: set[int] = set()
        if focus_atoms and step.pocket_radius_angstrom is not None:
            r2_cut = step.pocket_radius_angstrom * step.pocket_radius_angstrom
            focus_pts = [_atom_coord(a) for a in focus_atoms]
            for res in analysis.residues:
                if res.index in focus_res_set or res.entity_kind == "water":
                    continue
                found = False
                for a_idx in res.atom_indices:
                    ax, ay, az = _atom_coord(a_idx)
                    for fx, fy, fz in focus_pts:
                        dx, dy, dz = ax - fx, ay - fy, az - fz
                        if dx * dx + dy * dy + dz * dz <= r2_cut:
                            pocket_res_set.add(res.index)
                            found = True
                            break
                    if found:
                        break
        pocket_res = tuple(sorted(pocket_res_set))

        # Matching non-covalent contact IDs
        allowed_kinds = set(step.visible_contact_kinds)
        active_region = focus_res_set | pocket_res_set
        contact_ids: list[str] = []
        for c in analysis.contacts:
            if c.kind not in allowed_kinds:
                continue
            if (
                not focus_res_set
                or c.residue_a_index in focus_res_set
                or c.residue_b_index in focus_res_set
                or (
                    pocket_res_set
                    and c.residue_a_index in active_region
                    and c.residue_b_index in active_region
                )
            ):
                contact_ids.append(c.id)

        # Resolve optional QM Zoom target residues
        qm_res_set: set[int] = set()
        if step.qm_zoom_preset is not None:
            for sel in step.qm_zoom_preset.selectors:
                qm_res_set.update(_match_selector(sel, analysis))

        # Camera framing: frame focus atoms (or global camera if no focused selection)
        if focus_atoms:
            cam_pts = [_atom_coord(a) for a in focus_atoms]
            _, _, camera = compute_camera_pose(cam_pts, padding_factor=1.55, min_radius=5.0)
        else:
            camera = analysis.default_camera

        resolved_steps.append(
            ResolvedStoryStep(
                step=step,
                focus_residue_indices=focus_res,
                focus_atom_indices=focus_atoms,
                pocket_residue_indices=pocket_res,
                visible_contact_ids=tuple(contact_ids),
                qm_zoom_residue_indices=tuple(sorted(qm_res_set)),
                camera=camera,
                matched_selector_count=matched_sel,
                total_selector_count=len(step.focus_selectors),
            )
        )

    return ResolvedStory(
        story=story,
        structure_sha256=analysis.structure_sha256,
        resolved_steps=tuple(resolved_steps),
    )
