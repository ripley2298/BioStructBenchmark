"""Red-green-refactor verification tests for the doctrine-review fixes.

Every test here pins behavior introduced (or required) by a fix from the
2026-12-10 doctrine review. Each test is designed to FAIL against the
pre-fix code (git HEAD 2288384) and PASS against the fixed working tree.
Red-proof against pre-fix code is done via a worktree at HEAD:

    git worktree add /tmp/bsb-prefix HEAD
    # copy this file there, then:
    PYTHONPATH=/tmp/bsb-prefix .venv/bin/python -m pytest ...   # expect RED
    # back in the main checkout:                                  # expect GREEN

Run:
    .venv/bin/python -m pytest tests/test_review_fixes_rgr.py -v --no-cov

Review findings covered: F1 (hbond arity), F2 (angle vertex), F3 (zero
decomposition), F4 (secondary-structure stub), F5 (DSSR fabrication),
F6 (correspondence dead tier), F7 (frame label swap), F8 (donor table),
F12 (zero-on-undefined), F14 (RMSD estimators), F15 (insertion codes),
F17 (dead code / substring match / silent method fallback).
"""
import argparse
import json
import math
import warnings
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

try:
    from Bio.PDB.PDBExceptions import PDBConstructionWarning
    warnings.filterwarnings("ignore", category=PDBConstructionWarning)
except ImportError:  # older Biopython
    pass

from Bio.PDB import PDBParser
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from biostructbenchmark.core import alignment as alignment_mod
from biostructbenchmark.core.alignment import (
    ResidueRMSD,
    AlignmentResult,
    align_sequences,
    calculate_residue_rmsd,
    compare_structures,
    create_correspondence_map,
    align_structures_three_frames,
)

try:  # New in the fix; defensive so pre-fix runs fail per-test, not at collection
    from biostructbenchmark.core.alignment import PHOSPHATE_ATOM_NAMES
except ImportError:
    PHOSPHATE_ATOM_NAMES = None
from biostructbenchmark.core.metrics import (
    ErrorComponents,
    calculate_molecule_specific_rmsd,
    decompose_structural_error,
)
from biostructbenchmark.analysis.hbond import (
    HBondAnalyzer,
    HydrogenBond,
)
from biostructbenchmark.analysis.secondary import (
    SecondaryStructure,
    SecondaryStructureAnalyzer,
)
from biostructbenchmark.analysis.dssr import (
    DSSRAnalyzer,
    DSSRParameters,
    generate_dataset_summary_report,
)

DATA_DIR = Path(__file__).parent / "data"
P456_PDB = DATA_DIR / "proteins_pdb" / "p456_02_experimental.pdb"
P456_CIF = DATA_DIR / "proteins_cif" / "p456_02_predicted.cif"


# ----------------------------------------------------------------------
# Structure-construction helpers (no external data files needed)
# ----------------------------------------------------------------------

def make_atom(name, coord, serial=1, bfactor=0.0):
    return Atom(name, np.array(coord, dtype=float), float(bfactor), 1.0, ' ', name, serial)


def make_structure(chain_specs):
    """chain_specs: list of (chain_id, [(resname, resseq, icode, [(atom, coord), ...]), ...])"""
    structure = Structure('test')
    model = Model(0)
    structure.add(model)
    serial = 1
    for chain_id, residue_specs in chain_specs:
        chain = Chain(chain_id)
        model.add(chain)
        for resname, resseq, icode, atoms in residue_specs:
            residue = Residue((' ', resseq, icode), resname, segid=' ')
            for atom_name, coord in atoms:
                residue.add(make_atom(atom_name, coord, serial))
                serial += 1
            chain.add(residue)
    return structure


def make_protein_structure(residue_ids, coord_fn):
    """Backbone-complete ALA chain; coord_fn(resseq, atom_name) -> (x, y, z)."""
    residues = []
    for i, resseq in enumerate(residue_ids):
        atoms = [(name, coord_fn(i, name)) for name in ('N', 'CA', 'C', 'O')]
        residues.append(('ALA', resseq, ' ', atoms))
    return make_structure([('A', residues)])


def rotation_matrix_z_x(deg_z, deg_x):
    rz = math.radians(deg_z)
    rx = math.radians(deg_x)
    Rz = np.array([[math.cos(rz), -math.sin(rz), 0],
                   [math.sin(rz), math.cos(rz), 0],
                   [0, 0, 1]])
    Rx = np.array([[1, 0, 0],
                   [0, math.cos(rx), -math.sin(rx)],
                   [0, math.sin(rx), math.cos(rx)]])
    return Rz @ Rx


def displaced_structure(rng, rotation, translation):
    """obs/pred protein pair where pred = R @ obs + t (exact, noiseless)."""
    coords = {}
    for i in range(4):
        for name in ('N', 'CA', 'C', 'O'):
            coords[(i, name)] = rng.normal(size=3) * 2.0
    obs = make_protein_structure(range(1, 5),
                                 lambda i, name: coords[(i, name)])
    import copy
    pred = copy.deepcopy(obs)
    for atom in pred.get_atoms():
        atom.set_coord(rotation @ atom.get_coord() + translation)
    return obs, pred


# ----------------------------------------------------------------------
# F17 / F15 / F6 / F12 / F3 — alignment.py
# ----------------------------------------------------------------------

class TestAlignmentFixes:

    def test_phosphate_distance_matches_exact_names_not_substring(self):
        """F17: phosphate atoms matched by exact PDB name. A ligand-style
        atom whose name merely CONTAINS 'P' (e.g. ATP's 'PB') must not be
        treated as a DNA backbone phosphate."""
        dna_atoms = [make_atom('PB', (1.0, 0.0, 0.0)),
                     make_atom('OP1', (3.0, 0.0, 0.0))]
        protein_atoms = [make_atom('CA', (0.0, 0.0, 0.0))]
        rr = ResidueRMSD(residue_id='A:1', residue_type='ALA', chain_id='A',
                         position=1, rmsd=0.0, atom_count=1,
                         molecule_type='protein', dna_atoms=dna_atoms)
        dist = rr.min_phosphate_distance(protein_atoms)
        # Nearest REAL phosphate atom (OP1) is at 3.0; 'PB' at 1.0 is a decoy.
        assert dist == pytest.approx(3.0), (
            f"expected 3.0 (OP1), got {dist} — 'PB' was matched as phosphate "
            f"(substring 'P' in name); PHOSPHATE_ATOM_NAMES={PHOSPHATE_ATOM_NAMES}")

    def test_min_phosphate_distance_inf_without_atoms(self):
        """F12 family: undefined stays undefined — inf, never a number."""
        rr = ResidueRMSD(residue_id='A:1', residue_type='ALA', chain_id='A',
                         position=1, rmsd=0.0, atom_count=1,
                         molecule_type='protein', dna_atoms=None)
        assert rr.min_phosphate_distance([make_atom('CA', (0, 0, 0))]) == float('inf')

    def test_find_alignment_segments_removed(self):
        """F17: dead, broken function deleted — not merely unused."""
        assert not hasattr(alignment_mod, 'find_alignment_segments')

    def test_correspondence_map_uses_full_tuple_keys_and_reports_tiers(self):
        """F6/F12/F15: keys and values are (chain, (het, resseq, icode));
        insertion codes preserved; tiers reported per chain."""
        spec = [('ALA', 100, ' ', []), ('GLY', 101, ' ', []), ('ALA', 102, 'A', [])]
        observed = make_structure([('A', spec)])
        predicted = make_structure([('A', spec)])
        corr, tiers = create_correspondence_map(observed, predicted, 'protein',
                                                return_tiers=True)
        assert tiers == {'A': 'direct'}
        key_102a = ('A', (' ', 102, 'A'))
        assert key_102a in corr, f"insertion-code residue missing from map: {list(corr)}"
        assert corr[key_102a] == key_102a
        for k, v in corr.items():
            assert isinstance(k, tuple) and len(k) == 2
            assert isinstance(k[1], tuple) and len(k[1]) == 3
            assert isinstance(v, tuple) and len(v) == 2

    def test_align_sequences_reports_tier(self):
        """F6/F12: matching tier is observable, not implicit."""
        def res(resname, resseq):
            return Residue((' ', resseq, ' '), resname, segid=' ')

        obs = [res('ALA', 1), res('GLY', 2)]
        pred = [res('ALA', 1), res('GLY', 2)]
        pairs, tier = align_sequences(obs, pred, return_tier=True)
        assert tier == 'direct'
        assert len(pairs) == 2

        # Same content but one mismatched type below the 80% direct threshold
        obs2 = [res('ALA', 1), res('GLY', 2), res('VAL', 3)]
        pred2 = [res('ALA', 1), res('GLY', 2), res('SER', 3)]
        pairs2, tier2 = align_sequences(obs2, pred2, return_tier=True)
        assert tier2 == 'sequence'
        assert len(pairs2) == 3

        # Empty input: honest 'none', and the plain form still returns a list
        assert align_sequences([], [], return_tier=True) == ([], 'none')
        assert align_sequences([], []) == []

    def test_compare_structures_rejects_paths_and_unknown_methods(self):
        """F17: no silent fallbacks. Paths-as-structures is a TypeError;
        an unimplemented method is a ValueError."""
        with pytest.raises(TypeError):
            compare_structures('exp.pdb', 'pred.pdb')
        with pytest.raises(TypeError):
            compare_structures(P456_PDB, P456_CIF)

        observed = Structure('t')
        observed.add(Model(0))
        predicted = Structure('t2')
        predicted.add(Model(0))
        with pytest.raises(ValueError):
            compare_structures(observed, predicted, method='sequence')

    def test_three_frames_stores_fitted_transform(self):
        """F3: the superimposition transform is stored as fitted, not as
        identity/zero placeholders, and it actually maps predicted onto
        observed."""
        rng = np.random.default_rng(1234)
        rot = rotation_matrix_z_x(30.0, 20.0)
        tran = np.array([1.5, -2.0, 0.7])
        observed, predicted = displaced_structure(rng, rot, tran)
        import copy
        pred_orig = copy.deepcopy(predicted)

        results = align_structures_three_frames(observed, predicted)
        assert 'protein_centric' in results, f"frames returned: {list(results)}"
        res = results['protein_centric']

        # Not the old identity/zero placeholders:
        assert not np.allclose(res.rotation_matrix, np.eye(3)), \
            "rotation_matrix is identity — placeholder, not fitted transform"
        assert np.linalg.norm(res.translation_vector) > 1e-6, \
            "translation_vector is zero — placeholder, not fitted transform"

        # The stored transform maps original predicted CA onto observed CA.
        # Bio.PDB's convention is RIGHT multiplication: Atom.transform does
        # np.dot(coord, rot) + tran (see Bio/PDB/Atom.py), so the manual
        # application here is coord @ rot + tran, NOT rot @ coord + tran.
        for resseq in range(1, 5):
            rid = (' ', resseq, ' ')
            obs_ca = observed[0]['A'][rid]['CA'].get_coord()
            pred_ca = pred_orig[0]['A'][rid]['CA'].get_coord()
            mapped = pred_ca @ res.rotation_matrix + res.translation_vector
            assert np.allclose(mapped, obs_ca, atol=1e-6), \
                f"transform does not map predicted->observed at residue {resseq}"

        # Noiseless exact fit -> overall RMSD ~ 0
        assert res.overall_rmsd < 1e-6

    def test_residue_rmsd_id_preserves_insertion_code(self):
        """F15: residue identifiers keep the insertion code."""
        obs_res = Residue((' ', 100, 'A'), 'ALA', segid=' ')
        obs_chain = Chain('A')
        obs_chain.add(obs_res)
        obs_res.add(make_atom('N', (0.0, 0.0, 0.0), 1))
        obs_res.add(make_atom('CA', (1.0, 0.0, 0.0), 2))

        pred_res = Residue((' ', 100, 'A'), 'ALA', segid=' ')
        pred_chain = Chain('A')
        pred_chain.add(pred_res)
        pred_res.add(make_atom('N', (0.5, 0.0, 0.0), 3))
        pred_res.add(make_atom('CA', (1.5, 0.0, 0.0), 4))

        rr = calculate_residue_rmsd(obs_res, pred_res)
        assert rr is not None
        assert rr.residue_id == 'A:100A', \
            f"insertion code dropped: got {rr.residue_id!r}, expected 'A:100A'"
        assert rr.rmsd == pytest.approx(0.5)


# ----------------------------------------------------------------------
# F3 / F12 / F14 — metrics.py
# ----------------------------------------------------------------------

def _make_alignment_result(rotation, translation, overall_rmsd):
    return AlignmentResult(
        overall_rmsd=overall_rmsd,
        residue_rmsds=[],
        chain_rmsds=[],
        transformation_matrix=np.eye(4),
        rotation_matrix=rotation,
        translation_vector=translation,
        aligned_atom_count=0,
        reference_frame='test',
        aligned_predicted_structure=None,
        reference_structure=None,
    )


class TestMetricsFixes:

    def test_error_components_has_no_fabricated_orientation_field(self):
        """F3: the 'orientation_error' field (rotation_angle * 0.1 dressed
        up as Angstroms) is gone; rotation is an angle, translation a length."""
        import dataclasses
        fields = {f.name for f in dataclasses.fields(ErrorComponents)}
        assert fields == {'translation_error', 'total_error',
                          'translation_vector', 'rotation_angle'}
        ec = ErrorComponents(translation_error=1.0, total_error=1.0,
                             translation_vector=np.zeros(3), rotation_angle=0.0)
        assert not hasattr(ec, 'orientation_error')

    def test_decompose_reports_real_transform(self):
        """F3: decomposition of a known 90-degree rotation + (3,4,0)
        translation reports 90 degrees and 5 Angstrom."""
        rot = rotation_matrix_z_x(90.0, 0.0)
        ar = _make_alignment_result(rot, np.array([3.0, 4.0, 0.0]), 0.5)
        ec = decompose_structural_error(ar)
        assert ec.translation_error == pytest.approx(5.0)
        assert ec.rotation_angle == pytest.approx(90.0, abs=1e-6)
        assert ec.total_error == pytest.approx(0.5)

    def test_decompose_of_three_frames_output_is_nonzero(self):
        """F3 end-to-end: on a displaced structure the decomposition of the
        fitted transform is non-zero. (Pre-fix, three_frames stored
        identity/zero placeholders, so this was always 0/0.)"""
        rng = np.random.default_rng(99)
        rot = rotation_matrix_z_x(30.0, 0.0)
        tran = np.array([2.0, 0.0, 0.0])
        observed, predicted = displaced_structure(rng, rot, tran)
        results = align_structures_three_frames(observed, predicted)
        ec = decompose_structural_error(results['protein_centric'])
        assert ec.rotation_angle > 1.0, f"rotation_angle {ec.rotation_angle} ~ 0 — placeholders?"
        assert ec.translation_error > 1.0, f"translation_error {ec.translation_error} ~ 0 — placeholders?"

    def test_molecule_specific_rmsd_empty_population_is_none(self):
        """F12: no population -> None, not a fabricated 0.0."""
        protein, dna = calculate_molecule_specific_rmsd([])
        assert protein is None
        assert dna is None

    def test_molecule_specific_rmsd_is_atom_weighted(self):
        """F14: atom-weighted RMSD, not the mean of per-residue RMSDs."""
        r1 = ResidueRMSD(residue_id='A:1', residue_type='ALA', chain_id='A',
                         position=1, rmsd=1.0, atom_count=1,
                         molecule_type='protein')
        r2 = ResidueRMSD(residue_id='A:2', residue_type='ALA', chain_id='A',
                         position=2, rmsd=3.0, atom_count=3,
                         molecule_type='protein')
        protein, dna = calculate_molecule_specific_rmsd([r1, r2])
        expected = math.sqrt((1 * 1.0 + 3 * 9.0) / 4)  # sqrt(7) ~ 2.6458
        assert protein == pytest.approx(expected, abs=1e-9), (
            f"expected atom-weighted {expected:.4f}; mean-of-RMSDs would be 2.0")
        assert dna is None


# ----------------------------------------------------------------------
# F2 / F6 / F8 — hbond.py
# ----------------------------------------------------------------------

def make_bond(donor_atom, acceptor_atom, donor_residue, acceptor_residue,
              distance, donor_type='protein', acceptor_type='dna'):
    return HydrogenBond(
        donor_atom=donor_atom, acceptor_atom=acceptor_atom,
        donor_residue=donor_residue, acceptor_residue=acceptor_residue,
        donor_type=donor_type, acceptor_type=acceptor_type,
        distance=distance,
    )


class TestHBondFixes:

    def test_angle_measured_at_hydrogen_vertex(self):
        """F2: D-H...A angle is measured at H between H->D and H->A
        (linear = 180). Geometry built with a true angle of 150 degrees;
        the pre-fix code computed 180-150 = 30 degrees and rejected the
        bond."""
        analyzer = HBondAnalyzer()  # cutoffs: 3.5 A, 120 deg
        d = make_atom('N', (0.0, 0.0, 0.0))
        h = make_atom('H', (1.0, 0.0, 0.0))
        # H->A unit vector at 150 deg from H->D (-1,0,0): (cos30, sin30, 0)...
        # u . (-1,0,0) = cos(150) = -0.866  ->  u = (0.866, 0.5, 0)
        a = make_atom('O', (1.0 + 2.0 * 0.8660254, 2.0 * 0.5, 0.0))

        is_hbond, distance, angle = analyzer._is_hydrogen_bond_geometry(d, a, h)
        assert is_hbond, "true 150-degree bond rejected (pre-fix vertex bug?)"
        assert angle == pytest.approx(150.0, abs=1.0), \
            f"angle {angle} — expected ~150 (vertex at H)"
        assert distance == pytest.approx(2.908, abs=0.01)

    def test_angle_none_when_no_hydrogen(self):
        """F12 family: distance-only acceptance reports angle None,
        never a fabricated angle."""
        analyzer = HBondAnalyzer()
        d = make_atom('N', (0.0, 0.0, 0.0))
        a = make_atom('O', (2.8, 0.0, 0.0))
        is_hbond, distance, angle = analyzer._is_hydrogen_bond_geometry(d, a)
        assert is_hbond
        assert angle is None
        assert distance == pytest.approx(2.8)

    def test_donor_table_uses_real_pdb_names(self):
        """F8: real donor/hydrogen names; phantoms ('NH3', 'NH', 'SH') and
        the hydroxyl 'H' are gone."""
        analyzer = HBondAnalyzer()
        donors = analyzer.protein_donors
        for phantom in ('NH3', 'NH', 'SH'):
            assert phantom not in donors, f"phantom donor {phantom!r} still present"
        assert donors.get('OG') == ['HG']          # Ser
        assert donors.get('OG1') == ['HG1']        # Thr
        assert donors.get('OH') == ['HH'], f"hydroxyl hydrogen should be HH, got {donors.get('OH')}"
        assert donors.get('SG') == ['HG']          # Cys
        assert 'HD21' in donors.get('ND2', [])     # Asn
        assert 'HE21' in donors.get('NE2', [])     # Gln
        assert donors.get('NE') == ['HE']          # Arg
        assert 'HH11' in donors.get('NH1', [])     # Arg
        assert donors.get('NH2') == ['HH21', 'HH22']  # Arg (no duplicate-key clobber)
        assert len(donors.get('NZ', [])) == 3      # Lys HZ1-3
        assert donors.get('ND1') == ['HD1']        # His
        assert donors.get('NE1') == ['HE1']        # Trp
        assert donors.get('N') == ['H']            # backbone

    def test_rna_u_classified_as_nucleic_acid(self):
        """F15: RNA uracil ('U') is a nucleotide; it must not fall through
        to the protein default in molecule-type classification."""
        analyzer = HBondAnalyzer()
        u_residue = Residue((' ', 1, ' '), 'U', segid=' ')
        assert analyzer._classify_molecule_type(u_residue) == 'dna', \
            "RNA 'U' misclassified — nucleotides must classify as 'dna' (nucleic acid)"
        # Regression pins for the existing sets:
        assert analyzer._classify_molecule_type(Residue((' ', 2, ' '), 'DA', segid=' ')) == 'dna'
        assert analyzer._classify_molecule_type(Residue((' ', 3, ' '), 'ALA', segid=' ')) == 'protein'

    def test_parse_residue_identifier(self):
        """F6: bond residue identifiers parse into correspondence-map key
        form, insertion code preserved."""
        from biostructbenchmark.analysis.hbond import _parse_residue_identifier
        assert _parse_residue_identifier('A:ARG:156') == ('A', (' ', 156, ' '))
        assert _parse_residue_identifier('B:DG:12A') == ('B', (' ', 12, 'A'))
        assert _parse_residue_identifier('garbage') is None
        assert _parse_residue_identifier('A:ALA:') is None

    def test_same_residues_tier_is_tolerance_gated(self):
        """F6: 'same_residues' fuzzy matches respect the tolerance that the
        pre-fix code accepted but never used."""
        analyzer = HBondAnalyzer()
        exp = make_bond('A:SER:4:OG', 'B:DG:15:O6', 'A:SER:4', 'B:DG:15', 2.8)
        near = make_bond('A:SER:4:OG1', 'B:DG:15:O6', 'A:SER:4', 'B:DG:15', 2.9)
        far = make_bond('A:SER:4:OG2', 'B:DG:15:O6', 'A:SER:4', 'B:DG:15', 4.5)

        comparison = analyzer.compare_hydrogen_bonds([exp], [near, far],
                                                     tolerance=0.5)
        assert len(comparison.common_bonds) == 1, \
            "far bond (delta 1.7 A > tolerance 0.5) was matched — tolerance ignored"
        assert comparison.common_bonds[0][1].bond_id == near.bond_id
        tiers = list(comparison.match_tiers.values())
        assert 'same_residues' in tiers, f"tier not recorded: {comparison.match_tiers}"
        assert len(comparison.predicted_only) == 1
        assert comparison.predicted_only[0].bond_id == far.bond_id

    def test_exact_matches_recorded_with_tier(self):
        """F12: every match is labeled; exact matches say so."""
        analyzer = HBondAnalyzer()
        bond = make_bond('A:SER:4:OG', 'B:DG:15:O6', 'A:SER:4', 'B:DG:15', 2.8)
        comparison = analyzer.compare_hydrogen_bonds([bond], [bond])
        assert len(comparison.common_bonds) == 1
        assert comparison.match_tiers[bond.bond_id] == 'exact'

    def test_correspondence_tier_requires_mapped_endpoints_and_same_atoms(self):
        """F6: the strict tier hits when correspondence maps both endpoints
        and atom names agree; it is labeled 'correspondence'."""
        analyzer = HBondAnalyzer()
        exp = make_bond('A:ARG:10:NZ', 'B:DG:5:O6', 'A:ARG:10', 'B:DG:5', 2.8)
        pred = make_bond('A:ARG:12:NZ', 'B:DC:7:O6', 'A:ARG:12', 'B:DC:7', 3.0)
        corr = {
            ('A', (' ', 10, ' ')): ('A', (' ', 12, ' ')),
            ('B', (' ', 5, ' ')): ('B', (' ', 7, ' ')),
        }
        comparison = analyzer.compare_hydrogen_bonds_with_correspondence(
            [exp], [pred], corr, tolerance=0.5)
        assert len(comparison.common_bonds) == 1, \
            "correspondence-mapped bond with identical atoms did not match"
        assert 'correspondence' in comparison.match_tiers.values(), \
            f"tiers: {comparison.match_tiers}"

    def test_fallback_tier_requires_type_and_atom_identity(self):
        """F6: without correspondence, matching requires identical residue
        types AND atom names (pre-fix: any ARG matched any ARG)."""
        analyzer = HBondAnalyzer()
        exp = make_bond('A:ARG:10:NZ', 'B:DG:5:O6', 'A:ARG:10', 'B:DG:5', 2.8)

        # Different residue types (LYS vs ARG, DC vs DG): must NOT match.
        wrong_types = make_bond('A:LYS:3:NZ', 'B:DC:9:O4', 'A:LYS:3', 'B:DC:9', 2.9)
        comparison = analyzer.compare_hydrogen_bonds_with_correspondence(
            [exp], [wrong_types], {}, tolerance=0.5)
        assert len(comparison.common_bonds) == 0, \
            "type-mismatched bond matched without correspondence"
        assert len(comparison.predicted_only) == 1

        # Same types, same atom names, within tolerance: 'type_and_atom'.
        same_types = make_bond('A:ARG:12:NZ', 'B:DG:7:O6', 'A:ARG:12', 'B:DG:7', 3.0)
        comparison2 = analyzer.compare_hydrogen_bonds_with_correspondence(
            [exp], [same_types], {}, tolerance=0.5)
        assert len(comparison2.common_bonds) == 1
        assert 'type_and_atom' in comparison2.match_tiers.values(), \
            f"tiers: {comparison2.match_tiers}"


# ----------------------------------------------------------------------
# F4 — secondary.py
# ----------------------------------------------------------------------

class TestSecondaryFixes:

    def test_dihedral_matches_analytic_ground_truth(self):
        """F4: _dihedral computes a real signed dihedral. Ground truth:
        points on a cylinder around the p1->p2 axis have analytic dihedral
        degrees(beta - alpha). (NOT compared against Bio.PDB's
        calc_dihedral, which returns radians with unreliable sign logic.)"""
        from biostructbenchmark.analysis.secondary import _dihedral
        rng = np.random.default_rng(3)
        worst = 0.0
        for _ in range(200):
            alpha = rng.uniform(-math.pi, math.pi)
            beta = rng.uniform(-math.pi, math.pi)
            p0 = np.array([-0.5, math.cos(alpha), math.sin(alpha)])
            p1 = np.array([0.0, 0.0, 0.0])
            p2 = np.array([1.5, 0.0, 0.0])
            p3 = np.array([2.0, math.cos(beta), math.sin(beta)])
            truth = math.degrees(beta - alpha)
            truth = (truth + 180) % 360 - 180  # wrap to (-180, 180]
            got = _dihedral(p0, p1, p2, p3)
            err = abs(((got - truth + 180) % 360) - 180)
            worst = max(worst, err)
        assert worst < 1e-6, f"worst dihedral error {worst} deg vs analytic truth"

    def test_dihedral_planar_cases(self):
        """cis planar -> 0; trans planar -> +-180."""
        from biostructbenchmark.analysis.secondary import _dihedral
        cis = np.array([[0, 1, 0], [0, 0, 0], [1, 0, 0], [1, 1, 0]], float)
        trans = np.array([[0, 1, 0], [0, 0, 0], [1, 0, 0], [1, -1, 0]], float)
        assert abs(_dihedral(*cis)) < 1e-6
        assert abs(abs(_dihedral(*trans)) - 180.0) < 1e-6

    def test_dihedral_degenerate_axis_is_none(self):
        """F12 family: degenerate geometry -> None (undetermined), not nan."""
        from biostructbenchmark.analysis.secondary import _dihedral
        p = np.array([0.0, 0.0, 0.0])
        assert _dihedral(p, p, p, p) is None

    def test_classify_uses_phi_psi_windows(self):
        """F4: classification from dihedral windows; no dihedral -> '?'."""
        classify = SecondaryStructureAnalyzer._classify  # staticmethod
        assert classify(-60.0, -45.0) == 'H'    # alpha-helix region
        assert classify(-120.0, 135.0) == 'E'   # beta-sheet region
        assert classify(-60.0, 0.0) == 'L'      # neither window
        assert classify(None, None) == '?'
        assert classify(None, -45.0) != 'H'     # psi alone cannot make a helix

    def test_undetermined_excluded_from_accuracy(self):
        """F4: '?' residues are excluded from the accuracy denominator;
        an all-undetermined comparison reports accuracy None (never 0.0
        and never ~100% from '?'=='?' trivial matches)."""
        analyzer = SecondaryStructureAnalyzer()
        obs = [SecondaryStructure('ALA_1', 'A', 1, 'H', 1.0),
               SecondaryStructure('ALA_2', 'A', 2, '?', 0.0)]
        pred = [SecondaryStructure('ALA_1', 'A', 1, 'H', 1.0),
                SecondaryStructure('ALA_2', 'A', 2, '?', 0.0)]
        result = analyzer.compare_structures(obs, pred)
        assert result['accuracy'] == pytest.approx(1.0)
        assert result['undetermined'] == 1, \
            f"'?' counted in population: {result}"

        obs_all_q = [SecondaryStructure('ALA_1', 'A', 1, '?', 0.0)]
        pred_all_q = [SecondaryStructure('ALA_1', 'A', 1, '?', 0.0)]
        result2 = analyzer.compare_structures(obs_all_q, pred_all_q)
        assert result2['accuracy'] is None, \
            f"all-undetermined must be None, got {result2['accuracy']}"

    def test_insertion_codes_distinguish_positions(self):
        """F15: 100 and 100A are different positions in comparisons."""
        analyzer = SecondaryStructureAnalyzer()
        obs = [SecondaryStructure('ALA_100', 'A', 100, 'H', 1.0, icode=' '),
               SecondaryStructure('ALA_100A', 'A', 100, 'E', 1.0, icode='A')]
        pred = [SecondaryStructure('ALA_100', 'A', 100, 'H', 1.0, icode=' '),
                SecondaryStructure('ALA_100A', 'A', 100, 'E', 1.0, icode='A')]
        result = analyzer.compare_structures(obs, pred)
        assert result['accuracy'] == pytest.approx(1.0)
        # Both positions compared (no icode collision merging them):
        assert result['total'] >= 2 or result.get('determined', 2) >= 2, \
            f"icode positions collapsed: {result}"

    def test_real_structure_assigns_helix_or_sheet(self):
        """F4 end-to-end on real data: the pre-fix stub returned 'L' for
        everything; a real crystal structure must show H/E assignments."""
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('p456', str(P456_PDB))
        analyzer = SecondaryStructureAnalyzer()
        assignments = analyzer.analyze_structure(structure)
        assert assignments, "no residues assigned at all"
        labels = {ss.structure_type for ss in assignments}
        assert labels <= {'H', 'E', 'L', '?'}, f"unexpected labels: {labels}"
        assert labels & {'H', 'E'}, \
            f"no helix/sheet assigned in a real structure (labels={labels}) — " \
            f"stub behavior or broken dihedrals?"
        for ss in assignments:
            assert ss.confidence in (0.0, 0.5, 1.0)


# ----------------------------------------------------------------------
# F5 — dssr.py
# ----------------------------------------------------------------------

@pytest.fixture
def dssr_analyzer(monkeypatch):
    """DSSRAnalyzer without the x3dna-dssr binary check (extraction
    functions are pure dict parsing)."""
    monkeypatch.setattr(DSSRAnalyzer, '_verify_dssr_installation',
                        lambda self: None)
    return DSSRAnalyzer()


class TestDSSRFixes:

    def test_parameters_default_to_none(self):
        """F5: unspecified parameters are None, not measured-looking
        defaults."""
        params = DSSRParameters('test', 'Experimental')
        assert params.base_pairs is None
        assert params.helical_twist is None
        assert params.major_groove_width is None
        assert params.minor_groove_width is None
        assert params.stacking_energy is None

    def test_twist_none_without_measured_data(self, dssr_analyzer):
        """F5: no measured twist -> None (pre-fix: 36.0 fallback or
        hash-seeded random jitter)."""
        assert dssr_analyzer._extract_helical_twist({}) is None
        assert dssr_analyzer._extract_helical_twist({'pairs': [{'name': 'WC'}]}) is None

    def test_twist_mean_of_measured_steps(self, dssr_analyzer):
        data = {'helicalSteps': [{'twist': 34.0}, {'twist': 38.0}]}
        assert dssr_analyzer._extract_helical_twist(data) == pytest.approx(36.0)
        data2 = {'pairs': [{'step_twist': 40.0}, {'step_twist': 42.0}]}
        assert dssr_analyzer._extract_helical_twist(data2) == pytest.approx(41.0)

    def test_grooves_none_without_data(self, dssr_analyzer):
        """F5: no measured grooves -> (None, None) (pre-fix: 12.0/5.7
        B-form fallbacks plus random jitter)."""
        assert dssr_analyzer._extract_groove_widths({}) == (None, None)

    def test_grooves_measured(self, dssr_analyzer):
        data = {'grooves': [{'type': 'major', 'width': 13.0},
                            {'type': 'minor', 'width': 6.0}]}
        assert dssr_analyzer._extract_groove_widths(data) == pytest.approx((13.0, 6.0))

    def test_base_pairs_none_without_data(self, dssr_analyzer):
        """F5: no pair data -> None (pre-fix: bare except -> 0)."""
        assert dssr_analyzer._extract_base_pairs({}) is None
        assert dssr_analyzer._extract_base_pairs({'num_pairs': 12}) == 12
        wc = {'pairs': [{'name': 'WC'}, {'name': 'WC'}, {'name': 'stack'}]}
        assert dssr_analyzer._extract_base_pairs(wc) == 2

    def test_stacking_distinguishes_missing_from_absent(self, dssr_analyzer):
        """F5/F12 + round-3: no 'stacks' section -> (None, None); empty
        'stacks' -> (0.0, 'measured', a measured absence); direct energies
        -> (mean, 'measured')."""
        assert dssr_analyzer._extract_stacking_energy({}) == (None, None)
        assert dssr_analyzer._extract_stacking_energy({'stacks': []}) == (0.0, 'measured')
        data = {'stacks': [{'energy': -10.0}, {'energy': -8.0}]}
        value, provenance = dssr_analyzer._extract_stacking_energy(data)
        assert value == pytest.approx(-9.0)
        assert provenance == 'measured'

    def test_stacking_estimates_carry_their_provenance(self, dssr_analyzer):
        """Round-3 residual: an estimate must be nameable in the output.
        Overlap-derived, composition-derived, mixed, and measured+estimate
        means each report what fed them."""
        overlap, prov = dssr_analyzer._extract_stacking_energy(
            {'stacks': [{'overlap_area': 20.0}]})
        assert overlap == pytest.approx(-10.0)
        assert prov == 'overlap-estimate'

        comp, prov = dssr_analyzer._extract_stacking_energy(
            {'stacks': [{'num_nts': 2, 'nts_short': 'GG'}]})
        assert comp == pytest.approx(-12.0)
        assert prov == 'composition-estimate'

        mixed_value, prov = dssr_analyzer._extract_stacking_energy(
            {'stacks': [{'energy': -10.0}, {'overlap_area': 20.0}]})
        assert mixed_value == pytest.approx(-10.0)
        assert prov == 'measured/overlap-estimate'

    def test_stacking_provenance_reaches_the_export(self, dssr_analyzer):
        """The compare DataFrame carries a provenance column beside the
        energy, so an estimate is never indistinguishable from a
        measurement in the CSV."""
        from biostructbenchmark.analysis.dssr import DSSRParameters
        p = DSSRParameters(structure_name='x', structure_type='Experimental',
                           stacking_energy=-9.5,
                           stacking_energy_provenance='composition-estimate')
        row = p.to_dict()
        assert row['StackingEnergyProvenance'] == 'composition-estimate'
        absent = DSSRParameters(structure_name='y',
                                structure_type='Predicted').to_dict()
        assert absent['StackingEnergyProvenance'] == 'none'

    def test_dataset_summary_none_safe(self, tmp_path):
        """F5 end-to-end: a dataset where only base pairs were measured
        must produce a summary without crashing and without grading
        unmeasured parameters."""
        dssr_common = {
            'experimental_twist': None, 'predicted_twist': None,
            'experimental_major_groove': None, 'predicted_major_groove': None,
            'experimental_minor_groove': None, 'predicted_minor_groove': None,
            'experimental_stacking_energy': None, 'predicted_stacking_energy': None,
        }
        batch = [
            {'results': {'dssr': {'experimental_base_pairs': 20,
                                  'predicted_base_pairs': 17,
                                  'flagged_parameters': 1, **dssr_common}}},
            {'results': {'dssr': {'experimental_base_pairs': 22,
                                  'predicted_base_pairs': 21,
                                  'flagged_parameters': 0, **dssr_common}}},
        ]
        summary = generate_dataset_summary_report(batch, tmp_path)
        bp = summary['base_pairs']
        assert bp['n_compared'] == 2
        assert bp['flagged_count'] == 1  # |17-20| = 3 > threshold 2
        tw = summary['helical_twist']
        assert tw['n_compared'] == 0
        assert tw['flagged_percentage'] is None
        assert summary['key_findings']['most_problematic_param'] == 'base_pairs'
        report_file = tmp_path / 'DSSR_Dataset_Summary_Report.txt'
        assert report_file.exists(), "formatted report was not written"
        text = report_file.read_text()
        assert 'N/A' in text or 'NO DATA' in text, \
            "report grades unmeasured parameters without marking them"


# ----------------------------------------------------------------------
# F13 / F12 / F14 / F15 — bfactor.py
# ----------------------------------------------------------------------

from biostructbenchmark.analysis.bfactor import (
    BFactorAnalyzer,
    BFactorComparison,
    BFactorStatistics,
)


def make_bfactor_residue(chain, resseq, icode, bfactors):
    """One ALA residue with N/CA atoms carrying given B-factors.

    bfactors: dict atom_name -> bfactor value.
    """
    residue = Residue((' ', resseq, icode), 'ALA', segid=' ')
    coords = {'N': (0.0, 0.0, 0.0), 'CA': (1.5, 0.0, 0.0)}
    for i, (atom_name, b) in enumerate(bfactors.items()):
        residue.add(make_atom(atom_name, coords[atom_name], serial=i + 1,
                              bfactor=b))
    chain.add(residue)
    return residue


def make_bfactor_structure(specs):
    """specs: list of (chain_id, [(resseq, icode, {atom: bfactor}), ...])"""
    structure = Structure('bf')
    model = Model(0)
    structure.add(model)
    for chain_id, residues in specs:
        chain = Chain(chain_id)
        model.add(chain)
        for resseq, icode, bfactors in residues:
            make_bfactor_residue(chain, resseq, icode, bfactors)
    return structure


class TestBFactorFixes:

    def test_analyze_bfactors_exists_and_runs_on_real_pair(self, tmp_path):
        """F13: the module-level analyze_bfactors symbol both entry points
        import must exist, run, export CSV+JSON, and report population
        counts."""
        from biostructbenchmark.analysis.bfactor import analyze_bfactors
        result = analyze_bfactors(P456_PDB, P456_CIF, tmp_path)
        assert result is not None
        assert result['n_compared'] > 0, \
            f"no common residues extracted: {result}"
        assert result['n_experimental_residues'] > 0
        assert result['n_predicted_residues'] > 0
        assert (tmp_path / 'bfactor_comparison.csv').exists()
        assert (tmp_path / 'bfactor_summary.json').exists()

    def test_run_bfactor_analysis_no_longer_silent_none(self, tmp_path):
        """F13 end-to-end: run_bfactor_analysis must not degrade to a
        silent None via the phantom-import ImportError path."""
        from biostructbenchmark.__main__ import run_bfactor_analysis
        args = argparse.Namespace(quiet=True, verbose=False)
        result = run_bfactor_analysis(P456_PDB, P456_CIF, tmp_path, args)
        assert result is not None, \
            "run_bfactor_analysis returned None — phantom import swallowed?"

    def test_analyze_bfactors_raises_on_unloadable_structure(self, tmp_path):
        """F12 family: a load failure must not masquerade as an empty
        comparison."""
        from biostructbenchmark.analysis.bfactor import analyze_bfactors
        with pytest.raises(ValueError):
            analyze_bfactors(tmp_path / 'missing.pdb', P456_CIF, tmp_path)

    def test_empty_comparison_statistics_are_none_not_zeros(self):
        """F12: empty population -> None statistics, never fabricated 0s."""
        analyzer = BFactorAnalyzer()
        stats = analyzer.calculate_statistics([])
        assert stats.n_compared == 0
        for name in ('mean_experimental', 'mean_predicted', 'correlation',
                     'rmsd', 'mean_abs_difference_high_confidence',
                     'mean_abs_difference_low_confidence'):
            assert getattr(stats, name) is None, f"{name} fabricated for empty population"

    def test_accuracy_fields_renamed_to_difference_semantics(self):
        """F14: 'accuracy' of B-factor(Å²) vs pLDDT(0-100) differences is a
        mislabel — the fields report mean absolute difference instead."""
        import dataclasses
        fields = {f.name for f in dataclasses.fields(BFactorStatistics)}
        assert 'high_confidence_accuracy' not in fields
        assert 'low_confidence_accuracy' not in fields
        assert 'mean_abs_difference_high_confidence' in fields
        assert 'mean_abs_difference_low_confidence' in fields
        doc = (BFactorStatistics.__doc__ or '') + \
              (BFactorComparison.__doc__ or '')
        assert 'incommensurable' in doc.lower() or 'scale' in doc.lower(), \
            "scale-incommensurability not documented"

    def test_zero_variance_correlation_is_none(self):
        """F14: constant B-factors -> zero variance -> correlation None,
        not nan from an unguarded division."""
        analyzer = BFactorAnalyzer()
        comps = [
            BFactorComparison(residue_id=f'A:{i}', chain_id='A', position=i,
                              experimental_bfactor=25.0,
                              predicted_confidence=float(50 + i),
                              difference=25.0 + i,
                              normalized_bfactor=None)
            for i in range(1, 6)
        ]
        stats = analyzer.calculate_statistics(comps)
        assert stats.correlation is None, f"correlation {stats.correlation} — expected None for zero variance"
        assert stats.mean_experimental == pytest.approx(25.0)
        assert stats.rmsd is not None and not np.isnan(stats.rmsd)

    def test_insertion_code_residues_not_collapsed(self):
        """F15: 100 and 100A are distinct residues; keys must not collide
        and int('100A') must never be attempted."""
        analyzer = BFactorAnalyzer()
        obs = make_bfactor_structure([('A', [
            (100, ' ', {'N': 20.0, 'CA': 30.0}),
            (100, 'A', {'N': 40.0, 'CA': 50.0}),
        ])])
        pred = make_bfactor_structure([('A', [
            (100, ' ', {'N': 60.0, 'CA': 70.0}),
            (100, 'A', {'N': 80.0, 'CA': 90.0}),
        ])])
        comparisons = analyzer.analyze_structures(obs, pred)
        ids = {c.residue_id for c in comparisons}
        assert len(comparisons) == 2, f"icode residues collapsed: {ids}"
        assert ids == {'A:100', 'A:100A'}

    def test_normalized_bfactor_computed_when_defined(self):
        """F12/F3 family: normalized_bfactor is a real z-score of the
        experimental B-factors, or None when undefined — never a planted 0.0."""
        analyzer = BFactorAnalyzer()
        obs = make_bfactor_structure([('A', [
            (1, ' ', {'N': 10.0, 'CA': 10.0}),
            (2, ' ', {'N': 30.0, 'CA': 30.0}),
            (3, ' ', {'N': 50.0, 'CA': 50.0}),
        ])])
        pred = make_bfactor_structure([('A', [
            (1, ' ', {'N': 90.0, 'CA': 90.0}),
            (2, ' ', {'N': 80.0, 'CA': 80.0}),
            (3, ' ', {'N': 70.0, 'CA': 70.0}),
        ])])
        comparisons = analyzer.analyze_structures(obs, pred)
        norms = [c.normalized_bfactor for c in comparisons]
        assert all(n is not None for n in norms), "z-scores not computed"
        # z-scores of [10, 30, 50] are [-1.2247, 0, 1.2247]
        assert norms[0] == pytest.approx(-1.2247, abs=1e-3)
        assert norms[1] == pytest.approx(0.0)
        assert norms[2] == pytest.approx(1.2247, abs=1e-3)

    def test_normalized_bfactor_none_when_undefined(self):
        """Constant experimental B-factors: z-score undefined -> None."""
        analyzer = BFactorAnalyzer()
        obs = make_bfactor_structure([('A', [
            (1, ' ', {'N': 25.0, 'CA': 25.0}),
            (2, ' ', {'N': 25.0, 'CA': 25.0}),
        ])])
        pred = make_bfactor_structure([('A', [
            (1, ' ', {'N': 90.0, 'CA': 90.0}),
            (2, ' ', {'N': 70.0, 'CA': 70.0}),
        ])])
        comparisons = analyzer.analyze_structures(obs, pred)
        assert all(c.normalized_bfactor is None for c in comparisons)


# ----------------------------------------------------------------------
# F15 — core/io.py
# ----------------------------------------------------------------------

import biostructbenchmark.core.io as io_mod


class TestIOFixes:

    MINIMAL_PDB = (
        "ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00 20.00           N\n"
        "ATOM      2  CA  ALA A   1       2.000   3.000   4.000  1.00 21.00           C\n"
        "ATOM      3  C   ALA A   1       3.000   4.000   5.000  1.00 22.00           C\n"
        "ATOM      4  O   ALA A   1       4.000   5.000   6.000  1.00 23.00           O\n"
        "END\n"
    )

    def _write_minimal_pdb(self, tmp_path, name='min.pdb'):
        p = tmp_path / name
        p.write_text(self.MINIMAL_PDB)
        return p

    def test_get_structure_parses_exactly_once(self, tmp_path, monkeypatch):
        """F15: single parse. Pre-fix, get_structure validated by parsing
        the whole file, then parsed it a second time."""
        from Bio.PDB import PDBParser
        calls = []
        orig = PDBParser.get_structure

        def counting_get_structure(self, sid, file):
            calls.append(sid)
            return orig(self, sid, file)

        monkeypatch.setattr(PDBParser, 'get_structure', counting_get_structure)
        pdb = self._write_minimal_pdb(tmp_path)
        structure = io_mod.get_structure(pdb)
        assert structure is not None
        assert len(calls) == 1, \
            f"parsed {len(calls)} times — validate-then-load double parse?"

    def test_ent_extension_supported(self, tmp_path):
        """F15: .ent (PDB format) is a supported extension."""
        ent = self._write_minimal_pdb(tmp_path, 'min.ent')
        structure = io_mod.get_structure(ent)
        assert structure is not None, ".ent files must load via PDBParser"
        assert len(list(structure.get_atoms())) == 4

    def test_gzip_pdb_supported(self, tmp_path):
        """F15: gzip-compressed PDB loads transparently."""
        import gzip
        pdb = self._write_minimal_pdb(tmp_path)
        gz = tmp_path / 'min.pdb.gz'
        with open(pdb, 'rb') as fin, gzip.open(gz, 'wb') as fout:
            fout.write(fin.read())
        structure = io_mod.get_structure(gz)
        assert structure is not None, "gzipped PDB did not load"
        assert len(list(structure.get_atoms())) == 4

    def test_gzip_cif_supported(self, tmp_path):
        """F15: gzip-compressed mmCIF loads transparently."""
        import gzip
        src = DATA_DIR / 'proteins_cif' / '1bom.cif'
        gz = tmp_path / '1bom.cif.gz'
        with open(src, 'rb') as fin, gzip.open(gz, 'wb') as fout:
            fout.write(fin.read())
        structure = io_mod.get_structure(gz)
        assert structure is not None, "gzipped CIF did not load"
        assert len(list(structure.get_atoms())) > 0

    def test_errors_go_to_stderr_not_stdout(self, tmp_path, capsys):
        """F15: failure explanations go to stderr; stdout stays clean for
        data-piping consumers."""
        result = io_mod.get_structure(tmp_path / 'missing.pdb')
        captured = capsys.readouterr()
        assert result is None
        assert 'Error' not in captured.out, \
            f"errors leaked to stdout: {captured.out!r}"
        assert 'Error' in captured.err

    def test_binary_cif_gets_clear_message(self, tmp_path, capsys):
        """F15: binary data in a .cif file gets a message that says so,
        not a cryptic parser exception."""
        bad = tmp_path / 'binary.cif'
        bad.write_bytes(bytes(range(256)) * 4)
        result = io_mod.get_structure(bad)
        captured = capsys.readouterr()
        assert result is None
        assert 'binary' in captured.err.lower(), \
            f"message should identify binary input: {captured.err!r}"

    def test_parser_cache_shared_by_kind(self):
        """F15: parser cache keyed by parser kind — .pdb and .ent share
        one PDBParser instance (the old suffix-keyed cache could not
        serve .ent at all)."""
        from Bio.PDB import PDBParser
        io_mod._parsers.clear()
        try:
            p1 = io_mod.file_parser(Path('a.pdb'))
            p2 = io_mod.file_parser(Path('b.ent'))
            assert p1 is not None and p2 is not None
            assert p1 is p2, ".pdb and .ent should share one cached PDBParser"
            assert isinstance(p1, PDBParser)
            assert len(io_mod._parsers) == 1
        finally:
            io_mod._parsers.clear()

    def test_validate_file_bool_api_preserved(self, tmp_path, capsys):
        """Regression pin: validate_file keeps its bool contract for
        valid, missing and unknown-type files."""
        good = self._write_minimal_pdb(tmp_path)
        assert io_mod.validate_file(good) is True
        assert io_mod.validate_file(tmp_path / 'missing.pdb') is False
        txt = tmp_path / 'x.txt'
        txt.write_text('hello')
        assert io_mod.validate_file(txt) is False


# ----------------------------------------------------------------------
# F16 / F18 — cli.py
# ----------------------------------------------------------------------

class TestCLIFixes:

    def test_get_version_matches_package_metadata(self):
        """F18: the reported version equals the installed package version —
        no independent fabrication."""
        from importlib.metadata import version as meta_version
        from biostructbenchmark.cli import get_version
        import biostructbenchmark
        v = get_version()
        assert v == biostructbenchmark.__version__
        assert v == meta_version('biostructbenchmark')

    def test_no_fabricated_version_fallback(self):
        """F18: the hardcoded '0.1.0' default is gone — an unverifiable
        version must not be reported as a plausible-looking one."""
        import inspect
        from biostructbenchmark import cli
        src = inspect.getsource(cli.get_version)
        assert '0.1.0' not in src

    def test_parallel_flag_warns_when_explicitly_set(self, tmp_path, monkeypatch, capsys):
        """F16: --parallel is accepted but batch processing is sequential;
        warn instead of silently ignoring an explicit request."""
        import sys
        from biostructbenchmark import cli
        monkeypatch.setattr(sys, 'argv', [
            'biostructbenchmark', '-e', str(P456_PDB), '-p', str(P456_CIF),
            '--parallel', '8', '--output', str(tmp_path / 'out')])
        cli.arg_parser()
        err = capsys.readouterr().err
        assert 'parallel' in err.lower(), \
            f"no warning about ignored --parallel: {err!r}"

    def test_parallel_silent_by_default(self, tmp_path, monkeypatch, capsys):
        """Without --parallel there is nothing to warn about."""
        import sys
        from biostructbenchmark import cli
        monkeypatch.setattr(sys, 'argv', [
            'biostructbenchmark', '-e', str(P456_PDB), '-p', str(P456_CIF),
            '--output', str(tmp_path / 'out')])
        cli.arg_parser()
        err = capsys.readouterr().err
        assert 'parallel' not in err.lower()

    def test_cli_main_delegates_to_console_entry(self, tmp_path, monkeypatch):
        """F16: legacy cli.main() delegates to the maintained __main__.main
        instead of carrying a divergent broken copy (phantom
        perform_multi_frame_alignment import; Paths passed to
        compare_structures)."""
        import sys
        from biostructbenchmark import cli
        import biostructbenchmark.__main__ as console_mod
        called = []
        monkeypatch.setattr(console_mod, 'main',
                            lambda: called.append(True) or 0)
        monkeypatch.setattr(sys, 'argv', [
            'biostructbenchmark', '-e', str(P456_PDB), '-p', str(P456_CIF),
            '--output', str(tmp_path / 'out')])
        result = cli.main()
        assert called, "cli.main() did not delegate to __main__.main"
        assert result == 0


# ----------------------------------------------------------------------
# F1 / F7 / batch-report — __main__.py
# ----------------------------------------------------------------------

class TestMainFixes:

    def test_multi_frame_result_maps_frames_correctly(self):
        """F7: 'protein_centric' (protein CA superposed) measures DNA
        positioning; 'dna_centric' measures standalone DNA structure.
        These were swapped pre-fix."""
        from biostructbenchmark.__main__ import MultiFrameResult
        sentinel = {'global': 'G', 'protein_centric': 'P', 'dna_centric': 'D'}
        result = MultiFrameResult(sentinel)
        assert result.full_structure == 'G'
        assert result.dna_to_protein == 'P', \
            "dna_to_protein must come from the protein_centric frame"
        assert result.dna_to_dna == 'D', \
            "dna_to_dna must come from the dna_centric frame"

    def test_multi_frame_summary_keys(self):
        """F7: summary keys follow the corrected mapping."""
        from biostructbenchmark.__main__ import MultiFrameResult
        frames = {
            'global': SimpleNamespace(overall_rmsd=1.0, aligned_atom_count=10,
                                      residue_rmsds=[1, 2]),
            'protein_centric': SimpleNamespace(overall_rmsd=2.0,
                                               aligned_atom_count=10,
                                               residue_rmsds=[1]),
            'dna_centric': SimpleNamespace(overall_rmsd=3.0,
                                           aligned_atom_count=10,
                                           residue_rmsds=[1]),
        }
        summary = MultiFrameResult(frames).get_summary()
        assert summary['global_rmsd'] == 1.0
        assert summary['dna_positioning_rmsd'] == 2.0   # protein_centric frame
        assert summary['dna_structure_rmsd'] == 3.0     # dna_centric frame

    def test_json_safe_strips_private_keys(self):
        """Batch-report serialization: Structure-bearing '_'-prefixed keys
        are stripped recursively so json.dump cannot crash the report."""
        from biostructbenchmark.__main__ import _json_safe
        payload = {'a': 1, '_raw': object(),
                   'nested': {'_x': 2, 'y': [1, {'_z': 3, 'keep': 'v'}]}}
        cleaned = _json_safe(payload)
        assert cleaned == {'a': 1, 'nested': {'y': [1, {'keep': 'v'}]}}

    def test_hbond_analysis_completes_on_real_pair(self, tmp_path):
        """F1 end-to-end: the hbond analysis runs to completion on the real
        p456_02 pair (protein-DNA experimental vs protein-only predicted).
        Pre-fix this died on argument-count mismatches (TypeError)."""
        from biostructbenchmark.__main__ import run_hydrogen_bond_analysis
        args = argparse.Namespace(quiet=True, verbose=False)
        result = run_hydrogen_bond_analysis(P456_PDB, P456_CIF, tmp_path, args)
        assert result is not None, "hbond analysis returned None on a valid pair"
        assert any(tmp_path.iterdir()), "no output files written"

class TestMultiFrameDesignNote:
    """Cat's design direction (2026-12-10) must be recorded in the repo:
    multi-frame will be curtailed; for protein-ligand (protein-DNA) complex
    accuracy the rational approach is align-to-protein — hold the protein
    stationary and measure how far the ligand/DNA is from reality; the other
    alignment methods may remain but as explicitly user-called options, not
    defaults. Recorded as direction only — behavior is NOT changed this session."""

    def test_three_frames_docstring_records_design_note(self):
        from biostructbenchmark.core.alignment import align_structures_three_frames
        doc = align_structures_three_frames.__doc__ or ""
        assert "2026-12-10" in doc, "dated design note missing from docstring"
        low = doc.lower()
        assert "curtail" in low, "docstring must record that multi-frame will be curtailed"
        assert "align-to-protein" in low, "docstring must record the align-to-protein direction"

    def test_readme_records_design_note(self):
        readme = (Path(__file__).resolve().parents[1] / "README.md").read_text()
        assert "2026-12-10" in readme, "dated design note missing from README"
        assert "curtail" in readme.lower(), "README must record the curtailment direction"


class TestCriticalInteractionExport:
    """F18: truthiness checks turned genuine 0.0 distances into 'N/A'.
    Only None means missing; 0.0 is a measured value."""

    def _verification(self):
        return {
            'total_critical_interactions': 1,
            'experimental_dna_binding_residues': 1,
            'non_dna_binding_residues': 0,
            'conserved_interactions': 1,
            'missing_interactions': 0,
            'conservation_rate_all_residues': 1.0,
            'conservation_rate_dna_binders': 1.0,
            'meets_requirement': True,
        }

    def test_zero_distance_exports_as_zero_not_na(self, tmp_path):
        from biostructbenchmark.analysis.hbond import HBondAnalyzer, CriticalInteraction
        ci = CriticalInteraction(
            residue_name='ARG', residue_id='A:ARG:156',
            interaction_type='Arg_NH1_to_phosphate',
            experimental_distance=0.0, predicted_distance=0.0,
            distance_error=0.0,
            found_in_experimental=True, found_in_predicted=True,
        )
        out = tmp_path / 'critical.csv'
        HBondAnalyzer()._export_critical_interactions([ci], self._verification(), out)
        text = out.read_text()
        data_row = [ln for ln in text.splitlines() if ln.startswith('A:ARG:156')]
        assert data_row, "interaction row missing from export"
        assert 'N/A' not in data_row[0], (
            f"genuine 0.0 distances exported as N/A (truthiness bug): {data_row[0]}")
        assert '0.000' in data_row[0]

    def test_none_distance_still_exports_as_na(self, tmp_path):
        """Regression pin: None (genuinely missing) must remain 'N/A'."""
        from biostructbenchmark.analysis.hbond import HBondAnalyzer, CriticalInteraction
        ci = CriticalInteraction(
            residue_name='LYS', residue_id='B:LYS:42',
            interaction_type='Lys_NZ_to_phosphate',
            found_in_experimental=False, found_in_predicted=False,
        )
        out = tmp_path / 'critical2.csv'
        HBondAnalyzer()._export_critical_interactions([ci], self._verification(), out)
        data_row = [ln for ln in out.read_text().splitlines() if ln.startswith('B:LYS:42')]
        assert data_row and 'N/A' in data_row[0]


# ----------------------------------------------------------------------
# Residuals 2026-12-11 — tier labels must reach the outputs (F6/F12)
# ----------------------------------------------------------------------

class TestTierExport:

    def _comparison(self, analyzer):
        exp = make_bond('A:ARG:10:NZ', 'B:DG:5:O6', 'A:ARG:10', 'B:DG:5', 2.8)
        loose = make_bond('A:ARG:12:NZ', 'B:DG:7:O6', 'A:ARG:12', 'B:DG:7', 3.0)
        return analyzer.compare_hydrogen_bonds_with_correspondence(
            [exp], [loose], {}, tolerance=0.5)

    def test_details_csv_carries_match_tier(self, tmp_path):
        """Every 'common' row of the details CSV names the tier that made
        the match; the docstring claimed this and the code did not do it."""
        analyzer = HBondAnalyzer()
        comparison = self._comparison(analyzer)
        out = tmp_path / 'hbond_details.csv'
        analyzer._export_hbond_details(comparison, out)
        text = out.read_text()
        header = text.splitlines()[0]
        assert 'match_tier' in header, f"tier column missing: {header}"
        rows = [ln for ln in text.splitlines()[1:] if 'common' in ln]
        assert rows, "no common-bond rows exported"
        for row in rows:
            assert any(t in row for t in ('correspondence',
                                          'type_and_atom',
                                          'same_residues', 'exact')), \
                f"common row without a tier: {row}"
        assert any('type_and_atom' in ln for ln in rows), (
            "the loose-tier bond matched on identity, its row must say so")

    def test_unlabeled_common_bond_is_refused(self, tmp_path):
        """A (exp, pred) pair in common_bonds without a tier is a code
        bug, not silent output: export refuses."""
        analyzer = HBondAnalyzer()
        comparison = self._comparison(analyzer)
        # Plant an unlabeled pair as an honest bug would
        exp = make_bond('A:SER:4:OG', 'B:DG:15:O6', 'A:SER:4', 'B:DG:15', 2.8)
        pred = make_bond('A:SER:4:OG', 'B:DG:15:O6', 'A:SER:4', 'B:DG:15', 2.9)
        comparison.common_bonds.append((exp, pred))
        with pytest.raises(ValueError, match="match_tier"):
            analyzer._export_hbond_details(comparison, tmp_path / 'x.csv')

    def test_chain_csv_carries_correspondence_tier(self, tmp_path):
        """The per-chain CSV names how each chain's correspondence was
        established, from the result's tiers."""
        from biostructbenchmark.core.alignment import (
            ChainRMSD, AlignmentResult, export_comprehensive_alignment_report)
        chains = [ChainRMSD('A', 1.0, 10, 12, 'protein', 'direct'),
                  ChainRMSD('B', 2.0, 20, 24, 'dna', None)]
        result = AlignmentResult(
            overall_rmsd=1.5,
            residue_rmsds=[],
            chain_rmsds=chains,
            transformation_matrix=np.eye(4),
            rotation_matrix=np.eye(3),
            translation_vector=np.zeros(3),
            aligned_atom_count=30,
            reference_frame='global_alignment',
            aligned_predicted_structure=None,
            reference_structure=None,
            correspondence_tiers={'A': 'direct'})
        out = tmp_path / 'report'
        export_comprehensive_alignment_report(result, out, 'test')
        text = (out / 'test_per_chain_rmsd.csv').read_text()
        assert 'correspondence_tier' in text, "tier column missing from chain CSV"
        rows = {ln.split(',')[0]: ln for ln in text.splitlines()[1:]}
        assert 'direct' in rows['A'], f"chain A tier label missing: {rows['A']}"
        assert 'none' in rows['B'], (
            f"chain B without a correspondence must export 'none', not "
            f"an empty field: {rows['B']}")


class TestUndefinedPopulations:
    """Residuals 2026-12-11 (F12 class): an empty or single-point
    population is undefined, never 0.0."""

    def test_hbond_statistics_none_on_empty(self):
        """No experimental or predicted bonds: every rate is None, not a
        fabricated 0.0 that reads as 'nothing conserved'/'mean bias zero'."""
        from biostructbenchmark.analysis.hbond import HBondAnalyzer
        analyzer = HBondAnalyzer()
        comparison = analyzer.compare_hydrogen_bonds([], [])
        stats = analyzer.calculate_statistics(comparison)
        assert stats.mean_distance_difference is None, \
            "empty common population must be None, not 0.0"
        # An experimental population, no predicted bonds: accuracy is
        # undefined while conservation (0/0 of nothing) is too.
        exp = make_bond('A:SER:4:OG', 'B:DG:15:O6', 'A:SER:4', 'B:DG:15', 2.8)
        comparison2 = analyzer.compare_hydrogen_bonds([exp], [])
        stats2 = analyzer.calculate_statistics(comparison2)
        assert stats2.prediction_accuracy is None, \
            "empty predicted population: accuracy undefined, not 0.0"
        assert stats2.conservation_rate == pytest.approx(0.0), \
            "0 conserved of 1 experimental bond is a measured zero, not None"

    def test_mutation_neighbors_none_when_absent(self):
        """A mutation whose ±2 neighbors have no RMSD carries neighbor_rmsd
        None — the pre-fix 0.0 read as a perfect neighborhood. Unscored
        mutations stay None on every field."""
        from biostructbenchmark.analysis.mutations import (
            MutationAnalyzer, Mutation)
        from biostructbenchmark.core.alignment import ResidueRMSD
        analyzer = MutationAnalyzer()
        mut = Mutation(chain_id='A', position=100, wild_type='ARG',
                       mutant='ALA', local_rmsd=1.0, neighbor_rmsd=None,
                       impact_score=None, mutation_type='conservative')
        # The RMSD map only knows position 100; ±2 are unmapped
        rmsds = [ResidueRMSD('A:100', 'ARG', 'A', 100, 1.0, 5, 'protein')]
        summary = analyzer.analyze_mutation_impact([mut], rmsds)
        assert mut.neighbor_rmsd is None, \
            "unmapped neighbors must leave neighbor_rmsd None, not 0.0"
        assert summary['avg_impact'] == pytest.approx(1.0)

    def test_mutation_impact_none_on_empty_population(self):
        from biostructbenchmark.analysis.mutations import MutationAnalyzer
        summary = MutationAnalyzer().analyze_mutation_impact([], [])
        assert summary['avg_impact'] is None and summary.get('max_impact') is None, \
            f"empty impact population read as numbers: {summary}"

    def test_dssr_single_point_std_is_none(self):
        """A one-point population has no std; the pre-fix 0.0 read as 'no
        spread measured'."""
        from biostructbenchmark.analysis.dssr import DSSRAnalyzer, DSSRParameters
        # Build without the constructor: it probes the x3dna-dssr
        # executable, which is not part of this test's contract. The
        # statistics function touches no external tool.
        analyzer = DSSRAnalyzer.__new__(DSSRAnalyzer)
        analyzer.dssr_command = 'unused-for-this-function'
        exp = DSSRParameters(structure_name='e', structure_type='Experimental',
                             base_pairs=12, helical_twist=36.2,
                             major_groove_width=16.0, minor_groove_width=12.0,
                             stacking_energy=-9.0)
        pred = DSSRParameters(structure_name='p', structure_type='Predicted',
                              base_pairs=12, helical_twist=36.4,
                              major_groove_width=16.2, minor_groove_width=12.1,
                              stacking_energy=-9.1)
        df = pd.DataFrame([exp.to_dict(), pred.to_dict()])
        stats = analyzer._calculate_summary_statistics(df)
        # one value per column per side: std is undefined for both
        twist = stats['Twist(°)']
        assert twist['experimental_std'] is None and twist['predicted_std'] is None, \
            f"single-point stds present as numbers: {twist}"

    def test_pca_refuses_missing_feature(self):
        """Zero-filling a missing feature planted a fake measurement into a
        PCA row; the input is refused by name instead."""
        from biostructbenchmark.analysis.pca import PCAAnalyzer
        from biostructbenchmark.core.alignment import ResidueRMSD

        def make(units):
            return [ResidueRMSD(f'A:{i}', 'ALA', 'A', i, 1.0 + 0.1 * i, 5,
                                'protein')
                    for i in range(1, units + 1)]

        analyzer = PCAAnalyzer()
        for sid in ('s1', 's2', 's3'):
            analyzer.add_structure_comparison(sid, make(4))
        analyzer.add_structure_comparison('s4', make(4))
        # s4 is missing a feature the others report
        analyzer.structure_data['s4']['features'].pop('skewness')
        with pytest.raises(ValueError, match="missing features .*skewness"):
            analyzer.perform_structure_pca()


class TestQualityScaleSingleSource:
    """Residuals 2026-12-11 (F18): three unlabeled quality scales
    (README 2/3.5/5 vs positioning 3/5/8 vs accuracy 2/3/4.5). Two named
    constants are now the only definition, and the CLI interpreters and
    the production-output script read them."""

    def test_interpreters_use_the_named_constants(self):
        from biostructbenchmark import cli
        for interp, scale in ((cli.interpret_dna_positioning,
                               cli.RMSD_SCALE_POSITIONING),
                              (cli.interpret_dna_accuracy,
                               cli.RMSD_SCALE_ACCURACY)):
            good, moderate, poor = scale
            label = interp(good - 0.01)
            assert label.startswith('Excellent'), (interp, scale, label)
            label = interp(moderate - 0.01)
            assert label.startswith(('Good', 'Moderate')), (scale, label)
            assert interp(poor - 0.01).startswith(('Good', 'Moderate'))

    def test_production_script_bands_come_from_the_constants(self):
        """The production-output bands are derived from
        RMSD_SCALE_ACCURACY, so a drift between the two is a test failure
        instead of a third scale."""
        import production_output_tests as pot
        from biostructbenchmark.cli import RMSD_SCALE_ACCURACY
        bounds = [b for b, _ in pot.RMSD_QUALITY_BANDS]
        assert bounds == list(RMSD_SCALE_ACCURACY), \
            f"production bands {bounds} diverged from the named scale"


def _summary_row_for(rmsd, backbone_rmsd, tmp_path):
    """Run create_residue_analysis over one synthetic record (its plots
    go to tmp_path; only the summary CSV here is of interest)."""
    from types import SimpleNamespace
    from biostructbenchmark.visualization.residue_plots import \
        create_residue_analysis
    rec = SimpleNamespace(residue_id='A:1', chain_id='A', position=1,
                          rmsd=rmsd, backbone_rmsd=backbone_rmsd,
                          molecule_type='protein', residue_type='ALA')
    create_residue_analysis([rec], tmp_path)
    return (tmp_path / 'residue_summary.csv').read_text().splitlines()[1]


class TestGenuineZeroIsZero:
    """Residuals 2026-12-11 (F18 class, last site): a genuine 0.0 RMSD
    exports as 0.000, not 'N/A' — only None means undefined."""

    def test_backbone_zero_exports_as_zero(self, tmp_path):
        row = _summary_row_for(rmsd=1.2, backbone_rmsd=0.0, tmp_path=tmp_path)
        assert '0.000' in row, f"genuine 0.0 backbone RMSD printed as N/A: {row}"
        assert 'N/A' not in row

    def test_backbone_none_exports_as_na(self, tmp_path):
        row = _summary_row_for(rmsd=1.2, backbone_rmsd=None, tmp_path=tmp_path)
        assert 'N/A' in row


class TestAnalysisFailureLedger:
    """Round-3 item 2: a requested analysis that fails is named in the
    pair's results, accounted in the final summary, and persisted in the
    batch report — never absorbed silently into a 'Processed' pair."""

    def test_run_analyses_ledgers_requested_failures(self, tmp_path):
        """Two requested analyses over paths that cannot load: both are
        recorded as failures; both carry full provenance keys."""
        import argparse
        from unittest.mock import patch
        from io import StringIO
        from types import SimpleNamespace
        from biostructbenchmark.__main__ import run_analyses
        args = SimpleNamespace(verbose=False, quiet=True)
        flags = {'rmsd': False, 'multi_frame': False, 'curves': False,
                 'bfactor': True, 'consensus': False, 'mutations': False,
                 'hbond': True, 'dssr': False, 'visualize': False}
        with patch('sys.stdout', new_callable=StringIO):
            results = run_analyses(
                Path('/nonexistent/pair_exp.pdb'),
                Path('/nonexistent/pair_pred.pdb'), tmp_path, flags, args)
        assert results['analyses_requested'] == ['bfactor', 'hbond']
        assert sorted(results['analysis_failures']) == ['bfactor', 'hbond']

    def test_full_pair_failure_accounted_not_absorbed(self, tmp_path):
        """The batch report reads the ledger: a pair whose every requested
        analysis failed shows up per-analysis, not as a clean success."""
        from biostructbenchmark.__main__ import generate_batch_report
        all_results = [{'pair': 'p1', 'results': {
            'analyses_requested': ['hbond'],
            'analysis_failures': ['hbond'],
            'hbond': None}}]
        generate_batch_report(all_results, [], tmp_path)
        report = json.loads((tmp_path / 'batch_analysis_report.json').read_text())
        ledger = report['summary']['analysis_failures']['hbond']
        assert ledger == {'failed_pairs': 1, 'requested_pairs': 1}, \
            f"batch report does not account the failed analysis: {ledger}"
