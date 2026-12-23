"""The slab cut and its description; the wrong results reported for 0.10.4."""

import math
import os
import sys
from collections import Counter
from dataclasses import replace

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from slab_builder import cell_model as cm  # noqa: E402
from slab_builder import slab as sl  # noqa: E402

ZNO_CIF = """
data_ZnO
_cell_length_a 3.2495
_cell_length_b 3.2495
_cell_length_c 5.2069
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
_symmetry_space_group_name_H-M 'P 63 m c'
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
-y,x-y,z
-x+y,-x,z
-x,-y,z+1/2
y,-x+y,z+1/2
x-y,x,z+1/2
-y,-x,z
-x+y,y,z
x,x-y,z
y,x,z+1/2
x-y,-y,z+1/2
-x,-x+y,z+1/2
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Zn1 Zn 0.33333 0.66667 0
O1 O 0.33333 0.66667 0.3819
"""

NACL = [("Na", f) for f in ((0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0))]
NACL += [("Cl", f) for f in ((0.5, 0.5, 0.5), (0.5, 0, 0), (0, 0.5, 0), (0, 0, 0.5))]
BATIO3 = [
    ("Ba", (0, 0, 0)),
    ("Ti", (0.5, 0.5, 0.5224)),
    ("O", (0.5, 0.5, -0.0244)),
    ("O", (0.5, 0, 0.4895)),
    ("O", (0, 0.5, 0.4895)),
]


def make_cell(name, lengths, angles, sites, noise=None):
    """A bulk cell; ``noise`` holds Cartesian displacements in Angstrom."""
    lattice = cm.cell_vectors(lengths, angles)
    atoms = []
    for index, (element, site) in enumerate(sites):
        cart = np.array(site, dtype=float) @ lattice
        if noise is not None:
            cart = cart + noise[index]
        fract = cm.wrap_fractional(cm.cartesian_to_fractional(cart, lattice))
        atoms.append(cm.CellAtom(f"{element}{index}", element, fract, fract @ lattice, 1.0))
    return cm.Cell(name, lengths, angles, lattice, tuple(atoms), source="cif")


def cube(name, a, sites, noise=None):
    return make_cell(name, (a, a, a), (90.0, 90.0, 90.0), sites, noise)


def planes(slab, tolerance=0.02):
    """Element counts of each atomic plane, bottom to top."""
    normal = np.cross(slab.lattice[0], slab.lattice[1])
    normal /= np.linalg.norm(normal)
    found = []
    for height, element in sorted(
        (float(np.dot(atom.cart, normal)), atom.element) for atom in slab.atoms
    ):
        if not found or height - found[-1][0] > tolerance:
            found.append((height, Counter()))
        found[-1][1][element] += 1
    return [dict(counts) for _, counts in found]


# -- a cut through an atomic plane ------------------------------------------


@pytest.mark.parametrize("miller", [(1, 1, 0), (2, -1, 0), (1, -2, 0), (-1, 2, 0)])
def test_equivalent_zno_surfaces_get_whole_planes(miller):
    """2 * 0.33333 - 0.66667 is -1e-5: half of the plane went to the top face."""
    slab = sl.build_slab(cm.parse_cif(ZNO_CIF), miller, layers=3, vacuum=15.0)
    assert planes(slab) == [{"Zn": 2, "O": 2}] * 3


@pytest.mark.parametrize("shift", [0.0, 0.5, 1.0])
def test_relaxed_coordinates_do_not_split_the_surface(shift):
    rng = np.random.default_rng(3)
    for _ in range(20):
        bulk = cube("NaCl", 5.64, NACL, rng.normal(0.0, 1e-5, (8, 3)))
        slab = sl.build_slab(bulk, (0, 0, 1), layers=2, vacuum=15.0, shift=shift)
        assert planes(slab) == [{"Na": 2, "Cl": 2}] * 4


@pytest.mark.parametrize("miller", [(9, 8, 7), (7, 5, -9), (9, -9, 8), (1, 0, 0)])
@pytest.mark.parametrize("layers,vacuum", [(1, 0.0), (2, 12.0)])
def test_planes_closer_than_the_tolerance_are_not_split_either(miller, layers, vacuum):
    """High indices of a triclinic cell: real planes 0.004 A apart, four atoms each."""
    rng = np.random.default_rng(5)
    lengths, angles = (3.1, 3.7, 4.3), (82.0, 71.0, 97.0)
    base = rng.random((20, 3))
    centring = ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5))
    exact = np.vstack([base + np.array(shift) for shift in centring])
    bulk = make_cell(
        "x", lengths, angles, [("Cu", f) for f in exact], rng.normal(0.0, 1e-6, (80, 3))
    )
    levels = (exact @ np.array(miller)) % 1.0
    spacing = 1.0 / np.linalg.norm(np.linalg.inv(bulk.lattice) @ np.array(miller))
    for shift in (0.0, 0.5, float(levels[0]), 0.999999):
        slab = sl.build_slab(bulk, miller, layers=layers, vacuum=vacuum, shift=shift)
        assert Counter(atom.label for atom in slab.atoms) == {
            atom.label: layers for atom in bulk.atoms
        }
        normal = np.cross(slab.lattice[0], slab.lattice[1])
        normal /= np.linalg.norm(normal)
        lowest = {}
        for atom in slab.atoms:
            height = float(np.dot(atom.cart, normal))
            lowest[atom.label] = min(lowest.get(atom.label, math.inf), height)
        heights = np.array([lowest[atom.label] for atom in bulk.atoms])
        for level in levels:
            offset = levels - level
            plane = np.abs(offset - np.round(offset)) < 1e-9
            assert np.ptp(heights[plane]) < 0.5 * spacing


def test_a_cut_between_planes_stays_where_it_was_put():
    bulk = cube("BaTiO3", 4.0, BATIO3)
    slab = sl.build_slab(bulk, (0, 0, 1), layers=1, vacuum=10.0, shift=0.505)
    # Between O (0.4895) and Ti (0.5224), 0.06 A above the oxygen plane.
    assert planes(slab)[0] == {"Ti": 1}
    assert planes(slab)[-1] == {"O": 2}


# -- what the cut exposes ---------------------------------------------------


def test_a_split_buckled_layer_is_reported_with_a_better_shift():
    bulk = make_cell("BaTiO3", (3.9998, 3.9998, 4.018), (90.0, 90.0, 90.0), BATIO3)
    slab = sl.build_slab(bulk, (0, 0, 1), layers=6)
    info = sl.cut_info(bulk, slab, (0, 0, 1), 6, 0.0)
    assert (info.bottom, info.top) == ("Ba", "O")
    assert info.cut_gap == pytest.approx(0.0244 * 4.018, abs=1e-6)
    assert info.better_shift == pytest.approx(0.749, abs=1e-3)

    slab = sl.build_slab(bulk, (0, 0, 1), layers=6, shift=info.better_shift)
    info = sl.cut_info(bulk, slab, (0, 0, 1), 6, info.better_shift)
    assert (info.bottom, info.top, info.planes) == ("BaO", "TiO2", 12)
    assert info.better_shift is None


@pytest.mark.parametrize(
    "miller,count", [((0, 0, 1), 12), ((1, 1, 1), 12), ((9, 8, 7), 12)]
)
def test_atomic_planes_are_counted_not_layers(miller, count):
    bulk = cube("NaCl", 5.64, NACL)
    slab = sl.build_slab(bulk, miller, layers=6)
    info = sl.cut_info(bulk, slab, miller, 6, 0.0)
    assert info.planes == count
    assert info.better_shift is None


def test_alternating_hcp_planes_at_the_limit_are_no_warning():
    """hcp (1 0 -1 0) has gaps of d/3 and 2d/3: narrow, but a real termination."""
    sites = [("Ti", (1 / 3, 2 / 3, 0.25)), ("Ti", (2 / 3, 1 / 3, 0.75))]
    bulk = make_cell("Ti", (1.4, 1.4, 2.2), (90.0, 90.0, 120.0), sites)
    for shift in (0.0, 0.2, 0.5, 0.8):
        slab = sl.build_slab(bulk, (1, 0, 0), layers=3, shift=shift)
        assert sl.cut_info(bulk, slab, (1, 0, 0), 3, shift).better_shift is None


@pytest.mark.parametrize("shift", [0.0, 0.5])
def test_the_standard_cut_of_a_corundum_oxide_is_no_warning(shift):
    """Cr2O3 (0001) ends in single Cr planes 0.39 A apart; the wider gaps are polar."""
    chromium = [0.3475, 0.1525, 0.8475, 0.6525]
    oxygen = [(0.305, 0, 0.25), (0, 0.305, 0.25), (0.695, 0.695, 0.25)]
    oxygen += [(-x, -y, -z) for x, y, z in oxygen]
    sites = [("Cr", (0, 0, z)) for z in chromium] + [("O", site) for site in oxygen]
    centring = [(0, 0, 0), (2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)]
    sites = [(el, np.add(site, move)) for move in centring for el, site in sites]
    bulk = make_cell("Cr2O3", (4.958, 4.958, 13.594), (90.0, 90.0, 120.0), sites)
    slab = sl.build_slab(bulk, (0, 0, 1), layers=1, shift=shift)
    info = sl.cut_info(bulk, slab, (0, 0, 1), 1, shift)
    assert (info.bottom, info.top) == ("Cr", "Cr")
    assert info.cut_gap == pytest.approx(0.386, abs=1e-3)
    assert info.better_shift is None


def test_a_single_layer_centred_at_zero_is_not_taken_apart_silently():
    sites = [("Mo", (0, 0, 0)), ("S", (1 / 3, 2 / 3, 0.078)), ("S", (1 / 3, 2 / 3, -0.078))]
    bulk = make_cell("MoS2", (3.16, 3.16, 20.0), (90.0, 90.0, 120.0), sites)
    slab = sl.build_slab(bulk, (0, 0, 1), layers=1)
    info = sl.cut_info(bulk, slab, (0, 0, 1), 1, 0.0)
    assert (info.bottom, info.top, info.better_shift) == ("Mo", "S", 0.5)
    slab = sl.build_slab(bulk, (0, 0, 1), layers=1, shift=0.5)
    info = sl.cut_info(bulk, slab, (0, 0, 1), 1, 0.5)
    assert (info.bottom, info.top, info.better_shift) == ("S", "S", None)


def test_a_bulk_without_layers_gets_no_warning_about_them():
    rng = np.random.default_rng(1)
    bulk = cube("glass", 20.0, [("Si", site) for site in rng.random((500, 3))])
    for shift in (0.0, 0.3, 0.7):
        slab = sl.build_slab(bulk, (1, 1, 0), layers=1, shift=shift)
        info = sl.cut_info(bulk, slab, (1, 1, 0), 1, shift)
        assert info.widest_gap < sl.PLANE_TOLERANCE
        assert info.better_shift is None


@pytest.mark.parametrize("miller", [(0, 0, 1), (2, 1, -1)])
def test_the_slab_keeps_what_the_bulk_says_about_itself(miller):
    bulk = replace(cube("NaCl", 5.64, NACL), ghosts_dropped=2, space_group="F m -3 m")
    bulk = replace(bulk, atoms=tuple(replace(a, source_index=7) for a in bulk.atoms))
    slab = sl.build_slab(bulk, miller, layers=2)
    assert (slab.ghosts_dropped, slab.space_group, slab.source) == (2, None, "slab")
    assert {atom.source_index for atom in slab.atoms} == {7}


def test_contacts_across_a_missing_vacuum():
    iron = cube("Fe", 2.87, [("Fe", (0, 0, 0)), ("Fe", (0.5, 0.5, 0.5))])
    slab = sl.build_slab(iron, (1, 1, 1), layers=2, vacuum=0.0)
    here, in_bulk = sl.boundary_contacts(iron, slab, (1, 1, 1), 2)
    assert here == pytest.approx(0.8285, abs=1e-3)
    assert in_bulk == pytest.approx(2.87 * math.sqrt(3) / 2)
    kept = sl.build_slab(iron, (1, 1, 1), layers=2, vacuum=0.0, orthogonal_c=False)
    here, in_bulk = sl.boundary_contacts(iron, kept, (1, 1, 1), 2)
    assert here == pytest.approx(in_bulk)


@pytest.mark.parametrize(
    "lengths,angles,expected",
    [
        ((3.0, 3.0, 5.0), (90.0, 90.0, 120.0), True),
        ((3.0, 3.002, 5.0), (90.0, 90.05, 119.95), True),
        ((3.0, 3.0, 5.0), (90.0, 90.0, 60.0), False),
        ((3.0, 3.01, 5.0), (90.0, 90.0, 120.0), False),
        ((3.0, 3.0, 3.0), (90.0, 90.0, 90.0), False),
    ],
)
def test_is_hexagonal(lengths, angles, expected):
    cell = make_cell("x", lengths, angles, [("Ti", (0, 0, 0))])
    assert sl.is_hexagonal(cell) is expected
