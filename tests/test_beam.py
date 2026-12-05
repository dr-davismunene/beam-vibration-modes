import numpy as np
import pytest

from beammodes import Beam, exact_frequencies, modes

STEEL = Beam.rectangular(length=1.0, width=0.05, height=0.01, youngs_modulus=200e9, density=7850)


@pytest.mark.parametrize("support", ["simply-supported", "cantilever"])
def test_first_five_frequencies_within_half_percent(support):
    f, _, _ = modes(STEEL, support, n_elements=200, n_modes=5)
    exact = exact_frequencies(STEEL, support, 5)
    assert np.all(np.abs(f / exact - 1) < 5e-3)


@pytest.mark.parametrize("support", ["simply-supported", "cantilever"])
def test_second_order_convergence(support):
    exact = exact_frequencies(STEEL, support, 1)[0]
    e = [abs(modes(STEEL, support, n, 1)[0][0] - exact) for n in (25, 50, 100)]
    orders = np.log2(np.array(e[:-1]) / np.array(e[1:]))
    assert np.all((orders > 1.8) & (orders < 2.2)), orders


def test_cantilever_tip_moves_and_root_is_clamped():
    _, x, shapes = modes(STEEL, "cantilever", 200, 3)
    assert np.allclose(shapes[0], 0)
    assert np.allclose(abs(shapes[-1]), 1.0)  # free tip has the largest deflection


def test_mode_n_has_n_minus_1_nodes():
    _, _, shapes = modes(STEEL, "simply-supported", 200, 4)
    for k in range(4):
        interior = shapes[2:-2, k]
        crossings = np.sum(np.diff(np.sign(interior)) != 0)
        assert crossings == k


def test_simply_supported_modes_are_orthogonal():
    _, _, s = modes(STEEL, "simply-supported", 200, 4)
    gram = s.T @ s
    off = gram - np.diag(np.diag(gram))
    assert np.max(np.abs(off)) < 1e-8 * np.max(np.diag(gram))


def test_frequency_scaling_with_length():
    short = Beam.rectangular(0.5, 0.05, 0.01, 200e9, 7850)
    ratio = modes(short, "cantilever", 200, 1)[0][0] / modes(STEEL, "cantilever", 200, 1)[0][0]
    assert ratio == pytest.approx(4.0, rel=1e-3)  # f scales as 1/L^2
