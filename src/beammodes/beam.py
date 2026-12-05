"""Finite-difference modal analysis of a uniform Euler-Bernoulli beam.

Free vibration obeys  EI w'''' = rho A omega^2 w. The fourth derivative is
discretised with the five-point stencil, and boundary conditions enter through
ghost points, giving a matrix eigenvalue problem for omega^2.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# Roots of cos(bL) cosh(bL) = -1 for the first five cantilever modes.
CANTILEVER_BETA_L = np.array([1.875104069, 4.694091133, 7.854757438, 10.99554073, 14.13716839])


@dataclass
class Beam:
    length: float            # m
    youngs_modulus: float    # Pa
    second_moment: float     # m^4
    density: float           # kg/m^3
    area: float              # m^2

    @property
    def stiffness_ratio(self):
        """EI / (rho A), in m^4/s^2."""
        return self.youngs_modulus * self.second_moment / (self.density * self.area)

    @classmethod
    def rectangular(cls, length, width, height, youngs_modulus, density):
        return cls(length, youngs_modulus, width * height**3 / 12, density, width * height)


def _operator(n, support):
    """Return the matrix for d4/dx4 (times h^4) acting on the unknown nodes."""
    if support == "simply-supported":
        # unknowns w_1..w_{n-1}; w = 0 and w'' = 0 at both ends (odd ghost points)
        m = n - 1
        d2 = np.diag(-2.0 * np.ones(m)) + np.diag(np.ones(m - 1), 1) + np.diag(np.ones(m - 1), -1)
        return d2 @ d2
    if support == "cantilever":
        # unknowns w_1..w_n; clamped at x=0 (w0 = 0, w_-1 = w_1), free at x=L (w'' = w''' = 0)
        m = n

        def expand(j):
            """Express node j (possibly a ghost) as {unknown index: coefficient}."""
            if j == 0:
                return {}
            if j == -1:
                return {0: 1.0}
            if 1 <= j <= n:
                return {j - 1: 1.0}
            if j == n + 1:   # w_{N+1} = 2 w_N - w_{N-1}
                return {n - 1: 2.0, n - 2: -1.0}
            if j == n + 2:   # w_{N+2} = 4 w_N - 4 w_{N-1} + w_{N-2}
                return {n - 1: 4.0, n - 2: -4.0, n - 3: 1.0}
            raise IndexError(j)

        a = np.zeros((m, m))
        for i in range(1, n + 1):
            for offset, c in zip((-2, -1, 0, 1, 2), (1, -4, 6, -4, 1)):
                for col, k in expand(i + offset).items():
                    a[i - 1, col] += c * k
        return a
    raise ValueError("support must be 'simply-supported' or 'cantilever'")


def modes(beam: Beam, support="cantilever", n_elements=200, n_modes=5):
    """Natural frequencies (Hz) and mode shapes on the grid x (m).

    Returns (freqs_hz, x, shapes) with shapes[:, k] normalised to unit peak.
    """
    h = beam.length / n_elements
    a = _operator(n_elements, support) / h**4
    eigval, eigvec = np.linalg.eig(a)
    eigval, eigvec = eigval.real, eigvec.real
    order = np.argsort(eigval)[:n_modes]
    omega = np.sqrt(beam.stiffness_ratio * eigval[order])
    x = np.linspace(0, beam.length, n_elements + 1)
    shapes = np.zeros((x.size, n_modes))
    if support == "cantilever":
        shapes[1:, :] = eigvec[:, order]
    else:
        shapes[1:-1, :] = eigvec[:, order]
    shapes /= np.max(np.abs(shapes), axis=0)
    shapes *= np.sign(shapes[np.argmax(np.abs(shapes), axis=0), range(n_modes)])
    return omega / (2 * np.pi), x, shapes


def exact_frequencies(beam: Beam, support="cantilever", n_modes=5):
    """Closed-form natural frequencies in Hz."""
    if support == "simply-supported":
        beta_l = np.pi * np.arange(1, n_modes + 1)
    elif support == "cantilever":
        beta_l = CANTILEVER_BETA_L[:n_modes]
    else:
        raise ValueError("support must be 'simply-supported' or 'cantilever'")
    return (beta_l / beam.length) ** 2 * np.sqrt(beam.stiffness_ratio) / (2 * np.pi)
