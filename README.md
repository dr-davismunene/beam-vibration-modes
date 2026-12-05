# Beam Vibration Modes

![tests](https://github.com/dr-davismunene/beam-vibration-modes/actions/workflows/tests.yml/badge.svg)

Natural frequencies and mode shapes of Euler–Bernoulli beams by finite differences, checked against closed-form solutions.

**Origin.** This is an open reference implementation of a vibration example from my teaching of *Engineering Physics* at the Technical University of Kenya (2023–2025). The code here was written in 2026 as a clean, tested version.

![Cantilever mode shapes and convergence](docs/beam_demo.png)

## Method

Free vibration obeys `EI w'''' = ρA ω² w`. The fourth derivative uses the five-point stencil, and boundary conditions enter through ghost points:

- **Simply supported:** `w = 0` and `w'' = 0` at both ends.
- **Cantilever:** clamped at the root (`w = 0`, `w' = 0`) and free at the tip (`w'' = 0`, `w''' = 0`).

This gives a matrix eigenvalue problem for `ω²`.

## What the tests check

| Test | Expectation |
|---|---|
| Frequencies | First five modes within 0.5 % of the exact values, for both supports |
| Convergence | Observed order between 1.8 and 2.2 |
| Boundary conditions | Zero deflection at the clamped root; largest deflection at the free tip |
| Mode shapes | Mode *n* has *n − 1* interior nodes; simply supported modes are orthogonal |
| Scaling | Halving the length multiplies the frequency by 4 (`f ∝ 1/L²`) |

## Run it

```bash
pip install -r requirements.txt
pytest -q
PYTHONPATH=src python examples/demo.py     # regenerate docs/beam_demo.png
```

## Example

```python
from beammodes import Beam, modes, exact_frequencies

steel = Beam.rectangular(length=1.0, width=0.05, height=0.01, youngs_modulus=200e9, density=7850)
f, x, shapes = modes(steel, support="cantilever", n_elements=200, n_modes=3)
print(f, exact_frequencies(steel, "cantilever", 3))
```

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
