"""Natural frequencies and mode shapes of Euler-Bernoulli beams."""
from .beam import CANTILEVER_BETA_L, Beam, exact_frequencies, modes

__all__ = ["Beam", "modes", "exact_frequencies", "CANTILEVER_BETA_L"]
