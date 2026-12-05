"""Natural frequencies and mode shapes of Euler-Bernoulli beams."""
from .beam import Beam, modes, exact_frequencies, CANTILEVER_BETA_L

__all__ = ["Beam", "modes", "exact_frequencies", "CANTILEVER_BETA_L"]
