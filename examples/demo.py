"""Produce docs/beam_demo.png: cantilever mode shapes and convergence."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from beammodes import Beam, exact_frequencies, modes

beam = Beam.rectangular(length=1.0, width=0.05, height=0.01, youngs_modulus=200e9, density=7850)
f, x, s = modes(beam, "cantilever", 200, 4)
exact = exact_frequencies(beam, "cantilever", 4)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
for k in range(4):
    ax1.plot(x, s[:, k], label=f"mode {k + 1}: {f[k]:.1f} Hz (exact {exact[k]:.1f})")
ax1.axhline(0, color="grey", lw=0.6)
ax1.set(title="Steel cantilever, 1 m × 50 mm × 10 mm", xlabel="x (m)", ylabel="normalised deflection")
ax1.legend(fontsize=8)

ns = np.array([20, 40, 80, 160, 320])
for support, colour in (("cantilever", "#2f5fb3"), ("simply-supported", "#d1772e")):
    ex = exact_frequencies(beam, support, 1)[0]
    err = [abs(modes(beam, support, n, 1)[0][0] / ex - 1) for n in ns]
    ax2.loglog(ns, err, "o-", color=colour, label=support)
ax2.loglog(ns, 0.5 * (ns / ns[0]) ** -2 * 1e-2, "k--", lw=0.8, label="slope −2")
ax2.set(title="First-mode relative error", xlabel="grid elements", ylabel="|f / f_exact − 1|")
ax2.set_xticks(ns, [str(n) for n in ns]); ax2.minorticks_off()
ax2.legend(fontsize=8)
ax2.grid(alpha=0.3, which="both")
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "docs" / "beam_demo.png"
fig.savefig(out, dpi=130)
print("saved", out)
