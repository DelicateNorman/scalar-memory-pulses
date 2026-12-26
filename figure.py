import json
import numpy as np
import matplotlib.pyplot as plt
from independent import profile, evalpoly
from numpy.polynomial import Polynomial

cases = json.load(open("cases.json"))
x = -np.cos(np.linspace(0, np.pi, 1201))
fig, (a, b) = plt.subplots(
    1, 2, figsize=(9, 3.4), width_ratios=[1.45, 1], layout="constrained"
)
for ax in (a, b):
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(color="#e1e7ed", lw=0.7)
    ax.set_axisbelow(True)
a.plot([0, 1], [0.5, 1.25], ls="--", color="#8c5d39", label="Limit background")
for j, c in [(3, "#257fa2"), (20, "#c44a37")]:
    f, t, _ = profile(cases[j - 1])
    a.plot(
        x, [float(evalpoly(f, float(v))) for v in x], label=f"J = {j}", color=c, lw=1.8
    )
a.legend(frameon=False, loc="upper left")
a.set(
    xlabel="Cosine of polar angle",
    ylabel="Energy density",
    xlim=(-1, 1),
    ylim=(-0.07, None),
)
for u in t:
    for _ in range(2):
        h = [f[-1]]
        for v in f[-2:0:-1]:
            h.append(v + u * h[-1])
        f = h[::-1]
z = Polynomial([float(v) for v in f]).roots()
b.scatter(z.real, z.imag, color="#c44a37", s=25, label="Simple")
b.scatter(
    [float(v) for v in t],
    np.zeros(len(t)),
    edgecolor="#257fa2",
    facecolor="white",
    lw=1.3,
    label="Double",
)
b.set(
    xlabel="Real part", ylabel="Imaginary part", xlim=(-1.08, 1.08), ylim=(-0.15, 0.15)
)
b.legend(frameon=False, loc="upper left")
fig.savefig("flux.png", dpi=190)
