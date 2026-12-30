"""Finite-size dependence on the number of stiff springs at the damper."""

from audit import spectrum
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

navy = "#162F4C"
pine = "#056457"
orange = "#c75e1a"
fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.72), layout="constrained", sharey=True)
for i, m in enumerate([4, 6, 8]):
    n = m**3 // 2
    ax = axes[i]
    length = np.arange(0, int(1.5 * m * m) + 1)
    layer = int(round(np.pi / 4 * m * m))
    values = []
    for ell in length:
        k = 1.0 + (np.arange(n) < ell) / m**4
        values.append(-max(spectrum(k).real) * m**7)
    print(
        "n",
        n,
        "maximum in plotted range",
        np.argmax(values),
        round(max(values), 6),
        "prescribed",
        layer,
        flush=True,
    )
    ax.axhline(1, color="#9ba7ac", ls="--", lw=0.7)
    ax.plot(length, values, lw=1.5, color=navy)
    ax.scatter(length, values, s=7, color=navy)
    ax.scatter(
        [layer], [values[layer]], s=46, color=orange, edgecolor="white", zorder=3
    )
    ax.annotate(
        str(layer),
        (layer, values[layer]),
        xytext=(6, 16),
        textcoords="offset points",
        weight="bold",
        color=orange,
    )
    ax.set_title(f"{n} masses", fontsize=10, color=pine, loc="left", weight="bold")
    ax.set_xlim(0, length[-1])
    ax.set_ylim(0, 1.65)
    ax.tick_params(labelsize=8, colors=navy)
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#97a6aa")
axes[0].set_ylabel(r"$N\gamma/\epsilon$", color=navy, labelpad=4)
fig.supxlabel(
    "Number of consecutive stiff springs at the damped end", color=navy, fontsize=10
)
fig.savefig("layer.png", dpi=240)
