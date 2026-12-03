# This file is part of `pyfraglib`, a software suite to calculate fragmentomics
# features from cfDNA and perform downstream analyses.
#
# Copyright (C) 2026 Daniel Schütte, daniel.schuette@iccb-cologne.org
#
# This program is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later
# version. This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
# more details. You should have received a copy of the GNU General Public
# License along with this program. If not, see <https://www.gnu.org/licenses/>.
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GROUPS: list[str] = ["normal", "cancer"]
COLORS: dict[str, str] = {"normal": "#2980b9", "cancer": "#e74c3c"}


def group_of(sample: str) -> str:
    return sample.split("_")[0]


def panel_lengths(ax: plt.Axes) -> None:
    """Plot mean normalized fragment length distribution per group."""
    for group in GROUPS:
        curves: list[pd.Series] = []
        pattern: str = f"results/{group}_*/stats/*_length_distribution.csv"
        for path in sorted(glob.glob(pattern)):
            df: pd.DataFrame = pd.read_csv(path)
            counts: pd.Series = df.set_index("fragment_length")["count"]
            curves.append(counts / counts.sum())
        mean: pd.Series = pd.concat(curves, axis=1).fillna(0.0).mean(axis=1)
        mean = mean.sort_index()
        ax.plot(mean.index, mean.to_numpy() * 100, color=COLORS[group],
                label=f"{group} (n={len(curves)})")
    ax.set_xlim(50, 450)
    ax.set_xlabel("Fragment length (bp)")
    ax.set_ylabel("Fragments (%)")
    ax.set_title("Fragment length distribution")
    ax.legend(frameon=False)


def panel_nmf(ax: plt.Axes) -> None:
    """Plot per-sample fraction of each NMF signature.

    ``nmf_mixing_coefficients.csv`` holds the raw NMF loadings. To turn them
    into fractions that sum to 1 per sample, each loading is multiplied by
    the total of its signature and the result is normalized per sample.
    """
    w: pd.DataFrame = pd.read_csv("cohort/nmf/nmf_mixing_coefficients.csv",
                                  index_col=0)
    h: pd.DataFrame = pd.read_csv("cohort/nmf/nmf_signatures.csv",
                                  index_col=0)
    frac: pd.DataFrame = w * h.sum(axis=1)
    frac = frac.div(frac.sum(axis=1), axis=0)
    samples: pd.Index = frac.index.str.replace("_length_distribution", "")
    groups: np.ndarray = np.array([group_of(s) for s in samples])

    peaks: pd.Series = h.idxmax(axis=1)  # modal fragment length per signature
    rng: np.random.Generator = np.random.default_rng(0)
    for i, comp in enumerate(frac.columns):
        for j, group in enumerate(GROUPS):
            vals: np.ndarray = frac.loc[groups == group, comp].to_numpy()
            x: np.ndarray = i * 3 + j + rng.uniform(-0.2, 0.2, len(vals))
            ax.scatter(x, vals * 100, s=14, color=COLORS[group],
                       label=group if i == 0 else None)
    ax.set_xticks(
        [i * 3 + 0.5 for i in range(len(frac.columns))],
        labels=[f"{str(c).replace('_', ' ')}\n(peak {peaks[c]} bp)"
                for c in frac.columns],
    )
    ax.set_ylim(-5, 105)
    ax.set_ylabel("Fraction of sample (%)")
    ax.set_title("NMF fragment-length signatures")
    ax.legend(frameon=False)


def panel_volcano(ax: plt.Axes, path: str, label_col: str,
                  title: str, n_labels: int) -> None:
    """Plot volcano plot of differential analysis result table.

    The ``n_labels`` most significant rows are annotated by name.
    """
    df: pd.DataFrame = pd.read_csv(path)
    x: np.ndarray = df["log_fold_change"].to_numpy()
    y: np.ndarray = -np.log10(df["p_adjusted"].to_numpy())
    sig: np.ndarray = df["significant"].astype(bool).to_numpy()
    ax.scatter(x[~sig], y[~sig], s=8, color="#bbbbbb", label="n.s.")
    ax.scatter(x[sig], y[sig], s=10, color=COLORS["cancer"],
               label=f"FDR < 0.05 ({sig.sum()} of {len(df)})")
    ax.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8)
    ax.axvline(0, color="black", linewidth=0.4)
    for _, row in df.nsmallest(n_labels, "p_adjusted").iterrows():
        xy: tuple[float, float] = (float(row["log_fold_change"]),
                                   float(-np.log10(row["p_adjusted"])))
        ax.annotate(str(row[label_col]), xy, fontsize=7, xytext=(3, 3),
                    textcoords="offset points")
    ax.set_xlabel("log2 fold change (cancer / normal)")
    ax.set_ylabel("-log10(FDR)")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8)


def main() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    panel_lengths(axes[0, 0])
    panel_nmf(axes[0, 1])
    panel_volcano(axes[1, 0], "cohort/diff_motifs/differential_results.csv",
                  "motif", "Differential end motifs", n_labels=0)
    panel_volcano(axes[1, 1],
                  "cohort/diff_wps/differential_wps_results_power_170.csv",
                  "region", "Differential WPS (power_170)", n_labels=3)
    for ax, letter in zip(axes.flat, "abcd"):
        ax.text(-0.15, 1.08, letter, transform=ax.transAxes,
                fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(f"summary.png", dpi=200)


if __name__ == "__main__":
    main()
