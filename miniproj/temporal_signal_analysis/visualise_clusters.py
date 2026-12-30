import pandas as pd
import matplotlib.pyplot as plt
import os
import numpy as np

from scipy.stats import linregress, pearsonr
from matplotlib import rcParams
from matplotlib.ticker import MaxNLocator

csv_folder = "csvs"

rcParams.update({'font.size': 14})


def sci_notation(num):
    if num == 0:
        return "0"

    exp = int(np.floor(np.log10(abs(num))))
    base = num / (10**exp)

    sup = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")

    return f"{base:.2f} × 10{str(exp).translate(sup)}"


def build_formula(slope, intercept, r_value, p_value, r2):
    intercept_str = f"{abs(intercept):.3f}"
    sign = "−" if intercept < 0 else "+"

    formula = (
        f"y = {sci_notation(slope)} x {sign} {intercept_str}\n"
        f"$\\it{{p}}$ = {sci_notation(p_value)}\n"
        f"$\\it{{R}}$ = {r_value:.3f}, $\\it{{p}}$ = {sci_notation(p_value)}\n"
        f"$\\it{{R}}^2$ = {r2:.3f}, $\\it{{p}}$ = {sci_notation(p_value)}"
    )

    return formula


def plot_one(ax, data, name, legend_fontsize=11):

    ax.scatter(
        data['date'],
        data['distance'],
        color='blue',
        s=36,
        edgecolor='white',
        linewidth=0.5
    )

    slope, intercept, r_value, p_value, std_err = linregress(
        data['date'],
        data['distance']
    )

    r2 = r_value ** 2

    X_line = np.linspace(
        data['date'].min(),
        data['date'].max(),
        100
    )

    y_line = slope * X_line + intercept

    ax.plot(
        X_line,
        y_line,
        color='red',
        linewidth=2
    )

    formula = build_formula(
        slope,
        intercept,
        r_value,
        p_value,
        r2
    )

    ax.legend(
        [formula],
        fontsize=legend_fontsize,
        frameon=True
    )

    ax.set_title(
        name,
        fontsize=17,
        loc='left',
        pad=12
    )

    ax.set_xlabel("Collection year", fontsize=15)
    ax.set_ylabel("Root-to-tip distance", fontsize=15)

    ax.tick_params(labelsize=13)

    # Force integer years on X-axis
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))

    ax.autoscale(True)
    ax.margins(x=0.05, y=0.07)


def load_csvs(folder):

    items = []

    for file in sorted(os.listdir(folder)):

        if not file.endswith('.csv'):
            continue

        path = os.path.join(folder, file)

        data = pd.read_csv(path, sep='\t')

        name = os.path.splitext(file)[0]

        items.append((name, data))

    return items


items = load_csvs(csv_folder)


# --- Individual plots ---

for name, data in items:

    fig, ax = plt.subplots(figsize=(8, 7))

    plot_one(ax, data, name)

    plt.tight_layout()

    safe_name = name.replace(' ', '_')

    fig.savefig(
        f"{safe_name}.png",
        dpi=600
    )

    fig.savefig(
        f"{safe_name}.svg",
        dpi=600
    )

    plt.close(fig)


# --- Combined plot ---

n = len(items)

if n > 0:

    ncols = 2
    nrows = int(np.ceil(n / ncols))

    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols,
        figsize=(12, 7 * nrows)
    )

    axes = np.atleast_1d(axes).ravel()

    for ax, (name, data) in zip(axes, items):

        plot_one(ax, data, name)

    # Hide unused subplots

    for ax in axes[n:]:
        ax.axis('off')

    plt.tight_layout()

    fig.savefig(
        "all_serotypes_scatter.png",
        dpi=600
    )

    fig.savefig(
        "all_serotypes_scatter.svg",
        dpi=600
    )

    plt.close(fig)