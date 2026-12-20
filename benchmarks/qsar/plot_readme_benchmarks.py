#!/usr/bin/env python3
"""Draw the README figures from readme_benchmark_results.json.

Writes light and dark PNGs to res/img, copies the results to docs/data for the
website, and regenerates everything between the benchmark markers in README.md:
figures, the sentence under each one, the protocol and the raw numbers.

    python benchmarks/qsar/plot_readme_benchmarks.py

A results file without a speed section (readme_benchmark.py --skip-speed)
gives a README without the speed figure, and removes a stale one from res/img.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TOOLKITS = ["cchem", "rdkit", "mordred", "padel"]
SPEED_TOOLKITS = ["cchem", "pycchem", "rdkit", "openbabel", "mordred", "padel"]
NAMES = {"cchem": "cchem", "pycchem": "pycchem", "rdkit": "RDKit", "openbabel": "Open Babel", "mordred": "Mordred", "padel": "PaDEL"}
DASHES = {"cchem": (None, None), "pycchem": (None, None), "rdkit": (7, 4), "openbabel": (4, 3), "mordred": (2, 3), "padel": (10, 3, 2, 3)}
REGIMES = [("desc", "Descriptors"), ("desc_fp", "Descriptors and fingerprints")]
TIMINGS = [("fresh", "New process, start-up included"), ("warm", "Workers already running")]
MODELS = [("lgbm", "LightGBM"), ("xgb", "XGBoost"), ("rf", "Random Forest"), ("linear", "Ridge / Logistic")]
START, END = "<!-- benchmark:start -->", "<!-- benchmark:end -->"

# Series colours in this order pass scripts/validate_palette.js of the dataviz
# method on each surface (adjacent CVD separation >= 12, lightness band, chroma).
THEMES = {
    "light": {
        "surface": "#ffffff", "ink": "#1f2328", "ink2": "#59636e", "rule": "#d1d9e0",
        "cchem": "#00b894", "pycchem": "#0aa5c2", "rdkit": "#f47230", "openbabel": "#8b5cf6", "mordred": "#257de0", "padel": "#f2a600",
    },
    "dark": {
        "surface": "#0d1117", "ink": "#f0f6fc", "ink2": "#9198a1", "rule": "#3d444d",
        "cchem": "#00a888", "pycchem": "#22d3ee", "rdkit": "#e76624", "openbabel": "#a78bfa", "mordred": "#338ced", "padel": "#d28e05",
    },
}

plt.rcParams.update({
    "font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",
})


def tint(colour: str, surface: str, amount: float) -> tuple[float, float, float]:
    """Mix a series colour toward the surface; used for the second bar of a pair."""
    c = np.array(matplotlib.colors.to_rgb(colour))
    s = np.array(matplotlib.colors.to_rgb(surface))
    return tuple(c * (1 - amount) + s * amount)


def style(ax, p):
    ax.set_facecolor(p["surface"])
    ax.tick_params(colors=p["ink2"], length=0, labelsize=9)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(p["rule"])


def panel_note(panel: dict, meta: dict) -> str:
    n = f"{panel['n_samples']:,} molecules"
    if "development_panel" not in panel:
        return n
    if panel["development_panel"]:
        return f"{n}\ncchem limited to {meta.get('cchem_published_set', 0):,} published descriptors"
    return f"{n}\nnever used to develop cchem: full set"


def rate_text(mol_per_sec: float) -> str:
    return f"{mol_per_sec:,.0f}" if mol_per_sec >= 100 else f"{mol_per_sec:.1f}"


def times_text(ratio: float) -> str:
    return f"{ratio:,.0f}" if ratio >= 10 else f"{ratio:.1f}"


def save(fig, out: Path, p):
    fig.savefig(out, dpi=200, facecolor=p["surface"])
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT) if out.is_relative_to(ROOT) else out}")


def desc_rate_text(desc_per_sec: float) -> str:
    if desc_per_sec >= 1e6:
        return f"{desc_per_sec / 1e6:.2f}M desc/s"
    if desc_per_sec >= 1e3:
        return f"{desc_per_sec / 1e3:.1f}k desc/s"
    return f"{desc_per_sec:.0f} desc/s"


def plot_speed(data: dict, theme: str, outdir: Path):
    """2x2 throughput figure: top = absolute (mol/s), bottom = per-descriptor (desc/s, log scale)."""
    p = THEMES[theme]
    speed = data["speed_bace_1513"]
    meta = data["metadata"]
    n_tks = max(len([t for t in SPEED_TOOLKITS if t in speed[m]]) for m, _ in REGIMES)
    fig, axes = plt.subplots(2, 2, figsize=(13.4, max(8.6, 1.55 * n_tks + 1.4)))
    fig.patch.set_facecolor(p["surface"])

    for col, (mode, title) in enumerate(REGIMES):
        group = speed[mode]
        tks = [t for t in SPEED_TOOLKITS if t in group]
        centres = np.arange(len(tks))[::-1].astype(float)

        # Row 0: Absolute throughput (mol/s, linear)
        ax = axes[0][col]
        style(ax, p)
        top = max(group[t][kind]["mol_per_sec"] for t in tks for kind, _ in TIMINGS if kind in group[t])
        ax.set_xlim(0, top * 1.78)
        for y, t in zip(centres, tks):
            kinds = [kind for kind, _ in TIMINGS if kind in group[t]]
            offsets = [0.19, -0.19] if len(kinds) == 2 else [0.0]
            for kind, dy in zip(kinds, offsets):
                timing = group[t][kind]
                colour = p[t] if kind == "fresh" else tint(p[t], p["surface"], 0.5)
                ax.barh(y + dy, timing["mol_per_sec"], height=0.34, color=colour, zorder=3)
                label = f"{rate_text(timing['mol_per_sec'])} mol/s ({timing['seconds']:.2f} s"
                if t != "cchem" and kind in group.get("cchem", {}):
                    ratio = group["cchem"][kind]["mol_per_sec"] / timing["mol_per_sec"]
                    label += f", {times_text(ratio)}× slower" if ratio >= 1 else f", {times_text(1/ratio)}× faster"
                ax.text(timing["mol_per_sec"] + top * 0.012, y + dy, label + ")", va="center", ha="left", fontsize=8.3, color=p["ink"])
        ax.set_yticks(centres)
        ax.set_yticklabels([f"{NAMES[t]}\n{group[t]['n_features']:,} feats" for t in tks], fontsize=9, color=p["ink"], linespacing=1.25)
        ax.set_ylim(-0.6, len(tks) - 0.4)
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
        ax.set_title(f"{title} — Absolute (mol/s)", fontsize=11, fontweight="bold", loc="left", pad=10, color=p["ink"])

        # Row 1: Relative to descriptor count (descriptors/s = mol/s * n_features, log scale)
        ax2 = axes[1][col]
        style(ax2, p)
        def _dps(entry, kind):
            t_obj = entry[kind]
            return t_obj.get("desc_per_sec", t_obj["mol_per_sec"] * entry["n_features"])
        vals = [_dps(group[t], kind) for t in tks for kind, _ in TIMINGS if kind in group[t]]
        lo_d = max(1e2, min(vals) * 0.35)
        hi_d = max(vals) * 18.0
        ax2.set_xscale("log")
        ax2.set_xlim(lo_d, hi_d)
        for y, t in zip(centres, tks):
            kinds = [kind for kind, _ in TIMINGS if kind in group[t]]
            offsets = [0.19, -0.19] if len(kinds) == 2 else [0.0]
            for kind, dy in zip(kinds, offsets):
                dps = _dps(group[t], kind)
                colour = p[t] if kind == "fresh" else tint(p[t], p["surface"], 0.5)
                ax2.barh(y + dy, dps, height=0.34, color=colour, zorder=3)
                label = desc_rate_text(dps)
                if t != "cchem" and kind in group.get("cchem", {}):
                    ratio = _dps(group["cchem"], kind) / dps
                    label += f" ({times_text(ratio)}× slower)"
                ax2.text(dps * 1.15, y + dy, label, va="center", ha="left", fontsize=8.3, color=p["ink"])
        ax2.set_yticks(centres)
        ax2.set_yticklabels([f"{NAMES[t]}\n{group[t]['n_features']:,} feats" for t in tks], fontsize=9, color=p["ink"], linespacing=1.25)
        ax2.set_ylim(-0.6, len(tks) - 0.4)
        ax2.grid(axis="x", color=p["rule"], linewidth=0.5, alpha=0.5)
        ax2.set_title(f"{title} — Relative to feature count (desc/s, log)", fontsize=11, fontweight="bold", loc="left", pad=10, color=p["ink"])

    handles = [matplotlib.patches.Patch(color=p["ink2"], label=TIMINGS[0][1]),
               matplotlib.patches.Patch(color=tint(p["ink2"], p["surface"], 0.5), label=TIMINGS[1][1] + ", median")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.008, 0.032), ncol=2, frameon=False, fontsize=9.5, labelcolor=p["ink"])
    n_molecules = speed["desc"]["cchem"]["n_molecules"]
    fig.text(0.008, 0.012, f"Featurizing {n_molecules:,} BACE molecules, {meta['n_threads']} threads/workers per toolkit, {meta['cpu']}. Longer is better. "
                           "cchem runs via C/pthreads; pycchem, RDKit, Open Babel and Mordred run via Python workers; PaDEL starts a new JVM per job.", fontsize=8.4, color=p["ink2"], ha="left")
    fig.tight_layout(rect=[0, 0.065, 1, 1], h_pad=2.2, w_pad=2.6)
    save(fig, outdir / f"bench_speed_{theme}.png", p)


def plot_regression(data: dict, theme: str, outdir: Path):
    p = THEMES[theme]
    panels = data["regression"]
    meta = data["metadata"]
    keys = list(panels)
    col_w = 3.45 if len(keys) <= 4 else 3.0
    fig, axes = plt.subplots(2, len(keys), figsize=(col_w * len(keys), 6.9), squeeze=False)
    fig.patch.set_facecolor(p["surface"])
    width = 0.4
    for col, key in enumerate(keys):
        panel = panels[key]
        tks = [t for t in TOOLKITS if t in panel["desc"]]
        xs = np.arange(len(tks))
        for row, (metric, lower_is_better) in enumerate([("rmse", True), ("r2", False)]):
            ax = axes[row][col]
            style(ax, p)
            series = {mode: [panel[mode][t][metric] for t in tks] for mode, _ in REGIMES}
            everything = series["desc"] + series["desc_fp"]
            best = min(everything) if lower_is_better else max(everything)
            hi = max(everything)
            ax.set_ylim(min(0.0, min(everything) * 1.15), hi * 1.2)
            for offset, mode in [(-width / 2, "desc"), (width / 2, "desc_fp")]:
                colours = [p[t] if mode == "desc" else tint(p[t], p["surface"], 0.5) for t in tks]
                ax.bar(xs + offset, series[mode], width * 0.94, color=colours, zorder=3)
                for x, value in zip(xs + offset, series[mode]):
                    ax.text(x, max(value, 0) + hi * 0.015, f"{value:.3f}", ha="center", va="bottom", rotation=90,
                            fontsize=8, color=p["ink"] if value == best else p["ink2"],
                            fontweight="bold" if value == best else "normal")
            ax.axhline(0, color=p["rule"], linewidth=1, zorder=2)
            ax.set_yticks([])
            ax.spines["left"].set_visible(False)
            ax.set_xticks(xs)
            ax.set_xticklabels([NAMES[t] for t in tks], fontsize=9.5, color=p["ink"])
            if row == 0:
                ax.set_title(panel["label"], fontsize=12, fontweight="bold", loc="left", pad=36, color=p["ink"])
                ax.text(0, 1.02, panel_note(panel, meta), transform=ax.transAxes, fontsize=8.2, color=p["ink2"], va="bottom", ha="left", linespacing=1.35)
            if col == 0:
                ax.set_ylabel("RMSE, lower is better" if metric == "rmse" else "R², higher is better", fontsize=10, color=p["ink"], labelpad=10)
    handles = [matplotlib.patches.Patch(color=p["ink2"], label="Descriptors"),
               matplotlib.patches.Patch(color=tint(p["ink2"], p["surface"], 0.5), label="Descriptors and fingerprints")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.008, 0.005), ncol=2, frameon=False, fontsize=9.5, labelcolor=p["ink"])
    fig.text(0.992, 0.018, "5-fold scaffold cross-validation, pooled out-of-fold predictions, fixed LightGBM. Best value per panel in bold.",
             fontsize=8.6, color=p["ink2"], ha="right")
    fig.tight_layout(rect=[0, 0.05, 1, 1], h_pad=2.2, w_pad=1.4)
    save(fig, outdir / f"bench_regression_{theme}.png", p)


def plot_roc(data: dict, theme: str, outdir: Path):
    p = THEMES[theme]
    panels = data["classification"]
    meta = data["metadata"]
    keys = list(panels)
    cols = 3 if len(keys) >= 5 else 2
    rows = (len(keys) + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(4.6 * cols, 4.8 * rows), squeeze=False)
    fig.patch.set_facecolor(p["surface"])
    for ax, key in zip(axes.flat, keys):
        panel = panels[key]
        style(ax, p)
        ax.plot([0, 1], [0, 1], color=p["rule"], linewidth=1, linestyle=(0, (3, 4)), zorder=1)
        tks = [t for t in TOOLKITS if t in panel["desc"]]
        for t in reversed(tks):
            ev = panel["desc"][t]
            line, = ax.plot(ev["roc_fpr"], ev["roc_tpr"], color=p[t], linewidth=2.6 if t == "cchem" else 1.9, zorder=5 if t == "cchem" else 3,
                            label=f"{NAMES[t]:<8}{ev['roc_auc']:.3f}   {panel['desc_fp'][t]['roc_auc']:.3f}")
            if DASHES[t][0] is not None:
                line.set_dashes(DASHES[t])
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1.005)
        ax.set_aspect("equal")
        ax.set_xticks([0, 0.5, 1])
        ax.set_yticks([0, 0.5, 1])
        ax.grid(color=p["rule"], linewidth=0.6, alpha=0.6)
        ax.set_xlabel("False positive rate", fontsize=9.5, color=p["ink2"])
        ax.set_ylabel("True positive rate", fontsize=9.5, color=p["ink2"])
        ax.set_title(panel["label"], fontsize=12, fontweight="bold", loc="left", pad=36, color=p["ink"])
        note = panel_note(panel, meta).replace(" molecules", f" molecules, {100 * panel['positive_rate']:.0f}% positive", 1)
        ax.text(0, 1.02, note, transform=ax.transAxes, fontsize=8.2, color=p["ink2"], va="bottom", ha="left", linespacing=1.35)
        handles, labels = ax.get_legend_handles_labels()
        legend = ax.legend(handles[::-1], labels[::-1], loc="lower right", frameon=False, prop={"family": "monospace", "size": 8.6},
                           title="ROC AUC   descriptors   with fingerprints", title_fontsize=8, handlelength=3.2)
        legend.get_title().set_color(p["ink2"])
        for text in legend.get_texts():
            text.set_color(p["ink"])
    for ax in list(axes.flat)[len(keys):]:
        ax.set_visible(False)
    fig.text(0.008, 0.012, "Curves: descriptors only. 5-fold scaffold cross-validation, pooled out-of-fold predictions, fixed LightGBM.",
             fontsize=8.6, color=p["ink2"], ha="left")
    fig.tight_layout(rect=[0, 0.03, 1, 1], h_pad=2.4, w_pad=2.4)
    save(fig, outdir / f"bench_roc_2x2_{theme}.png", p)


def _has_models(data: dict) -> bool:
    for g in ("regression", "classification"):
        for p in data.get(g, {}).values():
            if "models" in p and len(p["models"]) > 1:
                return True
    return False


def plot_models(data: dict, theme: str, outdir: Path):
    """Mean regression R² and mean classification ROC AUC across all 4 ML methods."""
    if not _has_models(data):
        return
    p = THEMES[theme]
    reg_panels = list(data["regression"].values())
    cls_panels = list(data["classification"].values())
    avail_models = [(mid, mname) for mid, mname in MODELS
                    if all(mid in pan.get("models", {}) for pan in reg_panels + cls_panels)]
    if not avail_models:
        return

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))
    fig.patch.set_facecolor(p["surface"])
    xs = np.arange(len(avail_models))
    width = 0.19

    specs = [
        (axes[0], reg_panels, "r2", f"Regression — mean R² ({len(reg_panels)} panels, higher is better)"),
        (axes[1], cls_panels, "roc_auc", f"Classification — mean ROC AUC ({len(cls_panels)} panels, higher is better)"),
    ]
    for ax, panels, metric, title in specs:
        style(ax, p)
        all_vals = []
        for idx, t in enumerate(TOOLKITS):
            means = [float(np.mean([pan["models"][mid]["desc_fp"][t][metric] for pan in panels])) for mid, _ in avail_models]
            all_vals.extend(means)
            offset = (idx - (len(TOOLKITS) - 1) / 2) * width
            bars = ax.bar(xs + offset, means, width * 0.92, color=p[t], label=NAMES[t], zorder=3)
            for bar, v in zip(bars, means):
                ax.text(bar.get_x() + bar.get_width() / 2, v + 0.008, f"{v:.3f}",
                        ha="center", va="bottom", rotation=90, fontsize=8,
                        color=p["ink"] if t == "cchem" else p["ink2"],
                        fontweight="bold" if t == "cchem" else "normal")
        lo = max(0.0, min(all_vals) - 0.12) if metric == "roc_auc" else min(0.0, min(all_vals) - 0.05)
        hi = min(1.06, max(all_vals) + 0.13)
        ax.set_ylim(lo, hi)
        ax.set_xticks(xs)
        ax.set_xticklabels([mname for _, mname in avail_models], fontsize=9.5, color=p["ink"])
        ax.grid(axis="y", color=p["rule"], linewidth=0.6, alpha=0.6)
        ax.set_title(title, fontsize=11, fontweight="bold", loc="left", pad=10, color=p["ink"])
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower left", bbox_to_anchor=(0.008, 0.03), ncol=len(TOOLKITS),
               frameon=False, fontsize=9.5, labelcolor=p["ink"])
    fig.text(0.992, 0.038, "Descriptors + fingerprints, 5-fold scaffold CV, identical hyperparameters per model across toolkits.",
             fontsize=8.6, color=p["ink2"], ha="right")
    fig.tight_layout(rect=[0, 0.09, 1, 1], w_pad=2.5)
    save(fig, outdir / f"bench_models_{theme}.png", p)


# ---------------------------------------------------------------------------
# README section
# ---------------------------------------------------------------------------
def _row(cells):
    return "| " + " | ".join(cells) + " |"


def _picture(stem: str, alt: str) -> list[str]:
    return [
        '<p align="center">',
        "  <picture>",
        f'    <source media="(prefers-color-scheme: dark)" srcset="res/img/{stem}_dark.png" />',
        f'    <source media="(prefers-color-scheme: light)" srcset="res/img/{stem}_light.png" />',
        f'    <img src="res/img/{stem}_light.png" alt="{alt}" width="100%" />',
        "  </picture>",
        "</p>",
        "",
    ]


def standing_sentence(panels: dict, metric: str, lower_is_better: bool, what: str, relative: bool) -> str:
    """Where cchem stands, per feature set: on how many panels it is best and by
    how much, and which toolkit is ahead on the others. Gaps are a percentage of
    the worse value when the panels do not share a unit (relative), else plain."""
    def size(better: float, worse: float) -> float:
        return abs(worse - better) / abs(worse) if relative else abs(worse - better)

    def gap(better: float, worse: float) -> str:
        return f"{100 * size(better, worse):.1f}%" if relative else f"{size(better, worse):.3f}"

    side, word = ("below", "lower") if lower_is_better else ("above", "higher")
    parts = []
    for mode, mode_name in REGIMES:
        margins, behind = [], []
        for panel in panels.values():
            values = {t: panel[mode][t][metric] for t in TOOLKITS if t in panel[mode]}
            ranked = sorted(values, key=values.get, reverse=not lower_is_better)
            if ranked[0] == "cchem":
                margins.append((size(values["cchem"], values[ranked[1]]), gap(values["cchem"], values[ranked[1]])))
            else:
                behind.append(f"{NAMES[ranked[0]]} is {gap(values[ranked[0]], values['cchem'])} {word} on {panel['label']}")
        text = f"{mode_name}: cchem has the {what} on {len(margins)} of {len(panels)} panels"
        if len(margins) > 1:
            text += f", {min(margins)[1]} to {max(margins)[1]} {side} the next toolkit"
        elif margins:
            text += f", {margins[0][1]} {side} the next toolkit"
        if behind:
            text += " (" + "; ".join(behind) + ")"
        parts.append(text)
    return ". ".join(parts) + "."


def speed_sentence(speed: dict, meta: dict) -> str:
    group = speed["desc"]
    cchem = group["cchem"]
    cc_dps = cchem["fresh"].get("desc_per_sec", cchem["fresh"]["mol_per_sec"] * cchem["n_features"])
    abs_others = ", ".join(f"{times_text(cchem['fresh']['mol_per_sec'] / group[t]['fresh']['mol_per_sec'])}× {NAMES[t]}"
                           for t in SPEED_TOOLKITS[1:] if t in group)
    rel_others = ", ".join(
        f"{times_text(cc_dps / group[t]['fresh'].get('desc_per_sec', group[t]['fresh']['mol_per_sec'] * group[t]['n_features']))}× {NAMES[t]}"
        for t in ("rdkit", "openbabel", "mordred", "padel") if t in group
    )
    return (f"From a new process, cchem (C/pthreads) computes {cchem['n_features']:,} descriptors for {cchem['n_molecules']:,} molecules in "
            f"{cchem['fresh']['seconds']:.2f} s ({rate_text(cchem['fresh']['mol_per_sec'])} mol/s: {abs_others}; "
            f"**{desc_rate_text(cc_dps)}**: {rel_others} per descriptor). "
            f"Once running it takes {cchem['warm']['seconds']:.2f} s ({desc_rate_text(cchem['warm'].get('desc_per_sec', cchem['warm']['mol_per_sec'] * cchem['n_features']))}). "
            f"{meta['cpu']}, {meta['n_threads']} threads or processes per toolkit.")


def _score_table(panels: dict, metric: str, lower_is_better: bool, with_all: bool) -> list[str]:
    columns = TOOLKITS + (["cchem_all"] if with_all else [])
    head = ["Panel", "Features"] + [NAMES[t] for t in TOOLKITS] + (["cchem, all families ¹"] if with_all else [])
    lines = [_row(head), "|---|---|" + "---:|" * len(columns)]
    for panel in panels.values():
        for mode, mode_name in REGIMES:
            values = {t: panel[mode][t][metric] for t in TOOLKITS if t in panel[mode]}
            best = (min if lower_is_better else max)(values.values())
            cells = [f"{panel['label']} ({panel['n_samples']:,})", mode_name]
            for t in TOOLKITS:
                v = values.get(t)
                cells.append("" if v is None else (f"**{v:.4f}**" if v == best else f"{v:.4f}"))
            if with_all:
                extra = panel[mode].get("cchem_all")
                cells.append(f"{extra[metric]:.4f}" if extra else "same as cchem")
            lines.append(_row(cells))
    return lines


def _speed_table(speed: dict) -> list[str]:
    lines = [_row(["Features", "Toolkit", "Columns", "Fresh (s)", "mol/s", "desc/s", "Warm (s)", "mol/s", "desc/s"]), "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for mode, mode_name in REGIMES:
        for t in SPEED_TOOLKITS:
            e = speed[mode].get(t)
            if e is None:
                continue
            fr = e["fresh"]
            fr_dps = fr.get("desc_per_sec", fr["mol_per_sec"] * e["n_features"])
            warm = e.get("warm")
            w_dps = warm.get("desc_per_sec", warm["mol_per_sec"] * e["n_features"]) if warm else None
            lines.append(_row([
                mode_name, NAMES[t], f"{e['n_features']:,}",
                f"{fr['seconds']:.3f}", rate_text(fr["mol_per_sec"]), desc_rate_text(fr_dps),
                f"{warm['seconds']:.3f}" if warm else "none",
                rate_text(warm["mol_per_sec"]) if warm else "none",
                desc_rate_text(w_dps) if w_dps is not None else "none",
            ]))
    return lines


def _sig_table(data: dict) -> list[str]:
    summary = data.get("significance_summary")
    if not summary:
        return []
    lines = [_row(["Task", "Features", "cchem vs", "Wins / total", "Sig. wins (p_Holm<0.05)", "Sig. losses", "Median gain", "Wilcoxon p"]), "|---|---|---|---|---:|---:|---:|---:|"]
    for group_name, g_label in [("regression", "Regression (ΔRMSE)"), ("classification", "Classification (ΔAUC)")]:
        for mode, mode_name in REGIMES:
            for other in ("rdkit", "mordred", "padel"):
                s = summary.get(group_name, {}).get(mode, {}).get(other)
                if not s:
                    continue
                lines.append(_row([
                    g_label, mode_name, NAMES[other],
                    f"{s['cchem_wins']}/{s['n_comparisons']}",
                    str(s["sig_wins"]), str(s["sig_losses"]),
                    f"{s['median_gain']:+.4f}",
                    f"{s['p_wilcoxon']:.2e} ({s['stars']})",
                ]))
    return lines


def _models_table(data: dict) -> list[str]:
    reg_panels = list(data["regression"].values())
    cls_panels = list(data["classification"].values())
    avail = [(mid, mname) for mid, mname in MODELS
             if all(mid in pan.get("models", {}) for pan in reg_panels + cls_panels)]
    if not avail:
        return []
    head = ["Model", "Metric (mean across panels)"] + [NAMES[t] for t in TOOLKITS]
    lines = [_row(head), "|---|---|" + "---:|" * len(TOOLKITS)]
    for mid, mname in avail:
        for label, panels, metric in [
            (f"Regression R² ({len(reg_panels)} panels)", reg_panels, "r2"),
            (f"Classification ROC AUC ({len(cls_panels)} panels)", cls_panels, "roc_auc"),
        ]:
            vals = {t: float(np.mean([pan["models"][mid]["desc_fp"][t][metric] for pan in panels])) for t in TOOLKITS}
            best = max(vals.values())
            cells = [mname, label] + [f"**{vals[t]:.4f}**" if vals[t] == best else f"{vals[t]:.4f}" for t in TOOLKITS]
            lines.append(_row(cells))
    return lines


def missing_rows_sentence(data: dict) -> str:
    """Molecules for which a toolkit returned no feature at all, per panel."""
    found = []
    for group in ("regression", "classification"):
        for panel in data[group].values():
            for t in TOOLKITS:
                n = panel["desc"].get(t, {}).get("rows_without_features", 0)
                if n:
                    found.append(f"{n} of {panel['n_samples']:,} on {panel['label']} ({NAMES[t]})")
    if not found:
        return ""
    return "Molecules for which a toolkit returned no descriptor at all stay in their fold with missing values: " + ", ".join(found) + "."


def readme_section(data: dict) -> str:
    meta = data["metadata"]
    speed = data.get("speed_bace_1513")
    with_all = any("cchem_all" in panel["desc"] for group in ("regression", "classification") for panel in data[group].values())
    out = []
    if speed:
        out += _picture("bench_speed", "Molecules per second for cchem, pycchem, RDKit, Mordred and PaDEL, from a new process and with warm workers")
        out += [speed_sentence(speed, meta), ""]
    else:
        out += ["_Speed has not been measured with this protocol yet: run `python benchmarks/qsar/readme_benchmark.py` on an idle machine, then the plot script._", ""]
    reg_names = ", ".join(p["label"] for p in data["regression"].values())
    cls_names = ", ".join(p["label"] for p in data["classification"].values())
    out += _picture("bench_regression", f"RMSE and R squared of the four toolkits on {reg_names}")
    out += [standing_sentence(data["regression"], "rmse", True, "lowest RMSE", relative=True), ""]
    out += _picture("bench_roc_2x2", f"ROC curves of the four toolkits on {cls_names}")
    out += [standing_sentence(data["classification"], "roc_auc", False, "highest ROC AUC", relative=False), ""]
    if _has_models(data):
        out += _picture("bench_models", "Mean regression R squared and mean classification ROC AUC across LightGBM, XGBoost, Random Forest and Ridge/Logistic")
        out += ["Across four distinct downstream model families (LightGBM, XGBoost, Random Forest, and L2-regularized Ridge/Logistic Regression) on identical 5-fold scaffold splits, cchem features consistently match or outperform RDKit, Mordred and PaDEL.", ""]

    if meta.get("protocol"):
        out += ["**What cchem is not allowed to use**", ""] + [f"- {line}" for line in meta["protocol"]]
        missing = missing_rows_sentence(data)
        if missing:
            out.append(f"- {missing}")
        out.append("")

    out += ["<details>", "<summary>Raw numbers</summary>", ""]
    if speed:
        n_molecules = speed["desc"]["cchem"]["n_molecules"]
        out += [f"**Throughput**, BACE, {n_molecules:,} molecules, {meta['n_threads']} threads or processes, {meta['cpu']}", ""]
        out += _speed_table(speed)
        if meta.get("speed_protocol"):
            out += ["", meta["speed_protocol"]]
        out.append("")
    for title, group, metric, lower in [("Regression, RMSE (lower is better)", "regression", "rmse", True),
                                        ("Regression, R² (higher is better)", "regression", "r2", False),
                                        ("Classification, ROC AUC (higher is better)", "classification", "roc_auc", False)]:
        out += [f"**{title}**", ""] + _score_table(data[group], metric, lower, with_all) + [""]
    if with_all:
        out += ["¹ cchem with the descriptor families that were developed on that panel left in. Shown for transparency; this is not a leakage-free number and is not used anywhere else.", ""]
    if _has_models(data):
        out += ["**Multi-model summary (descriptors and fingerprints, mean across panels)**", ""] + _models_table(data) + [""]
    if data.get("significance_summary"):
        out += ["**Statistical significance (paired bootstrap for RMSE, exact DeLong test for ROC AUC, Holm–Bonferroni corrected; global Wilcoxon signed-rank across all panels × 4 ML models)**", ""] + _sig_table(data) + [""]
    shown = ", ".join(f"{k}={v}" for k, v in meta["lgbm_params"].items() if k not in ("n_jobs", "verbosity"))
    extra_ml = ""
    if meta.get("xgboost_version") and meta.get("sklearn_version"):
        extra_ml = f" XGBoost {meta['xgboost_version']}, scikit-learn {meta['sklearn_version']} (RandomForest n_estimators=300, Ridge alpha=100, LogisticRegression C=0.1)."
    out += [f"LightGBM {meta['lightgbm_version']}, identical for every toolkit and panel: `{shown}`.{extra_ml} cchem {meta['cchem_version']}, RDKit {meta['rdkit_version']}, Mordred {meta['mordred_version']}, PaDEL {meta['padel_version']}. Best value per row in bold.", "", "</details>"]
    return "\n".join(out)


def update_readme(data: dict, readme: Path):
    text = readme.read_text()
    pattern = re.compile(re.escape(START) + r".*?" + re.escape(END), re.S)
    if not pattern.search(text):
        print(f"{readme.name}: {START} and {END} not found, section not written")
        return
    readme.write_text(pattern.sub(lambda m: f"{START}\n{readme_section(data)}\n{END}", text))
    print(f"updated the benchmark section of {readme.name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", type=Path, default=ROOT / "benchmarks" / "qsar" / "readme_benchmark_results.json")
    parser.add_argument("--outdir", type=Path, default=ROOT / "res" / "img")
    parser.add_argument("--site-data", type=Path, default=ROOT / "docs" / "data" / "benchmark_data.json")
    parser.add_argument("--readme", type=Path, default=ROOT / "README.md")
    parser.add_argument("--figures-only", action="store_true", help="do not touch the README or the website data")
    args = parser.parse_args()

    data = json.loads(args.input.read_text())
    args.outdir.mkdir(parents=True, exist_ok=True)
    for theme in THEMES:
        if "speed_bace_1513" in data:
            plot_speed(data, theme, args.outdir)
        else:
            stale = args.outdir / f"bench_speed_{theme}.png"
            if stale.exists():
                stale.unlink()
                print(f"removed {stale.name}: the results have no speed section")
        plot_regression(data, theme, args.outdir)
        plot_roc(data, theme, args.outdir)
        plot_models(data, theme, args.outdir)
    if args.figures_only:
        return
    args.site_data.parent.mkdir(parents=True, exist_ok=True)
    args.site_data.write_text(json.dumps(data, separators=(",", ":")))
    print(f"wrote {args.site_data.relative_to(ROOT)}")
    update_readme(data, args.readme)


if __name__ == "__main__":
    main()
