#!/usr/bin/env python3
"""
combine_rtt_plots.py
====================
Combines the rates-through-time plots that PyRate (-plotRJ) wrote for each simulated
data set (outputs/<clade>/<treatment>/simNNN/pyrate_mcmc_logs/RTT_plots.r) into one
summary figure, with the true simulated rates overlaid.

The values are read directly from each RTT_plots.r, i.e. exactly what is drawn in the
individual RTT_plots.pdf files (posterior mean and 95% HPD of the rates, and frequency of
rate shifts per time bin). Curves are interpolated onto a common 0.05-Myr age grid.

The time axis shows 262-240 Ma (--xlim), with minor ticks every 1 Myr and labels every
4 Myr aligned on 252 Ma (--minor_tick, --label_every, --label_anchor).
Note: PyRate evaluates these curves on a ~0.5-Myr grid, which blurs the timing of rate
shifts by up to ~0.5 Myr. For timing statistics use summarize_onset.py, which reads the
raw *_ex_rates.log samples.

Usage (from the Simulations_prolonged/ folder; true event 255.90-249.90 Ma by default):
    python3 scripts/combine_rtt_plots.py --treatment exact
    python3 scripts/combine_rtt_plots.py --treatment stageunc
"""
import argparse, glob, os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["svg.fonttype"] = "none"   # SVG text stays editable text
from matplotlib.ticker import FixedLocator, MultipleLocator, FormatStrFormatter

VEC = re.compile(r"^\s*([A-Za-z_]+)\s*=\s*c\((.*)\)\s*$")
SCAL = re.compile(r"^\s*(bf2|bf6)\s*=\s*([-0-9.eE+]+)\s*$")
ORDER = ["speciation", "extinction", "net", "longevity"]


def parse_rtt(path):
    """vectors of each block of a PyRate RTT_plots.r file; ages returned as positive Ma"""
    blocks = {k: {} for k in ORDER}
    bf, k = {}, -1
    with open(path) as fh:
        for line in fh:
            m = VEC.match(line)
            if m:
                name = m.group(1).replace("net_", "")
                if name == "time":
                    k += 1
                vals = np.array([np.nan if v.strip() in ("NA", "NaN", "nan") else float(v)
                                 for v in m.group(2).split(",")])
                if name in ("time", "mids"):
                    vals = -vals
                blocks[ORDER[k]][name] = vals
                continue
            m = SCAL.match(line)
            if m:
                bf[m.group(1)] = float(m.group(2))
    return blocks, bf


def on_grid(age, y, grid):
    o = np.argsort(age)
    ok = ~np.isnan(y[o])
    return np.interp(grid, age[o][ok], y[o][ok], left=np.nan, right=np.nan)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", default="outputs/synapsida")
    p.add_argument("--treatment", default="exact")
    p.add_argument("--truth", default="input_data/synapsida/true_rates_synapsida.csv")
    p.add_argument("--outdir", default="results")
    p.add_argument("--prefix", default="", help="prefix for output file names, e.g. narrow_ or prolonged_")
    p.add_argument("--formats", nargs="+", default=["pdf", "png"], help="output formats (pdf png svg)")
    p.add_argument("--title", type=int, default=1, help="0: no figure title (caption goes in the figure legend)")
    p.add_argument("--name", default="", help="output base name (overrides <prefix>combined_RTT_<treatment>)")
    p.add_argument("--width_mm", type=float, default=0,
                   help=">0: journal style (Nature): figure this wide, Arial, small fonts, bold a-f panel labels")
    p.add_argument("--panel_label_size", type=float, default=12)
    p.add_argument("--png_dpi", type=float, default=110)
    p.add_argument("--xlim", type=float, nargs=2, default=[262.0, 240.0], help="time axis (old, young) in Ma")
    p.add_argument("--minor_tick", type=float, default=1.0, help="Myr between minor ticks")
    p.add_argument("--label_every", type=float, default=4.0, help="Myr between labelled ticks")
    p.add_argument("--label_anchor", type=float, default=252.0, help="age that must carry a label")
    p.add_argument("--true_onset", type=float, default=255.90)
    p.add_argument("--true_end", type=float, default=249.90)
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    nature = a.width_mm > 0
    if nature:
        # Arial everywhere. Liberation Sans has Arial's exact metrics and is used only if Arial is not
        # installed; SVG text is written with font-family Arial (see below), so it renders in Arial.
        plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"],
                             "font.size": 6, "axes.labelsize": 6.5, "xtick.labelsize": 5.5, "ytick.labelsize": 5.5,
                             "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                             "xtick.minor.width": 0.4, "ytick.major.size": 2.5, "xtick.major.pad": 1.5,
                             "ytick.major.pad": 1.5, "axes.labelpad": 2, "legend.handlelength": 1.6,
                             "mathtext.fontset": "custom", "mathtext.rm": "Arial", "pdf.fonttype": 42})
        W = a.width_mm / 25.4
        Z = dict(fig=(W, W * 1.22), lw_sim=0.45, lw_mean=1.2, lw_true=0.8, lw_ref=0.5, ms=1.0, bar=0.42,
                 leg=5, tick_maj=2.5, tick_min=1.5, sim_ncol=5, rect=(0, 0.105, 1, 1))
    else:
        Z = dict(fig=(11, 13), lw_sim=0.8, lw_mean=2.4, lw_true=1.6, lw_ref=0.8, ms=2.2, bar=0.42,
                 leg=8, tick_maj=6, tick_min=3, sim_ncol=None, rect=(0, 0.035, 1, 0.965 if a.title else 1))

    files = sorted(glob.glob(os.path.join(a.root, a.treatment, "sim*", "pyrate_mcmc_logs", "RTT_plots.r")))
    if not files:
        raise SystemExit("no RTT_plots.r found under %s/%s" % (a.root, a.treatment))
    sims = [f.split(os.sep)[-3] for f in files]
    parsed = [parse_rtt(f) for f in files]

    lo = max(b["speciation"]["time"].min() for b, _ in parsed)
    hi = min(b["speciation"]["time"].max() for b, _ in parsed)
    grid = np.round(np.arange(np.floor(hi * 20) / 20, np.ceil(lo * 20) / 20 - 1e-9, -0.05), 2)

    G = {}   # G[block][field] -> (n_sims x n_grid)
    for blk in ORDER:
        G[blk] = {fld: np.array([on_grid(b[blk]["time"], b[blk][fld], grid) for b, _ in parsed])
                  for fld in ("rate", "minHPD", "maxHPD")}
    # shift frequencies: sum per sim into common 0.5-Myr bins
    sbin = np.arange(np.ceil(grid[0] * 2) / 2, np.floor(grid[-1] * 2) / 2 - 1e-9, -0.5)
    smid = (sbin[:-1] + sbin[1:]) / 2
    S = {}
    for blk in ("speciation", "extinction"):
        mat = np.zeros((len(parsed), len(smid)))
        for i, (b, _) in enumerate(parsed):
            j = np.searchsorted(-sbin, -b[blk]["mids"]) - 1
            ok = (j >= 0) & (j < len(smid))
            np.add.at(mat[i], j[ok], b[blk]["counts"][ok])
        S[blk] = mat
    bf2 = np.mean([bf["bf2"] for _, bf in parsed])
    bf6 = np.mean([bf["bf6"] for _, bf in parsed])

    # truth
    tr = pd.read_csv(a.truth)
    t_age = np.r_[tr.age_old.to_numpy(), tr.age_young.iloc[-1]]
    t_lam = np.r_[tr.lambda_true.to_numpy(), tr.lambda_true.iloc[-1]]
    t_mu = np.r_[tr.mu_true.to_numpy(), tr.mu_true.iloc[-1]]
    truth = {"speciation": t_lam, "extinction": t_mu, "net": t_lam - t_mu, "longevity": 1 / t_mu}

    # ------------------------------------------------------------------ plotting
    cols = plt.cm.tab10(np.linspace(0, 1, 10))
    info = {"speciation": ("Speciation rate", "#4c4cec"), "extinction": ("Extinction rate", "#e34a33"),
            "net": ("Net diversification rate", "#504A4B"), "longevity": ("Mean longevity (Myr)", "#756bb1")}
    label_t = {"exact": "exact ages", "stageunc": "stage-level age uncertainty"}.get(a.treatment, a.treatment)

    def rate_panel(ax, blk, xl):
        ylab, col = info[blk]
        R = G[blk]
        keep = (grid <= xl[0]) & (grid >= xl[1])
        ax.fill_between(grid, np.nanmean(R["minHPD"], 0), np.nanmean(R["maxHPD"], 0), color=col, alpha=0.18, lw=0,
                        label="mean 95% HPD across data sets")
        for i in range(len(sims)):
            ax.plot(grid, R["rate"][i], color=cols[i % 10], lw=Z["lw_sim"], alpha=0.8)
        ax.plot(grid, np.nanmean(R["rate"], 0), color=col, lw=Z["lw_mean"], label="mean of posterior means")
        ax.step(t_age, truth[blk], where="post", color="orange", ls="--", lw=Z["lw_true"], label="true rate")
        vals = np.r_[np.nanmean(R["maxHPD"], 0)[keep], np.nanmean(R["minHPD"], 0)[keep],
                     R["rate"][:, keep].ravel(), truth[blk][(t_age <= xl[0]) & (t_age >= xl[1])]]
        vals = vals[np.isfinite(vals)]
        if blk == "net":
            pad = 0.05 * (vals.max() - vals.min())
            ax.set_ylim(vals.min() - pad, vals.max() + pad)
            ax.axhline(0, color="k", ls=":", lw=Z["lw_ref"])
        else:
            ax.set_ylim(0, vals.max() * 1.05)
        ax.set_ylabel(ylab)

    def shift_panel(ax, blk, xl):
        col = info[blk][1]
        m = S[blk].mean(0)
        keep = (smid <= xl[0]) & (smid >= xl[1])
        ax.bar(smid, m, width=Z["bar"], color=col, alpha=0.75, label="mean across data sets")
        for i in range(len(sims)):
            ax.plot(smid, S[blk][i], ls="none", marker="o", ms=Z["ms"], mew=0, color=cols[i % 10], alpha=0.7)
        ax.axhline(bf2, ls="--", color="k", lw=Z["lw_ref"])
        ax.axhline(bf6, ls="--", color="k", lw=Z["lw_ref"])
        top = max(S[blk][:, keep].max() if keep.any() else 0, bf6) * 1.1
        ax.set_ylim(0, top)
        ax.set_ylabel(("%s-rate shift frequency" % blk.capitalize()) if nature else ("Frequency of %s-rate shifts" % blk))

    xl = (max(a.xlim), min(a.xlim))
    k0 = np.ceil((xl[1] - a.label_anchor) / a.label_every)
    k1 = np.floor((xl[0] - a.label_anchor) / a.label_every)
    major = a.label_anchor + a.label_every * np.arange(k0, k1 + 1)

    fig, axes = plt.subplots(3, 2, figsize=Z["fig"])
    rate_panel(axes[0, 0], "speciation", xl); shift_panel(axes[0, 1], "speciation", xl)
    rate_panel(axes[1, 0], "extinction", xl); shift_panel(axes[1, 1], "extinction", xl)
    rate_panel(axes[2, 0], "net", xl); rate_panel(axes[2, 1], "longevity", xl)
    for ax in axes.ravel():
        ax.set_xlim(xl[0], xl[1])
        ax.xaxis.set_major_locator(FixedLocator(major))
        ax.xaxis.set_major_formatter(FormatStrFormatter("%g"))
        ax.xaxis.set_minor_locator(MultipleLocator(a.minor_tick))
        ax.tick_params(axis="x", which="major", length=Z["tick_maj"])
        ax.tick_params(axis="x", which="minor", length=Z["tick_min"])
        ax.axvspan(a.true_onset, a.true_end, color="orange", alpha=0.15, lw=0)
        ax.set_xlabel("Age (Ma)")
    if not nature:
        axes[1, 0].legend(fontsize=Z["leg"], loc="upper left")
        axes[1, 1].legend(fontsize=Z["leg"], loc="upper left")
    else:
        # shared key below the panels (keeps all data visible); line/bar colour follows each panel
        from matplotlib.patches import Patch
        key = [Patch(facecolor="0.6", alpha=0.35, lw=0), plt.Line2D([], [], color="0.35", lw=Z["lw_mean"]),
               plt.Line2D([], [], color="orange", ls="--", lw=Z["lw_true"]), Patch(facecolor="0.45", alpha=0.75, lw=0),
               plt.Line2D([], [], color="k", ls="--", lw=Z["lw_ref"])]
        fig.legend(key, ["mean 95% HPD across data sets", "mean of posterior means", "true rate",
                         "mean shift frequency across data sets", "BF = 2 and 6"],
                   fontsize=Z["leg"], ncol=3, loc="lower center", bbox_to_anchor=(0.5, 0.058), frameon=False,
                   columnspacing=1.2)
    hs = [plt.Line2D([], [], color=cols[i % 10], lw=1.2 if not nature else 0.8) for i in range(len(sims))]
    fig.legend(hs, sims, fontsize=Z["leg"], ncol=Z["sim_ncol"] or len(sims), loc="lower center", frameon=False,
               title="posterior mean, per data set", title_fontsize=Z["leg"],
               columnspacing=1.2 if nature else 2.0)
    if a.title:
        fig.suptitle("%d simulated data sets, %s\nshaded orange: true elevated extinction %.2f-%.2f Ma; "
                     "dashed lines in shift panels: BF = 2 and 6 thresholds" % (len(sims), label_t, a.true_onset, a.true_end), fontsize=10)
    fig.tight_layout(rect=Z["rect"], h_pad=0.8 if nature else None, w_pad=1.2 if nature else None)
    if nature:
        # bold lower-case panel labels above the top-left corner of each panel, aligned with the left edge of
        # the y-axis label; added as axes text so that tight_layout makes room for them (two passes to align)
        labs = []
        for lab, ax in zip("abcdef", axes.ravel()):
            labs.append(ax.text(0, 1.0, lab, transform=ax.transAxes, fontsize=a.panel_label_size,
                                fontweight="bold", ha="left", va="bottom"))
        for _ in range(3):
            r = fig.canvas.get_renderer()
            for t, ax in zip(labs, axes.ravel()):
                x0 = min(e.get_window_extent(r).x0 for e in [ax.yaxis.label] + ax.get_yticklabels())
                bb = ax.get_window_extent(r)
                t.set_x((x0 - bb.x0) / bb.width)
                t.set_y(1.0 + 2.0 / bb.height * (fig.dpi / 72.0))
            fig.tight_layout(rect=Z["rect"], h_pad=0.6, w_pad=1.2)
    base = os.path.join(a.outdir, a.name or "%scombined_RTT_%s" % (a.prefix, a.treatment))
    for ext in a.formats:
        fig.savefig("%s.%s" % (base, ext), dpi=a.png_dpi if ext == "png" else None)
        if ext == "svg" and nature:
            # declare Arial as the SVG font (metrics identical to Liberation Sans, if that was the fallback)
            t = open("%s.svg" % base).read().replace("Liberation Sans", "Arial")
            open("%s.svg" % base, "w").write(t)
    plt.close(fig)
    print("written:", base + "." + "/.".join(a.formats))


if __name__ == "__main__":
    main()
