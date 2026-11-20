#!/usr/bin/env python3
"""
compare_narrow_prolonged.py
===========================
Direct comparison of the narrow (mu = 1.20 in 251.90-250.90 Ma) and prolonged (mu = 0.28 in
255.90-249.90 Ma) PTB simulations, under exact and stage-level-uncertain ages, with the
empirical synapsid RJMCMC run.

Inputs (all produced by summarize_onset.py with identical settings, 10% burn-in):
  results/onset_exact/, results/onset_stageunc/      prolonged, scored against the prolonged truth
  results/narrow_same_metrics/                      narrow + empirical, scored against the narrow truth
Outputs (results/):
  comparison_narrow_vs_prolonged.csv        one row per scenario x treatment (+ empirical)
  comparison_windows_per_dataset.csv        window means per simulated data set
  comparison_extinction_narrow_vs_prolonged.pdf/.png/.svg

Window means are averages of the posterior-mean extinction rate on the 0.25-Myr grid of
rtt_extinction_summary.csv (grid points strictly inside each window). Windows are chosen so that
each is either elevated or background in each scenario:
  258.90-255.90  before both events            truth narrow 0.10, prolonged 0.10
  255.90-251.90  prolonged only                truth 0.10 / 0.28
  251.90-250.90  both (Siberian Traps onset)    truth 1.20 / 0.28
  250.90-249.90  prolonged only                truth 0.10 / 0.28
  249.90-246.90  after both events             truth 0.10 / 0.10
Onset/end ages are the edges of the elevated block (mu >= 1.5 x mean mu over 270-260 Ma that
contains the rate maximum), on the posterior-mean curve and as the median over posterior samples.
"""
import os
import numpy as np
import pandas as pd

R = "results"
WINS = [(258.90, 255.90), (255.90, 251.90), (251.90, 250.90), (250.90, 249.90), (249.90, 246.90)]
TRUTH = {"narrow": [0.10, 0.10, 1.20, 0.10, 0.10], "prolonged": [0.10, 0.28, 0.28, 0.28, 0.10]}
wname = lambda o, y: "win_mu_%.2f-%.2f" % (o, y)

ps_n = pd.read_csv(os.path.join(R, "narrow_same_metrics", "onset_per_dataset.csv"))
rt_n = pd.read_csv(os.path.join(R, "narrow_same_metrics", "rtt_extinction_summary.csv"))
ps_p = pd.concat([pd.read_csv(os.path.join(R, "onset_%s" % t, "onset_per_dataset.csv")) for t in ("exact", "stageunc")])
rt_p = pd.concat([pd.read_csv(os.path.join(R, "onset_%s" % t, "rtt_extinction_summary.csv")) for t in ("exact", "stageunc")])
ps_n["scenario"] = np.where(ps_n.treatment == "empirical", "empirical", "narrow")
rt_n["scenario"] = np.where(rt_n.treatment == "empirical", "empirical", "narrow")
ps_p["scenario"] = "prolonged"; rt_p["scenario"] = "prolonged"
ps = pd.concat([ps_n, ps_p], ignore_index=True)
rt = pd.concat([rt_n, rt_p], ignore_index=True)

# window means per data set
rows = []
for (sc, tr, sim), g in rt.groupby(["scenario", "treatment", "sim"]):
    r = dict(scenario=sc, treatment=tr, sim=sim)
    for o, y in WINS:
        m = (g.age < o - 1e-6) & (g.age > y + 1e-6)
        r[wname(o, y)] = g.mu_mean[m].mean()
    rows.append(r)
win = pd.DataFrame(rows).round(3)
win.to_csv(os.path.join(R, "comparison_windows_per_dataset.csv"), index=False)

ps = ps.merge(win, on=["scenario", "treatment", "sim"])
order = [("narrow", "exact"), ("prolonged", "exact"), ("narrow", "stageunc"), ("prolonged", "stageunc"), ("empirical", "empirical")]
cols = ["onset_age_postmean", "onset_age_median", "end_age_postmean", "end_age_median", "P_no_elevated_peak", "ref_mu"] + [wname(*w) for w in WINS]
out = []
for sc, tr in order:
    g = ps[(ps.scenario == sc) & (ps.treatment == tr)]
    r = dict(scenario=sc, treatment=tr, n_datasets=len(g))
    for c in cols:
        r[c] = g[c].median()
        if len(g) > 1:
            r[c + "_min"], r[c + "_max"] = g[c].min(), g[c].max()
    out.append(r)
for sc in ("narrow", "prolonged"):
    r = dict(scenario=sc, treatment="truth", n_datasets=0, ref_mu=0.10,
             onset_age_postmean=251.90 if sc == "narrow" else 255.90, onset_age_median=np.nan,
             end_age_postmean=250.90 if sc == "narrow" else 249.90, end_age_median=np.nan)
    r.update({wname(*w): v for w, v in zip(WINS, TRUTH[sc])})
    out.append(r)
cmp_ = pd.DataFrame(out)
lead = ["scenario", "treatment", "n_datasets"] + cols
cmp_ = cmp_[lead + [c for c in cmp_.columns if c not in lead]].round(3)
cmp_.to_csv(os.path.join(R, "comparison_narrow_vs_prolonged.csv"), index=False)
print(cmp_[lead].to_string())

# ------------------------------------------------------------------ figure
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["svg.fonttype"] = "none"   # keep SVG text as editable text, not outlines

col = {"narrow": "#2b6cb0", "prolonged": "#c0392b"}
lab = {"narrow": "narrow (1.20, 251.90-250.90 Ma)", "prolonged": "prolonged (0.28, 255.90-249.90 Ma)"}
tsteps = {"narrow": ([262, 251.9, 251.9, 250.9, 250.9, 240], [0.1, 0.1, 1.2, 1.2, 0.1, 0.1]),
          "prolonged": ([262, 255.9, 255.9, 249.9, 249.9, 240], [0.1, 0.1, 0.28, 0.28, 0.1, 0.1])}
emp = rt[rt.scenario == "empirical"].sort_values("age")
fig, axes = plt.subplots(1, 2, figsize=(12, 5.4), sharey=True)
for ax, tr, title in zip(axes, ("exact", "stageunc"), ("exact ages", "stage-level age uncertainty")):
    ax.fill_between(emp.age, emp.mu_hpd_lo, emp.mu_hpd_hi, color="grey", alpha=0.22, lw=0)
    ax.plot(emp.age, emp.mu_mean, color="black", lw=2.0, label="empirical synapsids (posterior mean, 95% HPD)")
    for sc in ("narrow", "prolonged"):
        g = rt[(rt.scenario == sc) & (rt.treatment == tr)]
        piv = g.pivot_table(index="age", columns="sim", values="mu_mean").sort_index()
        ax.fill_between(piv.index, piv.min(1), piv.max(1), color=col[sc], alpha=0.15, lw=0)
        ax.plot(piv.index, piv.mean(1), color=col[sc], lw=2.2, label="simulated %s: mean of 10 posterior means (range)" % sc)
        ax.plot(*tsteps[sc], color=col[sc], ls="--", lw=1.2, label="true rate, %s" % lab[sc])
    ax.axvline(251.90, color="k", ls=":", lw=0.8)
    ax.set_xlim(262, 240); ax.set_ylim(0, 1.0)
    ax.set_xticks(np.arange(260, 239, -4)); ax.set_xticks(np.arange(262, 239, -1), minor=True)
    ax.set_title(title); ax.set_xlabel("Age (Ma)")
axes[0].set_ylabel("Extinction rate")
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, fontsize=8, loc="lower center", ncol=3, frameon=False)
fig.suptitle("Narrow vs prolonged simulated extinction (synapsid-like data, RJMCMC); dotted line: 251.90 Ma", fontsize=10)
fig.text(0.99, 0.965, "y-axis clipped at 1.0", ha="right", fontsize=7.5, color="#444444")
fig.tight_layout(rect=(0, 0.11, 1, 0.95))
for ext in ("pdf", "png", "svg"):
    fig.savefig(os.path.join(R, "comparison_extinction_narrow_vs_prolonged.%s" % ext), dpi=130)
print("figure written")
