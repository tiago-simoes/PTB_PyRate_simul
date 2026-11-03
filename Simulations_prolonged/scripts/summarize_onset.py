#!/usr/bin/env python3
"""
summarize_onset.py
==================

Measures WHEN the inferred extinction-rate peak starts and ends in PyRate RJMCMC
output (*_ex_rates.log), identically for the simulated data sets and for the
empirical synapsid run, and compares it with the simulated truth.
PROLONGED version: truth is mu = 0.10 everywhere except 0.28 in 255.90-249.90 Ma
(defaults --true_onset 255.90 --true_end 249.90). For the narrow run use
--true_onset 251.90 --true_end 250.90.

Metrics (posterior samples after burn-in; ages on a 0.05-Myr grid)
-------------------------------------------------------------------
For each posterior sample s, mu_s(t) is the RJMCMC extinction rate at age t.
  ref_s     mean of mu_s over the reference window (default 270.00-260.00 Ma)
  elevated  mu_s(t) >= FACTOR * ref_s  (default FACTOR = 1.5)
  block     the contiguous elevated interval containing the maximum of mu_s in --peak_win (260.00-244.00 Ma)
  onset_s   older edge of the block;   lead_s = onset_s - true_onset (> 0: rise starts BEFORE the true onset)
  end_s     younger edge of the block; lag_s  = true_end - end_s     (> 0: rates stay high AFTER the true end)
  onset/end are also reported as absolute ages (onset_age_*, end_age_*), comparable across scenarios.
Reported per data set: median and 95% interval of lead and lag, P(lead >= 1, 2, 3 Myr),
P(lag >= 1, 2, 3 Myr), the same two quantities on the posterior-mean curve,
  precursor_mu  mean mu over the 3 Myr before the true onset (truth = 0.10)
  peak_mu       mean mu over the true event                 (truth = 0.28 prolonged; 1.20 narrow)
  tail_mu       mean mu over the 3 Myr after the true end   (truth = 0.10)
and the same windows divided by ref (ratios).
  mu_<old>-<young>  mean mu over FIXED windows (--fixed_wins; default the narrow run's
                    precursor/peak/tail windows 254.90-251.90, 251.90-250.90, 250.90-247.90),
                    so narrow, prolonged and empirical can be compared on identical windows
                    (grid points strictly inside each window).
Also writes posterior mean / 95% HPD extinction rates through time (0.25-Myr grid),
the number of extinction-rate shifts per 1-Myr bin, and a comparison figure.

Usage
-----
python summarize_onset.py --sim_root outputs --truth_root input_data --outdir results \
    --empirical synapsida=<path>/combined_10_ex_rates.log
"""
import argparse, glob, os, re, sys
import numpy as np
import pandas as pd


def read_rj_log(fname, burnin=0.0):
    rows = []
    with open(fname) as fh:
        for line in fh:
            v = line.split()
            if not v:
                continue
            try:
                v = np.array(v, dtype=float)
            except ValueError:
                continue
            k = (len(v) + 1) // 2
            rows.append((v[:k], v[k:]))
    return rows[int(burnin * len(rows)):]


def rates_on_grid(rows, grid):
    out = np.empty((len(rows), len(grid)))
    neg = -np.asarray(grid)
    for i, (r, t) in enumerate(rows):
        out[i] = r[np.searchsorted(-t, neg, side="right")]
    return out


def hpd(x, mass=0.95):
    x = np.sort(x); n = len(x); k = max(1, int(np.floor(mass * n)))
    if n <= k:
        return x[0], x[-1]
    i = int(np.argmin(x[k:] - x[:n - k]))
    return x[i], x[i + k]


def block(mu, grid, ref, factor, peak_win):
    pw = (grid <= peak_win[0]) & (grid >= peak_win[1])
    ip = np.where(pw)[0][np.argmax(mu[pw])]
    elev = mu >= factor * ref
    if not elev[ip]:
        return np.nan, np.nan
    i = j = ip
    while i > 0 and elev[i - 1]:
        i -= 1
    while j < len(mu) - 1 and elev[j + 1]:
        j += 1
    return grid[i], grid[j]


def summarize(rows, A):
    grid = np.round(np.arange(A.grid[0], A.grid[1] - 1e-9, -0.05), 2)
    M = rates_on_grid(rows, grid)
    w = lambda lo_hi: (grid <= lo_hi[0]) & (grid >= lo_hi[1])
    ref = M[:, w(A.ref_win)].mean(1)
    be = np.array([block(M[s], grid, ref[s], A.factor, A.peak_win) for s in range(len(M))])
    lead = be[:, 0] - A.true_onset
    lag = A.true_end - be[:, 1]
    pm = M.mean(0)
    on_pm, end_pm = block(pm, grid, pm[w(A.ref_win)].mean(), A.factor, A.peak_win)
    pre = M[:, w((A.true_onset + 3.0, A.true_onset + 0.05))].mean(1)
    peak = M[:, w((A.true_onset - 0.05, A.true_end + 0.05))].mean(1)
    tail = M[:, w((A.true_end - 0.05, A.true_end - 3.0))].mean(1)
    ok = ~np.isnan(lead)
    P = lambda x, v: float(np.mean(np.where(ok, x, -99) >= v))
    q = lambda x, p: float(np.nanquantile(x, p)) if ok.any() else np.nan
    fixed = {"mu_%.2f-%.2f" % (o, y): float(M[:, w((o - 0.01, y + 0.01))].mean())
             for o, y in A.fixed_wins}
    oa = be[:, 0]; ea = be[:, 1]
    res = dict(n_samples=len(M),
               onset_age_median=q(oa, .5), onset_age_postmean=float(on_pm),
               end_age_median=q(ea, .5), end_age_postmean=float(end_pm),
               lead_median=q(lead, .5), lead_q025=q(lead, .025), lead_q975=q(lead, .975),
               P_lead_ge1=P(lead, 1), P_lead_ge2=P(lead, 2), P_lead_ge3=P(lead, 3),
               lag_median=q(lag, .5), lag_q025=q(lag, .025), lag_q975=q(lag, .975),
               P_lag_ge1=P(lag, 1), P_lag_ge2=P(lag, 2), P_lag_ge3=P(lag, 3),
               P_no_elevated_peak=float(np.mean(~ok)),
               lead_postmean=float(on_pm - A.true_onset), lag_postmean=float(A.true_end - end_pm),
               ref_mu=float(ref.mean()), precursor_mu=float(pre.mean()), peak_mu=float(peak.mean()),
               tail_mu=float(tail.mean()), precursor_ratio=float(np.mean(pre / ref)),
               peak_ratio=float(np.mean(peak / ref)), tail_ratio=float(np.mean(tail / ref)), **fixed)
    sub = np.isclose((grid * 4) % 1, 0) | np.isclose((grid * 4) % 1, 1)
    lohi = np.array([hpd(M[:, j]) for j in np.where(sub)[0]])
    rtt = pd.DataFrame(dict(age=grid[sub], mu_mean=pm[sub], mu_hpd_lo=lohi[:, 0], mu_hpd_hi=lohi[:, 1]))
    return res, rtt


def shift_freq(rows, true_onset):
    edges = np.round(np.arange(true_onset + 12, true_onset - 8 - 1e-9, -1.0), 2)
    cnt = np.zeros(len(edges) - 1)
    for r, t in rows:
        for x in t:
            j = np.searchsorted(-edges, -x) - 1
            if 0 <= j < len(cnt):
                cnt[j] += 1
    return pd.DataFrame(dict(bin_old=edges[:-1], bin_young=edges[1:], shifts_per_sample=cnt / len(rows)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sim_root", default="", help="<clade>/<treatment>/<simNNN>/**/*_ex_rates.log")
    p.add_argument("--truth_root", default="input_data", help="folder with <clade>/true_rates_<clade>.csv")
    p.add_argument("--empirical", action="append", default=[], help="clade=path/to/combined_ex_rates.log (already burnt-in)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--burnin", type=float, default=0.1)
    p.add_argument("--factor", type=float, default=1.5)
    p.add_argument("--ref_win", type=float, nargs=2, default=[270.0, 260.0])
    p.add_argument("--peak_win", type=float, nargs=2, default=[260.0, 244.0])
    p.add_argument("--true_onset", type=float, default=255.90)
    p.add_argument("--true_end", type=float, default=249.90)
    p.add_argument("--fixed_wins", type=str, default="254.90,251.90 251.90,250.90 250.90,247.90",
                   help="space-separated old,young windows for the fixed-window mean rates")
    p.add_argument("--grid", type=float, nargs=2, default=[278.0, 232.0], help="ages analysed (avoid the 280/230 edges)")
    p.add_argument("--plot", type=int, default=1)
    A = p.parse_args()
    A.fixed_wins = [tuple(float(x) for x in wv.split(",")) for wv in A.fixed_wins.split()]
    os.makedirs(A.outdir, exist_ok=True)

    per_run, per_set, rtts, sfs = [], [], [], []
    for item in A.empirical:
        clade, path = item.split("=", 1)
        rows = read_rj_log(path, 0.0)
        res, rtt = summarize(rows, A)
        res.update(clade=clade, treatment="empirical", sim="empirical", n_runs=1)
        per_set.append(res)
        rtt["clade"], rtt["treatment"], rtt["sim"] = clade, "empirical", "empirical"
        rtts.append(rtt)
        sf = shift_freq(rows, A.true_onset); sf["clade"], sf["treatment"], sf["sim"] = clade, "empirical", "empirical"
        sfs.append(sf)
        print("empirical", clade, {k: round(v, 2) for k, v in res.items() if isinstance(v, float)})

    if A.sim_root:
        groups = {}
        for f in sorted(glob.glob(os.path.join(A.sim_root, "*", "*", "sim*", "**", "*_ex_rates.log"), recursive=True)):
            if os.path.basename(f).startswith("combined_"):
                continue      # pooled copies of the replicate logs (-combLogRJ): skip to avoid double counting
            clade, treat, sim = os.path.relpath(f, A.sim_root).split(os.sep)[:3]
            groups.setdefault((clade, treat, sim), []).append(f)
        for (clade, treat, sim), files in sorted(groups.items()):
            pooled = []
            for f in files:
                rows = read_rj_log(f, A.burnin)
                if len(rows) < 10:
                    print("skipping (too few samples):", f)
                    continue
                m = re.search(r"_(\d+)_[^/]*_ex_rates\.log$", os.path.basename(f))
                res, _ = summarize(rows, A)
                res.update(clade=clade, treatment=treat, sim=sim, replicate=int(m.group(1)) if m else -1, file=f)
                per_run.append(res)
                pooled += rows
            if not pooled:
                continue
            res, rtt = summarize(pooled, A)
            res.update(clade=clade, treatment=treat, sim=sim, n_runs=len(files))
            per_set.append(res)
            rtt["clade"], rtt["treatment"], rtt["sim"] = clade, treat, sim
            rtts.append(rtt)
            sf = shift_freq(pooled, A.true_onset); sf["clade"], sf["treatment"], sf["sim"] = clade, treat, sim
            sfs.append(sf)
            print(clade, treat, sim, "runs=%d lead=%.2f lag=%.2f precursor_mu=%.2f tail_mu=%.2f"
                  % (len(files), res["lead_median"], res["lag_median"], res["precursor_mu"], res["tail_mu"]))
    if not per_set:
        sys.exit("no logs found")
    if per_run:
        pd.DataFrame(per_run).round(3).to_csv(os.path.join(A.outdir, "onset_per_run.csv"), index=False)
    pd.concat(sfs).round(3).to_csv(os.path.join(A.outdir, "shift_freq.csv"), index=False)
    ps = pd.DataFrame(per_set)
    lead = ["clade", "treatment", "sim", "n_runs", "n_samples"]
    ps = ps[lead + [c for c in ps.columns if c not in lead]].round(3)
    ps.to_csv(os.path.join(A.outdir, "onset_per_dataset.csv"), index=False)
    rt = pd.concat(rtts).round(3)
    rt.to_csv(os.path.join(A.outdir, "rtt_extinction_summary.csv"), index=False)

    sim = ps[ps.treatment != "empirical"]
    if len(sim):
        agg = sim.groupby(["clade", "treatment"]).agg(
            n_datasets=("sim", "count"),
            lead_median=("lead_median", "median"), lead_postmean=("lead_postmean", "median"),
            mean_P_lead_ge3=("P_lead_ge3", "mean"),
            lag_median=("lag_median", "median"), lag_postmean=("lag_postmean", "median"),
            mean_P_lag_ge3=("P_lag_ge3", "mean"),
            precursor_mu=("precursor_mu", "median"), peak_mu=("peak_mu", "median"),
            tail_mu=("tail_mu", "median"), ref_mu=("ref_mu", "median"),
            onset_age_postmean=("onset_age_postmean", "median"), end_age_postmean=("end_age_postmean", "median"),
            **{c: (c, "median") for c in sim.columns if c.startswith("mu_")}).reset_index().round(3)
        agg.to_csv(os.path.join(A.outdir, "onset_overview.csv"), index=False)
        print(agg.to_string())

    if A.plot:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            print("matplotlib not available: skipping plot")
            return
        colors = {"stageunc": "#c0504d", "exact": "#4f81bd"}
        labels = {"stageunc": "simulated, stage-level age uncertainty", "exact": "simulated, exact ages"}
        for clade in dict.fromkeys(rt.clade):
            fig, ax = plt.subplots(figsize=(7, 4.3))
            d = rt[rt.clade == clade]
            for (treat, s), gdf in d.groupby(["treatment", "sim"]):
                if treat == "empirical":
                    ax.fill_between(gdf.age, gdf.mu_hpd_lo, gdf.mu_hpd_hi, color="grey", alpha=0.25, lw=0)
                    ax.plot(gdf.age, gdf.mu_mean, color="black", lw=2.2, label="empirical", zorder=5)
                else:
                    ax.plot(gdf.age, gdf.mu_mean, color=colors.get(treat, "green"), lw=0.9, alpha=0.6)
            for treat in colors:
                if treat in set(d.treatment):
                    ax.plot([], [], color=colors[treat], label=labels[treat])
            truth = os.path.join(A.truth_root, clade, "true_rates_%s.csv" % clade)
            if os.path.exists(truth):
                tr = pd.read_csv(truth)
                ax.step(list(tr.age_old) + [tr.age_young.iloc[-1]], list(tr.mu_true) + [tr.mu_true.iloc[-1]],
                        where="post", color="orange", lw=1.4, ls="--", label="true extinction rate")
            ax.axvspan(A.true_onset, A.true_end, color="orange", alpha=0.12, lw=0)
            ax.set_xlim(A.grid[0], A.grid[1])
            ax.set_ylim(0, None)
            ax.set_xlabel("Age (Ma)"); ax.set_ylabel("Extinction rate"); ax.set_title(clade)
            ax.legend(fontsize=7, loc="upper left")
            fig.tight_layout()
            fig.savefig(os.path.join(A.outdir, "extinction_rtt_%s.pdf" % clade))
            plt.close(fig)
        print("plots saved")


if __name__ == "__main__":
    main()
