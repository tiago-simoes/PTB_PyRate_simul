#!/usr/bin/env python3
"""
simulate_ptb_pulse.py
=====================

Null-model simulations for the response to reviewers. Question: can stage-level
fossil age uncertainty make inferred extinction rates rise BEFORE the true onset
of a mass extinction, or stay elevated AFTER it has ended (i.e. a spurious
protracted extinction into the Triassic)?

PROLONGED-EVENT VERSION (Simulations_prolonged). Same protocol and parameters as
Simulations_narrow, except that the elevated extinction spans six 1-Myr bins,
255.90-249.90 Ma (starting 4 Myr before the Siberian Traps at 251.90), with
mu = 0.28 instead of 1.20 in one bin. 0.28 = (5 x 0.10 + 1.20) / 6, so both
scenarios have the same integrated extinction hazard (1.7) over 255.90-249.90 Ma
and therefore the same expected diversity loss; they differ only in how the
extinction is spread in time. (mu = 1.20 over 6 Myr kills the clade in ~93% of
replicates.)

The birth-death parameters are FIXED (not taken from the empirical estimates),
so that variation among simulated data sets comes from sampling and age
uncertainty only:
    speciation  lambda = 0.15 in all time bins
    extinction  mu     = 0.10 in all time bins, except
                mu     = 0.28 in 255.90-249.90 Ma  (kills ~81% of lineages alive at 255.90;
                                                    Siberian Traps onset at 251.90 lies inside)
    time span   280-230 Ma
    preservation: one constant rate across time and lineages (no heterogeneity).

Empirical (Synapsida) information is used ONLY for the fossil record properties:
  * the catalogue of stratigraphic age ranges (age_max, age_min) and their
    frequencies -> stage/sub-stage level age uncertainty;
  * how often occurrences of the same genus share one range;
  * occurrences per genus (used once to set the constant preservation rate).

Steps
 1. simulate a birth-death process with the rates above (exact, piecewise-constant hazards);
 2. simulate occurrences as a homogeneous Poisson process (rate q) along each lineage;
 3. give each occurrence an empirical age range containing its true age, with
    P(range | t) proportional to n_range / width_range. Ranges are drawn once per
    genus x finest stratigraphic unit, and with probability `stick` a genus re-uses a
    range it already has (calibrated to the empirical shared-range fraction);
 4. accept a data set only if it has between --min_occ and --max_occ occurrences
    (default 2,500-3,000);
 5. write per data set:
      simNNN_stageunc.txt          PyRate table (Species Status min_age max_age)
      simNNN_stageunc_PyRate.py    10 uniform age replicates (= extract.ages(replicates=10))
      simNNN_exact_PyRate.py       control: true occurrence ages, 1 replicate
      simNNN_true_ts_te.txt        true origination/extinction times of all lineages
      simNNN_occurrences.txt       true age and assigned range of every occurrence
    plus true_rates_synapsida.csv, settings_synapsida.json and
    simulated_dataset_summary_synapsida.csv.
All ages are written with two decimals.

Requires numpy and pandas.
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd

ND = 2                      # decimals for all ages
CLADE = "synapsida"


# ----------------------------------------------------------------------------
# rates and hazards
# ----------------------------------------------------------------------------
def true_rates(t_root, t_end, lam, mu, mu_peak, peak_old, peak_young):
    """1-Myr bins aligned to peak_old (old -> young) with lambda and mu per bin"""
    up = peak_old + np.arange(0, int(t_root - peak_old) + 2)
    lo = peak_old - np.arange(1, int(peak_old - t_end) + 2)
    edges = np.concatenate([[t_root], up[up < t_root], lo[lo > t_end], [t_end]])
    edges = np.unique(np.round(edges, ND))[::-1]
    mid = (edges[:-1] + edges[1:]) / 2
    m = np.where((mid < peak_old) & (mid > peak_young), mu_peak, mu)
    l = np.full(len(mid), lam)
    return edges, l, m


class PiecewiseHazard:
    def __init__(self, breaks, rates):
        self.b = np.asarray(breaks, float)          # decreasing ages
        self.r = np.asarray(rates, float)
        dt = self.b[:-1] - self.b[1:]
        self.cum = np.concatenate([[0.0], np.cumsum(self.r * dt)])

    def H(self, t):
        i = np.clip(np.searchsorted(-self.b, -t, side="right") - 1, 0, len(self.r) - 1)
        return self.cum[i] + self.r[i] * (self.b[i] - t)

    def inv(self, h):
        if h >= self.cum[-1]:
            return -np.inf
        i = np.searchsorted(self.cum, h, side="right") - 1
        while self.r[i] == 0 and i < len(self.r) - 1:
            i += 1
        return self.b[i] - (h - self.cum[i]) / self.r[i]


def simulate_bd(rng, Hlam, Hmu, t_root, t_end, n0, max_lineages=20000):
    ts, te = [], []
    queue = [t_root] * n0
    while queue:
        b = queue.pop()
        d = max(Hmu.inv(Hmu.H(b) + rng.exponential()), t_end)   # alive at t_end -> truncated
        ts.append(b); te.append(d)
        h, hd = Hlam.H(b), Hlam.H(d)
        while True:
            h += rng.exponential()
            if h >= hd:
                break
            queue.append(Hlam.inv(h))
        if len(ts) > max_lineages:
            return None, None
    return np.array(ts), np.array(te)


def sample_fossils(rng, ts, te, q):
    """homogeneous Poisson sampling, rate q per lineage-Myr; returns (lineage idx, true age)"""
    n = rng.poisson(q * (ts - te))
    li = np.repeat(np.arange(len(ts)), n)
    t = rng.uniform(te[li], ts[li])
    return li, t


# ----------------------------------------------------------------------------
# empirical age-range catalogue
# ----------------------------------------------------------------------------
class RangeCatalog:
    def __init__(self, occ_csv):
        d = pd.read_csv(occ_csv)
        d["age_max"] = d.age_max.round(ND)
        d["age_min"] = d.age_min.round(ND)
        t = d.groupby(["age_max", "age_min"]).size().reset_index(name="n")
        self.amax = t.age_max.to_numpy(float)
        self.amin = t.age_min.to_numpy(float)
        self.n = t.n.to_numpy(float)
        self.w = self.n / (self.amax - self.amin)
        self.raw = d
        self.bounds = np.unique(np.concatenate([self.amax, self.amin]))[::-1]   # finest units

    def gaps(self, t_old, t_young):
        g = np.arange(t_young + 0.005, t_old, 0.01)
        cov = np.array([np.any((self.amin < x) & (self.amax >= x)) for x in g])
        return g[~cov]

    def draw_clustered(self, rng, lin, t, stick):
        b = self.bounds
        u = np.searchsorted(-b, -np.asarray(t), side="right") - 1
        amax_o = np.empty(len(t)); amin_o = np.empty(len(t))
        groups = {}
        for i in rng.permutation(len(t)):
            groups.setdefault((lin[i], u[i]), []).append(i)
        used = {}
        for (L, uu), idx in groups.items():
            contains = (self.amin <= b[uu + 1] + 1e-9) & (self.amax >= b[uu] - 1e-9)
            prev = [j for j in used.get(L, []) if contains[j]]
            if prev and rng.random() < stick:
                j = prev[rng.integers(len(prev))]
            else:
                p = self.w * contains
                j = rng.choice(len(p), p=p / p.sum())
                used.setdefault(L, []).append(j)
            amax_o[idx] = self.amax[j]; amin_o[idx] = self.amin[j]
        return amax_o, amin_o


def shared_range_fraction(species, amax, amin):
    """fraction of same-genus occurrence pairs with overlapping ranges whose ranges are identical"""
    df = pd.DataFrame(dict(sp=species, a=amax, m=amin))
    same = tot = 0
    for _, x in df.groupby("sp"):
        if len(x) < 2:
            continue
        a, m = x.a.to_numpy(), x.m.to_numpy()
        iu = np.triu_indices(len(a), 1)
        ov = (np.minimum(a[:, None], a[None, :]) > np.maximum(m[:, None], m[None, :]))[iu]
        idn = ((a[:, None] == a[None, :]) & (m[:, None] == m[None, :]))[iu]
        tot += ov.sum(); same += (idn & ov).sum()
    return same / tot if tot else np.nan


# ----------------------------------------------------------------------------
# PyRate input writer (mirrors pyrate_utilities.r::extract.ages)
# ----------------------------------------------------------------------------
def write_pyrate_py(outfile, taxa, ages_per_rep, fname):
    fmt = "%." + str(ND) + "f"
    with open(outfile, "w") as fh:
        fh.write("#!/usr/bin/env python\nfrom numpy import * \n\n")
        for j, ages in enumerate(ages_per_rep, start=1):
            fh.write("\ndata_%s=[" % j)
            fh.write(",\n".join("array([%s])" % ",".join(fmt % x for x in ages[sp]) for sp in taxa) + "\n")
            fh.write("]\n\n")
        nrep = len(ages_per_rep)
        fh.write("d=[%s]\n" % ", ".join("data_%s" % j for j in range(1, nrep + 1)))
        fh.write("names=[%s]\n" % ", ".join("'%s_%s'" % (fname, j) for j in range(1, nrep + 1)))
        fh.write("def get_data(i): return d[i]\n")
        fh.write("def get_out_name(i): return  names[i]\n")
        fh.write("taxa_names=['%s']\n" % "','".join(taxa))
        fh.write("def get_taxa_names(): return taxa_names\n")


# ----------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--occ", required=True, help="empirical cleaned synapsid occurrences (genus, age_max, age_min)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--n_sims", type=int, default=10)
    p.add_argument("--n_reps", type=int, default=10, help="age-randomised replicates per data set")
    p.add_argument("--seed", type=int, default=101)
    p.add_argument("--t_root", type=float, default=280.0)
    p.add_argument("--t_end", type=float, default=230.0)
    p.add_argument("--lam", type=float, default=0.15)
    p.add_argument("--mu", type=float, default=0.10)
    p.add_argument("--mu_peak", type=float, default=0.28)
    p.add_argument("--peak_old", type=float, default=255.90)
    p.add_argument("--peak_young", type=float, default=249.90)
    p.add_argument("--q", type=float, default=None,
                   help="constant preservation rate; default: set once so that occurrences/genus match the empirical data")
    p.add_argument("--max_occ", type=int, default=3000)
    p.add_argument("--min_occ", type=int, default=2500)
    p.add_argument("--n0", type=int, default=None, help="lineages at t_root (default: tuned to the occurrence target)")
    p.add_argument("--stick", type=float, default=-1, help="-1: calibrate to the empirical shared-range fraction")
    p.add_argument("--max_tries", type=int, default=20000)
    a = p.parse_args()

    rng = np.random.default_rng(a.seed)
    cat = RangeCatalog(a.occ)
    g = cat.gaps(a.t_root, a.t_end)
    if len(g):
        sys.exit("empirical ranges leave gaps in %s-%s Ma: %s" % (a.t_root, a.t_end, g[:10]))

    edges, lam, mu = true_rates(a.t_root, a.t_end, a.lam, a.mu, a.mu_peak, a.peak_old, a.peak_young)
    Hlam = PiecewiseHazard(edges, lam)
    Hmu = PiecewiseHazard(edges, mu)
    kill = 1 - np.exp(-a.mu_peak * (a.peak_old - a.peak_young))

    emp_ng = int(cat.raw.genus.nunique()); emp_no = int(len(cat.raw))
    emp_opg = emp_no / emp_ng
    emp_shared = shared_range_fraction(cat.raw.genus.to_numpy(), cat.raw.age_max.to_numpy(), cat.raw.age_min.to_numpy())
    print("empirical synapsida: %d genera, %d occurrences (%.2f per genus), shared-range fraction %.3f"
          % (emp_ng, emp_no, emp_opg, emp_shared), flush=True)

    cdir = os.path.join(a.outdir, CLADE)
    os.makedirs(cdir, exist_ok=True)
    pd.DataFrame(dict(age_old=edges[:-1], age_young=edges[1:], lambda_true=lam, mu_true=mu)
                 ).to_csv(os.path.join(cdir, "true_rates_%s.csv" % CLADE), index=False, float_format="%.2f")

    def bd_and_fossils(n0, q):
        ts, te = simulate_bd(rng, Hlam, Hmu, a.t_root, a.t_end, n0)
        if ts is None:
            return None
        sp, ta = sample_fossils(rng, ts, te, q)
        return (ts, te, sp, ta) if len(sp) else None

    # 1) constant preservation rate: occurrences per sampled genus as in the empirical data
    q = a.q
    if q is None:
        q = 1.0
        for it in range(8):
            r = []
            for _ in range(25):
                x = bd_and_fossils(10, q)
                if x and len(np.unique(x[2])) > 20:
                    r.append(len(x[2]) / len(np.unique(x[2])))
            f = np.median(r) / emp_opg
            print("  q=%.3f: occurrences per genus sim/emp = %.3f" % (q, f), flush=True)
            if abs(f - 1) < 0.02:
                break
            q /= f ** 1.5          # occ/genus responds sub-linearly to q
        q = round(q, 2)
    print("constant preservation rate q = %.2f" % q, flush=True)

    # 2) lineages at the root, so that data sets fall in the occurrence window
    target = (a.min_occ + a.max_occ) / 2
    n0 = a.n0
    if n0 is None:
        best = None
        for cand in range(2, 200, 2):
            sizes = [len(x[2]) if x else 0 for x in (bd_and_fossils(cand, q) for _ in range(30))]
            med = np.median(sizes)
            if best is None or abs(med - target) < best[0]:
                best = (abs(med - target), cand)
            if med > 1.5 * target:
                break
        n0 = best[1]
    print("lineages at %.2f Ma: n0 = %d" % (a.t_root, n0), flush=True)

    # 3) how often a genus re-uses a range it already has
    stick = a.stick
    if stick < 0:
        best = None
        for cand in [0.0, 0.25, 0.5, 0.75, 1.0]:
            vals = []
            while len(vals) < 6:
                x = bd_and_fossils(n0, q)
                if x:
                    am, an = cat.draw_clustered(rng, x[2], x[3], cand)
                    vals.append(shared_range_fraction(x[2], am, an))
            v = float(np.mean(vals))
            print("  stick=%.2f: shared-range fraction %.3f" % (cand, v), flush=True)
            if best is None or abs(v - emp_shared) < best[0]:
                best = (abs(v - emp_shared), cand)
        stick = best[1]
    print("stick = %.2f" % stick, flush=True)

    # 4) simulate and accept
    accepted, tries, stats = 0, 0, []
    while accepted < a.n_sims and tries < a.max_tries:
        tries += 1
        x = bd_and_fossils(n0, q)
        if x is None or not (a.min_occ <= len(x[2]) <= a.max_occ):
            continue
        ts, te, sp, ta = x
        amax, amin = cat.draw_clustered(rng, sp, ta, stick)
        accepted += 1
        tag = "sim%03d" % accepted
        sdir = os.path.join(cdir, tag)
        os.makedirs(sdir, exist_ok=True)
        sampled = np.unique(sp)
        names = {k: "%s_g%04d" % (tag, i + 1) for i, k in enumerate(sampled)}
        nocc = np.bincount(sp, minlength=len(ts))
        pd.DataFrame(dict(genus=[names.get(k, "unsampled_%05d" % k) for k in range(len(ts))],
                          ts=ts, te=te, alive_at_end=te <= a.t_end + 1e-9, n_occ=nocc)
                     ).to_csv(os.path.join(sdir, tag + "_true_ts_te.txt"), sep="\t", index=False, float_format="%.2f")
        occ = pd.DataFrame(dict(Species=[names[k] for k in sp], true_age=np.round(ta, ND),
                                max_age=amax, min_age=amin))
        occ.to_csv(os.path.join(sdir, tag + "_occurrences.txt"), sep="\t", index=False, float_format="%.2f")
        pd.DataFrame(dict(Species=occ.Species, Status="extinct", min_age=occ.min_age, max_age=occ.max_age)
                     ).to_csv(os.path.join(sdir, tag + "_stageunc.txt"), sep="\t", index=False, float_format="%.2f")
        taxa = sorted(occ.Species.unique())
        idx = {s: (occ.Species == s).to_numpy() for s in taxa}
        reps = []
        for _ in range(a.n_reps):
            new_age = np.round(rng.uniform(occ.min_age, occ.max_age), ND)
            reps.append({s: new_age[idx[s]] for s in taxa})
        write_pyrate_py(os.path.join(sdir, tag + "_stageunc_PyRate.py"), taxa, reps, tag + "_stageunc")
        true_age = occ.true_age.to_numpy()
        write_pyrate_py(os.path.join(sdir, tag + "_exact_PyRate.py"), taxa,
                        [{s: true_age[idx[s]] for s in taxa}], tag + "_exact")
        alive = lambda t: int(np.sum((ts > t) & (te < t)))
        n_in = lambda old, young: int(np.sum((ta <= old) & (ta > young)))
        po, py = a.peak_old, a.peak_young
        lab = lambda old, young: "%.2f-%.2f" % (old, young)
        st = {"sim": tag, "n_genera": int(len(sampled)), "n_occ": int(len(sp)),
              # windows relative to the true event (3 Myr before / event / 3 Myr after)
              "n_occ_true_" + lab(po + 3, po): n_in(po + 3, po),
              "n_occ_true_" + lab(po, py): n_in(po, py),
              "n_occ_true_" + lab(py, py - 3): n_in(py, py - 3)}
        # the fixed windows used in Simulations_narrow, for direct comparison
        for w in [(254.90, 251.90), (251.90, 250.90), (250.90, 247.90)]:
            k = "n_occ_true_" + lab(*w)
            if k not in st:
                st[k] = n_in(*w)
        st.update({"n_lineages_total": int(len(ts)),
              "diversity_at_%.2f" % (po + 0.1): alive(po + 0.1), "diversity_at_%.2f" % (py - 0.1): alive(py - 0.1),
              "diversity_at_252.00": alive(252.0), "diversity_at_245.00": alive(245.0),
              "extinct_in_event": int(np.sum((te <= po) & (te > py))),
              "sampled_genera_crossing_%.2f" % po: int(np.sum([(ts[k] > po) and (te[k] < po) for k in sampled])),
              "shared_range_fraction": round(float(shared_range_fraction(sp, amax, amin)), 3)})
        stats.append(st)
        print(st, flush=True)

    if accepted < a.n_sims:
        print("WARNING: only %d/%d data sets accepted after %d tries" % (accepted, a.n_sims, tries))
    pd.DataFrame(stats).to_csv(os.path.join(cdir, "simulated_dataset_summary_%s.csv" % CLADE), index=False)
    settings = dict(vars(a), q_used=q, n0_used=n0, stick_used=stick, kill_fraction_peak=round(float(kill), 3),
                    empirical_n_genera=emp_ng, empirical_n_occ=emp_no,
                    empirical_shared_range_fraction=round(float(emp_shared), 3), tries=tries, accepted=accepted)
    with open(os.path.join(cdir, "settings_%s.json" % CLADE), "w") as fh:
        json.dump(settings, fh, indent=2)
    print("accepted %d data sets after %d tries" % (accepted, tries))


if __name__ == "__main__":
    main()
