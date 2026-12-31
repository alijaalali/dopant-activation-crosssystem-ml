import json

import numpy as np
from scipy import stats, optimize

from common import DATA

d = json.load(open(DATA / "kinetic_validation_results.json"))

ALPHA = 0.05
POWER_TARGET = 0.80
MODELS = ["linear_mixed", "linear_mixed_without_implantT", "arrhenius_kinetic_mixed", "random_forest"]
SCHEMES = ["leave_one_source_out", "leave_one_lab_out"]


def mde_paired_t(sd, n, alpha=ALPHA, power=POWER_TARGET):
    df = n - 1
    t_crit = stats.t.ppf(1 - alpha / 2, df)

    def power_at_ncp(ncp):
        lower = stats.nct.cdf(-t_crit, df, ncp)
        lower = 0.0 if np.isnan(lower) else lower
        return 1 - stats.nct.cdf(t_crit, df, ncp) + lower - power

    ncp = optimize.brentq(power_at_ncp, 1e-6, 8)
    return ncp * sd / np.sqrt(n)


OUT = {}
for scheme in SCHEMES:
    res = d[scheme]
    base = res["training_mean"]["per_unit_mae_pp"]
    units = sorted(base)
    n = len(units)
    OUT[scheme] = {"n_units": n, "units": units, "models": {}}
    for m in MODELS:
        per_unit = res[m]["per_unit_mae_pp"]
        diffs = np.array([per_unit[u] - base[u] for u in units])
        sd = diffs.std(ddof=1)
        mean_diff = diffs.mean()
        mde = mde_paired_t(sd, n)
        t_obs = mean_diff / (sd / np.sqrt(n)) if sd > 0 else np.nan
        df = n - 1
        p_obs = 2 * (1 - stats.t.cdf(abs(t_obs), df)) if sd > 0 else np.nan
        OUT[scheme]["models"][m] = {
            "sd_of_per_unit_differences_pp": float(sd),
            "observed_mean_difference_pp": float(mean_diff),
            "observed_t": float(t_obs) if sd > 0 else None,
            "observed_p_two_sided": float(p_obs) if sd > 0 else None,
            "minimum_detectable_mean_difference_pp_80pct_power": float(mde),
        }
        print(f"{scheme:22s} {m:32s} n={n} sd={sd:6.2f} obs_diff={mean_diff:+6.2f} "
              f"MDE(80%)={mde:6.2f} pp  t={t_obs:+.2f} p={p_obs:.2f}")

json.dump(OUT, open(DATA / "power_analysis_results.json", "w"), indent=2)
print("DONE")
