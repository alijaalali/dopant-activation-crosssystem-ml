import json
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor

from common import DATA, FIG
from models import arrhenius_log_time, inv_logit, logit_act, reml_profile

warnings.filterwarnings("ignore")
db = pd.read_csv(DATA / "database.csv")
al = db[(db.system == "SiC") & (db.dopant == "Al")].copy()
al["log_time"] = np.log10(al.anneal_time_min)
al["log_conc"] = np.log10(al.implanted_conc_cm3)
al = al.dropna(subset=["activation_pct", "anneal_temp_C", "anneal_time_min", "implant_temp_C", "implanted_conc_cm3"])
al = al[(al.definition_class != "approximate") & (~al.two_step_anneal.fillna(False).astype(bool))].reset_index(drop=True)
al["y"] = logit_act(al.activation_pct)
EA_GRID = [0.5, 1, 2, 3, 4, 5, 6, 8, 10]


def design(frame, kind, ea=None):
    if kind == "kinetic":
        te = arrhenius_log_time(frame.anneal_temp_C, frame.anneal_time_min, ea)
        return np.column_stack([frame.implant_temp_C, frame.log_conc, te])
    if kind == "linear":
        return np.column_stack([frame.implant_temp_C, frame.anneal_temp_C, frame.log_time, frame.log_conc])
    if kind == "linear_no_implant":
        return np.column_stack([frame.anneal_temp_C, frame.log_time, frame.log_conc])
    raise ValueError(kind)


def mixed_predict(train, test, kind, ea=None):
    Xtr, Xte = design(train, kind, ea), design(test, kind, ea)
    mu, sd = Xtr.mean(0), Xtr.std(0, ddof=1)
    sd[sd == 0] = 1
    A = np.column_stack([np.ones(len(train)), (Xtr - mu) / sd])
    g = pd.factorize(train.source_id)[0]
    if g.max() == 0:
        beta = np.linalg.lstsq(A, train.y.to_numpy(), rcond=None)[0]
    else:
        beta = reml_profile(A, train.y.to_numpy(), g)[0]
    return 100 * inv_logit(np.column_stack([np.ones(len(test)), (Xte - mu) / sd]) @ beta)


def kinetic_predict(train, test):
    best, best_err = 2.0, np.inf
    for ea in EA_GRID:
        errs = []
        for s in train.source_id.unique():
            tr, te = train[train.source_id != s], train[train.source_id == s]
            if tr.source_id.nunique() < 2:
                continue
            errs.append(np.abs(mixed_predict(tr, te, "kinetic", ea) - te.activation_pct.to_numpy()))
        if errs:
            e = np.concatenate(errs).mean()
            if e < best_err:
                best, best_err = ea, e
    return mixed_predict(train, test, "kinetic", best)


def mean_predict(train, test):
    return np.full(len(test), 100 * inv_logit(train.y.mean()))


def rf_predict(train, test):
    m = RandomForestRegressor(n_estimators=200, max_depth=4, random_state=0, min_samples_leaf=2)
    m.fit(design(train, "linear"), train.activation_pct)
    return m.predict(design(test, "linear"))


MODELS = [
    ("training_mean", "Training mean", mean_predict),
    ("linear_mixed", "Linear mixed", lambda a, b: mixed_predict(a, b, "linear")),
    ("linear_mixed_without_implantT", "Linear, no implant T", lambda a, b: mixed_predict(a, b, "linear_no_implant")),
    ("arrhenius_kinetic_mixed", "Arrhenius-equivalent time", kinetic_predict),
    ("random_forest", "Random forest", rf_predict),
]

OUT = {}
preds_by_model = {}
for key, label, fn in MODELS:
    preds, trues = [], []
    for s in al.source_id.unique():
        tr, te = al[al.source_id != s], al[al.source_id == s]
        preds.append(fn(tr, te))
        trues.append(te.activation_pct.to_numpy())
    P, T = np.concatenate(preds), np.concatenate(trues)
    preds_by_model[key] = (P, T)
    r = float(np.corrcoef(P, T)[0, 1]) if np.std(P) > 0 else None
    mae = float(np.mean(np.abs(P - T)))
    OUT[key] = {"label": label, "pearson_r": r, "mae_pp": mae, "n": int(len(P)),
                "predicted": P.tolist(), "observed": T.tolist()}
    print(key, "MAE", round(mae, 1), "r", r)

json.dump(OUT, open(DATA / "parity_plot_results.json", "w"), indent=2)

fig, axes = plt.subplots(1, 5, figsize=(13.5, 3.0), sharex=True, sharey=True)
for ax, (key, label, _) in zip(axes, MODELS):
    P, T = preds_by_model[key]
    ax.scatter(T, P, color="black", s=22, edgecolor="none")
    ax.plot([0, 100], [0, 100], color="gray", linestyle="--", linewidth=1)
    ax.set_xlim(-5, 105)
    ax.set_ylim(-5, 105)
    mae = OUT[key]["mae_pp"]
    ax.set_title(f"{label}\nMAE={mae:.1f} pp", fontsize=8.5)
    ax.set_xlabel("Observed activation (%)", fontsize=8)
    ax.set_aspect("equal", adjustable="box")
axes[0].set_ylabel("Predicted activation (%)", fontsize=8)
plt.tight_layout(rect=[0, 0.04, 1, 1])
plt.savefig(FIG / "parity_plots_loso.png", dpi=150)
plt.savefig(FIG / "parity_plots_loso.pdf")
print("DONE")
