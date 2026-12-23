from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import t as tdist
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "input"
OUT = ROOT / "output"
OUT.mkdir(exist_ok=True)

counts = pd.read_csv(INPUT / "IPAH_mergedtDRtype_counts.csv", index_col=0)
meta = pd.read_csv(INPUT / "meta_all_sample.csv")
coef = pd.read_csv(INPUT / "index_coefficients.csv")
clinical = pd.read_csv(INPUT / "clinical_co_ci.csv")

features = [t.strip().strip("`") for t in coef["term"] if t.strip() != "(Intercept)"]
coefs = coef.set_index("term")["coefficient"]
intercept = float(coefs.loc["(Intercept)"])
feature_coefs = {f: float(coefs.loc[f"`{f}`"]) for f in features}

ipah_meta = meta[meta["type"].astype(str).str.strip().eq("IPAH")].copy()
ipah_ids = ipah_meta["sample"].astype(str).str.strip().tolist()
counts = counts.loc[:, [c for c in counts.columns if c in ipah_ids]]
lib_size = counts.sum(axis=0)
log_expr = np.log2(counts.div(lib_size, axis=1) * 1e6 + 1)
index_values = {}
for sid in log_expr.columns:
    val = intercept
    for f in features:
        val += feature_coefs[f] * float(log_expr.loc[f, sid])
    index_values[sid] = val
index_df = pd.DataFrame({"ID": list(index_values.keys()), "index": list(index_values.values())})

data = clinical.merge(index_df, on="ID", how="inner")
data["co"] = pd.to_numeric(data["co"], errors="coerce")
data["ci"] = pd.to_numeric(data["ci"], errors="coerce")

plt.rcParams.update({
    "font.family": "Arial",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.55,
    "axes.unicode_minus": False,
})


def ols_band(x, y, grid):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    X = np.column_stack([np.ones(len(x)), x])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ beta
    n = len(x)
    mse = np.sum(resid ** 2) / (n - 2)
    Xg = np.column_stack([np.ones(len(grid)), grid])
    pred = Xg @ beta
    se = np.sqrt(mse * (1 / n + (grid - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2)))
    crit = tdist.ppf(0.975, n - 2)
    return pred, pred - crit * se, pred + crit * se


def make_panel(variable, xlabel, color, marker, panel_name):
    d = data.dropna(subset=[variable, "index"]).copy()
    x = d[variable].astype(float)
    y = d["index"].astype(float)
    rho, pval = spearmanr(x, y)
    fig = plt.figure(figsize=(5.2 / 2.54, 5.2 / 2.54))
    ax = fig.add_axes([0.20, 0.18, 0.76, 0.78])
    ax.scatter(x, y, s=25, color=color, marker=marker, edgecolor="black",
               linewidth=0.35, alpha=0.9, zorder=3)
    grid = np.linspace(x.min(), x.max(), 100)
    pred, lo, hi = ols_band(x, y, grid)
    ax.fill_between(grid, lo, hi, color="#BDBDBD", alpha=0.35, linewidth=0)
    ax.plot(grid, pred, color="black", linewidth=1.1)
    ax.set_xlabel(xlabel, fontsize=6.5)
    ax.set_ylabel("tsRNA index", fontsize=6.5)
    ax.tick_params(labelsize=5.5, width=0.45, length=2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(0.02, 0.03, f"Spearman \u03c1 = {rho:.2f}", transform=ax.transAxes,
            fontsize=5.8, ha="left", va="bottom")
    fig.savefig(OUT / f"FigG_{panel_name}.pdf")
    fig.savefig(OUT / f"FigG_{panel_name}.png", dpi=600)
    plt.close(fig)
    return rho, pval, len(d)


rho_b, p_b, n_b = make_panel("co", "Cardiac output (L/min)", "#E07B39", "s", "B_cardiac_output")
rho_c, p_c, n_c = make_panel("ci", "Cardiac index (L/min/m\u00b2)", "#2A9D8F", "^", "C_cardiac_index")
print("B", rho_b, p_b, n_b)
print("C", rho_c, p_c, n_c)

combined_fig = plt.figure(figsize=(5.2 / 2.54, 10.8 / 2.54))
for i, (variable, xlabel, color, marker, panel_name) in enumerate([
    ("co", "Cardiac output (L/min)", "#E07B39", "s", "B"),
    ("ci", "Cardiac index (L/min/m\u00b2)", "#2A9D8F", "^", "C"),
]):
    d = data.dropna(subset=[variable, "index"]).copy()
    x = d[variable].astype(float)
    y = d["index"].astype(float)
    rho, _ = spearmanr(x, y)
    ax = combined_fig.add_axes([0.20, 0.56 - i * 0.46, 0.76, 0.34])
    ax.scatter(x, y, s=25, color=color, marker=marker, edgecolor="black",
               linewidth=0.35, alpha=0.9, zorder=3)
    grid = np.linspace(x.min(), x.max(), 100)
    pred, lo, hi = ols_band(x, y, grid)
    ax.fill_between(grid, lo, hi, color="#BDBDBD", alpha=0.35, linewidth=0)
    ax.plot(grid, pred, color="black", linewidth=1.1)
    ax.set_xlabel(xlabel, fontsize=6.5)
    ax.set_ylabel("tsRNA index", fontsize=6.5)
    ax.tick_params(labelsize=5.5, width=0.45, length=2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(0.02, 0.03, f"Spearman \u03c1 = {rho:.2f}", transform=ax.transAxes,
            fontsize=5.8, ha="left", va="bottom")
combined_fig.savefig(OUT / "FigG_combined.pdf")
combined_fig.savefig(OUT / "FigG_combined.png", dpi=600)
plt.close(combined_fig)
