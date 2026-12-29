"""Independent validation of the cleaned SAS workflow using the supplied CSV."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.diagnostic import het_breuschpagan

ROOT = Path(__file__).resolve().parents[1] / "data"
df = pd.read_csv(ROOT / "diabetes.csv")

# Mirrors the analysis-ready SAS dataset: median GlyHb, modal frame, and
# mean height/weight. Predictors used in regression are mean-imputed.
raw_n = len(df)
missing_before = df.isna().sum().to_dict()
work = df.copy()
work["glyhb"] = work["glyhb"].fillna(work["glyhb"].median())
work["frame"] = work["frame"].fillna(work["frame"].mode().iloc[0])
work["height"] = work["height"].fillna(work["height"].mean())
work["weight"] = work["weight"].fillna(work["weight"].median())
work["bmi"] = work["weight"] * 0.45359237 / (work["height"] * 0.0254) ** 2
work["bmi_category"] = pd.cut(work["bmi"], [-np.inf, 18.5, 25, 30, np.inf],
                              labels=["Underweight", "Normal", "Overweight", "Obese"], right=False)

numeric_summary = work[["age", "stab.glu", "glyhb", "chol", "hdl", "ratio", "bmi"]].agg(["count", "mean", "std", "median", "min", "max"]).T.round(2)
gender = work.groupby("gender", observed=True)["glyhb"].agg(["count", "mean", "median", "std"]).round(2)
bmi_groups = work.groupby("bmi_category", observed=True)["glyhb"].agg(["count", "mean", "median", "std"]).round(2)
female = work.loc[work.gender.eq("female"), "glyhb"].dropna()
male = work.loc[work.gender.eq("male"), "glyhb"].dropna()
t_test = stats.ttest_ind(female, male, equal_var=False)
mw = stats.mannwhitneyu(female, male, alternative="two-sided")
groups = [g.glyhb.dropna().values for _, g in work.groupby("bmi_category", observed=True)]
kw = stats.kruskal(*groups)
rho, rho_p = stats.spearmanr(work["bmi"], work["glyhb"])

model_vars = ["age", "stab.glu", "chol"]
model_data = work[["glyhb"] + model_vars].copy()
for col in model_vars:
    model_data[col] = model_data[col].fillna(model_data[col].mean())
fit = sm.OLS(model_data["glyhb"], sm.add_constant(model_data[model_vars])).fit(cov_type="HC3")
bp_lm, bp_p, _, _ = het_breuschpagan(fit.resid, sm.add_constant(model_data[model_vars]))

payload = {
    "records": raw_n,
    "columns": len(df.columns),
    "missing_before": missing_before,
    "imputation": {"glyhb": float(df.glyhb.median()), "frame": str(df.frame.mode().iloc[0]), "height": float(df.height.mean()), "weight": float(df.weight.median())},
    "numeric_summary": numeric_summary.to_dict(orient="index"),
    "gender_glyhb": gender.to_dict(orient="index"),
    "bmi_glyhb": bmi_groups.to_dict(orient="index"),
    "bmi_counts": work.bmi_category.value_counts().reindex(["Underweight", "Normal", "Overweight", "Obese"]).to_dict(),
    "tests": {"gender_welch_t_p": float(t_test.pvalue), "gender_wilcoxon_p": float(mw.pvalue), "bmi_kruskal_p": float(kw.pvalue), "bmi_glyhb_spearman_rho": float(rho), "bmi_glyhb_spearman_p": float(rho_p), "breusch_pagan_p": float(bp_p)},
    "model": {"n": int(fit.nobs), "r_squared": float(fit.rsquared), "adj_r_squared": float(fit.rsquared_adj), "coefficients": {k: float(v) for k, v in fit.params.items()}, "p_values_hc3": {k: float(v) for k, v in fit.pvalues.items()}, "ci_hc3": {k: [float(x) for x in v] for k, v in fit.conf_int().iterrows()}, "mae": float(np.mean(np.abs(fit.resid))), "rmse": float(np.sqrt(np.mean(fit.resid ** 2)))},
}
(ROOT / "analysis_results.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
print(json.dumps(payload, indent=2))
