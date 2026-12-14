## ============================================================
## 404_power_tost_v12.py
## 三.5 功效定义与 四.2 全矩阵 TOST
## 输出：
##   02_results/v12/Table28b_power_fixedOR.csv   各 OR 下的中位/分位功效
##   02_results/v12/Table28c_power_by_endpoint.csv
##   02_results/v12/Table29_tost_all_pairs.csv   3,798 对 × 三档界值
##   02_results/v12/Table29b_tost_by_endpoint.csv
## ============================================================
## NOTE (v33.7): the mdes80/power values here use the Q-inflated primary SE.
## They are NOT the design-SE values reported in Table 28/S9. The
## authoritative power calculation is R/06_robustness_power.R; this script
## is retained for the TOST tables (Table29*).
## ============================================================
import os
import math
import numpy as np
import pandas as pd

ROOT = r"E:\学弟的专刊投稿\cross_axis_MR"
OUT = os.path.join(ROOT, "02_results", "v12")
os.makedirs(OUT, exist_ok=True)

Z975 = 1.959963984540054
Z80 = 0.8416212335729143
Z90 = 1.6448536269514722



def ncdf(x):
    """Standard normal CDF via erf (no scipy)."""
    x = np.asarray(x, dtype=float)
    return 0.5 * (1.0 + np.vectorize(math.erf)(x / math.sqrt(2.0)))


prim = pd.read_csv(os.path.join(ROOT, "02_results", "MR_primary.csv"))
prim["se"] = pd.to_numeric(prim["se"], errors="coerce")
prim["b"] = pd.to_numeric(prim["b"], errors="coerce")
prim = prim[np.isfinite(prim.se) & (prim.se > 0)].copy()


def power_at(orr, se):
    """Two-sided 0.05 power for a true OR, given the SE of log OR."""
    z = np.abs(np.log(orr)) / se
    return ncdf(z - Z975) + ncdf(-z - Z975)


def mdes80(se):
    """OR detectable with 80% power (two-sided 0.05)."""
    return np.exp((Z975 + Z80) * se)



# ---------- 1. 功效：固定 OR 与观测 OR 两套口径 ----------
rows = []
for orr in [1.00, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30]:
    if orr == 1.0:
        continue
    p = power_at(orr, prim.se.values)
    rows.append(dict(
        definition=f"fixed true OR = {orr:.2f}",
        orr=orr,
        median_power=float(np.median(p)),
        q25=float(np.quantile(p, 0.25)),
        q75=float(np.quantile(p, 0.75)),
        share_power80=float((p >= 0.8).mean()),
    ))

p_obs = power_at(prim.OR.values, prim.se.values)
rows.append(dict(definition="power at each pair's own observed OR",
                 orr=np.nan, median_power=float(np.median(p_obs)),
                 q25=float(np.quantile(p_obs, 0.25)),
                 q75=float(np.quantile(p_obs, 0.75)),
                 share_power80=float((p_obs >= 0.8).mean())))
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "Table28b_power_fixedOR.csv"), index=False, encoding="utf-8-sig")

# 由 mdes80 反推 SE，核对两套口径是否自洽
prim["mdes80"] = mdes80(prim.se.values)
prim["power_obs"] = p_obs
prim["power_or110"] = power_at(1.10, prim.se.values)
prim["power_or115"] = power_at(1.15, prim.se.values)
prim["power_or120"] = power_at(1.20, prim.se.values)
by_ep = (prim.groupby("pheno")
         .agg(n=("se", "size"),
              median_se=("se", "median"),
              median_mdes80=("mdes80", "median"),
              median_power_obs=("power_obs", "median"),
              median_power_or110=("power_or110", "median"),
              median_power_or115=("power_or115", "median"),
              median_power_or120=("power_or120", "median"))
         .reset_index())
by_ep.to_csv(os.path.join(OUT, "Table28c_power_by_endpoint.csv"), index=False, encoding="utf-8-sig")

# ---------- 2. TOST：全矩阵 ----------
tost_rows = []
for margin in [1.10, 1.15, 1.20]:
    lo, hi = np.log(1 / margin), np.log(margin)
    # 90% CI（等价于双侧 0.05 的 TOST）
    
    ll = prim.b - Z90 * prim.se
    ul = prim.b + Z90 * prim.se
    eq = (ll > lo) & (ul < hi)
    tmp = prim[["id.exposure", "exposure", "pheno", "b", "se", "OR", "pval"]].copy()
    tmp["margin"] = margin
    tmp["ci90_low_OR"] = np.exp(ll)
    tmp["ci90_high_OR"] = np.exp(ul)
    tmp["equivalent"] = eq
    tost_rows.append(tmp)
tost = pd.concat(tost_rows, ignore_index=True)
tost.to_csv(os.path.join(OUT, "Table29_tost_all_pairs.csv"), index=False, encoding="utf-8-sig")

tost_ep = (tost.groupby(["margin", "pheno"])
           .agg(n=("equivalent", "size"), n_equiv=("equivalent", "sum"))
           .reset_index())
tost_ep["share_equiv"] = tost_ep.n_equiv / tost_ep.n
# 全矩阵
tot = (tost.groupby("margin")
       .agg(n=("equivalent", "size"), n_equiv=("equivalent", "sum"))
       .reset_index())
tot["share_equiv"] = tot.n_equiv / tot.n
tot.to_csv(os.path.join(OUT, "Table29b_tost_summary.csv"), index=False, encoding="utf-8-sig")
tost_ep.to_csv(os.path.join(OUT, "Table29c_tost_by_endpoint.csv"), index=False, encoding="utf-8-sig")

print("=== power definitions ===")
print(tab.to_string(index=False))
print("\n=== mdes80 median ===", round(float(prim.mdes80.median()), 4),
      " implied SE:", round(float(np.log(prim.mdes80.median()) / (Z975 + Z80)), 5))
print("\n=== TOST overall ===")
print(tot.to_string(index=False))
print("\n=== TOST by endpoint (head) ===")
print(tost_ep.head(12).to_string(index=False))

