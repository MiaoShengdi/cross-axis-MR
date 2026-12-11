## ============================================================
## 413_random_snp_D_final.py
## 四.5：随机 SNP 基线的最终口径（Spearman，与主分析同法）+ 自助 CI
## 输出 02_results/v12/413_random_snp_D_final.txt
## ============================================================
import os
import numpy as np
import pandas as pd

ROOT = r"E:\学弟的专刊投稿\cross_axis_MR"
OUT = os.path.join(ROOT, "02_results", "v12")
PHENO = ["K11_IBS", "K11_IBD_STRICT", "K11_UC_STRICT2", "K11_CD_STRICT2", "K11_COELIAC",
         "L12_ATOPIC", "L12_PSORIASIS", "L12_PSORI_VULG", "L12_URTICARIA", "L12_ACNE",
         "L12_ROSACEANAS", "F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE", "G6_MIGRAINE",
         "NAFLD", "CIRRHOSIS_BROAD", "T2D", "E4_OBESITY"]
AXIS = dict([(p, "Gut") for p in PHENO[:5]] + [(p, "Skin") for p in PHENO[5:11]] +
            [(p, "Brain") for p in PHENO[11:14]] + [(p, "Metabolic") for p in PHENO[14:]])

Z = pd.read_csv(os.path.join(OUT, "random_snp_Z.csv")).set_index("snp")[PHENO].dropna()
Zr = pd.DataFrame(Z.values).rank(axis=0).values
K = len(PHENO)
ax = np.array([AXIS[p] for p in PHENO])
iu = np.triu_indices(K, 1)
same = (ax[:, None] == ax[None, :])[iu]


def D_of(mat):
    R = np.corrcoef(mat.T)
    r = R[iu]
    return r[same].mean() - r[~same].mean(), r


d_rand, r_rand = D_of(Zr)
rng = np.random.default_rng(20261210)
boots = np.empty(5000)
n = Zr.shape[0]
for b in range(5000):
    idx = rng.integers(0, n, n)
    boots[b], _ = D_of(Zr[idx])
lo, hi = np.percentile(boots, [2.5, 97.5])

perm = np.empty(10000)
for b in range(10000):
    av = rng.permutation(ax)
    s = (av[:, None] == av[None, :])[iu]
    perm[b] = r_rand[s].mean() - r_rand[~s].mean()
p_perm = (1 + (perm >= d_rand).sum()) / 10001

# 仪器矩阵（Spearman），同法
Zi = pd.read_csv(os.path.join(ROOT, "02_results", "matrix_Z.csv")).set_index("id.exposure")[PHENO]
d_inst, r_inst = D_of(pd.DataFrame(Zi.values).rank(axis=0).values)

lines = [
    "=== 随机 SNP 基线的 D（Spearman，与主分析同法）===",
    f"随机 SNP 数: {n}；终点对数: 153",
    f"随机 SNP：同轴 mean r = {r_rand[same].mean():.3f}，跨轴 = {r_rand[~same].mean():.3f}，"
    f"D = {d_rand:.4f}（自助 95% CI {lo:.4f}–{hi:.4f}；轴标签置换 P = {p_perm:.4f}）",
    f"仪器矩阵（同法）：同轴 = {r_inst[same].mean():.3f}，跨轴 = {r_inst[~same].mean():.3f}，D = {d_inst:.4f}",
    "",
    "读法：不涉及任何分类单元、只用 1,500 个随机 SNP 的结局 Z 相关，就得到同等量级的 D；",
    "      说明四轴划分本身与疾病分类学重合，D 不能作为“微生物沿器官轴作用”的证据。",
]
open(os.path.join(OUT, "413_random_snp_D_final.txt"), "w", encoding="utf-8").write("\n".join(lines))
print("\n".join(lines))

# 逐轴对的随机 SNP 相关，供补充表
rows = []
R = np.corrcoef(Zr.T)
for i in range(K):
    for j in range(i + 1, K):
        rows.append(dict(a1=AXIS[PHENO[i]], a2=AXIS[PHENO[j]], pheno1=PHENO[i], pheno2=PHENO[j],
                         same_axis=AXIS[PHENO[i]] == AXIS[PHENO[j]], r_random=R[i, j]))
pd.DataFrame(rows).to_csv(os.path.join(OUT, "Table_S4J_random_snp_axis.csv"),
                          index=False, encoding="utf-8-sig")
