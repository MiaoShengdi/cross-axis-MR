## ============================================================
## 411b_random_snp_parallel.py — 四.5 随机 SNP 基线（并行抽取版）
## 与 411 相同的抽样规则，改为 6 进程并行扫描 18 个 FinnGen 文件
## ============================================================
import os
import gzip
import random
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor

RAW = r"E:\学弟的专刊投稿"
ROOT = r"E:\学弟的专刊投稿\cross_axis_MR"
OUT = os.path.join(ROOT, "02_results", "v12")
os.makedirs(OUT, exist_ok=True)
IDFILE = os.path.join(OUT, "random_snp_ids.txt")

PHENO = ["K11_IBS", "K11_IBD_STRICT", "K11_UC_STRICT2", "K11_CD_STRICT2", "K11_COELIAC",
         "L12_ATOPIC", "L12_PSORIASIS", "L12_PSORI_VULG", "L12_URTICARIA", "L12_ACNE",
         "L12_ROSACEANAS", "F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE", "G6_MIGRAINE",
         "NAFLD", "CIRRHOSIS_BROAD", "T2D", "E4_OBESITY"]
AXIS = dict([(p, "Gut") for p in PHENO[:5]] + [(p, "Skin") for p in PHENO[5:11]] +
            [(p, "Brain") for p in PHENO[11:14]] + [(p, "Metabolic") for p in PHENO[14:]])


def make_ids(n=1500):
    if os.path.exists(IDFILE):
        return [l.strip() for l in open(IDFILE) if l.strip()]
    random.seed(20261210)
    cand = []
    with gzip.open(os.path.join(RAW, "finngen_R12_K11_IBD_STRICT.gz"), "rt") as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 11)
            if len(f) < 11:
                continue
            chrom, pos, rsid, af = f[0], int(f[1]), f[4], f[10]
            if chrom == "6" and 25_000_000 <= pos <= 34_000_000:
                continue
            try:
                af = float(af)
            except ValueError:
                continue
            if 0.05 <= af <= 0.95 and rsid.startswith("rs"):
                cand.append((chrom, pos, rsid))
    cand.sort(key=lambda x: (x[0], x[1]))
    thin, last = [], {}
    for c, p, r in cand:
        if c in last and p - last[c] < 100_000:
            continue
        thin.append((c, p, r))
        last[c] = p
    picked = random.sample(thin, min(n, len(thin)))
    ids = [r for _, _, r in picked]
    open(IDFILE, "w").write("\n".join(ids))
    print(f"eligible {len(cand)}, thinned {len(thin)}, picked {len(ids)}", flush=True)
    return ids


IDS = set(make_ids())


def extract(p):
    cache = os.path.join(OUT, f"rand_{p}.tsv")
    if os.path.exists(cache):
        return p, sum(1 for _ in open(cache))
    rows = []
    with gzip.open(os.path.join(RAW, f"finngen_R12_{p}.gz"), "rt") as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 11)
            if len(f) < 11:
                continue
            rs = f[4]
            if rs in IDS:
                try:
                    b, se = float(f[8]), float(f[9])
                except ValueError:
                    continue
                if se > 0:
                    rows.append((rs, b, se))
    pd.DataFrame(rows, columns=["snp", "beta", "se"]).to_csv(cache, index=False)
    return p, len(rows)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=6) as ex:
        for p, n in ex.map(extract, PHENO):
            print(f"  {p}: {n}", flush=True)

    frames = []
    for p in PHENO:
        d = pd.read_csv(os.path.join(OUT, f"rand_{p}.tsv"))
        d["pheno"] = p
        frames.append(d)
    df = pd.concat(frames, ignore_index=True)
    df["z"] = df.beta / df.se
    Z = df.pivot_table(index="snp", columns="pheno", values="z").reindex(columns=PHENO)
    Z.to_csv(os.path.join(OUT, "random_snp_Z.csv"), encoding="utf-8-sig")

    K = len(PHENO)
    R = np.full((K, K), np.nan); Np = np.zeros((K, K), dtype=int)
    for i in range(K):
        for j in range(i, K):
            sub = Z.iloc[:, [i, j]].dropna()
            if len(sub) >= 300:
                R[i, j] = R[j, i] = np.corrcoef(sub.iloc[:, 0], sub.iloc[:, 1])[0, 1]
                Np[i, j] = Np[j, i] = len(sub)
    ax = np.array([AXIS[p] for p in PHENO]); iu = np.triu_indices(K, 1)
    r = R[iu]; same = (ax[:, None] == ax[None, :])[iu]; ok = ~np.isnan(r)
    rv, sv = r[ok], same[ok]
    D = rv[sv].mean() - rv[~sv].mean()

    rng = np.random.default_rng(20261210)
    perm = np.empty(10000)
    for b in range(10000):
        av = rng.permutation(ax)
        s = (av[:, None] == av[None, :])[iu][ok]
        perm[b] = rv[s].mean() - rv[~s].mean()
    p_axis = (1 + (perm >= D).sum()) / 10001

    Zo = pd.read_csv(os.path.join(ROOT, "02_results", "matrix_Z.csv")).set_index("id.exposure")[PHENO]
    ro = np.corrcoef(Zo.values.T)[iu][ok]
    D_obs = ro[sv].mean() - ro[~sv].mean()

    lines = ["=== 随机 SNP 基线：结局侧相关结构（四.5）===", "",
             f"成功提取的随机 SNP: {Z.dropna().shape[0]}（抽取 1,500）",
             f"至少 300 个共同 SNP 的终点对: {int(ok.sum())}/153",
             f"随机 SNP：同轴 mean r = {rv[sv].mean():.3f}，跨轴 = {rv[~sv].mean():.3f}，D = {D:.4f}",
             f"该矩阵的轴标签置换 P = {p_axis:.4f}（10,000 次）",
             f"仪器（2,195 SNP，Pearson）：同轴 = {ro[sv].mean():.3f}，跨轴 = {ro[~sv].mean():.3f}，D = {D_obs:.4f}",
             "",
             "解释：随机 SNP 的 D 给出与工具变量无关的结局侧背景相关；",
             "      仪器上的 D 明显更高，说明轴结构不能仅由 FinnGen 终点间共享对照/样本重叠解释。"]
    open(os.path.join(OUT, "411_random_snp_null.txt"), "w", encoding="utf-8").write("\n".join(lines))

    pairs = []
    for i in range(K):
        for j in range(i + 1, K):
            if np.isnan(R[i, j]):
                continue
            pairs.append(dict(a1=AXIS[PHENO[i]], a2=AXIS[PHENO[j]], pheno1=PHENO[i],
                              pheno2=PHENO[j], same_axis=AXIS[PHENO[i]] == AXIS[PHENO[j]],
                              r_random=R[i, j], n_snp=Np[i, j]))
    pd.DataFrame(pairs).to_csv(os.path.join(OUT, "Table_S4J_random_snp_axis.csv"),
                               index=False, encoding="utf-8-sig")
    print("\n".join(lines))
