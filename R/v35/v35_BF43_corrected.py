
"""v35 BF43 correction for coloc pair-level posteriors.
Corrects the original BF43 by the number of tested variants (n-1), as described in Methods 2.8.
Input: 02_results/Table_S11_BF43.csv (main-prior 588 combinations)
Output: 02_results/Table_S11c_BF43_corrected_588_v35.csv and summary text.
"""
import pandas as pd, numpy as np
from pathlib import Path
root = Path(__file__).resolve().parents[2]
df = pd.read_csv(root / "02_results" / "Table_S11_BF43.csv")
df = df.rename(columns={"nsnps": "nsnps"})
df["p12"] = 1e-4                                   # primary coloc prior
df["p12_effective"] = np.where(df["p12"] * df["nsnps"] >= 1, 1.0 / (df["nsnps"] + 1), df["p12"])
df["prior_odds_H4_H3"] = (df["PP.H4"] / df["PP.H3"]) / df["BF43"]
df["BF43_corrected"] = df["BF43"] * (df["nsnps"] - 1)
df["BF43_legacy"] = df["BF43"]
out = root / "02_results" / "Table_S11c_BF43_corrected_588_v35.csv"
df.to_csv(out, index=False)
print("n =", len(df), "median =", df["BF43_corrected"].median(), "max =", df["BF43_corrected"].max(),
      ">1", int((df["BF43_corrected"] > 1).sum()), ">3", int((df["BF43_corrected"] > 3).sum()),
      ">10", int((df["BF43_corrected"] > 10).sum()))
