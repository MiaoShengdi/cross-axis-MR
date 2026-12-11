# -*- coding: utf-8 -*-
"""Li–Ji effective endpoint count for the v21 manuscript."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(r'E:\学弟的专刊投稿\cross_axis_MR')
z = pd.read_csv(ROOT / '02_results' / 'matrix_Z.csv').set_index('id.exposure')
correlation = z.corr(method='spearman')
eigenvalues = np.linalg.eigvalsh(correlation.to_numpy())
# Li & Ji (2005): I(lambda >= 1) + (lambda - floor(lambda)).
contributions = (eigenvalues >= 1).astype(float) + eigenvalues - np.floor(eigenvalues)
meff = float(contributions.sum())
# Eigenvalues are ordered by size, not by endpoint.
out = pd.DataFrame({'eigenvalue': eigenvalues, 'li_ji_contribution': contributions})
out.to_csv(ROOT / '200_revision_round9' / 'liji_v21_components.csv', index=False)
pd.DataFrame({'n_endpoints': [len(eigenvalues)], 'Meff_Li_Ji': [meff],
              'correlation': ['Spearman'], 'formula': ['I(lambda>=1) + lambda-floor(lambda)']}).to_csv(
    ROOT / '200_revision_round9' / 'liji_v21_summary.csv', index=False)
assert abs(meff - 16.0) < 1e-12
print(f'Li-Ji Meff = {meff:.12f} of {len(eigenvalues)} endpoints')
