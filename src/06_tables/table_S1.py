"""Reconstructed export of Supplementary Table S1 from saved consensus outputs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import loadmat

def load_runs(folder):
    runs = [loadmat(folder / f'consensus_metrics_{tag}_python.mat', squeeze_me=True)
            for tag in ('real', 'null', 'repeat')]
    for r in runs:
        if not np.array_equal(r['K_range'], np.arange(2, 21)):
            raise ValueError('Expected K = 2–20 in each run')
    return runs

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('results_dir', type=Path)
    p.add_argument('--output', type=Path, default=Path('Table_S1.csv'))
    a = p.parse_args()
    real, null, repeat = load_runs(a.results_dir)
    table = pd.DataFrame({'K': real['K_range'], 'PAC': real['PAC'],
        'PAC, null reference': null['PAC'], 'PAC, independent repeat': repeat['PAC'],
        'CDF area': real['CDF_area'], 'ΔAUC': real['DeltaK']})
    for col in table.columns[1:-1]:
        table[col] = table[col].map(lambda v: f'{v:.3f}')
    table['ΔAUC'] = table['ΔAUC'].map(lambda v: f'{v:.4f}')
    table.to_csv(a.output, index=False)

if __name__ == '__main__':
    main()
