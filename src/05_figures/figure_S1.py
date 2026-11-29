"""Reconstructed Supplementary Figure S1 plotting code; no clustering rerun."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.io import loadmat
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('results_dir', type=Path)
    p.add_argument('--output', type=Path, default=Path('Figure_S1.png'))
    a = p.parse_args()
    real, null = [loadmat(a.results_dir / f'consensus_metrics_{tag}_python.mat', squeeze_me=True)
                  for tag in ('real', 'null')]
    k = np.arange(2, 21)
    for r in (real, null):
        if not np.array_equal(r['K_range'], k):
            raise ValueError('Expected K = 2–20')
    fig = plt.figure(figsize=(12, 8), layout='constrained')
    gs = fig.add_gridspec(2, 3)
    ax = [fig.add_subplot(gs[0, i]) for i in range(3)]
    for j, field, ylabel in [(0, 'PAC', 'PAC'), (2, 'DeltaK', 'Relative change in CDF area')]:
        ax[j].plot(k, real[field], 'o-', label='Observed')
        ax[j].plot(k, null[field], '--', label='Shuffled')
        ax[j].set(xlabel='K', ylabel=ylabel, xlim=(2, 20))
        ax[j].legend(frameon=False)
    cmap = plt.get_cmap('viridis')
    for i, kval in enumerate(k):
        ax[1].step(np.r_[0, np.atleast_1d(real['cdf_x'][i])],
                   np.r_[0, np.atleast_1d(real['cdf_F'][i])], where='post', color=cmap(i/18))
    ax[1].set(xlabel='Consensus index', ylabel='CDF', xlim=(0, 1), ylim=(0, 1))
    fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(2,20), cmap=cmap), ax=ax[1], label='K')
    for label, axis in zip('ABC', ax):
        axis.set_title(label, loc='left', fontweight='bold')
    for i, (kval, color) in enumerate(zip((3,4,5), ('tab:blue','tab:orange','tab:green'))):
        j = np.flatnonzero(real['K_show'] == kval).item()
        c = np.array(real['subC'][:,:,j], dtype=float)
        if c.shape != (2000,2000) or not np.isfinite(c).all():
            raise ValueError('Expected finite 2000 x 2000 consensus matrix')
        d = 1 - (c+c.T)/2
        np.fill_diagonal(d, 0)
        order = leaves_list(linkage(squareform(d), method='average'))
        axis = fig.add_subplot(gs[1,i])
        im = axis.imshow(c[np.ix_(order,order)], cmap='Greys', vmin=0, vmax=1, interpolation='nearest')
        axis.set_title(f'K = {kval}', color=color)
        axis.set_xticks([]); axis.set_yticks([])
        if i == 0: axis.text(-.08,1.05,'D',transform=axis.transAxes,fontweight='bold')
    fig.colorbar(im, ax=fig.axes[-1], label='Consensus', fraction=.05)
    fig.savefig(a.output, dpi=300, bbox_inches='tight')
    plt.close(fig)

if __name__ == '__main__':
    main()
