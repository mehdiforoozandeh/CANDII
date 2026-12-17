import sys, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import recipe as R
rng = np.random.default_rng(1); G = 1_000_003
n = np.zeros(G, np.int32); idx = rng.integers(0, G, 30000); np.add.at(n, idx, 1)
for mode in ('chip', 'atac', 'dnase'):
    for v in R.VARIANTS:
        new = R.extend_bins(n, 50, 180, mode, v, seed=3, frag_for_local=180)
        # brute force per-base reference
        pos = np.flatnonzero(n); (op, wp), (om, wm) = R.plus_minus_boxes(50, 180, mode)
        if v == 'center':
            w = 180 if mode == 'chip' else 150; old = R.bins(R.pile_boxes(n, int(round(25 - w / 2)), w, G))
        elif v == 'half':
            h = n * 0.5; old = R.bins(R.pile_boxes(None, op, wp, G, h) + R.pile_boxes(None, om, wm, G, h))
        else:
            r = np.random.default_rng(3); p = np.full(pos.size, .5) if v == 'random' else R.local_plus_share(n, pos, 50, 180, prior=float(v[6:]) if v.startswith('localp') else 0.0)
            k = r.binomial(n[pos], p); a = np.zeros(G, np.int32); b = np.zeros(G, np.int32); a[pos] = k; b[pos] = n[pos] - k
            old = R.bins(R.pile_boxes(a, op, wp, G) + R.pile_boxes(b, om, wm, G))
        print(mode, v, 'max abs diff', float(np.abs(new - old).max()))
