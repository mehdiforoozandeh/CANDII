import sys, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import recipe as R
rng = np.random.default_rng(0); G = 2_000_000; L = 50
st = rng.integers(0, G - 300, 200_000); en = st + L
st[:3000] += 0; en[:3000] += rng.choice([-2, -1, 1, 2], 3000)   # 1.5% odd spans
D = np.zeros(G + 1, np.int64); np.add.at(D, st, 1); np.add.at(D, en, -1); D = np.cumsum(D)[:G].astype(np.int32)
n, s = R.decode(D, L)
tl = np.bincount(st, minlength=G)
print('decoder', s, 'abs err/read', np.abs(n - tl).sum() / st.size)
x, y, z = (R.extend_bins(n, L, 200, 'chip', v, seed=0) for v in ('half', 'random', 'localp1'))
print('bin mass x 25 / read (expect about d = 200)', x.sum() * 25 / st.size, y.sum() * 25 / st.size, z.sum() * 25 / st.size)
c = (D * (1e6 / st.size)).astype(np.float32).astype(np.float64)
D2, sh = R.denormalize(c, st.size); print('denorm equal', (D2 == D).mean(), sh)
