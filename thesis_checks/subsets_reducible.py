"""How many subsystem purities are completely reducible?  DU brickwork on a ring of L qudits,
solvable Bell-pair initial state (pairs on the bonds not hit by the first layer).  For every
subset A of the output sites we run the boundary reduction of quench.py.
The locally averaged collision probability is (q+1)^-L sum_A tr rho_A^2, so anticoncentration
is controlled by the subsets that are NOT reducible."""
import itertools
from reducibility import A, B, reduce
from quench import build_quench

L = 12
print("DU brickwork, ring of L=%d, Bell pairs with offset 1" % L)
print("  t | reducible subsets (of %d) | of which contiguous blocks | sum_A d^-N_ab over reducible / (d+1)^L for d=2  [PT: %.2e, SWAP circuit: %.2e]"
      % (2 ** L, 2 / (2 ** L + 1), (2 / 6) ** (L / 2)))
for t in range(0, 9):
    nred = ncont = 0; tot = 0.0
    for mask in range(2 ** L):
        colors = [B if mask >> w & 1 else A for w in range(L)]
        left, nab = reduce(*build_quench([[0]], 1, L, t, colors, offset=1))
        if left == 0:
            nred += 1; tot += 2.0 ** (-nab)
            # contiguous on the ring <=> at most two domain walls
            ncont += sum(colors[w] != colors[(w + 1) % L] for w in range(L)) <= 2
    print(" %2d | %5d | %4d | %.3e" % (t, nred, ncont, tot / 3 ** L))
