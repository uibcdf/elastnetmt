# Sparse low modes on the Linux development checkout

The local Python 3.14 run compares two mode windows and contact densities on
GNMs of 3,600 and 6,000 nodes and ANMs of 1,200 nodes. The 6,000-node
nearest-neighbor GNM supplies an analytic sparse control. The cloud uses
NumPy seed 817 and a cube of side `3 * (nodes / 1200) ** (1/3)` nm.
All systems use unit springs and nonperiodic boundaries.
The [raw measurement record](sparse_local_completion.json) includes timing
samples, process memory and numerical verification for each case.

Each row ran in a fresh Python process on one Intel Xeon E5-2630 v4 core,
with native thread pools limited to one. Preparation starts with an in-memory
MolSysMT structure. The first and repeated mode calls use the same prepared
model. The repeated times are medians of two calls. Query times use the
returned modes for a 12-by-48 PRS block. Peak RSS is the process high-water
mark through those calls, including imports and model preparation.

| Model and geometry | Nodes | Cutoff (Å) | Solver | Modes | Springs | Prepare (ms) | First solve (ms) | Repeat solve (ms) | Repeat PRS (ms) | Peak RSS (MiB) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GNM chain | 6,000 | 2.5 | Shift-invert | 5 | 5,999 | 556 | 44 | 31 | 32 | 197 |
| GNM chain | 6,000 | 2.5 | Shift-invert | 20 | 5,999 | 563 | 91 | 77 | 34 | 209 |
| GNM cloud | 3,600 | 5.5 | Shift-invert | 5 | 48,202 | 758 | 266 | 245 | 20 | 211 |
| GNM cloud | 3,600 | 5.5 | Shift-invert | 20 | 48,202 | 725 | 446 | 424 | 21 | 219 |
| GNM cloud | 3,600 | 8.0 | Shift-invert | 5 | 137,814 | 1,092 | 607 | 583 | 21 | 241 |
| GNM cloud | 3,600 | 8.0 | Shift-invert | 20 | 137,814 | 1,131 | 843 | 798 | 21 | 252 |
| GNM cloud | 6,000 | 5.5 | Shift-invert | 5 | 82,547 | 906 | 600 | 560 | 34 | 238 |
| GNM cloud | 6,000 | 5.5 | Shift-invert | 20 | 82,547 | 916 | 986 | 928 | 36 | 252 |
| GNM cloud | 6,000 | 8.0 | Shift-invert | 5 | 239,584 | 1,684 | 1,414 | 1,348 | 34 | 296 |
| GNM cloud | 6,000 | 8.0 | Shift-invert | 20 | 239,584 | 1,666 | 2,093 | 2,143 | 41 | 313 |
| GNM cloud | 6,000 | 8.0 | Lanczos | 5 | 239,584 | 1,773 | 1,203 | 1,181 | 37 | 261 |
| GNM cloud | 6,000 | 8.0 | Lanczos | 20 | 239,584 | 1,772 | 1,323 | 1,239 | 36 | 262 |
| ANM cloud | 1,200 | 8.0 | Shift-invert | 5 | 40,751 | 804 | 1,307 | 1,206 | 11 | 261 |
| ANM cloud | 1,200 | 8.0 | Shift-invert | 20 | 40,751 | 742 | 1,747 | 1,671 | 12 | 267 |
| ANM cloud | 1,200 | 10.0 | Shift-invert | 5 | 72,679 | 1,082 | 2,144 | 2,017 | 12 | 303 |
| ANM cloud | 1,200 | 10.0 | Shift-invert | 20 | 72,679 | 996 | 2,981 | 2,968 | 13 | 307 |

The denser 6,000-node GNM raises the repeat shift-invert time for twenty
modes from 0.93 s to 2.14 s and peak RSS from 252 to 313 MiB. Lanczos
takes 1.24 s and 262 MiB on the denser network. At five modes the same
comparison is 1.35 s versus 1.18 s. The denser ANM raises the twenty-mode
time from 1.67 to 2.97 s. The complete scan of four fixed 12-node pockets
on the 3,600-node GNM at 8 Å takes 3.62 s. It uses the 5/9 reference and
candidate windows with independent matching and reaches 249 MiB RSS.

All mode calls use a relative eigensolver tolerance of `1e-10`. The analytic
chain or independent SciPy operator verifies every eigenvalue against
`rtol=1e-8, atol=1e-11`, all terminal separators, and the computed subspace.
The ANM control assembles the operator as the Gram matrix of the spring
extension gradients and lifts the six verified rigid modes before applying
ARPACK. The maximum sine of a principal angle across the sixteen cases is
`5.13e-10`. The bounded cases support retaining shift-invert as the default
and offering Lanczos for high-fill networks.

Run one combination per process. The other table rows use the corresponding
node count, cutoff in nm, mode count, model and solver. Add `--pockets 4` to
the five-mode, 3,600-node GNM with an 0.8 nm cutoff to reproduce the scan.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python -m devtools.sparse_benchmark --model gnm --geometry cloud --nodes 6000 \
  --cutoff 0.8 --modes 20 --solver lanczos --output measurement.json
```
