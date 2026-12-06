# Labeled partial orders and topologies on 20 points

The number of partial orders on a fixed set of 20 labels is

```
P(20)   = 2318349898859360533546006682188851320190219
T(20)   = 2444993644239788020763559347254270305422234
G(17,3) =   18539029019606797121385291203257246065878
```

The first number also counts labeled T₀ topologies. The second counts all labeled topologies. The third is the quantity we needed to compute for this enumeration. If a poset has `d` order ideals, it contributes `d³` to the cubic moment. The 17-point moment above sums this quantity over all partial orders on 17 labels. The corresponding sequences are [A001035](https://oeis.org/A001035), [A000798](https://oeis.org/A000798) and [A397764](https://oeis.org/A397764). [Paper draft](paper/p20.pdf) · [LaTeX source](paper/p20.tex)

## Verify the numbers

From the repository root, run the following with Python 3.8 or newer.

```sh
python3 scripts/verify_residue_table.py data/shards.csv.gz
```

This reads all 471,634 rows. It reconstructs the integer sums by the Chinese remainder theorem, checks them against known counts, and prints the three results above. It reproduces the original finalizer receipt, which records coverage for every stratum, G(17,3) and P(20), then computes T(20) by the Stirling transform. A stratum here is simply the set of shards with the same number of core points. The verification uses only the Python standard library. [Expected output](data/verification.txt) · [Original receipt](data/COMPLETE)

File digests are recorded in [SHA256SUMS](SHA256SUMS). Run `shasum -a 256 -c SHA256SUMS` (or `sha256sum -c SHA256SUMS` on Linux) from the repository root to verify the entire deposit.

## Method

An order ideal is a subset closed under taking smaller elements. Start with a one-point order on `c` and two new points `x,y` required to be minimal. Each may lie below `c` or be incomparable with it. The four resulting orders have 8, 6, 6 and 5 ideals. Together they contribute `8³ + 6³ + 6³ + 5³ = 1069`. The example and its extension to the full cubic moment on three labels can be run directly.

```sh
python3 src/worked_example.py
```

For the 17-point calculation, prescribe `r` labels to be minimal and leave the order on the other `m = 17 − r` labels free. An unlabeled order on those `m` labels is a *core*. Each new minimum may be placed below any upward-closed subset of the core. The kernel sums the cubes of the resulting ideal counts. One representative of each core contributes with the labeling weight `m! / |Aut(Q)|`. The 15-point stratum uses two prescribed minima, the 14-point stratum three. The marked-minimum identity in the paper combines the strata to give `G(17,3)`.

At 19 points the calculation used a single inserted point. At 20 points the marked-minimum identity lets the largest core size stay at 15. The Erné–Stege reduction and the lower moments then give

```
P(20) = 1140 G(17,3) − 18816143183492388184833225289524409194910701.
T(20) = P(20) + 126643745380427487217552665065418985232015.
```

The second identity is the Stirling transform. To see why it occurs, partition the labels of a finite topology by topological indistinguishability. Its quotient is a T₀ topology, equivalently a partial order on the blocks. Both constants above can be rebuilt from the earlier counts with `python3 scripts/assemble_constant.py`. [P(19) code and data](https://github.com/Rafael-Ayala/posets-and-topologies-19/tree/704b5eab45ded166ed8fbfa4ed3de81b5eed5ee5)

## Repository layout

| File | Contents |
|---|---|
| [src/direct_kernels.cpp](src/direct_kernels.cpp), [src/rank3_kernel.hpp](src/rank3_kernel.hpp) | C++17 worker used for the census, including the two- and three-minimum kernels. |
| [src/reference_moments.py](src/reference_moments.py) | Direct enumeration of labeled orders and an exact test of the reduction through six points. |
| [scripts/assemble.py](scripts/assemble.py) | Production assembler. It validates individual shard files and combines the strata. |
| [scripts/run_shard.py](scripts/run_shard.py), [scripts/make_shards_csv.py](scripts/make_shards_csv.py) | Run one canonical shard and collect finished outputs into a portable residue table. |
| [data/shards.csv.gz](data/shards.csv.gz) | Complete residue table in core-size and shard-index order. |
| [data/strata.csv](data/strata.csv) | The same table summed and reconstructed as exact integers, one row per core size. |
| [data/moments.csv](data/moments.csv), [data/d_histograms.txt](data/d_histograms.txt) | Earlier moments and ideal-count histograms from the P(19) deposit. |
| [data/m15-parents.tsv](data/m15-parents.tsv) | Index and parent count of each of the 307,200 historical 15-point shards. |
| [data/expected_values.json](data/expected_values.json) | The three results above, written as decimal strings to preserve every digit. |
| [verification/README.md](verification/README.md) | Independent prime-pair reconstructions, lower-order replays, arithmetic certificates and tests of the two largest kernels. |

## Residue table

The first five columns are `i,parts,parents,m,r`. Shard `i` belongs to the partition of the `m`-point cores into `parts` pieces. `parents` is the number of unlabeled cores generated in that piece. For each core the worker accumulates three quantities, each reduced modulo four primes.

| Columns | Quantity in this shard |
|---|---|
| `p0` through `p3` | The marked contribution, summed with labeling weights over cores and all attachments of the specified minima. |
| `weight_p0` through `weight_p3` | Sum of the labeling weights. |
| `diag_p0` through `diag_p3` | Sum of `weight × d(Q)^(20−m)`, with `d(Q)` the number of order ideals of the core. |

The four primes in column order are `2305843009213693951`, `2305843009213693921`, `2305843009213693907` and `2305843009213693723`. The worker recorded the four residues in a single pass. The ordinary verifier reconstructs each subtotal with the first three and checks the fourth. An independent verifier can use any pair on its own. For example, these commands use two disjoint pairs.

```sh
python3 scripts/audit_shard_crt.py data/shards.csv.gz data/d_histograms.txt --pair 01
python3 scripts/audit_shard_crt.py data/shards.csv.gz data/d_histograms.txt --pair 23
```

Each run recovers the same 1,414,902 integers. The weight and diagonal checks use historical data. The marked sums use bounds on contributions and congruences from smaller orders to resolve possible CRT multiples. A common error in the value fed to all four primes can survive modular agreement. The lower-order replays and direct tests of the counting code address that separate question. [Derivation and test commands](verification/README.md)

## Reproduce the enumeration

For a fresh enumeration, build the worker with a C++17 compiler supporting unsigned 128-bit integers, and build Gunnar Brinkmann’s `genposetg` from the included nauty 2.8.9 source. These commands also run the worker’s self-test.

```sh
mkdir -p build
c++ -O3 -std=c++17 src/direct_kernels.cpp -o build/census
build/census --selftest
tar xzf vendor/nauty/nauty2_8_9.tar.gz -C build
(cd build/nauty2_8_9 && ./configure && make genposetg)
```

For a small complete example, generate and filter every 5-point core. The result contains 63 unlabeled parents.

```sh
python3 scripts/run_shard.py 5 0 rerun --generator build/nauty2_8_9/genposetg --worker build/census
python3 scripts/assemble.py --verify-row rerun/m05/shard-5-0-of-1.csv
```

For example, `JOBS=2 scripts/run_shards.sh 4 5` runs the complete four- and five-point strata and reuses finished shards. With no positional arguments the script visits every size. Set `OUTDIR`, `GENPOSETG` and `WORKER` to override its defaults.

For a batch scheduler, submit one invocation of `run_shard.py m i rerun` per row of the partition below, using indices from zero to one less than the shard count. Supply the same two executable paths as in the example. Each shard is independent. The driver checks and skips a previously completed file. An interrupted invocation can be restarted from the beginning of its shard. On large strata the production run also checkpointed the generator cursor and the partial sums inside each shard.

| Core size `m` | 0–9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Shards per size | 1 | 8 | 64 | 512 | 32,768 | 131,072 | 307,200 |

For example, shard 17 of the 15-point partition corresponds to the following pipeline. The generator writes topologically labeled orders in digraph6 format. The worker obtains the automorphism order of each core, constructs its ideals and emits a single row of totals.

```sh
build/nauty2_8_9/genposetg 15 t m 17 307200 | build/census --digraph6 15 2
```

Once every shard is complete, collect the files and compare the reconstruction with the stored results.

```sh
python3 scripts/make_shards_csv.py rerun rebuilt.csv.gz
python3 scripts/verify_residue_table.py rebuilt.csv.gz
python3 scripts/verify_residue_table.py rebuilt.csv.gz --print-strata > rebuilt-strata.csv
diff data/strata.csv rebuilt-strata.csv
```

The collector checks the SHA-256 of the uncompressed stream against the frozen result. Its `--partial` option is useful for inspecting a smaller collection such as the 5-point example. Pass `--partial` to the verifier too when checking a partial file.

## References and citation

- R. Ayala, *The number of labeled partial orders and topologies on 19 points*, 2026. [Paper](https://arxiv.org/abs/2606.31526) · [Code and data](https://github.com/Rafael-Ayala/posets-and-topologies-19)
- M. Erné and K. Stege, *Counting finite posets and topologies*, Order **8** (1991), 247–265. [DOI](https://doi.org/10.1007/BF00383446)
- G. Brinkmann and B. D. McKay, *Posets on up to 16 points*, Order **19** (2002), 147–179. [Paper](https://users.cecs.anu.edu.au/~bdm/papers/posets.pdf)
- A. Björklund, T. Husfeldt, P. Kaski, M. Koivisto, J. Nederlof and P. Parviainen, *Fast Zeta Transforms for Lattices with Few Irreducibles*, SODA 2012, 1436–1444. [DOI](https://doi.org/10.1137/1.9781611973099.113)
- G. Tuffal, *Congruences modulo pᵉ des nombres P(i,j,n) et P′(i,j,n) et automorphismes des ordres sans jumeaux*, Zenodo, 2026, [doi:10.5281/zenodo.24496521](https://doi.org/10.5281/zenodo.24496521). See Corollary 4.15 and Tables 4–5 for the predicted residues.

For the new values, cite Rafael Ayala’s accompanying 20-point manuscript and the OEIS entries for labeled posets and topologies. For the historical moment tables, cite the 19-point paper. [Source and data notices](LICENSE)
