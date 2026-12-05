# Checks on the computation

The complete run comprises 471,634 shards and three integer sums in each shard. The first verification reconstructs all 1,414,902 sums. Further checks use a different CRT implementation, known lower moments, or small posets for which a direct count is practical. The commands below run from the repository root with Python 3.8 or newer. [Recorded output](../data/audit.txt)

## Reconstruct from two disjoint sets of residues

```sh
for pair in 01 02 03 12 13 23; do
  python3 scripts/audit_shard_crt.py data/shards.csv.gz data/d_histograms.txt --pair "$pair"
done
python3 scripts/check_crt_faults.py data/shards.csv.gz data/d_histograms.txt
```

Each invocation reads only the selected numeric residue fields, recovers every shard and assembles all three final counts. All six pairs give SHA-256 `f8fe1028720223bc3c9c9958d2b73fbe3b9eb9a6194698ec08961998d38d7c5f` for the reconstructed rows. The hashed stream is ASCII decimal `m,i,parents,marked,weight,diagonal` in increasing `(m,i)` order, with a line feed after each row and no header. Running the same command without `--pair` compares the six pairs and all four choices of three primes in one pass.

Why do two primes suffice? Write M for their product. A nonnegative true sum can exceed its least CRT representative only by a multiple of M. Each shard’s parent count times m! bounds its weight. The least representatives of the diagonals already sum to the known historical diagonal in every stratum. Their nonnegativity thus excludes an extra multiple in any shard.

For a marked sum, bound the number of ideals above each trace by its rank from the top in a linear extension of the ideal lattice. This excludes extra multiples directly in 471,539 rows. In each of the remaining six strata, the total number of possible extra multiples is small. A p-cycle acting on core labels fixes an antichain of twins. Contract it to one vertex and count the fixed configurations on a smaller core. Direct counts through six points give the independent moduli in the last column below. For each of the six prime pairs, M is coprime to those moduli. Hence the extra multiples must sum to zero in every stratum. [Exact bounds and fixed-point counts](../scripts/audit_shard_crt.py)

| Core size | Rows left by the rank bound | Maximum extra multiples across the stratum | Independent modulus |
|---:|---:|---:|---:|
| 9 | 1 | 3 | 35 |
| 10 | 4 | 11 | 35 |
| 11 | 12 | 30 | 77 |
| 12 | 32 | 54 | 77 |
| 13 | 40 | 46 | 143 |
| 14 | 6 | 6 | 143 |

The fault test changes one or two residues in a copy of the first worker row. All 12 single-residue and 18 two-residue changes were detected.

## Recover the lower moments and congruences

```sh
python3 scripts/assemble_constant.py
python3 scripts/verify_residue_table.py data/shards.csv.gz > build-results.txt
python3 scripts/verify_congruences.py build-results.txt
python3 scripts/check_strata.py data/shards.csv.gz
```

The first script reconstructs every lower diagonal moment from the P(19) data. The third derives the signed-Stirling congruences in Guilhem Tuffal’s Tables 4 and 5. In particular, it reproduces the prediction for P(20) directly from P(0), …, P(19).

| Quantity | Independent prediction |
|---|---|
| P(20), Tuffal Table 4 | 613844017419 modulo 670442572800 |
| G(17,3), Tuffal Table 5 | 2287685078 modulo 8821612800 |
| P(20), two 7-cycles | 3 modulo 49 |
| P(20), four 5-cycles | 219 modulo 625 |
| P(20), combining the preceding constraints with its affine identity | 185655994110219 modulo 351982350720000 |

The residues overlap. For the order of the historical P(19) paper’s check, 232792560, the P(20) residue is 202829259. The stratum checker sums ordered triples of ideals on independently generated cores through eight points. It recovers the exact small-core strata and checks the larger ones by prime-cycle and twin-free Stirling congruences. The fixed counts for 49 and 625 can be recomputed separately. [Proof and orbit counts](prime-powers.md)

```sh
mkdir -p build
c++ -O3 -std=c++17 src/prime_power_certificate.cpp -o build/prime_power
build/prime_power
python3 scripts/orbit_certificate.py
python3 scripts/orbit_f4_check.py
```

The July project notes also made empirical predictions. `python3 scripts/check_forecasts.py build-results.txt` tests these against the new count. One finite-difference conjecture would give P(20) ≡ 219 modulo 243. The independent combined congruence gives 138, which is what the census returns. The registered modulo-81 prediction passes. The measured log₂ P(20) is 140.734078307979. The primary forecast contains it and the rival interval [140.76, 141.08] misses it. [Numerical results](../data/audit.txt)

## Check the counting code with other enumerations

Build the worker as in the repository README, then run

```sh
python3 src/reference_moments.py
python3 scripts/replay_small.py build/census
python3 scripts/check_frontier.py build/census
c++ -O3 -std=c++17 src/benchmark_complete.cpp -o build/one_insertion
python3 scripts/benchmark_complete.py build/census build/one_insertion build/fixtures --target 13 --repeats 1
python3 scripts/benchmark_complete.py build/census build/one_insertion build/fixtures --target 14 --repeats 1
```

The first script enumerates all labeled orders through six points. The replay regenerates small unlabeled orders independently and gets P(10), P(11) and P(12) through both native input formats. At P(13) and P(14) the one-point insertion and marked-minimum methods give the same known counts. At the actual frontier sizes of 14 and 15 the third script uses independent exact calculations on 12 named cores, including asymmetric examples and wide ideal lattices, and compares every residue in both input formats.

The optional historical comparison uses the complete P(19) shard table. If that repository is alongside this one, run

```sh
python3 scripts/check_p19_shards.py ../posets-and-topologies-19/data/shards.csv.gz data/shards.csv.gz
```

The comparison requires SHA-256 `97884428707976ad02dd3d5c4b4177b2e7cfe050f5a081f085464f555c941527` on the older compressed table. It matches 307,200 shard IDs and parent counts, covering 68,275,077,901,156 parents, independently reconstructs all five published G(16,k), and bounds all three P(20) quantities on every 15-point shard by older insertion moments. The historical data used by the ordinary and two-prime verifiers are included in this repository. [Original P(19) table](https://github.com/Rafael-Ayala/posets-and-topologies-19/blob/704b5eab45ded166ed8fbfa4ed3de81b5eed5ee5/data/shards.csv.gz)

## File identity

The compressed P(20) table has SHA-256 `643e32da444b117a4bbd7f1c215a08a0ddf50f4c682df9b676bc8e0c19bdc4f4`. Its uncompressed CSV has SHA-256 `3b21d20f4fa15517f693db3dead00f5de09b04b7b9c1aacd5143891cafbda310`. The production worker was compiled with GCC 8.5.0 on x86-64 with `-O3 -std=c++17 -march=haswell`. Its binary digest was `7d95364eb5ee429f0f651af33489ef9f8b906ee3b2a44e1f89abcfec099f6bf0`. The `genposetg` executable was the same binary used for the earlier 15-point partition, SHA-256 `8e0632bb1de860d670b1748e83a2f045178903326b6fef8aace75ba20775d225`. Its included nauty source distribution has SHA-256 `c97ab42bf48796a86a598bce3e9269047ca2b32c14fc23e07208a244fe52c4ee`.

The export metadata records the row count and the SHA-256 digests of the uncompressed table, assembler and completion receipt. The receipt lists the verified sizes of all 16 strata. The portable verifier reproduces the receipt byte for byte and computes the topology count by the Stirling transform. [Export metadata](../data/snapshot.json) · [Completion receipt](../data/COMPLETE) · [Independent verification](../data/verification.txt)
