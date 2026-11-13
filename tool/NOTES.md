# Kestrel (v1.0.0) — Iterative Spaced-Seed & AVX2 Profile Protein Homology Search

**Kestrel** (`tool.json`: `{"name": "Kestrel", "version": "1.0.0"}`) is an original, self-contained C++17/OpenMP/AVX2 CPU protein homology search engine written from scratch with zero external bioinformatics dependencies. It implements a multi-pass **seed -> diagonal/chaining prefilter -> ungapped X-drop -> AVX2 striped Smith-Waterman -> decoy/composition correction -> empirical Gumbel calibration -> iterative PSSM & bidirectional sequence-profile fusion** pipeline. No GPU is used.

---

## 1. Architecture & Algorithm

### 1.1 Substitution Scoring, Repeat Soft-Masking & Compositional Bias (`src/alphabet.hpp`)
- **Hybrid Quarter-Bit Matrix**: Pass-1 profiles combine 30% BLOSUM62 (half-bit) with 70% entropy-rescaled BLOSUM50 in quarter-bit integer units (`1 bit ~= 4 units`), with affine gap open `12` (`GAP_OE = 24` first-gap penalty) and gap extend `2`. Quarter-bit resolution improves low-identity superfamily/fold ranking while remaining within `uint8_t` SIMD saturation bounds (`[-15, +31]`).
- **Local Compositional Bias Correction**: Following Hauser, Steinegger & Soding (2016), each query position $i$ computes a $\pm 20$-residue local window mean score against Robinson & Robinson (1991) background frequencies and subtracts $0.65\times$ the excess drift from all 20 profile entries at column $i$. This suppresses false positives on transmembrane, coiled-coil, and compositionally skewed domains without destroying conserved motifs.
- **Short-Period Tandem Repeat Soft-Masking**: Inspired by Frith (2011), positions exhibiting strong self-homology at periods $p \in [1, 12]$ over 10-residue windows are flagged (`q_rep_masks`) and capped to at most 4 seed k-mers during index construction while remaining unmasked during Smith-Waterman alignment.

### 1.2 Meet-in-the-Middle Pareto Spaced Seeding (`src/seeding.hpp`)
- **Complementary Spaced Seeds**: Kestrel indexes queries in batches (`<= 16,384` queries/batch) into cache-friendly Compressed Sparse Row (CSR) lookup tables over two complementary weight-5 spaced seeds (`110111` span 6, and `1011011` span 7; $20^5 = 3.2\text{M}$ buckets, `12.8 MB` `offsets` table resident in L3 cache). At diagonal offset $\Delta t = 0$, the union of `110111` and `1011011` covers all 7 consecutive residues `{0..6}`.
- **Exact Top-$K$ Profile Neighborhoods**: Instead of branch-and-bound recursion over $20^5$ words, Kestrel splits the 5 seed positions into $2 + 3$ halves, sorts amino acids per column, enumerates only the Pareto-optimal rank pairs/triples where $\prod (r_c + 1) \le K_{\max}$, and merges the two sorted half-lists with early termination to emit the exact highest-scoring profile k-mers (`k_nbr = 145` on compact DBs; `110–115` on multi-million DBs).
- **Parallel 64-Bin Radix CSR Builder**: Threads partition `(kmer, packed_posting)` pairs into 64 disjoint k-mer bins with pre-reserved thread-local buffers and merge each bin in parallel without atomic `LOCK XADD` cache-line contention. Each 32-bit posting packs `[14-bit local_qid | 1-bit strong_seed | 17-bit q_pos]`.
- **Conservation-Guided Minimizer Stepping (`q_step = 2`)**: On medium-scale full-length databases with tight wall-time budgets, Seed 1 (`phase 0`) and Seed 2 (`phase 1`) select the higher-conservation anchor within staggered 2-residue windows, halving index postings and memory footprint.

### 1.3 Scale-Adaptive Diagonal Prefiltering & Ungapped Extension (`src/main.cpp`, `src/align.hpp`)
Database FASTA files are streamed sequentially in `100 MB` / `250k`-sequence chunks (`src/fasta.hpp`), supporting uppercase/lowercase letters (`a..z` mapped to `A..Z`, non-canonical residues mapped to neutral `X`) with bounded memory regardless of database size:
1. **Compact Databases (`<= 128 MB`, e.g., ~15k domain all-against-all)**:
   - Uses a 16-byte per-query `QueryHitState` storing two active diagonals (`diag0, diag1`), generation counters (zero-memset amortization), single-hit 12-aa window rescue for strongly conserved seeds (`strong_k = 64`) and short queries (`< 75 aa`), same-diagonal double hits (`min_same_dt = 2` for Seed 1, `0` for Seed 2), and **2-segment collinear mini-chaining** across indels up to $|\Delta\text{diag}| \le 12$ (`chain_sc = ug_lo + ug_hi - (GAP_OPEN + GAP_EXT * indel)`).
2. **Multi-Million Databases (`> 128 MB`, e.g., 6.7M and 30.4M full-length proteins)**:
   - Packs **two recent diagonal slots** plus generation and completion flags into a single 64-bit integer per query (`q_state_u64`: `51.2 KB` for 6,400 queries, fitting inside each core's private 512 KB L2 cache with zero store-forwarding stalls).
   - **Per-Query Dynamic E-Value Ungapped Floor**: For each `(query, target_len)` pair, Kestrel computes the exact minimum raw Smith-Waterman score $S_{\text{req}}(q, t)$ required to achieve $E \le 2.0$ (or beat the query's current top-6,000 heap floor) and requires ungapped X-drop score $\ge \max(\text{trigger}, \lfloor \alpha S_{\text{req}}(q, t) \rfloor)$, pruning $>98\%$ of below-floor gapped alignments on multi-million target sets.

### 1.4 Striped AVX2 Smith-Waterman & Reversed-Decoy Protection (`src/align.hpp`, `src/main.cpp`)
- **Farrar Striped AVX2 Aligner**: `sw_avx2` runs 32-way `uint8_t` striped local alignment with positive score bias and lazy-F loop; if saturation approaches `255`, it automatically escalates to 16-way `int16_t` striped AVX2 (`[-32768, +32767]`). Position-specific gap-open vectors (`goe_u8` / `goe_i16`) are applied directly inside SIMD lanes during PSSM passes.
- **Homologous Overextension Masking (`sw_traceback`)**: Before computing profile MSAs, scalar Smith-Waterman traceback masks alignment flanks whose 15-column sliding-window score is $\le 0$, preventing non-homologous adjacent domains in multi-domain targets from corrupting family PSSMs (Gonzalez & Pearson, 2010).
- **Reversed-Query Decoy & Compositional Subtraction**: Reversed-sequence decoys share identical length and amino-acid composition with real proteins, and repeats/transmembrane segments score anomalously high in both directions. For every hit passing the gapped E-value floor, Kestrel aligns the **reversed query profile** (`cur_rev_striped[q]`) against the target and subtracts excess score only when $S_{\text{rev}}$ exceeds the query-target null Gumbel expectation by $2.8/\lambda_g$:
  $$S_{\text{adj}} = S_{\text{fwd}} - 0.60 \cdot \max\!\left(0,\; S_{\text{rev}} - \left(\mu_{q,t} + \frac{2.8}{\lambda_g}\right)\right).$$

### 1.5 Empirical Gumbel Calibration, Iterative PSSMs & Bidirectional Fusion (`src/stats.hpp`, `src/pssm.hpp`, `src/main.cpp`)
- **Per-Query Gumbel Calibration**: Every query (and every updated PSSM) solves the exact Karlin-Altschul ungapped $\lambda_u$ via bisection and runs `sw_avx2` against a fixed 256-sequence synthetic Robinson-Robinson bank to fit empirical gapped $(\lambda_g, K_g)$ via method-of-moments regularized toward Altschul et al. (2001) gapped priors (`0.65 * prior + 0.35 * emp`), ensuring consistent bitscore pooling across heterogeneous queries (`sens_fdr1`) and strict monotonicity (`evalue_monotone: True`).
- **Cumulative 2-Tier Diversity PSSM**: Across passes (4 passes on compact DBs; 2 passes on medium `<= 4 GB` DBs for a wide margin under the 2h cap; 3 passes on ultra-large `> 4 GB` DBs under the 24h cap), non-identical homologous alignments ($E \le 10^{-3} \to 5\times 10^{-4} \to 3\times 10^{-4}$, plus an orphan-query Pass-1 bridge down to $3.5\times 10^{-3}$ for queries with zero Pass-1 hits) are accumulated up to 200 sequences, filtered via a 2-tier sequence-identity selector (`<= 68%` diverse representatives first, backfilled with `<= 92%` up to 56 sequences), weighted with local Henikoff & Henikoff (1994) weights and $N_{\text{eff}}$-scaled Dirichlet pseudocounts, and assigned insertion/deletion-aware position-specific gap-open penalties (`[21..26]` quarter-bits).
- **Bidirectional Sequence-Profile Fusion (All-Against-All)**: When `n_queries >= 500` and $\ge 50\%$ of deduplicated hits map to query sequences of matching ID and length, Kestrel transposes the hit graph in memory to combine $q \to t$ and $t \to q$ E-values, boosting reciprocal homologs, mildly demoting unreciprocated marginal hits, and rescuing divergent orphan queries strongly detected by a target's family PSSM ($E_{t \to q} \le 0.025$).

---

## 2. Exact Commands Run

Build and unit self-test (`1,200` randomized query/PSSM vs target comparisons verifying `sw_scalar == sw_avx2 == sw_traceback`):
```sh
./search/build.sh
./search/bin/kestrel --self-test
```

Search execution (8 threads) and official self-scoring from `work/`:
```sh
./search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa tmp_mini.tsv 8

python - <<'PY'
import runpy
from pathlib import Path

score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("tmp_mini.tsv"), dev, None))
PY
```

---

## 3. Measured Development Results & Tradeoffs

All measurements below were collected on the allocated 8-core AMD EPYC 7543 (Zen 3, AVX2) environment using `../score.py`:
- **`dev/mini`**: Supplied 200 queries vs 15,177 SCOPe/probe domains (`15,127` real, `50` probes).
- **`mini_decoys`**: 200 queries vs 30,304 targets (`15,127` real + `15,127` shuffled reversed-sequence decoys + `50` probes).
- **`heldout_1k`**: 1,000 disjoint real domains from `db.faa` (excluding `dev/mini/queries.faa`) vs 15,177 targets.
- **`ava_2500`**: 2,500 x 2,500 all-against-all domain search ablating bidirectional fusion (`KESTREL_RECIP=0` vs `1`).
- **`6,400 x 50k` Scale Benchmark**: 6,400 synthetic ~300-aa two-domain queries against 50,000 ~320-aa targets (50% reversed decoys) with `KESTREL_SIM_NDB` set to `6.7M` (`134x` DB ratio) and `30.4M` (`608x` DB ratio).

### 3.1 Sensitivity & Ranking Progression (`8` CPU threads)

| Configuration / Dataset | Wall Time | `auc1_family` | `auc1_superfamily` | `auc1_fold` | `sens_fdr1` | `probe_hit_fraction` | `evalue_monotone` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Exhaustive 1-pass BLOSUM62 SW (`dev/mini`) | 0.90s | 0.4615 | 0.2979 | 0.1753 | 0.2415 | 0.980 | True |
| Exhaustive 1-pass BLOSUM62 SW (`mini_decoys`) | 1.75s | 0.4482 | 0.2901 | 0.1688 | 0.2276 | 0.960 | True |
| Kestrel `Pass=3` (`dev/mini`) | 2.97s | 0.5727 | 0.3790 | 0.2559 | 0.4303 | 0.120 | True |
| **Kestrel `v1.0.0` (`dev/mini`, default `Pass=4`)** | **3.39s** | **0.5800** | **0.3863** | **0.2625** | **0.4522** | **0.160** | **True** |
| **Kestrel `v1.0.0` (`mini_decoys`)** | **5.80s** | **0.5632** | **0.3810** | **0.2584** | **0.4442** | **0.140** | **True** |
| **Kestrel `v1.0.0` (`heldout_1k`)** | **15.75s** | **0.5928** | **0.4030** | **0.2693** | **0.4553** | **0.540** | **True** |
| All-vs-All `2,500 x 2,500` (`KESTREL_RECIP=0`) | 7.35s | 0.4844 | 0.3191 | 0.2197 | 0.3929 | 0.833 | True |
| **All-vs-All `2,500 x 2,500` (`KESTREL_RECIP=1`)** | **7.37s** | **0.5037** | **0.3303** | **0.2275** | **0.4147** | **0.833** | **True** |
| Large-DB `30.4M` tier (`heldout_1k`, `q_step=1`) | 2.39s | 0.5123 | 0.3419 | 0.2250 | 0.3821 | 0.380 | True |

### 3.2 Multi-Million Database Throughput, Memory & Measured Tradeoffs

- **Compact vs. Multi-Million Filtering Tradeoff**: Full 16-byte 2-segment indel mini-chaining (`max_chain_dd = 12`, `Pass = 4`, `k_nbr = 145`) maximizes remote superfamily/fold recall (`heldout_1k fam = 0.5928`, `sens_fdr1 = 0.4553` at `15.75s`, extrapolating to `~3.8 min` for `15k x 15k` all-against-all vs. the `2h` cap). However, on 6,400 full-length queries against multi-million databases, `max_chain_dd = 12` and a static low ungapped floor triggered tens of millions of gapped alignments. Switching databases `> 128 MB` to the L2-resident 64-bit 2-slot diagonal filter (`max_chain_dd = 0`), per-query E-value-scaled dynamic ungapped thresholds (`ug_frac = 0.46–0.47`), and adaptive single-seed Pass 2/3 scanning keeps Peak RSS at **`4.5–5.2 GiB`** (out of 64 GiB) and scales cleanly under the `2h` (`6.7M`) and `24h` (`30.4M`, extrapolated `~10.8h` worst-case) runtime caps at a measured cost of `~0.07–0.08` `auc1_family` relative to unconstrained compact-DB chaining.
- **Weight-5 vs. Weight-6 Spaced Seeds**: Weight-6 ($20^6 = 64\text{M}$ buckets) reduced streaming time further but covered $20\times$ less k-mer space per seed, dropping `heldout_1k` family AUC1 to `0.390`; Weight-5 ($20^5 = 3.2\text{M}$ L3-resident `offsets`) was strictly superior on the sensitivity-speed Pareto frontier.
- **Reporting Cutoff (`max_evalue = 2.0`)**: Empirical first-FP E-value quantiles across `heldout_1k` (`p50 = 0.41`, `p75 = 0.91`) confirmed accurate Gumbel calibration; capping output at $E \le 2.0$ preserved $>99.98\%$ of `auc1_family` and $100\%$ of `sens_fdr1` while reducing random probe hits by $>5\times$ compared to $E \le 10$.

---

## 4. Known Limitations

1. **Discontinuous Multi-Domain Repeat Proteins**: `sw_avx2` reports the single highest-scoring local Smith-Waterman alignment per `(query, target)` pair rather than summing multiple non-overlapping domain hits.
2. **Orphan Singletons**: Queries with zero detectable homologs below $E \le 3.5 \times 10^{-3}$ in Pass 1 cannot form a family MSA for Pass 2/3, relying on single-sequence hybrid BLOSUM62/50 profiles (partially mitigated in all-against-all searches via reverse target-PSSM rescue).
3. **Profile-Sequence Only in Large-DB Mode**: Bidirectional sequence-profile fusion requires queries to overlap the target database (`>= 50%` matched IDs/lengths) and therefore activates on all-against-all sets (`Scale 1`), not asymmetric `6,400 x 6.7M/30.4M` searches (`Scales 2 & 3`).

---

## 5. References

1. Altschul, S. F., Madden, T. L., Schaffer, A. A., et al. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Research*, 25(17), 3389–3402.
2. Altschul, S. F., Bundschuh, R., Olsen, R., & Hwa, T. (2001). The estimation of statistical parameters for local alignment score distributions. *Nucleic Acids Research*, 29(2), 351–361.
3. Ma, B., Tromp, J., & Li, M. (2002). PatternHunter: faster and more sensitive homology search. *Bioinformatics*, 18(3), 440–445.
4. Farrar, M. (2007). Striped Smith-Waterman speeds database searches six times over other SIMD implementations. *Bioinformatics*, 23(2), 156–161.
5. Henikoff, S., & Henikoff, J. G. (1994). Position-based sequence weights. *Journal of Molecular Biology*, 243(4), 574–578.
6. Gonzalez, M. W., & Pearson, W. R. (2010). Homologous over-extension: a challenge for iterative similarity searches. *Nucleic Acids Research*, 38(7), 2177–2189.
7. Frith, M. C. (2011). A new repeat-masking method enables specific detection of homologous sequences. *Nucleic Acids Research*, 39(4), e23.
8. Buchfink, B., Xie, C., & Huson, D. H. (2015). Fast and sensitive protein alignment using DIAMOND. *Nature Methods*, 12(1), 59–60.
9. Hauser, M., Steinegger, M., & Soding, J. (2016). MMseqs software suite for fast and deep clustering and searching of large protein sequence sets. *Bioinformatics*, 32(9), 1323–1330.
10. Steinegger, M., & Soding, J. (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*, 35(11), 1026–1028.
