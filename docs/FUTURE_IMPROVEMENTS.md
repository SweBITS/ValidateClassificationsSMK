# Future Improvements & Feature Roadmap

This document tracks prioritized performance optimizations, algorithmic explorations, and operational improvements identified during large-scale validation runs (such as the 400-species Ljungbyhed `Trends400` cohort).

---

## 1. Stage 5 Memory Optimization: Eliminate High-Cardinality `read_id` Group-By

**Status:** Proposed (High Priority for hyper-abundant species)  
**Affected Files:**
- `workflow/scripts/filter_sam_to_parquet.py`
- `workflow/scripts/validate_and_regress.py`
- `workflow/scripts/generate_enhanced_species_dashboard.py` (lines 604–614)
- `workflow/rules/06_regress_and_report.smk`

### Empirical Bottleneck (`Trends400` — *Betula pendula*, TaxID `3505`)
- **Input:** `1,167,630,201` read pairs (`67 GB` R1 + `67 GB` R2 gzipped).
- **Parquet artifact:** `3505.passing_alignments.parquet` is **`13 GB`** on disk (compressed/dictionary-encoded), containing **`1,728,362,672` rows** (`864M` passing read pairs × `2` mate rows per pair) with full `String` columns (`read_id`, `sample_id`, `cr_id`, `bin_id`).
- **Observed Peak RSS:**
  - `validate_and_regress_species`: **`297.5 GB` peak RSS** (`9m 46s`; `~22.9×` Parquet size; succeeded on Attempt 1 thanks to its `30×` Parquet-size memory heuristic).
  - `generate_species_10panel_figure`: **OOM'd at `47 GB`, `80 GB`, and `136 GB`** because its Attempt 1 heuristic (`input_mb_mult = 3.0`) underestimates the compressed-to-in-memory expansion. **Succeeded on Attempt 4 (`232 GB` requested, SLURM job `48884923`)** in **`22m 34s`** (total job `23m 56s`), peaking at **`203.1 GiB` (`218.1 GB` / `212,983,396 KB`) SLURM `MaxRSS`** (`195.6 GB` Snakemake script `max_rss`, `365.1 GB` `max_vms`, `~16.8×` the `13 GB` Parquet size).

### Root Cause
Although both scripts use `pl.scan_parquet(...)`, they perform an un-streamed in-memory `group_by(["read_id", "sample_id", "cr_id", "bin_id"]).collect()` strictly to collapse the two mate rows of each passing pair (e.g., computing `pair_max_mm` for the Panel D2 identity histogram in `generate_enhanced_species_dashboard.py:604-614`, or deduplicating fragments in `validate_and_regress.py`). Polars must decompress all `1.73B` unique Illumina `read_id` strings plus `sample_id`/`cr_id`/`bin_id` strings and materialize an **864-million-key hash table in RAM**.

### Proposed Solutions
1. **Best long-term fix — emit pair-level Parquet + pre-aggregated histograms in `filter_sam_to_parquet.py`:**
   - Because `filter_sam_to_parquet.py` already pairs R1 and R2 mates on the fly when enforcing `RNEXT == "="` and dual-mate filters, write **1 row per passing read pair** (with `pair_max_mismatch_frac`, `pair_min_mapq`, etc.) and drop `read_id` entirely (or hash it to `UInt64` only if needed). This halves Parquet disk size and eliminates the high-cardinality `read_id` `group_by` completely.
   - Pre-aggregate the `(bin_id, id_bin)` pair-minimum identity histogram (a tiny `n_bins × 12` table) and `(cr_id, sample_id)` counts directly during SAM streaming, reducing Stage 5 peak RSS from **~300 GB down to < 2 GB**.
2. **Low-effort intermediate fix — Polars streaming + updated heuristic:**
   - Switch the high-cardinality `.collect()` calls to `.collect(engine="streaming")` and benchmark peak RSS on `3505.passing_alignments.parquet`.
   - Raise `plot_species_10panel`'s `input_mb_mult` in `workflow/rules/06_regress_and_report.smk` from `3.0` to `25.0–30.0` (matching `validate_and_regress`) as an immediate safety net for uncompressed string expansion.

---

## 2. Explore Subsampling for Hyper-Abundant Species

**Status:** Proposed (Research / Benchmarking)  
**Motivation:**
In `Trends400`, just `11` hyper-abundant species (`> 50M` read pairs each) accounted for **`2.54B / 3.04B` (`83%`)** of all clade reads. For *Betula pendula* (`3505`), `864M` passing read pairs mapped across a `~404 Mbp` genome (`> 600×` coverage), requiring `5h 05m` on `16` cores (`289 GB` RAM requested) for `minimap2` alone plus `~300 GB` RAM in Stage 5 — far beyond the coverage needed to accurately estimate the linear regression slope, Pearson $R$ (`0.9451`, `0` bins pruned), and outlier bins.

### Candidate Subsampling Strategies (Deterministic via `random_seed`)
Because Stage 5 computes both the **genomic proportionality regression** and **516-week temporal diagnostics / time series** (Panels C, G, H, I, J), any subsampling must preserve unbiased temporal abundance estimates:

1. **Stratified Per-Week Cap (Recommended to test first):**
   - Keep **100%** of read pairs in low-abundance weeks (below a threshold such as `max_pairs_per_week = 100,000–250,000`), and deterministically downsample only peak-bloom weeks (e.g., spring birch pollen weeks with tens of millions of reads) during `extract_sample_reads` or `merge_species_fastq`.
   - Record each week's exact sampling weight $w_t = N_{\text{raw},t} / N_{\text{kept},t}$ so `validated_clean_bin_reads` can be rescaled without losing detection sensitivity in quiet off-season weeks.
   - *Caveat to check:* Ensure the pooled bin regression accounts for per-week weights $w_t$ (so high-abundance peak weeks still reflect their true proportion of the total signal).
2. **Global Uniform Proportional Subsampling:**
   - If a species exceeds `max_pairs_per_species` (e.g., `10M–20M` pairs), retain each read pair with uniform probability $p = \text{cap} / N_{\text{total}}$ and scale all validated counts back by $1/p$.
   - *Caveat to check:* For a `1.17B`-read species, $p \approx 0.01$ drops rare off-season weeks (`< 100` reads) to zero, increasing Poisson noise in low-count weeks.
3. **Target-Coverage Cap:**
   - Scale the subsample cap to genome/CR length (e.g., cap at `5×–10×` expected CR depth) rather than a fixed read count, since a `40 Mbp` fungus needs far fewer reads than a `4 Gbp` plant to achieve uniform Poisson precision across all `n_bins` bins.

### Validation Plan Before Enabling by Default
- Benchmark candidate strategies against the **completed full-depth `batch_08_mega_reads` (`11` species)** from `Trends400`.
- Verify concordance across: initial & final Pearson $R$, OLS slope/intercept (after rescaling), exact set of pruned outlier bins, bin-level cosine similarity (Panel C/G), and weekly time-series correlation ($r$ across all 516 weeks, including low-count tails).
- Expose as opt-in config keys (e.g., `subsample_max_pairs_per_week: 0` or `subsample_target_depth: 0`, disabled by default for backwards compatibility) and display a clear badge/annotation in HTML reports and logs whenever subsampling was applied.

---

## 3. Smaller Operational Improvements Noted from `Trends400`

- **Avoid `PATH` dependency in `workflow_start_info` (`00_preflight_and_assemblies.smk`):** Replace `subprocess.check_output(["snakemake", "--version"])` with importing `snakemake.__version__` (or `Path(sys.executable).parent / "snakemake"`), so submitting the controller SLURM job by absolute path without modifying `PATH` never fails `workflow_start_info` (and never requires appending `snakemake/bin` to `PATH`, where prepending can shadow rule conda environments).
- **Short Organellar Genomes (`50–165 kb`) & Bin-Edge Effects:** Empirical `batch_09_organellar` results (`1` chloroplast + `6` mitogenomes, `58.7–163.4 kb`) confirmed that `n_bins = 50` makes the smallest bins only `~350–900 bp` long, causing strong paired-end edge-clipping loss (`2/7` validated at `50` bins → `4/7` at `20` bins → `6/7` at `10` bins). Consider adding a config option / warning or automatic minimum mean bin length (e.g., `>= 5 kb`) when validating organellar or tiny viral/microbial genomes, and an option to map against the un-split CR FASTA (or padded intervals) before assigning pairs to bins by fragment midpoint.
