#!/usr/bin/env Rscript
# Simulate reads with polyester.
#
# For each seed we produce ONE sample of paired-end reads from the L1-free
# background transcriptome. 
#
#
# TIER SYSTEM ):
#   LTE  = 253    (~4M pairs, low)
#   MTE1 = 1010   (~16M pairs)
#   MTE2 = 2525   (~40M pairs, matches real MCF-7 depth) <- USE THIS
#   HTE  = 15153  (~240M pairs, stress test)


suppressMessages({
  library(polyester)
  library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: 21_polyester.R <input_fasta> <output_dir> <tier> <seed>\n",
       "  tier must be one of: LTE, MTE1, MTE2, HTE")
}
input_fa   <- args[1]
output_dir <- args[2]
tier       <- args[3]
seed       <- as.integer(args[4])

# Pick baseline from tier
base <- switch(tier,
               "LTE"  = 253,
               "MTE1" = 1010,
               "MTE2" = 2525,
               "HTE"  = 15153,
               stop("Unknown tier '", tier, "'. Must be LTE/MTE1/MTE2/HTE."))

cat(sprintf("=== polyester simulation ===\n"))
cat(sprintf("input FASTA: %s\n", input_fa))
cat(sprintf("output dir:  %s\n", output_dir))
cat(sprintf("tier:        %s (baseline = %d)\n", tier, base))
cat(sprintf("seed:        %d\n", seed))
cat(sprintf("R version:   %s\n", R.version.string))
cat(sprintf("polyester:   %s\n", as.character(packageVersion("polyester"))))

# --- Set the seed BEFORE any random draws ---
# This seed governs BOTH the rlnorm depth draws below AND polyester's internal
# read sampling. Same seed => same simulated dataset.
set.seed(seed)

# --- Load transcripts, compute per-transcript read counts ---
cat("\nreading FASTA...\n")
fa <- readDNAStringSet(input_fa)
n <- length(fa)
widths <- width(fa)
cat(sprintf("  %d transcripts\n", n))
cat(sprintf("  median length: %.0f bp\n", median(widths)))
cat(sprintf("  total tx bp:   %s\n", format(sum(as.numeric(widths)), big.mark=",")))

# Per-transcript reads:
#   base       = tier baseline (2525 for MTE2)
#   widths/1000 = length scaling (longer transcripts get proportionally more reads)
#   rlnorm(n, 0, 0.5) = lognormal expression variability per transcript
#   pmax(1L, ...) = floor at 1 read minimum
reads_per_tx <- pmax(1L, as.integer(round(
  base * (widths / 1000) * rlnorm(n, 0, 0.5)
)))

# Report distribution of per-transcript read counts
cat(sprintf("\nper-transcript read counts:\n"))
cat(sprintf("  min:    %d\n", min(reads_per_tx)))
cat(sprintf("  median: %.0f\n", median(reads_per_tx)))
cat(sprintf("  mean:   %d\n", as.integer(mean(reads_per_tx))))
cat(sprintf("  max:    %d\n", max(reads_per_tx)))
cat(sprintf("  total:  %s reads expected\n",
            format(sum(as.numeric(reads_per_tx)), big.mark=",")))

# --- Fold-change matrix ---
# We are not doing DE analysis, but polyester requires a fold-change matrix.
# One column = one group. Setting all fold-changes to 1 = no DE.
# Two groups just because polyester's default wants 2+, but with num_reps=c(1,0)
# we get a single sample from group 1.
fold_changes <- matrix(1, nrow = n, ncol = 2)

# --- Create output dir ---
if (dir.exists(output_dir)) {
  cat(sprintf("\nWARNING: %s already exists, will be overwritten\n", output_dir))
  unlink(output_dir, recursive = TRUE)
}
dir.create(output_dir, recursive = TRUE)

# --- Simulate ---
# Parameters
#   readlen        = 150            (matches real MCF-7)
#   paired         = TRUE
#   strand_specific = TRUE          (fr-secondstrand: R1 in sense orientation)
#   error_model    = "uniform"      (0.5% -- polyester's illumina models require <102bp)
#   error_rate     = 0.005
#   gcbias         = 0              (no GC bias adjustment)
#   num_reps       = c(1, 0)        (one sample per call; replicates come from separate seeds)
#   distr          = "empirical"    (fragment lengths from empirical distribution)
cat("\nrunning simulate_experiment... (this can take 15-60 min)\n")
t0 <- Sys.time()

simulate_experiment(
  fasta        = input_fa,
  outdir       = output_dir,
  num_reps     = c(1, 0),
  reads_per_transcript = reads_per_tx,
  fold_changes = fold_changes,
  readlen      = 150,
  paired       = TRUE,
  strand_specific = TRUE,
  error_model  = "uniform",
  error_rate   = 0.005,
  gcbias       = 0,
  seed         = seed
)

t1 <- Sys.time()
cat(sprintf("\nsimulation took %.1f minutes\n", as.numeric(t1 - t0, units = "mins")))

# --- Verify output ---
cat("\noutput files:\n")
outfiles <- list.files(output_dir, full.names = TRUE)
for (f in outfiles) {
  info <- file.info(f)
  cat(sprintf("  %-40s %s\n", basename(f), format(info$size, big.mark=",")))
}

# Count reads in the output
r1 <- file.path(output_dir, "sample_01_1.fasta")
if (file.exists(r1)) {
  cmd <- sprintf("grep -c '^>' %s", r1)
  n_reads <- as.integer(system(cmd, intern = TRUE))
  cat(sprintf("\nREADS PRODUCED: %s read pairs\n", format(n_reads, big.mark=",")))
}
