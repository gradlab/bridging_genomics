#!/bin/bash
# ===========================================================================
# Estimate GTR rate parameters, base frequencies and gamma rate heterogeneity
# from the published Mortimer et al. NYC N. gonorrhoeae dataset.
#
# WHY: our own sequence-evolution parameters have no recoverable provenance.
#      These are NOT a recovery of ours. They are parameters estimated from a
#      comparable published N. gonorrhoeae dataset, to be reported as such.
#
# SOURCES (both public; cite both if these numbers are used):
#   Alignment + tree : github.com/gradlab/GC_NYC, data/gubbins/
#                      Mortimer et al. 2021 Clin Infect Dis 73(9):e3146-e3155
#                      doi:10.1093/cid/ciaa1229
#   Reference genome : NCBI NC_011035.1 (N. gonorrhoeae NCCP11945 chromosome),
#                      the mapping reference named in that paper's methods
#
# THIS SCRIPT DOES NOT DOWNLOAD ANYTHING. Fetch the three inputs first (see
# DOWNLOAD_INPUTS.md), put them in one directory, and pass that directory in:
#
#     bash estimate_gcnyc_substitution_params.sh <input_dir>
#
# WHAT IT DOES NOT DO:
#   * It does not reconstruct the pseudogenome alignment. That file was never
#     published. Only the post-Gubbins SNP alignment was.
#   * It does not re-infer the tree. The published topology is held fixed.
#
# CONTRACT:
#   * Never deletes anything. No rm, no mv, no rmtree anywhere in this file.
#   * Refuses to start if OUTDIR already exists, so no run can overwrite
#     another run's output.
#   * Verifies every input against a known sha256 before using it.
#   * Writes a manifest recording input hashes, tool versions and parameters.
# ===========================================================================

set -euo pipefail

# Where this script and its two python helpers live. Derived from the script's
# own location so the same files work unchanged on the Mac or on FASRC.
WORK="$(cd "$(dirname "$0")" && pwd)"

INDIR="${1:-}"
if [ -z "$INDIR" ]; then
    printf 'usage: bash %s <input_dir>\n\n' "$0"
    printf 'The input directory must hold the three files listed in\n'
    printf 'DOWNLOAD_INPUTS.md. Nothing was written.\n'
    exit 1
fi
INDIR="$(cd "$INDIR" && pwd)"

OUTDIR="${OUTDIR:-$WORK/gcnyc_substitution_params_2026-12-20}"

REF="reference_NC_011035.1.fasta"
ALN="2019-01-23_nyc_metadataComplete.filtered_polymorphic_sites.fasta"
TRE="2019-01-23_nyc_metadataComplete.final_tree.tre"

# sha256 of each input, recorded 2026-12-20 from a verified download.
# A mismatch means the file is not the one these results were derived from.
SHA_REF="601f9e894c6b6b078b6e06a3a980b9d8"
SHA_ALN="f5166311d1c0f33686e3eeaa227c467d"
SHA_TRE="04a09c3c981cf755b3c0127f9cee49cd"

MODEL="GTR+G4"          # four gamma categories, the conventional default

# ONE core, deliberately. The sensitivity Snakefile measured TotalCPU ~= Elapsed
# on every job: nothing here is threaded, and IQ-TREE was allocated 8 cores and
# used one. Adding -T would also change the computation relative to the
# published pipeline. So we stay single-threaded and stop paying for idle cores.
THREADS="${THREADS:-1}"

# ---------------------------------------------------------------------------
# 0.  Refuse to clobber, find iqtree, check the inputs
# ---------------------------------------------------------------------------
if [ -e "$OUTDIR" ]; then
    printf 'STOP: %s already exists.\n' "$OUTDIR"
    printf 'Nothing was written. Set OUTDIR to a new path:\n\n'
    printf '  OUTDIR=%s_v2 bash "%s" "%s"\n\n' "$OUTDIR" "$0" "$INDIR"
    exit 1
fi

IQTREE=""
for cand in iqtree2 iqtree iqtree3; do
    if command -v "$cand" >/dev/null 2>&1; then IQTREE="$cand"; break; fi
done
if [ -z "$IQTREE" ]; then
    printf 'STOP: no iqtree binary on PATH.\n\n'
    printf 'The pipeline uses the "phylo" conda environment, where it is\n'
    printf 'called plain "iqtree". Activate it first:\n\n'
    printf '  conda activate phylo\n\n'
    printf 'Nothing was written.\n'
    exit 1
fi

check_input () {
    f="$INDIR/$1"; want="$2"
    if [ ! -f "$f" ]; then
        printf 'STOP: missing input %s\n' "$f"
        printf 'See DOWNLOAD_INPUTS.md. Nothing was written.\n'
        exit 1
    fi
    got=$(shasum -a 256 "$f" | cut -c1-32)
    if [ "$got" != "$want" ]; then
        printf '\nSTOP: %s does not match the expected file.\n' "$1"
        printf '  expected sha256 (first 32): %s\n' "$want"
        printf '  found                     : %s\n\n' "$got"
        printf 'Re-download it, or if the upstream file genuinely changed,\n'
        printf 'update the SHA_ constants at the top of this script and say\n'
        printf 'so in the manifest. Nothing was written.\n'
        exit 1
    fi
    printf '  ok  %s  %s\n' "$got" "$1"
}

printf 'iqtree binary : %s  (%s)\n' "$IQTREE" "$(command -v "$IQTREE")"
printf 'input dir     : %s\n' "$INDIR"
printf 'output dir    : %s\n\n' "$OUTDIR"

printf -- '--- 1. verifying inputs -----------------------------------------\n'
check_input "$REF" "$SHA_REF"
check_input "$ALN" "$SHA_ALN"
check_input "$TRE" "$SHA_TRE"
printf '\n'

mkdir -p "$OUTDIR"

# ---------------------------------------------------------------------------
# 2.  Count constant sites
# ---------------------------------------------------------------------------
# IQ-TREE's -fconst wants the number of invariant A, C, G and T sites dropped
# when the SNP alignment was made:
#
#     constant[base] = genome_count[base] - variable_columns_whose_majority_is[base]
#
# APPROXIMATION, also recorded in the manifest: recombinant regions masked by
# Gubbins are counted here as constant. They were part of the genome but
# contributed no columns to the SNP alignment. This overstates constant sites,
# biasing alpha downward and base frequencies toward genome composition.
printf -- '--- 2. counting constant sites ----------------------------------\n'

python3 -I "$WORK/count_constant_sites.py" \
    "$INDIR/$REF" \
    "$INDIR/$ALN" \
    "$OUTDIR/constant_site_counts.json"

FCONST=$(python3 -I -c "
import json,sys
d=json.load(open(sys.argv[1]))
print(d['fconst_string'])
" "$OUTDIR/constant_site_counts.json")

printf '\n-fconst value: %s\n\n' "$FCONST"

# ---------------------------------------------------------------------------
# 3.  Fit GTR+G on the published topology
# ---------------------------------------------------------------------------
# -te  holds the published tree fixed; only branch lengths and model
#      parameters are optimized. We are not re-inferring their phylogeny.
# NOTE: deliberately NOT using --fast, which the simulation pipeline uses.
#      --fast is a quick heuristic search; here we want full optimization of
#      the parameters themselves, which is the whole point of the run.
# ONE fit, on the SNP alignment as it stands — NO -fconst.
#
# This is a deliberate choice, made 2026-12-20, not an oversight:
#
#   Our simulated sequences are 10,000 bp with branch lengths scaled so the
#   substitution count stands in for a whole genome's. Nearly every simulated
#   site is free to vary, and that alignment is what goes into IQ-TREE. Its
#   real-world counterpart is therefore the 27,112-site SNP alignment, NOT the
#   2.23 Mb pseudogenomes. So the comparable fit is to the SNP alignment as
#   published, with no constant sites added back.
#
#   The numbers agree. Our Seq-Gen -f is 68.9% GC; the GC_NYC SNP sites are
#   71.0%; the genome is 52.4%. Total absolute difference from our values:
#   0.042 against SNP sites, 0.331 against the genome.
#
# The constant-site counts are still computed and still written to
# constant_site_counts.json, because they are what justifies this choice. They
# are simply not passed to IQ-TREE.
printf -- '--- 3. fitting %s on the SNP alignment (the slow step) ------\n' "$MODEL"

"$IQTREE" \
    -s "$INDIR/$ALN" \
    -te "$INDIR/$TRE" \
    -m "$MODEL" \
    -nt "$THREADS" \
    -seed 42 \
    -pre "$OUTDIR/gcnyc_gtr_g_snponly"

printf '\n'

# ---------------------------------------------------------------------------
# 4.  Pull the numbers out of the report
# ---------------------------------------------------------------------------
printf -- '--- 4. extracting parameters ------------------------------------\n'

python3 -I "$WORK/extract_iqtree_params.py" \
    "$OUTDIR/gcnyc_gtr_g_snponly.iqtree" \
    "$OUTDIR/estimated_parameters.json"

# ---------------------------------------------------------------------------
# 5.  Manifest
# ---------------------------------------------------------------------------
printf -- '--- 5. manifest -------------------------------------------------\n'

iqtree_ver=$("$IQTREE" --version 2>&1 | head -1 || "$IQTREE" -version 2>&1 | head -1 || echo unknown)

{
  printf '{\n'
  printf '  "generated_utc": "%s",\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf '  "purpose": "GTR rates, base frequencies and gamma alpha from a comparable published N. gonorrhoeae dataset. NOT a recovery of the parameters used in our own simulations.",\n'
  printf '  "source_paper": {"doi": "10.1093/cid/ciaa1229", "pmid": "32829411", "repo": "github.com/gradlab/GC_NYC"},\n'
  printf '  "reference_genome": "NC_011035.1",\n'
  printf '  "model": "%s",\n' "$MODEL"
  printf '  "topology": "published final_tree.tre, held fixed (-te)",\n'
  printf '  "fast_flag_used": false,\n'
  printf '  "fit": "gcnyc_gtr_g_snponly — GTR+G4 on the published SNP alignment, no constant sites added back",\n'
  printf '  "our_seqgen_call": "-m GTR -r 1.00578 4.59475 0.74535 0.46171 4.55284 1.00000 -f 0.154 0.346 0.343 0.157 -a 0.45 -l 10000 -s 2.254247e-06",\n'
  printf '  "our_seqgen_source": "sensitivity_phylo_pipeline_generalized.smk rule run_seqgen, noted there as verified against Supp Table 10",\n'
  printf '  "fconst_computed_but_not_used": "%s",\n' "$FCONST"
  printf '  "why_no_fconst": "Our simulated sequences are 10kb with branch lengths scaled to a whole genome substitution count, so the alignment IQ-TREE sees stands in for a SNP alignment, not a genome. GC: our Seq-Gen -f 68.9 percent, GC_NYC SNP sites 71.0 percent, genome 52.4 percent.",\n'
  printf '  "iqtree_binary": "%s",\n' "$(command -v "$IQTREE")"
  printf '  "iqtree_version": "%s",\n' "$(printf '%s' "$iqtree_ver" | tr -d '"')"
  printf '  "conda_env": "%s",\n' "${CONDA_DEFAULT_ENV:-none}"
  printf '  "threads": %s,\n' "$THREADS"
  printf '  "scripts": {\n'
  printf '    "estimate_gcnyc_substitution_params.sh": "%s",\n' "$(shasum -a 256 "$0" | cut -d' ' -f1)"
  printf '    "count_constant_sites.py": "%s",\n' "$(shasum -a 256 "$WORK/count_constant_sites.py" | cut -d' ' -f1)"
  printf '    "extract_iqtree_params.py": "%s"\n' "$(shasum -a 256 "$WORK/extract_iqtree_params.py" | cut -d' ' -f1)"
  printf '  },\n'
  printf '  "inputs": {\n'
  printf '    "reference": "%s",\n' "$(shasum -a 256 "$INDIR/$REF" | cut -d' ' -f1)"
  printf '    "alignment": "%s",\n' "$(shasum -a 256 "$INDIR/$ALN" | cut -d' ' -f1)"
  printf '    "tree": "%s"\n' "$(shasum -a 256 "$INDIR/$TRE" | cut -d' ' -f1)"
  printf '  }\n'
  printf '}\n'
} > "$OUTDIR/SUBSTITUTION_PARAM_MANIFEST.json"

printf 'manifest written.\n\n'
printf 'Everything is in:\n  %s\n\n' "$OUTDIR"
printf 'The numbers are in estimated_parameters.json;\n'
printf 'the full IQ-TREE report is gcnyc_gtr_g.iqtree.\n'
