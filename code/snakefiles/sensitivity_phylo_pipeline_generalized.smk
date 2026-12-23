# ============================================================================
# SENSITIVITY ANALYSIS — PHYLODYNAMIC PIPELINE, NO DOWNSAMPLING
# ============================================================================
# Revision-specific. Distinct from 11_17_single_sim_phylo.smk and
# single_sim_phylo_existing.smk; neither of those is modified.
#
# Produces everything needed for the Figure 3 / 4 / 5 analogues for the MSMW
# prop_hi sensitivity analysis.
#
# WHAT IS DIFFERENT FROM 11_17_single_sim_phylo.smk
# -------------------------------------------------
# 1. NO CHECKPOINT. Without downsampling the dataset list is a fixed set of six
#    per simulation, known before the run starts. 11_17 needed a checkpoint
#    because the count depended on the downsampling grid — and its aggregation
#    rules bypassed the checkpoint API with os.path.exists(), so on a fresh run
#    the batch rules were absent from the DAG entirely and the first invocation
#    silently did no phylogenetics. Static dataset names remove the problem
#    rather than fixing it.
# 2. REAL OUTPUT FILES, NOT FLAGS. Every rule declares the artifact it actually
#    produces, so a missing tree is an error instead of a touched flag.
# 3. NO `python -c "..."` INSIDE shell BLOCKS. Tools are invoked directly, and
#    `set -euo pipefail` means a failing IQ-TREE fails the rule. 11_17 ran
#    everything through os.system() and never checked the return code.
# 4. NO BATCHING. Six datasets per simulation does not need a batch manifest,
#    tiers, or dynamic per-batch resources.
# 5. SIMULATIONS ARE REUSED, NOT RE-RUN. The screen already produced every input
#    the tree builder needs. The pipeline starts at tree building.
# 6. A COMPLETENESS RULE at the end asserts the expected row count and fails if
#    anything is short, instead of printing "aggregation complete" over partial
#    results.
#
# RUN
# ---
#   Normally you do not call this directly -- use the controller, which sets
#   the config and captures provenance:
#
#       sbatch submit_sensitivity_phylo_generalized.sh behav_prop_sens arm
#       sbatch submit_sensitivity_phylo_generalized.sh behav_prop_sens arm --pilot
#
#   Directly, for a dry run:
#
#   snakemake -s sensitivity_phylo_pipeline_generalized.smk -n \
#       --config sweep=behav_prop_sens group_col=arm \
#       --executor slurm --default-resources slurm_account=grad_lab \
#       --jobs 50 --keep-going --rerun-incomplete
#
#   Pilot (one simulation):  --config max_sims=1 outdir=...
# ============================================================================

import os
import pandas as pd

# ----------------------------------------------------------------------------
# CONDA — activated explicitly in every rule
# ----------------------------------------------------------------------------
# Snakemake's `conda:` directive does nothing unless --use-conda is passed, so
# 11_17's `conda: "phylo"` lines were inert: rules inherited whatever the
# submitting shell had, via sbatch's default --export=ALL. That usually works,
# which is worse than failing — it works by accident until something changes.
#
# Instead every rule sources conda and activates the env itself. `set +u` first
# because conda's init block references unset variables; `set -euo pipefail`
# goes back on afterwards so a failing tool fails the rule.
#
# Confirmed 2026-11-13: `conda info --base` on the cluster gives
#   /n/sw/eb/apps/centos7/Anaconda3/2019.10
# — a shared EasyBuild install, not a home-directory conda. Sourcing conda.sh
# at an absolute path also avoids depending on ~/.bashrc, which a
# non-interactive compute-node shell may not read (and which errors on line 10
# anyway, looking for a hutlab script that no longer exists).
CONDA_SH  = "/n/sw/eb/apps/centos7/Anaconda3/2019.10/etc/profile.d/conda.sh"
CONDA_ENV = "phylo"

shell.prefix(
    f"set +u; source {CONDA_SH}; conda activate {CONDA_ENV}; set -euo pipefail; "
)

# ----------------------------------------------------------------------------
# PATHS — edit these
# ----------------------------------------------------------------------------
# ----------------------------------------------------------------------------
# Cluster locations. This pipeline ran on Harvard FASRC. The paths are built
# from $USER so that another account on the same filesystems runs them
# unchanged, and so that no username is published with the code. Export the
# variables below to point somewhere else.
import os
_USER = os.environ.get("USER", "")
_SOFTWARE = os.environ.get("BRIDGING_SOFTWARE",
    f"/n/holylfs05/LABS/grad_lab/Users/{_USER}/bridging_sims/software")
_PROJECT = os.environ.get("BRIDGING_PROJECT",
    f"/n/netscratch/grad_lab/Lab/{_USER}/bridging_project")
_REPO = os.environ.get("BRIDGING_REPO",
    f"/n/lab_storage/grad_lab/Users/{_USER}/bridging_project")
# ----------------------------------------------------------------------------
REVISIONS = f"{_PROJECT}/revisions"

# ---------------------------------------------------------------------------
# WHICH SWEEP
#
# Output is grouped by sweep first, then by stage:
#
#   <REVISIONS>/output/<sweep>/sim_output/<arm>/rep_NNN/
#   <REVISIONS>/output/<sweep>/phylo_output/
#   <REVISIONS>/output/<sweep>/selection_summary.csv
#
# so everything below derives from one name. Select a sweep with
#   --config sweep=behav_prop_sens group_col=arm
#
# NOTE: the previous defaults (<REVISIONS>/output for the screen,
# <REVISIONS>/phylo for the output) stopped being correct when the tree was
# rearranged on 2026-11-17. They are not merely stale for the new sweep -- they
# no longer resolve for the old one either.
# ---------------------------------------------------------------------------
SWEEP      = config.get("sweep", "prop_hi_sens")
GROUP_COL  = config.get("group_col", "prop_hi")

SWEEP_ROOT   = config.get("sweep_root", f"{REVISIONS}/output/{SWEEP}")
SCREEN_OUT   = config.get("screen_out", f"{SWEEP_ROOT}/sim_output")
SELECTION    = config.get("selection",  f"{SWEEP_ROOT}/selection_summary.csv")

# Everything this pipeline writes. Override with --config outdir=...
# A pilot should be sent to a throwaway outdir so a test run cannot leave
# half-finished or stale output in the real tree.
OUT = config.get("outdir", f"{SWEEP_ROOT}/phylo_output")

REPO_SCRIPTS = f"{_REPO}/code/scripts"
NEW_SCRIPTS  = f"{REVISIONS}/code"                 # sensitivity_* scripts

SEQGEN = f"{_SOFTWARE}/Seq-Gen/source/seq-gen"
LSD2   = f"{_SOFTWARE}/lsd2/src/lsd2"

PIPELINE_SEED = 42
# GROUP_COL is set from config above, with "prop_hi" as its default. It used to
# be assigned here as well; that second assignment ran later and silently won,
# so --config group_col=... would have had no effect.

# ----------------------------------------------------------------------------
# THE SIX DATASETS — fixed, which is why no checkpoint is needed
# ----------------------------------------------------------------------------
# Five come from 10_26_infection_filtering_downsampling.py --n-replicates 0,
# the sixth from sensitivity_create_full_sequences.py. All land at the same
# path shape: <filtering>/<dataset>/complete/sequences.fasta
DATASETS = [
    "full_sequences",                   # population 'all',  dataset 'full'
    "detected_only",
    "symptomatic_only",
    "symptomatic_men",
    "high_activity_symptomatic_men",
    "random_subsample_high_activity",
]
GROUPINGS = ["msmw_msm", "msmw_msw"]

# ----------------------------------------------------------------------------
# RESOURCES — MEASURED from the 2026-11-13 pilot, not inherited guesses
# ----------------------------------------------------------------------------
# Measured peak usage (MaxRSS) and elapsed time for simulation 0.075_005:
#
#   rule                     dataset          elapsed   MaxRSS    old request
#   iqtree                   full_sequences   6:03:21   53.2 GB   125 GB / 48 h
#   iqtree                   detected_only    1:49:20   24.0 GB    31 GB / 12 h
#   iqtree                   symptomatic_only 1:43:47   25.5 GB    31 GB / 12 h
#   lsd2                     full_sequences   4:25:56   0.13 GB   125 GB / 48 h  <-- 950x over
#   lsd2                     detected_only    1:39:38   0.11 GB    31 GB / 12 h
#   treetime                 full_sequences   0:04:41   0.35 GB   125 GB / 48 h  <-- 370x over
#   treetime                 (others)         0:02:57   0.19 GB    31 GB / 12 h
#
# Two facts drive the rewrite:
#
# 1. IQ-TREE needs the memory; LSD2 and TreeTime emphatically do not. LSD2's
#    time scales steeply with tree size (1 min to 4.4 h) while its memory stays
#    flat near 100 MB. Sharing one table across the three rules was wrong.
#
# 2. Fairshare charges allocated resources x time, with memory converted to
#    core-equivalents. A 125 GB request on a ~4 GB/core partition bills as ~31
#    cores regardless of the 1 core actually used, so the LSD2 and TreeTime
#    over-requests were the single largest avoidable cost.
#
# Memory is set to roughly 1.5-2x observed peak; runtime to 2-3x observed, since
# over-requesting runtime costs scheduling priority but not fairshare.
#
# CPUs are 1 everywhere: TotalCPU ~= Elapsed on every job measured, so nothing
# is threaded. IQ-TREE was allocated 8 cores and used one. Adding -T would
# change the computation relative to the published run, so we keep it
# single-threaded and stop paying for cores that sit idle.
# ----------------------------------------------------------------------------

# (mem_mb, runtime_min, cpus) per rule, keyed by dataset
RESOURCES = {
    "iqtree": {
        "full_sequences": (80000, 720, 1),   # 53.2 GB / 6.1 h observed
        "_default":       (40000, 360, 1),   # 25.5 GB / 1.8 h observed
    },
    "lsd2": {
        "full_sequences": ( 4000, 900, 1),   # 0.13 GB / 4.4 h observed
        "_default":       ( 4000, 360, 1),   # 0.11 GB / 1.7 h observed
    },
    "treetime": {
        "full_sequences": ( 4000, 120, 1),   # 0.35 GB / 4.7 min observed
        "_default":       ( 4000,  60, 1),   # 0.19 GB / 3.0 min observed
    },
}

_RES_IDX = {"mem_mb": 0, "runtime": 1, "cpus": 2}

def res(rule, dataset, key):
    table = RESOURCES[rule]
    return table.get(dataset, table["_default"])[_RES_IDX[key]]

# ----------------------------------------------------------------------------
# PARTITIONS — submit to all of them at once
# ----------------------------------------------------------------------------
# SLURM accepts a comma-separated list and starts the job in whichever can run
# it soonest, so this maximises the chance of getting scheduled rather than
# sitting behind a queue on one partition.
#
# This replaces the earlier escalate-on-retry function, which only changed
# partition *after* a failure and so did nothing for congestion.
#
# `intermediate` is DELIBERATELY ABSENT. FASRC enforces a *minimum* runtime on
# it — "Jobs on intermediate must run for longer than 3 days, please use
# sapphire or shared instead" — and every job here is far shorter. Worse,
# sbatch REJECTS a submission naming any partition the job is ineligible for
# rather than quietly skipping it, so one bad entry in this list kills the whole
# run at submission. (Learned the hard way on 2026-11-14.)
#
# Longest job here is lsd2/full_sequences at 15 h base, 45 h on a third attempt,
# comfortably inside shared's 3-day cap.
PARTITIONS = "hsph,sapphire,shared"

# ----------------------------------------------------------------------------
# RETRY SCALING
# ----------------------------------------------------------------------------
# Resources grow with each attempt, so a job killed for running out of memory
# or time gets more of both on its next try instead of failing the same way.
# Costs nothing when a job succeeds first time, which from the pilot they all
# should. Requires --retries on the command line; the submit script passes it.
#
# CAPS MUST FIT THE SMALLEST PARTITION IN THE LIST. sbatch rejects a submission
# naming any partition that cannot satisfy it, so a cap above the smallest node
# kills the run at submission rather than quietly preferring a bigger partition.
#
#   sapphire  990 GB/node, 3-day limit
#   shared    172 GB/node, 3-day limit   <-- the binding constraint
#   hsph      lab node, not in the public table; the pilot ran a 125 GB
#             IQ-TREE job there, so it holds at least that
#
# 120 GB sits under both known limits. IQ-TREE on full_sequences measured
# 53.2 GB, so that is still 2.3x headroom even before the base request of 80 GB.
#
# 2880 min (48 h) is inside the 3-day cap on both sapphire and shared, and the
# longest base request (lsd2/full_sequences at 900 min) reaches 2700 min on a
# third attempt — still inside.
MAX_MEM_MB      = 120000
MAX_RUNTIME_MIN = 2880

def mem_x(base):
    """Fixed base memory, scaled by attempt."""
    return lambda wildcards, attempt: min(base * attempt, MAX_MEM_MB)

def rt_x(base):
    """Fixed base runtime, scaled by attempt."""
    return lambda wildcards, attempt: min(base * attempt, MAX_RUNTIME_MIN)

def res_mem(rule):
    """Per-dataset memory for `rule`, scaled by attempt."""
    return lambda wildcards, attempt: min(
        res(rule, wildcards.dataset, "mem_mb") * attempt, MAX_MEM_MB)

def res_rt(rule):
    """Per-dataset runtime for `rule`, scaled by attempt."""
    return lambda wildcards, attempt: min(
        res(rule, wildcards.dataset, "runtime") * attempt, MAX_RUNTIME_MIN)

# ----------------------------------------------------------------------------
# WHICH SIMULATIONS — read from the selection manifest, never regenerated here
# ----------------------------------------------------------------------------
if not os.path.exists(SELECTION):
    raise WorkflowError(
        f"Selection manifest not found: {SELECTION}\n"
        f"Run sensitivity_analysis_seed_selector.py first — the choice of which "
        f"simulations enter the analysis is a decision, not something this "
        f"pipeline should make or silently change."
    )

_sel = pd.read_csv(SELECTION)
if "sim_id" not in _sel.columns:
    raise WorkflowError(f"{SELECTION} has no sim_id column. Columns: "
                        f"{list(_sel.columns)}")

SIM_IDS = sorted(_sel["sim_id"].astype(str).unique())
if config.get("max_sims"):
    SIM_IDS = SIM_IDS[:int(config["max_sims"])]

SIM_GROUP = dict(zip(_sel["sim_id"].astype(str), _sel[GROUP_COL]))

def screen_dir(sim_id):
    """sim_id '0.075_001' -> <SCREEN_OUT>/0.075/rep_001"""
    arm, rep = sim_id.rsplit("_", 1)
    return f"{SCREEN_OUT}/{arm}/rep_{rep}"

# Fail now, loudly, rather than after a tree build
STAGED_FILES = [
    "transmission_df.csv", "nodes_df.csv", "initial_infectors.csv",
    "parameters_used.json", "lineage_episodes.json", "lineage_test_results.json",
    "infection_behavior_classifications.csv", "bridging_analysis.csv",
]
_missing = []
for s in SIM_IDS:
    for f in STAGED_FILES:
        p = os.path.join(screen_dir(s), f)
        if not os.path.exists(p):
            _missing.append(p)
if _missing:
    raise WorkflowError(
        "Required simulation outputs are missing:\n  "
        + "\n  ".join(_missing[:20])
        + (f"\n  ... and {len(_missing) - 20} more" if len(_missing) > 20 else "")
    )

print(f"[sensitivity_phylo] {len(SIM_IDS)} simulations x {len(DATASETS)} datasets "
      f"= {len(SIM_IDS) * len(DATASETS)} trees")

wildcard_constraints:
    sim_id   = r"[0-9.]+_[0-9]+",
    dataset  = "|".join(DATASETS),
    grouping = "|".join(GROUPINGS),

# ============================================================================

rule all:
    input:
        f"{OUT}/workflow.as-run.smk",
        f"{OUT}/workflow.as-run.manifest.txt",
        f"{OUT}/aggregated/environment_report.txt",
        f"{OUT}/aggregated/MASTER_phylogenetic_bridging.csv",
        f"{OUT}/aggregated/MASTER_ground_truth_bridging.csv",
        f"{OUT}/aggregated/completeness_report.txt",

# ----------------------------------------------------------------------------
# As-run snapshot — a copy of this workflow, next to the output it produced
# ----------------------------------------------------------------------------
# Filenames are not versioned: this file keeps one canonical name and gets
# edited in place. So instead of `_v2` suffixes, every output directory carries
# the exact workflow that made it, plus checksums of the scripts it called.
#
# "Which version produced these results?" then becomes a diff rather than a
# guess — which is the question that cost a long afternoon when two copies of
# 10_16_core_sim.py differed by 85 bytes with the same name.
# ----------------------------------------------------------------------------
rule record_workflow:
    output:
        workflow_copy = f"{OUT}/workflow.as-run.smk",
        manifest      = f"{OUT}/workflow.as-run.manifest.txt",
    params:
        smk = workflow.main_snakefile,
    resources:
        mem_mb = mem_x(1000), runtime = rt_x(10), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        mkdir -p $(dirname {output.workflow_copy})
        cp "{params.smk}" {output.workflow_copy}

        M={output.manifest}
        echo "WORKFLOW AS RUN"                       >  $M
        echo "recorded : $(date)"                    >> $M
        echo "host     : $(hostname)"                >> $M
        echo "output   : {OUT}"                      >> $M
        echo "selection: {SELECTION}"                >> $M
        echo ""                                      >> $M
        echo "snakefile"                             >> $M
        sha256sum "{params.smk}" | sed 's/^/  /'     >> $M
        echo ""                                      >> $M
        echo "scripts called (repo checkout)"        >> $M
        for s in 10_21_build_hybrid_transmission_tree.py \
                 10_20_tree_trimmer.R \
                 10_21_tree_additional_trimming.R \
                 10_26_infection_filtering_downsampling.py \
                 10_27_extract_tip_dates.py \
                 10_27_extract_tip_states.py \
                 10_30_treetime_bridging.py; do
            if [ -f "{REPO_SCRIPTS}/$s" ]; then
                sha256sum "{REPO_SCRIPTS}/$s" | sed 's/^/  /' >> $M
            else
                echo "  MISSING: {REPO_SCRIPTS}/$s"  >> $M
            fi
        done
        echo ""                                      >> $M
        echo "scripts called (revision-specific)"    >> $M
        for s in sensitivity_create_full_sequences.py; do
            if [ -f "{NEW_SCRIPTS}/$s" ]; then
                sha256sum "{NEW_SCRIPTS}/$s" | sed 's/^/  /' >> $M
            else
                echo "  MISSING: {NEW_SCRIPTS}/$s"   >> $M
            fi
        done
        echo ""                                      >> $M
        echo "selection manifest"                    >> $M
        sha256sum "{SELECTION}" | sed 's/^/  /'      >> $M

        cat $M
        """

# ----------------------------------------------------------------------------
# Environment check — runs before anything else, takes ~10 seconds.
# ----------------------------------------------------------------------------
# Everything depends on this, so a missing package or a moved binary fails in
# seconds with a clear message instead of after a multi-hour tree build.
#
# The report it writes also records the exact versions that ran, which is worth
# having for the methods section.
#
# Dependencies, read out of the scripts themselves:
#   R      ape (both trimmers), tidyverse (10_21_tree_additional_trimming.R)
#   Python pandas, numpy, Bio (biopython), dendropy
#   tools  iqtree, treetime, seq-gen, lsd2
# ----------------------------------------------------------------------------
rule check_environment:
    output:
        report = f"{OUT}/aggregated/environment_report.txt",
    resources:
        mem_mb = mem_x(2000), runtime = rt_x(15), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        r"""
        mkdir -p $(dirname {output.report})
        R={output.report}
        fail=0

        echo "SENSITIVITY PHYLO PIPELINE - ENVIRONMENT CHECK"  > $R
        echo "generated: $(date)"                             >> $R
        echo "host     : $(hostname)"                         >> $R
        echo "conda env: $CONDA_DEFAULT_ENV"                   >> $R
        echo "=============================================="  >> $R

        echo ""                                               >> $R
        echo "PYTHON"                                          >> $R
        echo "  which    : $(which python)"                   >> $R
        echo "  version  : $(python -c 'import sys; print(sys.version.split()[0])')" >> $R
        for pkg in pandas numpy Bio dendropy; do
            if python -c "import $pkg" 2>/dev/null; then
                v=$(python -c "import $pkg; print(getattr($pkg, '__version__', 'unknown'))" 2>/dev/null)
                echo "  $pkg : OK ($v)"                       >> $R
            else
                echo "  $pkg : *** MISSING ***"               >> $R
                fail=1
            fi
        done

        echo ""                                               >> $R
        echo "R"                                              >> $R
        if command -v Rscript >/dev/null 2>&1; then
            echo "  which    : $(which Rscript)"              >> $R
            echo "  version  : $(Rscript -e 'cat(R.version.string)' 2>/dev/null)" >> $R
            for pkg in ape tidyverse; do
                if Rscript -e "quit(status = !requireNamespace('$pkg', quietly = TRUE))" 2>/dev/null; then
                    v=$(Rscript -e "cat(as.character(packageVersion('$pkg')))" 2>/dev/null)
                    echo "  $pkg : OK ($v)"                   >> $R
                else
                    echo "  $pkg : *** MISSING ***"           >> $R
                    fail=1
                fi
            done
        else
            echo "  *** Rscript NOT FOUND ***"                >> $R
            fail=1
        fi

        echo ""                                               >> $R
        echo "TOOLS ON PATH"                                  >> $R
        for tool in iqtree treetime; do
            if command -v $tool >/dev/null 2>&1; then
                echo "  $tool : $(which $tool)"               >> $R
                $tool --version 2>&1 | head -1 | sed 's/^/      /' >> $R
            else
                echo "  $tool : *** NOT FOUND ***"            >> $R
                fail=1
            fi
        done

        echo ""                                               >> $R
        echo "BINARIES AT HARDCODED PATHS"                    >> $R
        for bin in "{SEQGEN}" "{LSD2}"; do
            if [ -x "$bin" ]; then
                echo "  OK  : $bin"                           >> $R
            else
                echo "  *** MISSING OR NOT EXECUTABLE: $bin" >> $R
                fail=1
            fi
        done

        echo ""                                               >> $R
        if [ "$fail" -eq 0 ]; then
            echo "RESULT: all dependencies present"           >> $R
        else
            echo "RESULT: FAILED - see *** markers above"     >> $R
        fi

        cat $R

        if [ "$fail" -ne 0 ]; then
            echo "" >&2
            echo "ERROR: environment check failed. Nothing else was run." >&2
            exit 1
        fi
        """

# ----------------------------------------------------------------------------
# Stage the existing simulation as symlinks, so the tree builder's outputs land
# here instead of polluting the screen's run directories.
# ----------------------------------------------------------------------------
rule stage_simulation:
    input:
        env      = f"{OUT}/aggregated/environment_report.txt",
        manifest = f"{OUT}/workflow.as-run.manifest.txt",
    output:
        marker = f"{OUT}/{{sim_id}}/sim/.staged",
    params:
        src = lambda w: screen_dir(w.sim_id),
        dst = lambda w: f"{OUT}/{w.sim_id}/sim",
        files = " ".join(STAGED_FILES),
    resources:
        mem_mb = mem_x(1000), runtime = rt_x(10), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        mkdir -p {params.dst}
        for f in {params.files}; do
            ln -sf "{params.src}/$f" "{params.dst}/$f"
        done
        touch {output.marker}
        """

rule build_transmission_tree:
    input:
        marker = f"{OUT}/{{sim_id}}/sim/.staged",
    output:
        tree = f"{OUT}/{{sim_id}}/sim/final_trimmed_tree.nwk",
    params:
        sim = lambda w: f"{OUT}/{w.sim_id}/sim",
    resources:
        # measured: 2.72 GB, 32:44, single-threaded (was 64 GB / 180 min / 4 cpu)
        mem_mb = mem_x(8000), runtime = rt_x(120), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        python {REPO_SCRIPTS}/10_21_build_hybrid_transmission_tree.py "{params.sim}"

        TREE_FILE=$(ls "{params.sim}"/tree_*_hybrid_episodes*.newick 2>/dev/null | head -1)
        if [ -z "$TREE_FILE" ]; then
            echo "ERROR: tree builder produced no tree_*_hybrid_episodes*.newick" >&2
            exit 1
        fi

        Rscript {REPO_SCRIPTS}/10_20_tree_trimmer.R \
            "$TREE_FILE" "{params.sim}" "{params.sim}/trimmed_tree.nwk"

        Rscript {REPO_SCRIPTS}/10_21_tree_additional_trimming.R \
            "{params.sim}/trimmed_tree.nwk" \
            "{params.sim}/transmission_df.csv" \
            "{output.tree}"
        """

rule run_seqgen:
    input:
        tree = f"{OUT}/{{sim_id}}/sim/final_trimmed_tree.nwk",
    output:
        fasta = f"{OUT}/{{sim_id}}/sequences/sequences.fasta",
    resources:
        mem_mb = mem_x(4000), runtime = rt_x(60), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        # Parameters verified against Supp Table 10
        """
        mkdir -p $(dirname {output.fasta})
        {SEQGEN} -m GTR \
            -r 1.00578 4.59475 0.74535 0.46171 4.55284 1.00000 \
            -f 0.154 0.346 0.343 0.157 \
            -a 0.45 -l 10000 -n 1 -s 2.254247e-06 -z {PIPELINE_SEED} \
            < {input.tree} > {output.fasta}
        """

# ----------------------------------------------------------------------------
# The five FILTERED populations, each at 100% coverage.
# (The sixth dataset, 'all' / full_sequences, comes from the next rule.)
#
# --n-replicates 0 disables downsampling with no change to MK's script:
#
#   for rate in downsample_rates:
#       for replicate in range(n_replicates):     <- range(0), never executes
#
# so apply_temporal_downsampling() returns an empty dict and the loop that
# writes downsampled datasets never runs.
#
# This is safe because 10_26 writes each population's undownsampled dataset
# (the one tagged dataset='complete', meaning 100% coverage rather than
# '50pct_rep01') BEFORE it calls apply_temporal_downsampling. Those five
# datasets are already on disk by the time downsampling would have happened,
# so switching it off cannot remove them.
# ----------------------------------------------------------------------------
rule filter_populations:
    input:
        fasta  = f"{OUT}/{{sim_id}}/sequences/sequences.fasta",
        marker = f"{OUT}/{{sim_id}}/sim/.staged",
    output:
        summary = f"{OUT}/{{sim_id}}/filtering/filtering_summary.csv",
        # Both files per population. 10_26 writes infections.csv alongside
        # sequences.fasta, and tip_dates / tip_states need it — declaring only
        # the FASTA leaves infections.csv with no producing rule.
        fastas  = expand(f"{OUT}/{{{{sim_id}}}}/filtering/{{dataset}}/complete/sequences.fasta",
                         dataset=[d for d in DATASETS if d != "full_sequences"]),
        infections = expand(f"{OUT}/{{{{sim_id}}}}/filtering/{{dataset}}/complete/infections.csv",
                            dataset=[d for d in DATASETS if d != "full_sequences"]),
    params:
        sim = lambda w: f"{OUT}/{w.sim_id}/sim",
        out = lambda w: f"{OUT}/{w.sim_id}/filtering",
    resources:
        # measured: ~0.5 GB, ~1:30 (was 32 GB / 120 min)
        mem_mb = mem_x(4000), runtime = rt_x(30), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        python {REPO_SCRIPTS}/10_26_infection_filtering_downsampling.py \
            "{params.sim}" "{input.fasta}" "{params.out}" \
            --n-replicates 0 \
            --high-activity-subsample 0.25 \
            --seed {PIPELINE_SEED}
        """

rule full_sequences_dataset:
    input:
        fasta  = f"{OUT}/{{sim_id}}/sequences/sequences.fasta",
        marker = f"{OUT}/{{sim_id}}/sim/.staged",
    output:
        summary    = f"{OUT}/{{sim_id}}/filtering/full_sequences_summary.csv",
        fasta      = f"{OUT}/{{sim_id}}/filtering/full_sequences/complete/sequences.fasta",
        infections = f"{OUT}/{{sim_id}}/filtering/full_sequences/complete/infections.csv",
    params:
        sim = lambda w: f"{OUT}/{w.sim_id}/sim",
        out = lambda w: f"{OUT}/{w.sim_id}/filtering",
    resources:
        # measured: ~0.5 GB, ~1:30 (was 32 GB / 120 min)
        mem_mb = mem_x(4000), runtime = rt_x(30), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        python {NEW_SCRIPTS}/sensitivity_create_full_sequences.py \
            "{params.sim}" "{input.fasta}" "{params.out}" \
            --summary-file "{output.summary}"
        """

# ----------------------------------------------------------------------------
# Per-dataset chain. Six datasets per simulation, each a separate SLURM job.
# ----------------------------------------------------------------------------
rule iqtree:
    input:
        fasta = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta",
    output:
        tree = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta.treefile",
    resources:
        mem_mb        = res_mem("iqtree"),
        runtime       = res_rt("iqtree"),
        cpus_per_task = 1,   # measured single-threaded; see the note on -T below
        slurm_partition = PARTITIONS,
    shell:
        # No -T, matching the published invocation. Measured TotalCPU ~= Elapsed,
        # so IQ-TREE does not thread by default and extra cores sat idle.
        "iqtree -s {input.fasta} -m GTR+G --fast -seed {PIPELINE_SEED} -redo"

rule tip_dates:
    input:
        fasta      = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta",
        infections = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/infections.csv",
    output:
        dates = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/dates.txt",
    params:
        sim = lambda w: f"{OUT}/{w.sim_id}/sim",
    resources:
        # measured: well under 0.5 GB, under 2 min (was 8 GB / 60 min)
        mem_mb = mem_x(2000), runtime = rt_x(30), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        python {REPO_SCRIPTS}/10_27_extract_tip_dates.py \
            "{input.infections}" "{input.fasta}" "{params.sim}" "{output.dates}"
        """

rule tip_states:
    input:
        fasta      = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta",
        infections = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/infections.csv",
    output:
        msm = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/behaviors_msmw_msm_states.csv",
        msw = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/behaviors_msmw_msw_states.csv",
    params:
        sim    = lambda w: f"{OUT}/{w.sim_id}/sim",
        prefix = lambda w: f"{OUT}/{w.sim_id}/filtering/{w.dataset}/complete/behaviors",
    resources:
        # measured: well under 0.5 GB, under 2 min (was 8 GB / 60 min)
        mem_mb = mem_x(2000), runtime = rt_x(30), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        python {REPO_SCRIPTS}/10_27_extract_tip_states.py \
            "{input.infections}" "{input.fasta}" "{params.sim}" "{params.prefix}"
        """

rule lsd2:
    input:
        tree  = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta.treefile",
        dates = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/dates.txt",
    output:
        nwk    = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta.treefile.result.nwk",
        result = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta.treefile.result",
    params:
        dir = lambda w: f"{OUT}/{w.sim_id}/filtering/{w.dataset}/complete",
    resources:
        mem_mb        = res_mem("lsd2"),
        runtime       = res_rt("lsd2"),
        cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        # LSD2 writes relative to the working directory, so cd in first.
        """
        cd "{params.dir}"
        {LSD2} -i sequences.fasta.treefile -d dates.txt -s 10000 -r a -l 0
        """

rule treetime_mugration:
    input:
        nwk    = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta.treefile.result.nwk",
        states = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/behaviors_{{grouping}}_states.csv",
    output:
        nexus = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/{{grouping}}/annotated_tree.nexus",
    params:
        outdir = lambda w: f"{OUT}/{w.sim_id}/filtering/{w.dataset}/complete/{w.grouping}",
    resources:
        mem_mb        = res_mem("treetime"),
        runtime       = res_rt("treetime"),
        cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        mkdir -p "{params.outdir}"
        treetime mugration \
            --tree "{input.nwk}" --states "{input.states}" \
            --attribute state --outdir "{params.outdir}" \
            --verbose 2 --confidence
        """

rule tree_bridging:
    input:
        msm    = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/msmw_msm/annotated_tree.nexus",
        msw    = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/msmw_msw/annotated_tree.nexus",
        result = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/sequences.fasta.treefile.result",
    output:
        csv = f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/tree_bridging_treetime_bridging.csv",
    params:
        prefix = lambda w: f"{OUT}/{w.sim_id}/filtering/{w.dataset}/complete/tree_bridging",
    resources:
        # measured: 4.7 MB, under 1 min (was 16 GB / 120 min)
        mem_mb = mem_x(2000), runtime = rt_x(30), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    shell:
        """
        python {REPO_SCRIPTS}/10_30_treetime_bridging.py \
            "{input.msm}" "{input.msw}" "{input.result}" "{params.prefix}"
        """

# ----------------------------------------------------------------------------
# Aggregation — matches the published MASTER_* schema so the existing R
# figure scripts need minimal adaptation.
# ----------------------------------------------------------------------------
rule aggregate_phylo:
    input:
        expand(f"{OUT}/{{sim_id}}/filtering/{{dataset}}/complete/tree_bridging_treetime_bridging.csv",
               sim_id=SIM_IDS, dataset=DATASETS),
    output:
        master = f"{OUT}/aggregated/MASTER_phylogenetic_bridging.csv",
    resources:
        # measured: well under 0.5 GB, under 2 min (was 8 GB / 60 min)
        mem_mb = mem_x(2000), runtime = rt_x(30), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    run:
        rows = []
        for sim_id in SIM_IDS:
            for dataset in DATASETS:
                f = (f"{OUT}/{sim_id}/filtering/{dataset}/complete/"
                     f"tree_bridging_treetime_bridging.csv")
                df = pd.read_csv(f, index_col=0).reset_index()
                for _, r in df.iterrows():
                    row = {
                        "sim_id": sim_id,
                        GROUP_COL: SIM_GROUP[sim_id],
                        "dataset_id": ("full_sequences" if dataset == "full_sequences"
                                       else f"{dataset}_complete"),
                        "population": "all" if dataset == "full_sequences" else dataset,
                        "dataset_type": "complete",
                        "dataset": "full" if dataset == "full_sequences" else "complete",
                        "downsample_rate": "100",
                        "replicate": ("full_sequences" if dataset == "full_sequences"
                                      else "all"),
                        "measure": r["measure"],
                    }
                    for col in df.columns:
                        if col != "measure":
                            row[f"phylo_30_{col}"] = r[col]
                    rows.append(row)

        os.makedirs(os.path.dirname(output.master), exist_ok=True)
        pd.DataFrame(rows).to_csv(output.master, index=False)
        print(f"Wrote {len(rows)} rows to {output.master}")

rule aggregate_ground_truth:
    # Ground truth was already computed by the screen; this only collects it.
    input:
        env = f"{OUT}/aggregated/environment_report.txt",
    output:
        master = f"{OUT}/aggregated/MASTER_ground_truth_bridging.csv",
    resources:
        mem_mb = mem_x(4000), runtime = rt_x(30), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    run:
        rows = []
        for sim_id in SIM_IDS:
            f = os.path.join(screen_dir(sim_id), "bridging_analysis.csv")
            df = pd.read_csv(f, index_col=0).reset_index()
            df["sim_id"] = sim_id
            df[GROUP_COL] = SIM_GROUP[sim_id]
            rows.append(df)

        os.makedirs(os.path.dirname(output.master), exist_ok=True)
        pd.concat(rows, ignore_index=True).to_csv(output.master, index=False)
        print(f"Collected ground truth for {len(rows)} simulations")

rule completeness_report:
    # The thing 11_17 never did: assert we got everything, and fail if not.
    input:
        phylo = f"{OUT}/aggregated/MASTER_phylogenetic_bridging.csv",
        gt    = f"{OUT}/aggregated/MASTER_ground_truth_bridging.csv",
    output:
        report = f"{OUT}/aggregated/completeness_report.txt",
    resources:
        mem_mb = mem_x(4000), runtime = rt_x(30), cpus_per_task = 1,
        slurm_partition = PARTITIONS,
    run:
        phylo = pd.read_csv(input.phylo)
        problems = []
        lines = []

        n_sims = phylo["sim_id"].nunique()
        lines.append(f"simulations   : {n_sims} (expected {len(SIM_IDS)})")
        if n_sims != len(SIM_IDS):
            problems.append(f"expected {len(SIM_IDS)} simulations, found {n_sims}")

        per_sim = phylo.groupby("sim_id")["population"].nunique()
        lines.append(f"datasets/sim  : {sorted(per_sim.unique())} "
                     f"(expected [{len(DATASETS)}])")
        short = per_sim[per_sim != len(DATASETS)]
        if len(short):
            problems.append(f"{len(short)} simulations have fewer than "
                            f"{len(DATASETS)} datasets: {list(short.index)}")

        counts = phylo.groupby("sim_id").size()
        lines.append(f"rows/sim      : {sorted(counts.unique())}")
        if counts.nunique() != 1:
            problems.append(f"row counts differ between simulations: "
                            f"{counts.to_dict()}")

        key = "total_between_network_proportion"
        have = phylo[phylo["measure"] == key].groupby("sim_id")["population"].nunique()
        missing = [s for s in SIM_IDS if have.get(s, 0) != len(DATASETS)]
        lines.append(f"{key}: complete for {len(SIM_IDS) - len(missing)}"
                     f"/{len(SIM_IDS)} simulations")
        if missing:
            problems.append(f"{key} missing for: {missing}")

        os.makedirs(os.path.dirname(output.report), exist_ok=True)
        with open(output.report, "w") as fh:
            fh.write("SENSITIVITY PHYLO PIPELINE — COMPLETENESS\n")
            fh.write("=" * 60 + "\n")
            fh.write("\n".join(lines) + "\n\n")
            if problems:
                fh.write("PROBLEMS:\n")
                for p in problems:
                    fh.write(f"  - {p}\n")
            else:
                fh.write("All expected outputs present.\n")

        print("\n".join(lines))
        if problems:
            raise WorkflowError(
                "Completeness check failed:\n  " + "\n  ".join(problems))
