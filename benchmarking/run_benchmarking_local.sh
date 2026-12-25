#!/bin/bash
# Runs one benchmarking workflow on a local computer, with a hard memory limit,
# on the lpcc SLURM cluster, or on the Alpine HPC (SLURM).
# Usage, from benchmarking/ inside tmux: bash run_benchmarking_local.sh semi
# Workflows: gen_refs, semi, pereira, synthetic, compare_all
# Options after the workflow name go to snakemake, for example:
#   bash run_benchmarking_local.sh semi -n
#
# Set these variables before the command to fit a different computer.
# Memory values are in MB, except CGROUP_MAX.
#   EXECUTOR       local, lpcc or alpine (default local). lpcc and alpine submit the jobs to SLURM.
#                  For lpcc, start the script from /shared/big/HoMi/benchmarking.
#   KRAKEN_MEM_MB  memory for each kraken job inside HoMi (default 18000)
#   SKIP_HUMANN    true or false (default true, alpine: false). false also runs MetaPhlAn and HUMAnN.
#   CLEANUP_HOMI   true or false (default true). true deletes the HoMi intermediate
#                  files after each HoMi run, with HoMi_cleanup.py.
#   HUMANN_MEM_MB  memory for each HUMAnN job inside HoMi (default 24000).
#                  For local, it must not be more than HOMI_MEM_MB.
# Only for EXECUTOR=local:
#   CORES          CPU cores for snakemake and for each HoMi run (default 4)
#   HOMI_MEM_MB    memory for each HoMi run (default 26000)
#   SMK_MEM_MB     memory for all jobs that run at the same time (default 27000).
#                  Must be at least HOMI_MEM_MB.
#   CGROUP_MAX     hard limit (default 28G). Above it, the kernel stops pipeline
#                  processes, not the OS or sshd. Keep it a few GB below total RAM.
# Only for EXECUTOR=lpcc:
#   SLURM_PROFILE  profile name in ~/.config/snakemake, or a path (default slurm)
#   HOMI_JOBS      maximum SLURM jobs at one time for each HoMi run (default 16)
#   HOMI_MAX_THREADS  maximum threads for each job (default 4)
#   PEREIRA_HUMANN_MEM_MB  memory for each HUMAnN job in the Pereira runs (default 28000)
# Only for EXECUTOR=alpine (the settings of the earlier Alpine runs, run_benchmarking_synthetic.sh):
#   ALPINE_PROFILE    SLURM profile name or path (default $HOME/.config/snakemake/slurm)
#   ALPINE_PARTITION  partition (default acpu)
#   ALPINE_QOS        QOS for each job (default cpu-normal)
#   ALPINE_CORES      cores for the outer snakemake (default 2)
#   ALPINE_CONDA_PREFIX  folder for the conda environments (default
#                  /gpfs/alpine1/scratch/.xsede.org/joconnor/HoMi/.snakemake/conda/, the folder of the earlier runs).
#                  Set it to an empty value to use the Snakemake default.
#   Start it from inside an sbatch job or a tmux session on a login node, for example
#   with run_benchmarking_alpine_synthetic.sh (16 CPUs, 50G, 10 hours, acpu, cpu-normal).
# Examples:
#   CORES=8 HOMI_MEM_MB=40000 SMK_MEM_MB=48000 CGROUP_MAX=56G bash run_benchmarking_local.sh semi
#   EXECUTOR=lpcc bash run_benchmarking_local.sh synthetic
#   EXECUTOR=alpine bash run_benchmarking_local.sh synthetic
set -euo pipefail
# --conda-frontend conda: Snakemake 7 cannot create environments with mamba 2,
# because it makes the environment directory before it calls mamba.

RUN=${1:?"usage: run_benchmarking_local.sh <gen_refs|semi|pereira|synthetic|compare_all>"}
EXECUTOR=${EXECUTOR:-local}
KRAKEN_MEM_MB=${KRAKEN_MEM_MB:-18000}
# The Alpine runs ran HUMAnN (the benchmarking.smk default for slurm).
if [[ "$EXECUTOR" == alpine ]]; then
    SKIP_HUMANN=${SKIP_HUMANN:-false}
    CLEANUP_HOMI=${CLEANUP_HOMI:-true}
    # benchmarking.smk uses the name slurm for the Alpine mode
    SMK_EXECUTOR=slurm
else
    SKIP_HUMANN=${SKIP_HUMANN:-true}
    CLEANUP_HOMI=${CLEANUP_HOMI:-true}
    SMK_EXECUTOR=$EXECUTOR
fi
HUMANN_MEM_MB=${HUMANN_MEM_MB:-24000}

SMK_CONFIG=(run="$RUN" executor="$SMK_EXECUTOR"
            kraken_mem_mb="$KRAKEN_MEM_MB"
            skip_humann="$SKIP_HUMANN" humann_mem_mb="$HUMANN_MEM_MB"
            cleanup_homi="$CLEANUP_HOMI")

case "$EXECUTOR" in
    local)
        CORES=${CORES:-4}
        HOMI_MEM_MB=${HOMI_MEM_MB:-26000}
        SMK_MEM_MB=${SMK_MEM_MB:-27000}
        CGROUP_MAX=${CGROUP_MAX:-28G}

        if (( SMK_MEM_MB < HOMI_MEM_MB )); then
            echo "ERROR: SMK_MEM_MB ($SMK_MEM_MB) must be at least HOMI_MEM_MB ($HOMI_MEM_MB)." >&2
            exit 1
        fi
        if (( HUMANN_MEM_MB > HOMI_MEM_MB )); then
            echo "ERROR: HUMANN_MEM_MB ($HUMANN_MEM_MB) must not be more than HOMI_MEM_MB ($HOMI_MEM_MB)." >&2
            exit 1
        fi

        SMK_CONFIG+=(homi_cores="$CORES" homi_mem_mb="$HOMI_MEM_MB")

        snakemake -s benchmarking.smk --config "${SMK_CONFIG[@]}" --unlock

        systemd-run --user --scope --unit="homi-bench-$RUN-$$" \
            -p MemoryMax="$CGROUP_MAX" -p MemorySwapMax=0 \
            snakemake -s benchmarking.smk \
                --config "${SMK_CONFIG[@]}" \
                --cores "$CORES" \
                --resources mem_mb="$SMK_MEM_MB" homi_runs=1 \
                --use-conda --conda-frontend conda --rerun-incomplete \
                "${@:2}" \
            2>&1 | tee "local_$RUN.log"
        ;;
    lpcc)
        SLURM_PROFILE=${SLURM_PROFILE:-slurm}
        HOMI_JOBS=${HOMI_JOBS:-16}
        HOMI_MAX_THREADS=${HOMI_MAX_THREADS:-4}
        PEREIRA_HUMANN_MEM_MB=${PEREIRA_HUMANN_MEM_MB:-28000}

        SMK_CONFIG+=(slurm_profile="$SLURM_PROFILE" homi_jobs="$HOMI_JOBS"
                     homi_max_threads="$HOMI_MAX_THREADS"
                     pereira_humann_mem_mb="$PEREIRA_HUMANN_MEM_MB")

        snakemake -s benchmarking.smk --config "${SMK_CONFIG[@]}" \
            --profile "$SLURM_PROFILE" --unlock

        # SLURM limits the memory and the CPUs of each job, so no systemd scope is necessary.
        # homi_runs=1 lets only one nested HoMi run start at a time.
        snakemake -s benchmarking.smk \
                --config "${SMK_CONFIG[@]}" \
                --profile "$SLURM_PROFILE" \
                --resources homi_runs=1 \
                --use-conda --conda-frontend conda --rerun-incomplete \
                --rerun-triggers mtime \
                "${@:2}" \
            2>&1 | tee "lpcc_$RUN.log"
        ;;
    alpine)
        ALPINE_PROFILE=${ALPINE_PROFILE:-$HOME/.config/snakemake/slurm}
        ALPINE_PARTITION=${ALPINE_PARTITION:-acpu}
        ALPINE_QOS=${ALPINE_QOS:-cpu-normal}
        ALPINE_CORES=${ALPINE_CORES:-2}
        ALPINE_CONDA_PREFIX=${ALPINE_CONDA_PREFIX-/gpfs/alpine1/scratch/.xsede.org/joconnor/HoMi/.snakemake/conda/}

        SMK_CONFIG+=(wanted_partition="$ALPINE_PARTITION")
        CONDA_PREFIX_ARGS=()
        if [[ -n "$ALPINE_CONDA_PREFIX" ]]; then
            CONDA_PREFIX_ARGS=(--conda-prefix "$ALPINE_CONDA_PREFIX")
        fi

        snakemake -s benchmarking.smk --config "${SMK_CONFIG[@]}" \
            --profile "$ALPINE_PROFILE" --unlock

        # homi_runs=1 lets only one nested HoMi run start at a time, so the disk holds
        # the intermediate files of only one run.
        # The nested HoMi runs use SLURM_HOMI_ARGS in benchmarking.smk (qos=cpu-normal, 40 jobs).
        # The HoMi configs set the acpu partition and the Kraken2 --memory-mapping option.
        snakemake -s benchmarking.smk \
                --config "${SMK_CONFIG[@]}" \
                --cores "$ALPINE_CORES" \
                --profile "$ALPINE_PROFILE" \
                --default-resources qos="$ALPINE_QOS" \
                --resources homi_runs=1 \
                --use-conda "${CONDA_PREFIX_ARGS[@]}" \
                "${@:2}" \
            2>&1 | tee "alpine_$RUN.log"
        ;;
    *)
        echo "ERROR: EXECUTOR must be local, lpcc or alpine, not $EXECUTOR." >&2
        exit 1
        ;;
esac
