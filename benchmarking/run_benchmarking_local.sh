#!/bin/bash
# Runs one benchmarking workflow on a local computer, with a hard memory limit,
# or on the lpcc SLURM cluster.
# Usage, from benchmarking/ inside tmux: bash run_benchmarking_local.sh semi
# Workflows: gen_refs, semi, pereira, synthetic, compare_all
# Options after the workflow name go to snakemake, for example:
#   bash run_benchmarking_local.sh semi -n
#
# Set these variables before the command to fit a different computer.
# Memory values are in MB, except CGROUP_MAX.
#   EXECUTOR       local or lpcc (default local). lpcc submits the jobs to SLURM.
#                  For lpcc, start the script from /shared/big/HoMi/benchmarking.
#   KRAKEN_MEM_MB  memory for each kraken job inside HoMi (default 18000)
#   SKIP_HUMANN    true or false (default true). false also runs MetaPhlAn and HUMAnN.
#   CLEANUP_HOMI   true or false (default true). true deletes the HoMi intermediate
#                  files after each HoMi run, with cleanup_homi_run.py.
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
# Examples:
#   CORES=8 HOMI_MEM_MB=40000 SMK_MEM_MB=48000 CGROUP_MAX=56G bash run_benchmarking_local.sh semi
#   EXECUTOR=lpcc bash run_benchmarking_local.sh synthetic
set -euo pipefail
# --conda-frontend conda: Snakemake 7 cannot create environments with mamba 2,
# because it makes the environment directory before it calls mamba.

RUN=${1:?"usage: run_benchmarking_local.sh <gen_refs|semi|pereira|synthetic|compare_all>"}
EXECUTOR=${EXECUTOR:-local}
KRAKEN_MEM_MB=${KRAKEN_MEM_MB:-18000}
SKIP_HUMANN=${SKIP_HUMANN:-true}
CLEANUP_HOMI=${CLEANUP_HOMI:-true}
HUMANN_MEM_MB=${HUMANN_MEM_MB:-24000}

SMK_CONFIG=(run="$RUN" executor="$EXECUTOR"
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
    *)
        echo "ERROR: EXECUTOR must be local or lpcc, not $EXECUTOR." >&2
        exit 1
        ;;
esac
