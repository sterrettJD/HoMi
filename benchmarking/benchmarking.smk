import os
import pandas as pd

######## MADIS NOTES ########
## 1. might need to change filepaths to python/R scripts since subworkflows are now in sep directory? 
## 2. changed all partitions for benchmarking and homi (config files) to amilan 
## 3. added qos=normal as a default resource for homi_args (i think this will work but idk) - need to check strings 
## if this doesn't work, could add `default_slurm_extra: qos=normal` to ALL homi configs 

######## CONFIG ########

## IMPORTANT!! this is what determines which parts of benchmarking are run right now
## options for WANT_TO_RUN: "gen_refs", "synthetic", "semi", "pereira", "compare_all"
## define on the command line when you call snakemake like so: --config run=gen_refs
WANT_TO_RUN = config["run"]

## executor=slurm (default) submits jobs to SLURM on an HPC, such as Alpine.
## executor=lpcc submits jobs to SLURM on a small cluster (lpcc: 4 to 8 CPUs and 7 to 29 GB per node).
## executor=local runs on this computer.
## define on the command line when you call snakemake like so: --config executor=local
EXECUTOR = config.get("executor", "slurm")
IS_LOCAL = EXECUTOR == "local"
IS_LPCC = EXECUTOR == "lpcc"

## this may need to be changed based on HPC being used!!
## define on the command line when you call snakemake like so: --config wanted_partition=amilan
hpc_partition = config.get("wanted_partition", "main")

## SLURM profile, as a name in ~/.config/snakemake or as a path. See profile_setup.py.
SLURM_PROFILE = config.get("slurm_profile", "slurm")
## maximum number of SLURM jobs at one time for each nested HoMi run when executor=lpcc
HOMI_JOBS = int(config.get("homi_jobs", 16))
## maximum threads for each job when executor=lpcc. The smallest lpcc nodes have 4 CPUs.
HOMI_MAX_THREADS = int(config.get("homi_max_threads", 4))

## I skipped humann by default in local runs because my desktop is only 4 cores/32GB RAM which means humann can take a while...
SKIP_HUMANN = str(config.get("skip_humann", IS_LOCAL)).lower() == "true"
## cores and memory (MB) for each nested HoMi run when executor=local
HOMI_CORES = int(config.get("homi_cores", 4))
HOMI_MEM_MB = int(config.get("homi_mem_mb", 26000))
## kraken memory (MB) when executor=local or lpcc. The Standard-16 database needs about 16 GB.
KRAKEN_MEM_MB = int(config.get("kraken_mem_mb", 18000))
## HUMAnN and MetaPhlAn database setup memory (MB) when executor=local or lpcc and skip_humann=False
HUMANN_MEM_MB = int(config.get("humann_mem_mb", 24000))
## HUMAnN memory (MB) for Pereira when executor=lpcc. HUMAnN used more than 27 GB on Pereira sample 0.
## 28000 MB is almost all of the lpcc desktop (RealMemory=29000), so no other job runs next to HUMAnN.
## The Pereira HoMi configs also set DIAMOND options that use less memory (run_humann_nonhost_extra).
PEREIRA_HUMANN_MEM_MB = int(config.get("pereira_humann_mem_mb", 28000))

## local runs delete the HoMi intermediate files after each HoMi run (HoMi_cleanup.py).
## The plots use only the reads breakdown, Kraken2 and MetaPhlAn outputs.
## Otherwise, HoMi_cleanup.py only lists the files.
CLEANUP_HOMI = str(config.get("cleanup_homi", IS_LOCAL)).lower() == "true"
homi_cleanup_flag = "--delete" if CLEANUP_HOMI else ""

## nested HoMi targets for local and lpcc runs. Explicit targets keep HoMi from running its rule all,
## which also asks for host read mapping (210 GB) and nonpareil outputs.
## The MultiQC reports read the trimmed reads, so they must be made before those are deleted.
LOCAL_HOMI_TARGETS = "aggregate_bracken_all_confidences reads_breakdown multiqc_pass1 multiqc_pass2"
## Targets for the first nested HoMi run: Kraken2 outputs for the kraken_confidence values (in the HoMi
## configs) other than 0. If cleanup deleted the nonhost reads, HoMi makes them again for these targets.
## The other targets are in a second HoMi run after cleanup. If they were in the same run, the
## steps that read the new nonhost reads (HUMAnN, Kraken2 at confidence 0) would run again.
KRAKEN_CONF_HOMI_TARGETS = "aggregate_bracken_nonzero_confidences"
LOCAL_HUMANN_TARGETS = "aggregate_humann_outs_nonhost"

## The HoMi configs set run_kraken_extra to --memory-mapping for the large HPC database.
## Local and lpcc runs use Standard-16 database, which is quite a bit smaller and doesn't need memory mapping.
LOCAL_HOMI_CONFIG = "run_kraken_extra=''"

## Memory (MB) for small HoMi jobs when executor=lpcc. The HoMi defaults are 8000 to 12000 MB,
## which is more than these tools use. With less memory, these jobs can also run on the
## MacBook Air (6800 MB), and more of them can run at the same time on the other nodes.
## If a job uses more than this, SLURM stops it (OverMemoryKill), and Snakemake shows the error.
## remove_adapters runs Trimmomatic, which used about 400 MB on the synthetic samples.
LPCC_SMALL_JOB_RESOURCES = ("remove_adapters:mem_mb=3000 "
                            "concat_nonhost_reads:mem_mb=2000 "
                            "run_bracken:mem_mb=4000 "
                            "trim_forward:mem_mb=4000 "
                            "trim_reverse:mem_mb=4000")
## The original Alpine runs stopped the nested HoMi runs after host read removal (--until host_filter).
# SLURM_HOMI_ARGS = """--profile slurm --snakemake_extra "--jobs 40 --default-resources qos=cpu-normal --until host_filter" """
SLURM_HOMI_ARGS = """--profile slurm --snakemake_extra "--jobs 40 --default-resources qos=cpu-normal" """
SLURM_KRAKEN_CONF_HOMI_ARGS = f"""--profile slurm --snakemake_extra "{KRAKEN_CONF_HOMI_TARGETS} --jobs 40 --default-resources qos=cpu-normal" """


def build_targets_and_config(homi_config, skip_humann, kraken_conf_only=False):
    """
    Returns the nested HoMi targets and one --config with all values.
    --config takes a list of values, so all values go in one --config.
    kraken_conf_only=True gives only the targets for the first HoMi run (KRAKEN_CONF_HOMI_TARGETS).
    """
    if kraken_conf_only:
        return f"{KRAKEN_CONF_HOMI_TARGETS} --config {homi_config} skip_humann=True"
    if skip_humann:
        return f"{LOCAL_HOMI_TARGETS} --config {homi_config} skip_humann=True"
    return f"{LOCAL_HOMI_TARGETS} {LOCAL_HUMANN_TARGETS} --config {homi_config}"


def build_set_resources(kraken_mem_mb, humann_mem_mb, skip_humann):
    """
    Returns the rule memory values (MB) for --set-resources.
    """
    set_resources = f"run_kraken:mem_mb={kraken_mem_mb}"
    if not skip_humann:
        set_resources += (f" run_humann_nonhost:mem_mb={humann_mem_mb}"
                          f" setup_metaphlan:mem_mb={humann_mem_mb}")
    return set_resources


def build_local_homi_args(cores, mem_mb, kraken_mem_mb, humann_mem_mb, skip_humann, kraken_conf_only=False):
    """
    Returns the HoMi.py arguments for a local run.
    Targets must come first in --snakemake_extra, because HoMi.py adds it at the end of
    the snakemake command, and --resources and --set-resources take a list of values.
    """
    targets_and_config = build_targets_and_config(LOCAL_HOMI_CONFIG, skip_humann, kraken_conf_only)
    set_resources = build_set_resources(kraken_mem_mb, humann_mem_mb, skip_humann)
    # Snakemake 7 cannot create conda environments with mamba 2, so use conda.
    # HoMi_cleanup.py deletes the intermediate files. If a changed param or code made
    # a completed step run again, HoMi would have to start again from read trimming.
    # So only missing or older files make HoMi steps run.
    snakemake_extra = (f"{targets_and_config} "
                       f"--rerun-triggers mtime "
                       f"--conda-frontend conda "
                       f"--resources mem_mb={mem_mb} "
                       f"--set-resources {set_resources}")
    return f'--cores {cores} --snakemake_extra "{snakemake_extra}"'


def build_lpcc_homi_args(profile, partition, jobs, max_threads,
                         kraken_mem_mb, humann_mem_mb, skip_humann, kraken_conf_only=False):
    """
    Returns the HoMi.py arguments for a run on lpcc with SLURM.
    This is the same as a local run, but SLURM controls the memory and the CPUs.
    The HoMi configs set the Alpine partition (acpu), so the partitions are set again here.
    """
    homi_config = (f"{LOCAL_HOMI_CONFIG} "
                   f"default_short_partition_name={partition} "
                   f"default_long_partition_name={partition} "
                   f"get_kraken_db_partition={partition}")
    targets_and_config = build_targets_and_config(homi_config, skip_humann, kraken_conf_only)
    set_resources = (f"{build_set_resources(kraken_mem_mb, humann_mem_mb, skip_humann)} "
                     f"{LPCC_SMALL_JOB_RESOURCES}")
    # The other args are the same as in build_local_homi_args.
    # Some HoMi rules ask for 16 or 32 threads, which is more than any lpcc node has.
    snakemake_extra = (f"{targets_and_config} "
                       f"--rerun-triggers mtime "
                       f"--conda-frontend conda "
                       f"--jobs {jobs} "
                       f"--max-threads {max_threads} "
                       f"--set-resources {set_resources}")
    return f'--profile {profile} --snakemake_extra "{snakemake_extra}"'


if IS_LOCAL:
    homi_args = build_local_homi_args(HOMI_CORES, HOMI_MEM_MB, KRAKEN_MEM_MB,
                                      HUMANN_MEM_MB, SKIP_HUMANN)
    kraken_conf_homi_args = build_local_homi_args(HOMI_CORES, HOMI_MEM_MB, KRAKEN_MEM_MB,
                                                  HUMANN_MEM_MB, SKIP_HUMANN, kraken_conf_only=True)
    # the outer snakemake counts this memory for each nested HoMi run
    homi_job_mem_mb = HOMI_MEM_MB
elif IS_LPCC:
    homi_args = build_lpcc_homi_args(SLURM_PROFILE, hpc_partition, HOMI_JOBS, HOMI_MAX_THREADS,
                                     KRAKEN_MEM_MB, HUMANN_MEM_MB, SKIP_HUMANN)
    kraken_conf_homi_args = build_lpcc_homi_args(SLURM_PROFILE, hpc_partition, HOMI_JOBS, HOMI_MAX_THREADS,
                                                 KRAKEN_MEM_MB, HUMANN_MEM_MB, SKIP_HUMANN,
                                                 kraken_conf_only=True)
    # run_HoMi_* rules are localrules on lpcc. They only submit the nested HoMi jobs.
    homi_job_mem_mb = int(1*1000)
else:
    homi_args = SLURM_HOMI_ARGS
    kraken_conf_homi_args = SLURM_KRAKEN_CONF_HOMI_ARGS
    homi_job_mem_mb = int(8*1000)

# CONDA ENVIRONMENT PATHS!
hostile_conda = "../conda_envs/hostile.yaml"
bbmap_conda = "../conda_envs/bbmap.yaml"
r_conda = "../conda_envs/r_env.yaml"
sra_conda = "../conda_envs/sra_tools.yaml"


# some global vars here
synthetic_work_dir = "synthetic"
synthetic_communities_dir = "synthetic_communities"
semi_work_dir = "semi"

# Synthetic communities metadata
metadata_file = os.path.join(synthetic_work_dir, "sample_data.csv")
metadata = pd.read_csv(metadata_file)
samples = metadata.drop(columns=["genome", "GCF_id"]).columns
reads = ["R1", "R2"]
organisms = metadata["genome"].to_list()
microbial_organisms = [x for x in organisms if (x != "human")]


# Semisynthetic communities metadata
semi_metadata_file = os.path.join(semi_work_dir, "sample_data.csv")
semi_metadata = pd.read_csv(semi_metadata_file)
semi_samples = semi_metadata.drop(columns=["genome", "SRR"]).columns
semi_organisms = semi_metadata["genome"].to_list()
semi_microbial_organisms = [x for x in semi_organisms if (x != "human")]
# SRR IDs are formatted as period separated lists within the SRR column
semi_srr_ids = [srr_id
                for taxon_srr_ids_list in semi_metadata["SRR"].apply(
                    lambda x: x.split(".")
                    ).values
                for srr_id in taxon_srr_ids_list]
semi_homi_args = homi_args


# mock community data
pereira_df = pd.read_csv("Pereira/Pereira_data.csv")
pereira_srr_ids = pereira_df["SRR"]
# Local runs keep humann_mem_mb, because the local memory limit (homi_mem_mb) is less than 28000 MB.
if IS_LPCC:
    pereira_homi_args = build_lpcc_homi_args(SLURM_PROFILE, hpc_partition, HOMI_JOBS, HOMI_MAX_THREADS,
                                             KRAKEN_MEM_MB, PEREIRA_HUMANN_MEM_MB, SKIP_HUMANN)
else:
    pereira_homi_args = homi_args

# Per nucleotide quality score for Polyester-simulated reads
## error rate changes depending on the phred score
polyester_phred_scores = [30, 40]
polyester_error_rate=0.001

# hostile reference data
custom_hostile_index_specs = ["rna", "hisat2"]

# host removal index option
indexes = ["dna", "rna", "hisat2"]


# metaphlan taxonomy comes from HUMAnN, so it is only plotted if HUMAnN runs
taxonomy_methods = ["kraken"] if SKIP_HUMANN else ["kraken", "metaphlan"]

# kraken_confidence values other than 0 in the HoMi configs. Each value gets its own taxonomy plots.
# Keep this the same as kraken_confidence in the HoMi configs.
kraken_plot_confidences = [0.05]

# HoMi writes outputs to the PROJ path in each HoMi config, e.g. synthetic/homi_outputs/dna_transcriptomes_p30
synthetic_homi_proj_suffixes = {
    "synthetic": "",
    "synthetic_transcriptomes_p30": "_transcriptomes_p30",
    "synthetic_transcriptomes_p40": "_transcriptomes_p40"
}


def get_synthetic_homi_proj(wildcards):
    suffix = synthetic_homi_proj_suffixes[wildcards.proj]
    return os.path.join(synthetic_work_dir, "homi_outputs", f"{wildcards.index}{suffix}")


## this is not dependent on anything
gen_refs_out = [expand("t2t_hla_{hostile_index_spec}_index",
                        hostile_index_spec=indexes),
                "reference_genomes_downloaded"]

## this is dependent on gen refs 
synthetic_outs = [expand(os.path.join(synthetic_work_dir, synthetic_communities_dir, "{sample}_R1.fastq.gz"),
                      sample=samples),
                  expand(os.path.join(synthetic_work_dir, synthetic_communities_dir, "{sample}_R2.fastq.gz"),
                    sample=samples),
                  os.path.join(synthetic_work_dir, "synthetic_homi_metadata.csv"),
                  expand("{index}_synthetic_communities_benchmark.pdf",
                      index=indexes),
                  expand("{index}_synthetic_communities_benchmark_lm_results.txt",
                      index=indexes),
                  expand(os.path.join(synthetic_work_dir, "synthetic_transcriptomes_p{score}/combined/{sample}_R1.fastq.gz"),
                      sample=samples,
                      score=polyester_phred_scores),
                  expand(os.path.join(synthetic_work_dir, "synthetic_transcriptomes_p{score}/combined/{sample}_R2.fastq.gz"),
                      sample=samples,
                      score=polyester_phred_scores),
                  expand(os.path.join(synthetic_work_dir, "synthetic_transcriptomes_p{score}_homi_metadata.csv"),
                      score=polyester_phred_scores),
                  expand("{index}_HoMi_is_done_synthetic_transcriptomes_p{score}",
                      index=indexes,
                      score=polyester_phred_scores),
                  expand("{index}_index_synthetic_transcriptomes_p{score}_benchmark.pdf",
                        score=polyester_phred_scores,
                        index=indexes),
                  expand("{index}_index_synthetic_transcriptomes_p{score}_benchmark_lm_results.txt",
                        score=polyester_phred_scores,
                        index=indexes),
                  expand("taxonomy_compared/{index}/{proj}/{method}_genus.pdf",
                      index=indexes,
                      proj=["synthetic_transcriptomes_p30", 
                            "synthetic_transcriptomes_p40", 
                            "synthetic"],
                      method=taxonomy_methods),
                  expand("taxonomy_compared/{index}/{proj}/{method}_species.pdf",
                      index=indexes,
                      proj=["synthetic_transcriptomes_p30", 
                            "synthetic_transcriptomes_p40", 
                            "synthetic"],
                      method=taxonomy_methods),
                  expand("taxonomy_compared/{index}/{proj}/kraken_conf{conf}/kraken_{level}.pdf",
                      index=indexes,
                      proj=["synthetic_transcriptomes_p30",
                            "synthetic_transcriptomes_p40",
                            "synthetic"],
                      conf=kraken_plot_confidences,
                      level=["genus", "species"])]

synthetic_homi_args = homi_args

## this is only dependent on gen refs 
semi_outs = [expand(os.path.join("semi", "samples", "{sample}_{read}.fastq.gz"),
               sample=semi_samples, read=reads),
             expand("{index}_semi_benchmark.pdf",
                    index=indexes),
             expand("{index}_semi_benchmark_lm_results.txt",
                    index=indexes)]


## this is only dependent on gen refs
pereira_outs = [expand(os.path.join("Pereira", "{srr_id}_R1.fastq.gz"),
                srr_id=pereira_srr_ids),
                expand(os.path.join("Pereira", "{srr_id}_R2.fastq.gz"),
                        srr_id=pereira_srr_ids),
                expand("{index}_Pereira_benchmark.pdf",
                    index=indexes),
                expand("{index}_Pereira_benchmark_lm_results.txt",
                    index=indexes),
                expand("{index}_Pereira_benchmark_from_paper.pdf",
                    index=indexes),
                expand("{index}_Pereira_benchmark_from_paper_lm_results.txt",
                    index=indexes)]
                
## this requires all other subworkflows to be run!
compare_all_outs = ["all_hostile_out_benchmark.pdf"]
# the combined taxonomy plots use metaphlan outputs from HUMAnN
if not SKIP_HUMANN:
    compare_all_outs.extend(["taxonomy_compared/combined_taxa_boxplot_genus.pdf",
                             "taxonomy_compared/combined_taxa_boxplot_species.pdf"])


## dictionary of outputs per sub-workflow 
sub_snake_outs = {
    "gen_refs": gen_refs_out,
    "synthetic": synthetic_outs,
    "pereira": pereira_outs,
    "semi": semi_outs,
    "compare_all": compare_all_outs
}

## dictionary of paths to sub-workflows 
sub_smk_paths = {
    "gen_refs": "rules/01_gen_refs.smk",
    "synthetic": "rules/02a_synthetic.smk",
    "pereira": "rules/02b_pereira.smk",
    "semi": "rules/02c_semi.smk",
    "compare_all": "rules/03_compare_all.smk"
}

## put together hierarchy based on which sub-workflows are dependent on each other 
sub_snake_hierarchy = {
    "gen_refs": ["gen_refs"],
    "synthetic": ["gen_refs", "synthetic"],
    "pereira": ["gen_refs", "pereira"],
    "semi": ["gen_refs", "semi"],
    "compare_all": ["gen_refs", "synthetic", "semi", "pereira", "compare_all"] 
}

## pulling which subworkflows to run 
snakes_to_run = sub_snake_hierarchy[WANT_TO_RUN]

## empty rule all input list
rule_all_input_list = []

## add rule_all outputs to list and include the correct subworkflows based on the 
## sub-workflows specified (or lack of)
for snake in snakes_to_run:
    rule_all_input_list.extend(sub_snake_outs[snake])
    include: sub_smk_paths[snake]

## run_HoMi_* rules only start the nested HoMi runs, which submit their own SLURM jobs.
## On lpcc, they run on the submit host, so that they do not keep a node busy for days.
## workflow.localrules is the same as the localrules keyword, but it can use a list.
homi_run_rules = {
    "synthetic": ["run_HoMi_synthetic_communities", "run_HoMi_synthetic_transcriptomes"],
    "pereira": ["run_HoMi_mock_data"],
    "semi": ["run_HoMi_semi"]
}
if IS_LPCC:
    for snake in snakes_to_run:
        workflow.localrules(*homi_run_rules.get(snake, []))

## finally call rule all 
rule all:
    input:
        rule_all_input_list
