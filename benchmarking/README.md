# Benchmarking HoMi

This directory includes helper scripts to benchmark HoMi against simulated fully synthetic and semi-synthetic communities.

## Environment
`benchmarking_env.yaml` contains the conda environment used for benchmarking. To create this environment, run the following command from this `benchmarking/` directory:
```
mamba env create -n benchmarking-homi --file benchmarking_env.yaml
pip install -e ..
```

**NOTE:** Users need to install the SRA toolkit outside of conda, as SRA-tools doesn't support a conda distribution. See the [SRA toolkit official instructions](https://github.com/ncbi/sra-tools/wiki/01.-Downloading-SRA-Toolkit).

This pipeline can alternatively be run on ARM using Docker via a command such as
```
docker run --platform linux/amd64 -v "$(pwd)":/workdir:rw -w /workdir snakemake/snakemake:v7.32.3 snakemake -s benchmarking.smk --cores 4 --use-conda
```

## Pipeline Structure

The benchmarking pipeline is modularized into independent workflows in the `rules/` directory:
- `01_gen_refs.smk` - Generate reference genomes and indices
- `02a_synthetic.smk` - Benchmark synthetic communities
- `02b_pereira.smk` - Benchmark mock communities (Pereira et al.)
- `02c_semi.smk` - Benchmark semi-synthetic data
- `03_compare_all.smk` - Compare results across all datasets

This structure allows you to run specific workflows independently or together, reducing computational overhead and improving debuggability.

## Run the Pipeline

The workflows are `gen_refs`, `semi`, `pereira`, `synthetic` and `compare_all`.
Run the commands from this `benchmarking/` directory.

### Set Up

1. Create the benchmarking environment:
   ```bash
   mamba env create -n benchmarking-homi --file benchmarking_env.yaml
   ```
2. Activate the environment:
   ```bash
   conda activate benchmarking-homi
   ```
3. Install HoMi from this repository:
   ```bash
   pip install -e ..
   ```
4. Create the `hostile` environment. HoMi uses this environment name for host read removal:
   ```bash
   mamba env create -n hostile --file ../src/homi_pipeline/conda_envs/hostile.yaml
   ```

### Run on an HPC with SLURM

1. Install a Snakemake SLURM profile named `slurm`.
2. Download the Kraken2 database with `manual_kraken_db_download.sh`.
3. Run each workflow. Replace `<workflow>`, `<partition>` and `<qos>`:
   ```bash
   snakemake -s benchmarking.smk \
       --config run=<workflow> wanted_partition=<partition> \
       --profile slurm \
       --default-resources qos=<qos> \
       --use-conda
   ```

On Alpine, `run_benchmarking_local.sh` has a mode with the settings of the earlier Alpine runs: partition `acpu`, QOS `cpu-normal`, 2 cores for the main Snakemake run. 

It deletes the HoMi intermediate files after each HoMi run, the same as the other modes. To keep them, set `CLEANUP_HOMI=false`. Start it inside an sbatch job (see `run_benchmarking_alpine_synthetic.sh`) or in tmux on a login node:
```bash
EXECUTOR=alpine bash run_benchmarking_local.sh compare_all
```
To change the settings, set `ALPINE_PROFILE`, `ALPINE_PARTITION`, `ALPINE_QOS`, `ALPINE_CORES` or `ALPINE_CONDA_PREFIX`. The output goes to `alpine_<workflow>.log`.

If HoMi steps are complete and you changed a param or the code, add `--rerun-triggers mtime` after the workflow name. Then only missing or older files make steps run again. Without it, changed params can make HoMi start again from read trimming, because the cleanup deleted the intermediate files:
```bash
EXECUTOR=alpine bash run_benchmarking_local.sh compare_all --rerun-triggers mtime
```
Put other Snakemake options before `--rerun-triggers mtime`, because Snakemake reads the words after it as more trigger names.

#### Changes from Original Alpine Run Script

These are the differences from `run_benchmarking_synthetic.sh` and the other original Alpine scripts:

* **One HoMi run is running at a time.** The alpine mode adds `--resources homi_runs=1`. The cleanup deletes the intermediate files after each HoMi run, so the disk has to hold the files of only one run. This could be increased.
* **The nested HoMi runs do not stop after host read removal.** In `benchmarking.smk`, the `SLURM_HOMI_ARGS` line with `--until host_filter` is now a comment. The new line has the same options without `--until host_filter`.
* **The intermediate files are deleted.** The alpine mode sets `CLEANUP_HOMI=true`, the same as local and lpcc. The original scripts kept the files.
* **The two HoMi runs for Kraken2 confidence values.** Each `run_HoMi_*` job runs HoMi two times. See Kraken2 Confidence Values.

### Run on a Small Cluster with SLURM (lpcc)

Use `executor=lpcc` runs on John's local small SLURM [cluster](https://github.com/sterrettJD/lpcc). Its nodes have 4 to 8 CPUs and 7 to 29 GB of memory. This mode has these differences from the HPC mode:

* HoMi runs to the Kraken2, reads breakdown, MultiQC and HUMAnN outputs. 
* Kraken and HUMAnN resources are scaled down (Kraken2=18 GB, HUMAnN=24 GB and each job <= 4 threads).
* Kraken2 does not use `--memory-mapping`.
* All jobs go to the `main` partition. To use a different partition, add `wanted_partition=<partition>`. lpcc does not use a QOS.
* `run_HoMi_*` rules run on the computer that submits the jobs. Each nested HoMi run then submits its own jobs.
* Only missing or older files make HoMi steps run again (`--rerun-triggers mtime`).

The project folder and conda must have the same path on all nodes.

1. Make the SLURM profile. Do this once at the beginning:
   ```bash
   profile_setup.py --cluster_type slurm-smt --output_dir ~/.config/snakemake
   ```
   Snakemake finds a profile in `~/.config/snakemake` by its name, `slurm`. If the profile is in a different folder, add `slurm_profile=<path to the profile>` to `--config`.
2. Start a tmux session on the computer that submits the jobs: `tmux new -s bench`
3. Go to the project folder on the shared disk: `cd /shared/big/HoMi/benchmarking`
4. Do a dry run. Replace `<workflow>`:
   ```bash
   snakemake -s benchmarking.smk \
       --config run=<workflow> executor=lpcc \
       --profile slurm \
       --rerun-triggers mtime \
       -n
   ```
   or 
   ```bash
   EXECUTOR=lpcc bash run_benchmarking_local.sh synthetic -n
   ```
   Make sure that the dry run shows only the work that is not complete.

5. Run the same command without `-n`. Use run_benchmarking_local.sh with the lpcc executor.

   ```bash
   export EXECUTOR=lpcc SKIP_HUMANN=false
   bash run_benchmarking_local.sh gen_refs
   bash run_benchmarking_local.sh semi
   bash run_benchmarking_local.sh pereira
   bash run_benchmarking_local.sh synthetic
   bash run_benchmarking_local.sh compare_all

   # you can also just run all workflows in a single command using:
   EXECUTOR=lpcc SKIP_HUMANN=false bash run_benchmarking_local.sh compare_all
   ```

This pipeline deletes the HoMi intermediate files after each HoMi run, like is described in the local run section. 
To keep the files, set `CLEANUP_HOMI=false`. The output goes to `lpcc_<workflow>.log`.

| Variable | Default | Description |
| --- | --- | --- |
| `SLURM_PROFILE` | `slurm` | Profile name in `~/.config/snakemake`, or a path |
| `HOMI_JOBS` | 16 | Maximum SLURM jobs at one time for each HoMi run |
| `HOMI_MAX_THREADS` | 4 | Maximum threads for each job |
| `PEREIRA_HUMANN_MEM_MB` | 28000 | Memory for each HUMAnN job in the Pereira runs |

`KRAKEN_MEM_MB`, `SKIP_HUMANN`, `CLEANUP_HOMI` and `HUMANN_MEM_MB` also apply. `CORES`, `HOMI_MEM_MB`, `SMK_MEM_MB` and `CGROUP_MAX` apply only to local runs, because SLURM limits the memory and the CPUs.

The profile sets `local-cores: 1`, so one nested HoMi run starts at a time. To start more nested HoMi runs at the same time, add `--local-cores 3`. Do this only after the first run makes the conda environments, because two runs can try to make the same environment.

### Kraken2 Confidence Values

The `kraken_confidence` line in each HoMi config sets the Kraken2 `--confidence` values. The benchmarking configs use `kraken_confidence: [0, 0.05]`. Confidence 0 writes to `<PROJ>.f0.0.r0.0.nonhost.kraken/`. Other values write to folders such as `<PROJ>.f0.0.r0.0.nonhost.kraken_conf0.05/`. If you change the values, also change `kraken_plot_confidences` in `benchmarking.smk`. That list gives the values to plot. 

Because we have already run the workflow with default conf, I set up this to run HoMi two times to avoid rerunning the FULL workflow (including HUMAnN) and duplicating jobs that have already been run:
1. HoMi makes only the Kraken2 outputs for the values other than 0.
2. HoMi makes all the other outputs.

The first HoMi run makes the deleted reads again and runs Kraken2 at the new value. The cleanup then deletes the reads again. In the second HoMi run, the deleted files do not count as changed, so HUMAnN and Kraken2 at confidence 0 do not run again. Each HoMi project takes approximately 2 hours on lpcc.

### Run on a Local Computer

The local mode runs each step on a single workstation. HoMi makes the MultiQC reports, the Kraken2 results and the reads breakdown report. By default, it does not run MetaPhlAn or HUMAnN. It uses the Kraken2 Standard-16 database, which needs approximately 16 GB of memory. The HoMi configs set `run_kraken_extra` to `--memory-mapping` for running on HPC. Local mode removes this option in `benchmarking.smk`, because Standard-16 fits in memory. 

The run script runs the pipeline via systemd to set a hard memory limit. If this is exceeded, the pipeline stops.

For running "locally" on a non-slurm cluster via an ssh connection:

1. Turn on linger. Linger keeps the memory limit and the pipeline active after you disconnect from SSH. This is primarily useful if you SSH into this computer.
   ```bash
   loginctl enable-linger $USER
   ```
2. Start a tmux session:
   ```bash
   tmux new -s bench
   ```
3. Download the Kraken2 database:
   ```bash
   bash download_kraken_standard16.sh
   ```
4. Activate the environment:
   ```bash
   conda activate benchmarking-homi
   ```
5. Run the workflows in this sequence:
   ```bash
   bash run_benchmarking_local.sh gen_refs
   bash run_benchmarking_local.sh semi
   bash run_benchmarking_local.sh pereira
   bash run_benchmarking_local.sh synthetic
   bash run_benchmarking_local.sh compare_all
   ```

   To give more options to Snakemake, write them after the workflow name. Example: `bash run_benchmarking_local.sh semi --rerun-triggers mtime`

6. To disconnect from the tmux session, push `Ctrl+b`, then `d`. You can then log off.

To examine a run after you log in again:
* To see the output, connect to the tmux session:
  ```bash
  tmux attach -t bench
  ```
* To read the log, type `tail -f local_<workflow>.log`.
* To see the memory use, type:
  ```bash
  systemctl --user status 'homi-bench-*'
  ```

#### Memory and CPU Limits

The default limits are for a computer with 32 GB of memory and 4 CPU cores. Memory values are in MB, except `CGROUP_MAX`.

| Variable | Default | Description |
| --- | --- | --- |
| `EXECUTOR` | `local` | Set to `lpcc` to submit the jobs to SLURM. See Run on a Small Cluster with SLURM (lpcc). |
| `CORES` | 4 | CPU cores for Snakemake and for each HoMi run |
| `HOMI_MEM_MB` | 26000 | Memory for each HoMi run |
| `KRAKEN_MEM_MB` | 18000 | Memory for each Kraken2 job in HoMi |
| `SKIP_HUMANN` | `true` | Set to `false` to also run MetaPhlAn and HUMAnN |
| `CLEANUP_HOMI` | `true` | Set to `false` to keep the HoMi intermediate files. See Delete Intermediate Files. |
| `HUMANN_MEM_MB` | 24000 | Memory for each HUMAnN job in HoMi. Must not be more than `HOMI_MEM_MB`. |
| `SMK_MEM_MB` | 27000 | Memory for all jobs that run at the same time. Must be at least `HOMI_MEM_MB`. |
| `CGROUP_MAX` | `28G` | Hard memory limit. Keep it a few GB below the total memory. |

Example for a computer with 64 GB of memory and 8 CPU cores:
```bash
CORES=8 HOMI_MEM_MB=40000 SMK_MEM_MB=48000 CGROUP_MAX=56G bash run_benchmarking_local.sh semi
```

#### Run MetaPhlAn and HUMAnN

Set `SKIP_HUMANN=false`. You can do this after a run without HUMAnN. HoMi then runs only the MetaPhlAn and HUMAnN steps and the reads breakdown report. It does not run the read trimming, host read removal or Kraken2 steps again.
```bash
SKIP_HUMANN=false bash run_benchmarking_local.sh semi
```
The first run downloads the MetaPhlAn, ChocoPhlAn, UniRef90 and utility mapping databases to `synthetic/data/`. These databases need approximately 50 GB of disk space. HUMAnN also keeps large temporary files for each sample. To delete them after a run, use `HoMi_cleanup.py` (see below).

#### Delete Intermediate Files

The run_benchmarking script runs `HoMi_cleanup.py` (installed with HoMi, from `src/homi_pipeline/`) after each HoMi run. HoMi runs one at a time, so the disk only has to hold the intermediate files of only one run. 

The script keeps the files that the plots use: the reads breakdown report, the Kraken2 `Combined-taxonomy.tsv` and the MetaPhlAn bugs lists. It deletes the trimmed reads, the Kraken2 read outputs, the HUMAnN temporary files and the nonhost reads. These deletions do not cause Snakemake to run HoMi steps again, as they aren't required files for completion. To keep the files, set `CLEANUP_HOMI=false`.

If a changed param made a completed step run again, HoMi would have to start again from read trimming, so the local mode runs HoMi with `--rerun-triggers mtime`. Only missing or older files make HoMi steps run. 

This script can be run outside the pipeline - it deletes only the files that HoMi does not need again. Give it a HoMi config to clean up that run. Without `--delete`, it only lists the files and their sizes.
```bash
HoMi_cleanup.py semi/dna_semi_HoMi_config.yaml
HoMi_cleanup.py semi/dna_semi_HoMi_config.yaml --delete
```

### Legacy Scripts

`benchmark_host_read_removal_method.smk` does some alternative benchmarking of hostile using HISAT2 via updates to hostile on a forked branch of the repo. This will hopefully become redundant if HISAT2 is incorporated into hostile, but for now it relies on running this pipeline after the main `benchmarking.smk`. It can be run using `snakemake -s benchmark_host_read_removal_method.smk --profile slurm`.


## Synthetic communities
Synthetic communities were generated in two ways.

### Synthetic transcriptome simulation with Polyester

Polyester was used to simulate transcriptomes from the human transcriptome, using the GRCh38 reference. Details on polyester can be found [here](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4635655/).

### Simulated communities from genomes including the human pangenome

A custom script (`synthetic/create_mock_community.py`) was used to create communities with reads from the [human pangenome](https://humanpangenome.org/). Errors in the reads were simulated based on a mean PHRED score of 35 with a standard deviation of 3 at each base position. This could be improved, but the main point of this simulation was to make sure HoMi recovered proper portions of host reads when using "noisier" human reads than what are provided by the GRCh reference genome/transcriptome.

## Semisynthetic transcriptomes

Samples were simulated containing real transcriptomic data combined in known portions. Specified numbers of reads were subsampled from publicly available FASTQ files from bacterial isolate studies and human colon chip samples. The SRRs used for this project can be found in `semi/sample_data.csv`. These data are downloaded and subsampled as part of `benchmarking.smk`.

## Mock communities

Mock communities were pulled from the [Pereira-Marques et al. low biomass paper](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10913719/). These mock communities include 97%, 90%, 70%, 10%, and 0% host cells combined with a mock microbial community, then sequenced. 

`Pereira/Pereira_data.csv` contains the sample host percents and SRR accession IDs. Running `benchmarking.smk` will pull these SRR runs using prefetch+fasterq-dump to the `Pereira/` directory.

## Directory Structure

```
benchmarking/
├── benchmarking.smk          # Main Snakefile (workflow manager)
├── benchmark_host_read_removal_method.smk  # Legacy HISAT2 benchmarking
├── README.md
├── conda_envs/               # Conda environment YAML files
│   ├── hostile.yaml
│   ├── hostile_dev.yaml
│   ├── bbmap.yaml
│   ├── r_env.yaml
│   └── sra_tools.yaml
├── rules/                    # Modularized workflow rules
│   ├── 01_gen_refs.smk
│   ├── 02a_synthetic.smk
│   ├── 02b_pereira.smk
│   ├── 02c_semi.smk
│   └── 03_compare_all.smk
├── synthetic/                # Synthetic community data and configs
│   ├── sample_data.csv
│   ├── create_mock_community.py
│   └── *_HoMi_config.yaml    # HoMi configs for different indices
├── semi/                     # Semi-synthetic community data and configs
│   ├── sample_data.csv
│   └── *_HoMi_config.yaml
└── Pereira/                  # Mock community data (Pereira et al.)
    ├── Pereira_data.csv
    └── *_HoMi_config.yaml
```
