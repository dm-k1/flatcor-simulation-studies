# Running the studies elsewhere

`Rscript run.R` runs the studies on one machine, and saves every finished batch in
`project_*/batches/`. So it can run anywhere a run may stop (a laptop, a cluster, a cloud machine):
the same command goes on where it was, as long as the project folder survives and the code and
packages stay the same. To start from scratch, move or delete a study's folder in `batches/`.

## The container image

`cluster/Dockerfile` builds R 4.6.2, the packages of `renv.lock` and CmdStan
2.40.0. GitHub Actions ([`.github/workflows/image.yml`](../.github/workflows/image.yml))
builds it whenever the environment changes and publishes it as
`ghcr.io/dm-k1/flatcor-simulation-studies:env-<fingerprint>`. The fingerprint is a
hash of the three files the image is built from (the Dockerfile, its ignore
file and `renv.lock`); [`image_tag.sh`](image_tag.sh) prints it for the
checkout you are in, so every commit finds the image of its own environment,
whatever the branch. The checks (`check.yml`) wait for an image build still
running ([`ci/wait_for_image.sh`](../ci/wait_for_image.sh)) and then test in the
new image, so use an image only when the check of its commit
is green.

Older images, among them the one of the v2 run, are under this repository's
old name: `ghcr.io/dm-k1/flatcor-validation`.

To run every study in it, from the project folder:

```bash
docker run --rm -v "$PWD":/project "ghcr.io/dm-k1/flatcor-simulation-studies:$(cluster/image_tag.sh)"
```

Without the image, `renv::restore()` installs the same packages; CmdStan comes
from `cmdstanr::install_cmdstan()`.

## How long it takes

Not known yet for everything together. 1a took 0.3 core hours in full. From small runs, 1b should take
about 20 to 25 and 2b's Stan fits about 40. `run.R` stops at 2,500 core hours.

A run reports every ten minutes what it has spent and still expects. Until a task has been measured
for the first time, that covers only its first datasets, so read it as the least it will take. For an
estimate in advance, add `first_round_only = TRUE` to `run_plans()` in `run.R`: every task runs its
first datasets and is measured once, and the run then stops with what is still needed. Those datasets
are kept for the real run.

## On a cluster

The run uses one machine with many cores: a worker for every 4 cores (each fit runs Stan's 4 chains at
the same time). On a cluster that is one job on one node, submitted again until everything is done.
Several nodes would need crew's cluster controllers instead; not set up.

**1. The project, at the commit to run.** Clone it onto storage that survives
between jobs (your home or project space, not a node's local scratch):

```bash
git clone https://github.com/dm-k1/flatcor-simulation-studies.git
cd flatcor-simulation-studies
```

**2. The image, as an Apptainer file.** Clusters seldom allow Docker, but
Apptainer (formerly Singularity) runs the same image. Pull it once; the
`.sif` file is then fixed for the whole run:

```bash
apptainer pull flatcor-simulation-studies.sif "docker://ghcr.io/dm-k1/flatcor-simulation-studies:$(cluster/image_tag.sh)"
```

**3. A job script**, here for SLURM (`run_validation.sbatch`, next to the
project; adjust the partition, cores, memory and time to the cluster):

```bash
#!/bin/bash
#SBATCH --job-name=flatcor-simulation-studies
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=33
#SBATCH --mem=66G                  # 2 GB per core
#SBATCH --time=5-00:00:00
#SBATCH --output=cache/logs/slurm-%j.log

cd "$SLURM_SUBMIT_DIR"
apptainer exec --bind "$PWD":/project --pwd /project flatcor-simulation-studies.sif \
  Rscript run.R
```

```bash
mkdir -p cache/logs          # SLURM opens the log before the script runs
sbatch run_validation.sbatch
```

- **Cores.** `run.R` uses the job's allocation (`--cpus-per-task`), not all cores of the node
  (`parallelly::availableCores()`), and starts (cores - 1) / 4 workers, rounded down: one core is for
  the scheduler. So ask for 4 × workers + 1: 33 cores give 8 workers, 32 would give 7.
- **Memory.** Not measured for a full run; 2 GB per core is a safe start. After the first job,
  `sacct -j <job id> --format=MaxRSS,Elapsed` shows what it used.
- **Time.** The core hours divided by the cores, which is longer than most clusters allow for one job.
  When a job reaches its limit, submit the same script again. Use the same `.sif`, because other
  package versions make the run stop.
- **Afterwards.** The results are in `project_*/results/per_dataset/`. Copy `batches/` back too if you
  want the results tables or each fit's details.

## On AWS

[`aws/user-data.sh`](aws/user-data.sh) runs the studies on one EC2 spot instance (Amazon Linux 2023),
given to it as user data with seven values filled in: the S3 bucket, a name for the run, smoke test or
not, where to download the code from, which commit of it, the studies, and a safety cutoff in hours. A
value left unfilled stops it at once, saying which. It installs Docker, downloads the code at that
commit, runs `run.R` in the published image, copies the results, the progress and the logs to
`s3://<bucket>/<run name>/`, and shuts down. Launched with shutdown behaviour "terminate", the
instance then deletes itself.

AWS can take a spot instance back at any moment, its disk included. So a real run copies the finished
batches to S3 every 15 minutes, and a new instance with the same run name first copies them back and
goes on from there. An interruption costs at most 15 minutes of work.

[`aws/keep_running.sh`](aws/keep_running.sh), run in the background on your own computer, launches
that new instance. Every 2 minutes it checks the run's instance. When that is gone and the run's log in
S3 does not say that the run finished, it launches the fleet again (at most 12 times). When the log
says that `run.R` stopped on an error, it stops too and shows the end of the log, since a new instance
would stop on the same error.

The instance needs a role that may read and write the bucket. With 32 cores there are 7 workers.
