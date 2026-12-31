# Running the studies elsewhere

`Rscript run.R` runs the studies on one machine, and saves every finished batch
in `project_*/batches/`. So it can run anywhere a run may stop (a laptop, a
cluster, a cloud machine): the same command goes on where it was, as long as the
project folder survives and the code and packages stay the same. To start from
scratch, move or delete a study's folder in `batches/`.

## The container image

`cluster/Dockerfile` builds R 4.6.2, the packages of `renv.lock` and CmdStan
2.40.0. GitHub Actions
([`.github/workflows/image.yml`](../.github/workflows/image.yml)) builds it
whenever the environment changes and publishes it as
`ghcr.io/dm-k1/flatcor-simulation-studies:env-<fingerprint>`. The fingerprint is
a hash of the three files the image is built from (the Dockerfile, its ignore
file and `renv.lock`); [`image_tag.sh`](image_tag.sh) prints it for the checkout
you are in, so every commit finds the image of its own environment, whatever the
branch. The checks (`ci.yaml`) wait for an image build still running
([`ci/wait_for_image.sh`](../ci/wait_for_image.sh)) and then test in the new
image, so use an image only when the check of its commit is green.

The images that made the results are there too. Their texts at those tags still
name them by the package's old name, `flatcor-validation`:

| Results | Image | Digest |
|---|---|---|
| tag `v1-results` | `v1-results` | `sha256:d11b706faf85cd57e958c43268cc962ce79b018e7639ef40af25c2091df8363d` |
| tag `v2-results` | `env-c4893495cf21` | `sha256:8ba2984a057c4fcbbd0f233d550b014f7485edfa3b67daff71ab957fadbc4fdd` |

To run every study in it, from the project folder:

```bash
docker run --rm -v "$PWD":/project "ghcr.io/dm-k1/flatcor-simulation-studies:$(cluster/image_tag.sh)"
```

Without the image, `renv::restore()` installs the same packages; CmdStan comes
from `cmdstanr::install_cmdstan()`.

## How long it takes

Not known yet for everything together. 1a took 0.3 core hours in full. From
small runs, 1b should take about 20 to 25 and 2b's Stan fits about 40. `run.R`
stops at 2,500 core hours.

A run reports every ten minutes what it has spent and still expects. Until a
task has been measured for the first time, that covers only its first datasets,
so read it as the least it will take. For an estimate in advance, run
`Rscript run.R estimate`: every task runs its first datasets and is measured
once, and the run then stops with what is still needed. Those datasets are kept
for the real run.

## On a cluster

The run uses one machine with many cores: a worker per core, and one core for
the scheduler (a fit runs Stan's 4 chains one after another; why: `run.R`). On a
cluster that is one job on one node, submitted again until everything is done.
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

- **Cores.** `run.R` uses the job's allocation (`--cpus-per-task`), not all
  cores of the node (`parallelly::availableCores()`), and starts a worker for
  each core but one: that one is for the scheduler. So 33 cores give 32 workers.
- **Memory and disk.** The largest fit takes 1.4 GB of memory, and up to 0.4 GB
  in the temporary folder until it is done. So 2 GB of memory per core is
  enough, and 0.5 GB of disk. After the first job,
  `sacct -j <job id> --format=MaxRSS,Elapsed` shows what it used.
- **Time.** The core hours divided by the cores, which is longer than most
  clusters allow for one job. When a job reaches its limit, submit the same
  script again. Use the same `.sif`, because other package versions make the run
  stop.
- **Afterwards.** The results are in `project_*/results/per_dataset/`. Copy
  `batches/` back too if you want the results tables or each fit's details.

## On AWS

One run is one EC2 spot machine, which deletes itself when it is done. These
files in [`aws/`](aws/) are for that:

| File | What it does |
|---|---|
| [`settings.example`](aws/settings.example) | The settings of one run. Copy it to somewhere outside the repository and fill it in |
| [`launch.sh`](aws/launch.sh) | Starts the machine, and prints its id. **From then on it costs money** |
| [`user-data.sh`](aws/user-data.sh) | What the machine does: it installs Docker, downloads the code at the commit you gave, runs it in the published image, copies the results, the progress and the logs to `s3://<bucket>/<run name>/`, and shuts down |
| [`keep_running.sh`](aws/keep_running.sh) | Runs on your own computer, and starts a new machine when AWS took the old one back |
| [`look_at_run.sh`](aws/look_at_run.sh) | Shows what a run is doing, or how it ended. It only looks |

```bash
aws login
cluster/aws/launch.sh my-run.settings check    # is it allowed? starts nothing
cluster/aws/launch.sh my-run.settings
```

The machine needs a role that may read and write the bucket. With 32 cores there
are 31 workers. `MAX_HOURS` is the safety cutoff: the run then stops, saves what
there is, and the machine is gone.

**When AWS takes the machine back.** It can do that at any moment, the disk
included. So a real run copies the finished batches to S3 every minute, and all
the time once AWS warns that it takes the machine back, 2 minutes ahead. A new
machine with the same run name first copies them back and goes on from there. It
also takes over the compiled models, if its processor is the same. Never have
two machines with the same run name.

[`aws/keep_running.sh`](aws/keep_running.sh), run in the background on your own
computer, starts that new machine for you, at most 12 times. Every 2 minutes it
looks if the machine is still there. When it is gone, the end of the run's log
in S3 says why. If the run finished, stopped on an error or reached `MAX_HOURS`,
no new machine is started, and you see the end of the log.

```bash
caffeinate -i cluster/aws/keep_running.sh my-run.settings i-0123456789abcdef0
```

**To follow a run,** use [`aws/look_at_run.sh`](aws/look_at_run.sh). With
`watch` it shows SimScheduler's dashboard until the run is over, with a line
above it about the machine: how busy it is, and if AWS took it back. Without
`watch` it looks once. It needs R on your own computer, with SimScheduler 0.3.0
or newer; the machine copies what it shows to S3 every few seconds.

```bash
cluster/aws/look_at_run.sh my-run.settings watch
```
