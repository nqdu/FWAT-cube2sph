# FWAT skills for Codex

Use the four [FWAT skills](https://github.com/nqdu/FWAT-cube2sph/tree/devel/skills)
to check an installed run, choose a launcher or investigate an interrupted inversion.
Start with `$fwat-workflow` and give Codex the path to the run directory containing
`config.env`, `fwat_params/` and the installed shell scripts.

```{warning}
`run_forward.sh` overwrites observations in `fwat_data/` with synthetics for the events and channels it processes.
If you already have observations, skip this step. Both inversion launchers run their own forward solves.
For a synthetic experiment, use a separate run directory with its own observation files.
```

## Choose a skill

| Task | Skill | Launcher |
| --- | --- | --- |
| Check inputs and choose a workflow | `$fwat-workflow` | Start here |
| Generate synthetic observations | `$fwat-forward` | `run_forward.sh` |
| Run locally or monitor Slurm arrays | `$fwat-fwi` | `run_fwi.sh` |
| Run parallel events in one allocation | `$fwat-big-job` | `run_fwi_big_job.sh` |

## Install the skills

The skills are separate from the [FWAT installation](install.md). Run the
following Bash commands from the root of a `devel` checkout. They link all four
skills into your user directory and skip existing entries.

```bash
mkdir -p "$HOME/.agents/skills"
for name in fwat-workflow fwat-forward fwat-fwi fwat-big-job; do
    target="$HOME/.agents/skills/$name"
    if [ -f "$PWD/skills/$name/SKILL.md" ] && [ ! -e "$target" ] && [ ! -L "$target" ]; then
        ln -s "$PWD/skills/$name" "$target"
    fi
done
```

Keep the checkout in place. In Codex CLI, type `/skills` to verify the four names
or type `$` to select a skill. If they are missing, check the links and restart
Codex. See [OpenAI's skill discovery guide](https://learn.chatgpt.com/docs/build-skills#where-codex-loads-local-skills)
for other installation locations.

## Check inputs without submitting jobs

For a run with existing observations, try this prompt in Codex.

> Use `$fwat-workflow` to inspect /scratch/project/run01 for Slurm inversion.
> Keep my observed data intact. Report missing inputs and explain which launcher
> fits this setup. Do not change files or submit jobs.

You can also run the read-only checker directly from the source checkout.
Use Python with PyYAML installed and set `RUN` to the installed run directory.

```bash
RUN=/scratch/project/run01
python skills/fwat-workflow/scripts/check_run.py "$RUN" fwi
```

Use `fwi` for standard inversion, `big-job` for one allocation or `forward` to
inspect the synthetic observation destinations. In `forward` mode the checker
prints existing destination directories and resolves symlinks. It never runs
the launcher.

Exit code 0 means the static checks passed. Review any warnings, including
observation overwrites. Exit code 1 means the checker found input issues.
Exit code 2 means it could not complete the inspection or parse the arguments.
Check MPI availability, scratch paths, scheduler settings and file contents
separately. The checker does not source `config.env`.

Before launching, check how the installed workers handle scratch storage.
In particular, if `MYDIR` and `curr_dir` point to the same directory, the
inversion workers on `devel` can delete the gradients they are about to copy.
The inversion skills describe how to check this before running a job.

## Plan a run or investigate a restart

Replace the example paths and resource counts with your own.

**Synthetic observations**

> Use `$fwat-forward` to check /scratch/project/checkerboard. Identify the
> database used for the forward solve and list the observation destinations.
> Stop before writing any files.

**One allocation**

> Use `$fwat-big-job` to plan /scratch/project/run01 on two Slurm nodes with
> 64 ranks each. Check the per-event NPROC, measurement ranks and scratch
> staging. Show the command without submitting it.

**Interrupted inversion**

> Use `$fwat-fwi` to inspect /scratch/project/run01. Compare the optimizer flag
> with the model directories, logs and active jobs. Identify the last completed
> stage and the next safe action. Do not reset the monitor or restart jobs.

For L-BFGS, `INIT` starts event calculations on the current model, `GRAD` reuses
accepted kernels for postprocessing, and `LS` evaluates a trial model. For
example, if `iter` is 3 and the flag is `LS`, check `optimize/MODEL_M03.ls/`
alongside `optimize/MODEL_M03/`. A rejected step can repeat `LS` without
advancing the model. Count accepted models separately from launcher passes.

For the underlying parameters and data layout, see the
[Full Waveform Inversion Tutorial](fwat.md) and the [checkerboard example](example.md).
