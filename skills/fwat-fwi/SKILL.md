---
name: fwat-fwi
description: Run, monitor, diagnose or resume FWAT-cube2sph inversion with run_fwi.sh, local stages or Slurm event arrays. Use for SEM dependencies, retries, kernel postprocessing, L-BFGS, gradient descent and Wolfe line searches.
---

# Run standard FWAT inversion

Use the [shared checks](../fwat-workflow/SKILL.md#check-inputs) in `fwi` mode and read [inversion stages and restart checks](references/inversion.md) before a launch or resume. For concurrent events within one allocation use [fwat-big-job](../fwat-big-job/SKILL.md).

## Prepare the installed run

- At iteration zero, if `optimize/MODEL_M00/` is absent, `run_fwi.sh` creates it and copies `initial_model/*`. An existing empty or incomplete directory suppresses this copy. Verify the expected model and all rank files.
- Local execution runs sequentially. The supplied `sbash_measure.sh` needs a shared-directory fix for local runs. Disabling scratch exposes the gradient deletion described in the reference. Enabling it with a valid local directory leaves `MYDIR` at the run root and the final recursive cleanup can delete the run. Resolve these paths before execution.
- For Slurm, verify dedicated scratch and job ID on the compute node, database staging, GPU settings and MPI resources. The default SEM array throttle is ten per type. Inspect the POST and WOLFE headers too. Ensure `sbatch`, `sacct`, `squeue` and `scancel` are available to the driver. Each SEM submission overwrites `DATA/Par_file` with the type's file. The final copy supplies POST settings.
- Inspect existing `LOG/monitor_state.json` (or `MONITOR_STATE`), `LOG/monitor.log` and scheduler records before starting. A nonlocal launch clears state at startup and after each successful pass. Avoid duplicate drivers or resetting records for live jobs.

## Execute and observe

For an authorized run, use `bash run_fwi.sh` without arguments from the installed directory. The supplied loop runs **four passes**. For a different budget, adjust the installed loop only within the requested scope. Keep the driver alive through the monitor waits.

The driver assembles `tmp.adj.<type>.sh` from `sbash_measure.sh` and `tmp.post.sh` or `tmp.wolfe.sh` from `sbash_post.sh`. On Slurm, each `sem_<type>_iter<iter>` array is a parent of `post_iter<iter>` or `wolfe_iter<iter>` via `afterok`. GRAD submits only POST. Local runs bypass registration and polling.

For status, inspect the saved records and scheduler separately. With an existing log directory use `fwat-utils monitor --cmd=show` to read the latest IDs and retries. Use `sacct -j "$JOB_ID" --format=JobID,State,ExitCode` to check task outcomes. An empty registry alone cannot prove completion.

- `fwat-utils monitor --cmd=wait` actively retries failed tasks or jobs and may rewire dependencies. The driver already runs it. For an interrupted driver, verify registered jobs, parent IDs, scripts and retry authorization before resuming the monitor. Do not start a second waiter.
- `MONITOR_MAX_RETRIES` and `MONITOR_POLL_SECS` default to 3 and 60. Exit 2 signals exhausted retries and 3 a cancellation abort. Investigate persistent UNKNOWN with scheduler accounting. `--cmd=reset` deletes tracking state without cancelling jobs.
- Trace local `LOG/ADJ.*`, `LOG/POST.*`, `LOG/WOLFE.*` or scheduled stdout, then `LOG/output_fwat1_log.*` for INIT or `LOG/output_fwat3_log.*` for LS and archived model logs. Verify the optimizer transition and on-disk artifacts after the final pass. Report accepted iterations separately from submitted or completed stages.
