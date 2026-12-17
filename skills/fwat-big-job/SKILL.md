---
name: fwat-big-job
description: Size, prepare, run or debug FWAT-cube2sph run_fwi_big_job.sh for concurrent events in a single local or Slurm allocation. Use for rank budgets, hostfile checkout, worker staging and event coverage.
---

# Run FWAT in one allocation

Apply [shared checks](../fwat-workflow/SKILL.md#check-inputs) in `big-job` mode and read [inversion stages and restart checks](../fwat-fwi/references/inversion.md). This launcher builds `tmp.fwi.sh` from `sbash_or_local_fwi.sh` and runs the optimizer loop inside one job. It has no array monitor or automatic event retries.

## Verify prerequisites and capacity

- Pre-stage `optimize/MODEL_M00/` for a fresh run or the required checkpoint for a resume. Supply a matching `DATA/Par_file` for POST in addition to the per-type files. This wrapper performs neither the initial model copy nor the per-type copy to the shared parameter file. Ensure `LOG/` exists before Slurm opens `LOG/FWI.log`.
- Use one consistent `NPROC` across types and the shared parameter file. The worker collects all source rows, then reads the **last** type's process count for all events. Compute concurrent events as `floor(total_ranks / NPROC)`. For example, 2 nodes × 64 ranks with NPROC 32 give four simultaneous events. Check that `NPROC_MEASURE` fits each worker's assigned slots and account for memory, GPUs and scratch.
- Slurm capacity comes from `SLURM_NNODES * SLURM_NTASKS_PER_NODE`. Check `scontrol`, `flock`, GNU `sed -i` and MPI hostfile support. Verify `all_slots.txt` matches the allocation, with a line per rank. Workers take and return ranks using `hostfile_<event>.txt`. Use distinct event IDs. Inspect the literal `mpirun` used for kernel combination, which omits the worker hostfile. PBS needs changes to rank calculation and submission arguments.

## Inspect worker staging before launch

The supplied shared-directory path can delete its own gradient, as described in the inversion reference. The scratch path also needs review. It copies `seismograms.h5` back **before** packing and does not stage `fwat_params/` for kernel conversion. Ensure the installed worker packs the file before copying it back, makes the parameters available and preserves the combined gradients. For node-local storage verify that every MPI rank can access its inputs and that kernel collection covers all nodes. Resolve any applicable issue before using this launcher.

## Launch and verify

For an authorized run use one matching command from the installed root. Supply positive integers. `MAX_ITER` is the count of optimizer passes including retries of LS.

| Platform | Invocation |
| --- | --- |
| Local | `bash run_fwi_big_job.sh "$NPROCS_TOTAL" "$MAX_ITER"` |
| Slurm | `bash run_fwi_big_job.sh "$NODES" "$NPROCS_PER_NODE" "$MAX_ITER"` |

Local execution blocks. For Slurm capture the submission ID, check `squeue`, `sacct` and `LOG/FWI.log`. Ensure the requested wall time covers all passes.

Inspect `LOG/output_fwat1_log.*` for INIT, `LOG/output_fwat2_log.*` for LS, `LOG/POST.*` and `LOG/WOLFE.*` plus archived logs. The background loop uses a bare `wait`, and the final type's log prefix can be reused across types. Verify event outputs against **every** source list even when the job exits successfully. Check for stranded hostfiles and slot loss on worker failure. Confirm the final model and optimizer state before resuming. Avoid overlapping a new allocation with an active one.
