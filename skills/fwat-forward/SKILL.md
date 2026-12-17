---
name: fwat-forward
description: Prepare, run or troubleshoot FWAT-cube2sph run_forward.sh for synthetic observations from noise, tele, SKS or receiver function simulations. Use for forward-only SPECFEM runs and checking packed seismograms and SAC outputs.
---

# Generate synthetic observations

**`run_forward.sh` overwrites observations in `fwat_data/` with synthetics.** The worker calls `fwat-main measure TYPE ITER EVENT 1`, which writes directly to the observation filenames. A partial run can leave a mix of original and synthetic traces.

Apply the [shared setup and input checks](../fwat-workflow/SKILL.md#check-inputs) in `forward` mode from the installed run root. Inspect the destination paths and symlinks. Run in place only when replacing the observations is intended. To preserve them while generating synthetics, use a separate run with its own `fwat_data/`. For inversion of existing observations, skip this launcher entirely.

## Verify the model and scratch paths

- `fwat_params/lbfgs.yaml` supplies the iteration for the `M%02d` label. Option 1 in `src/fwat/submit.py` links the root `DATABASES_MPI/` as the model, regardless of that label.
- Set `USE_IO_TMPDIR=0` for local forward runs. With a valid scratch directory and local mode, `sbash_forward.sh` leaves `MYDIR` at the run root and its final cleanup can remove the entire run.
- On Slurm, verify that scratch resolves to a dedicated disposable directory under `IO_TMPDIR` with a valid job ID. With `MOVE_DATABASE=1` the worker substitutes `optimize/MODEL_Mxx` for the forward database. Disable that substitution when the root database is the intended truth and ensure linked files are accessible on compute nodes. Check AxiSEM files after staging.

## Launch and verify

For an authorized forward run, execute `bash run_forward.sh` with no arguments. It overwrites `DATA/Par_file` for each type and builds `tmp.fwd.<type>.sh` from `sbash_forward.sh`. Local mode runs all events sequentially per type. Slurm submits one array per type with a default concurrency limit of five per array. Record each returned ID and check array tasks via `squeue` and `sacct`. The wrapper returns after submission and has no FWAT monitor.

Trace a missing output by following one source row through the worker.

1. `fwat-main prepare forward TYPE ITER EVENT 1` writes the work IDs into transient `LOG/.TYPE-ITER-EVENT-1`. The worker consumes and removes it. For noise, a single source can expand into several solver directories.
2. For each work ID, MPI runs `xspecfem3D` with the type's `NPROC`. Inside `solver/Mxx/<work-id>/`, `fwat-main pack` merges `OUTPUT_FILES/all_seismograms.*` into `OUTPUT_FILES/seismograms.h5`. Check that the packed file is readable and has station data. The worker removes the raw parts.
3. Once per original event, MPI runs `fwat-main measure TYPE ITER EVENT 1` with `NPROC_MEASURE`. Verify station coverage, SAC headers, time alignment and finite samples in `fwat_data/<event>/` for tele, SKS and RF (`*.rf.sac` for RF). Noise uses `fwat_data/<event>_<source-component>/`, for example `_T` for TT even though the solver used E and N.
4. Check event completions in `LOG/output_fwat0_log.Mxx.<type>.job<task>.txt`, local `LOG/FWD.<type>.0.txt` or Slurm `LOG/FWD.<type>-*_set*.txt`. Compare against the full source list. Normal cleanup removes temporary databases and wavefields. Avoid a third argument to `fwat-utils clean` since even the string `False` triggers deep cleanup.

For a synthetic inversion, use the verified observations with the requested starting model and matching station metadata. Keep the forward truth separate. Report missing events or channels before advancing.
