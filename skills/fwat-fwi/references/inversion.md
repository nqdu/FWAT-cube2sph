# Inversion stages and restart checks

Use this for both inversion launchers. Run the checks in the installed run root. Use the installed worker versions to confirm whether the hazards below still apply.

## Before any inversion

Start from the intended observations. Skip `run_forward.sh` when using existing data because it overwrites them with synthetics. Both inversion drivers generate their own solver seismograms using options 3 and 2.

Read `fwat_params/lbfgs.yaml` for `iter`, `iter_start`, `flag`, `iter_ls`, `alpha`, `alpha_L` and `alpha_R`. A fresh run starts at 0, INIT, with `alpha=-1`. The label for iteration 3 is M03. An iteration number alone cannot identify the next operation.

Check station and channel completeness in `fwat_data/<event>/` or `fwat_data/<event>_<source-component>/` for noise. Compare SAC codes and timing with the configured measurement, including direct-arrival time zero for tele. SKS SI can read `si_obs.txt`. Preserve existing `misfits/excluded_*_from_iter*.txt` and reference weights with their matching iteration history.

**Inspect the actual worker before launching.** In both supplied workers the gradient copy-back first removes the destination. When `MYDIR` and `curr_dir` resolve to the same place, this deletes the source too. This includes fallback when scratch is unavailable. In a shared-directory adaptation, keep the combined `GRADIENT` in place and skip destination removal, copy and scratch deletion. With scratch, ensure it is distinct, disposable, available to the required ranks and contains `fwat_params/` for `fwat-model combine_kl`. Check launcher-specific details as well.

## Select the stage

| Flag | Required state | Work in one pass |
| --- | --- | --- |
| INIT | Current `optimize/MODEL_Mxx` including model, mesh, `*Database`, `*adepml*` and `*undeformed_xyz.bin` files | Run events with option 3 on Mxx, then POST. |
| GRAD | Accepted model and `optimize/SUM_KERNELS_Mxx/` including gradients and Hessian, prior L-BFGS history, valid `DATA/Par_file` | POST reuses stored kernels and computes the next direction and trial. |
| LS | Current model, misfits, gradients and direction, plus complete `optimize/MODEL_Mxx.ls/` with regenerated databases | Run events with option 2 on Mxx.ls, then WOLFE. |

Investigate any other flag before proceeding. The shell routes every other value to WOLFE while event workers switch to trial paths only for LS. The loop budget counts passes. Neither the YAML iteration limits nor the number of passes guarantees a particular accepted model.

## Follow the output chain

1. **Events** use `fwat-main prepare forward TYPE ITER EVENT OPT`, then MPI `xspecfem3D` and `fwat-main pack` for every returned work ID. MPI `fwat-main measure TYPE ITER EVENT OPT` uses the original event once. Check packed `OUTPUT_FILES/seismograms.h5`, per-band `misfits/<label>/*_window_chi` and adjoint sources. Check `output_solver.fwd.txt` and `output_solver.adj.txt` under each solver event's `OUTPUT_FILES/`.
2. **Adjoint** runs even for LS. `fwat-main prepare adjoint` switches solver settings. MPI repeats the solver and `fwat-model combine_kl` produces `solver/<label>/<work-id>/GRADIENT/*.h5` including `hess_kernel.h5`. Check expected rank datasets and finite values before aggregation. For noise verify every expanded work ID.
3. **POST** uses `sbash_post.sh post`. INIT runs `fwat-main sum_kernel`, smooths with `xsmooth_sem_sph_pde` and packs HDF5 with `fwat-main bin2h5`. Check `optimize/SUM_KERNELS_Mxx/` and the directions named by `fwat-model name direc`. Both INIT and GRAD use `fwat-main direc`, `fwat-main update` and `xgenerate_databases`. L-BFGS leaves LS and a trial model. GD promotes the new model directly, advances `iter` and `iter_start`, resets `alpha` and returns to INIT.
4. **WOLFE** uses `sbash_post.sh wolfe`. Compare `fwat-main misfit Mxx TYPE` and `fwat-main misfit Mxx.ls TYPE` for each type, checking both total and sample count. Missing files can be skipped silently. A single-event list can yield a scalar in `cal_misfit.py` and fail at `len(evts)`. Multi-type WOLFE reads `optimize/weights.txt` in type order, even if adaptive weighting was disabled. Verify this file exists and matches the kernel weights. The worker sums and smooths trial kernels before calling `fwat-main linesearch`.
5. **Acceptance** increments `iter`, resets `iter_ls`, sets GRAD, appends to `misfit.log` and promotes trial model, summed kernels, solver and misfit directories to the new label. The script replaces existing next-label destinations, archives logs and removes per-event SEM and GRADIENT directories. **Rejection** keeps LS and the current iteration, increments `iter_ls`, adjusts the step and rebuilds the trial database. Check for repeated unchanged trials before extending the run.

## Resume

Compare state against `LOG/output_fwat2_post_log_Mxx.txt`, `LOG/output_fwat4_log_Mxx.txt`, POST and WOLFE stdout and archived `LOG/Mxx/`. The optimizer writes YAML before the shell finishes database generation or promotion. If interrupted, identify the last complete stage and preserve the partial evidence. Reconcile missing directories with the matching checkpoint before relaunching. Avoid rerunning a completed promotion or resetting the YAML from `.org` on an active inversion. Report the last verified model, trial status, counts, first failed event or stage, and what remains.
