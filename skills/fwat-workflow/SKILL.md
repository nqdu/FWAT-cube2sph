---
name: fwat-workflow
description: Prepare, inspect, and coordinate an end-to-end FWAT-cube2sph run from installation and SPECFEM inputs through optional synthetic observations, inversion and restart checks. Use for project setup, preflight or choosing a launcher.
---

# Prepare an FWAT run

Distinguish the source checkout from the installed run directory. Compare installed scripts with the checkout when diagnosing a mismatch. Paths below are relative to the run directory unless stated otherwise. For planning or troubleshooting, inspect files without sourcing shell code or launching jobs.

## Choose the path

1. Identify the target directory, observation source, starting model, platform and requested stopping point. Inspect existing state before changing files. One run directory has one mutable optimizer, shared temporary scripts and one set of logs.
2. **`run_forward.sh` replaces observations in `fwat_data/` with synthetics.** Skip it for inversion of existing observations. The inversion workers already perform their own forward solves. Only follow [fwat-forward](../fwat-forward/SKILL.md) when generating synthetic observations. Keep the synthetic truth database separate from the inversion starting model.
3. Choose **one** inversion launcher. Use [fwat-fwi](../fwat-fwi/SKILL.md) for sequential local execution or monitored Slurm arrays. Use [fwat-big-job](../fwat-big-job/SKILL.md) for concurrent events inside one allocation. Both use the [same optimizer](../fwat-fwi/references/inversion.md).
4. Follow the chosen skill through verification. Run or submit only within the requested scope. Report the run root, mode, model, configuration issues, actual job IDs if any, verified outputs and next stage.

## Set up a new directory

From the checkout, use the intended Python environment (Python 3.9+ with MPI) and an absolute, **new** target path. Both `./INSTALL` and `fwat-utils install` remove an existing target recursively. For an existing run, inspect and reconcile individual files instead. Avoid whitespace in paths because the launchers expand many variables unquoted.

```bash
test -n "$RUN" && test ! -e "$RUN" && test ! -L "$RUN" && ./INSTALL "$RUN"
```

The installer runs `pip install -e .`, copies scripts, parameters and plots, and appends constants such as `FWAT_SRC_REC` and `LBFGS_FILE` to `utils.sh`. Run the installed launchers from that directory. Raw `scripts/utils.sh` lacks those assignments. Preserve existing YAML and model history on resume.

## Check inputs

Use the bundled [checker](scripts/check_run.py) with PyYAML. From the checkout, run the relevant command with `RUN` set to the installed directory.

```bash
python skills/fwat-workflow/scripts/check_run.py "$RUN" forward
python skills/fwat-workflow/scripts/check_run.py "$RUN" fwi
python skills/fwat-workflow/scripts/check_run.py "$RUN" big-job
```

It inspects file presence, event rows, selected YAML constraints and stage inputs. Exit 1 indicates issues, 2 an inspection or argument error. Review warnings even on exit 0. Verify contents, resources and worker behavior separately.

- Inspect `config.env` before sourcing it. Replace site-specific modules, preload, MPI launcher, `SEM_PATH`, `PLATFORM`, `NPROC_MEASURE` and scratch settings for the target. Verify `fwat-main`, `fwat-utils`, `fwat-model`, MPI, `bc` and `$SEM_PATH/bin/xspecfem3D` on execution nodes. Inversion also uses `xsmooth_sem_sph_pde`, `xgenerate_databases`, literal `mpirun` and GNU `mv -t`.
- Adapt the relevant `SHELL_HEADER_*` functions in the installed launchers for account, partition, mail, wall time, tasks and GPUs. The supplied Slurm headers contain personal settings. PBS branches are incomplete. Array workers reject PBS and the big job computes capacity with Slurm variables.
- Match `simulation.types` to `weights` in order. Use `gradient` or `misfit` for multi-type `norm_type`. For forward and standard FWI give `NJOBS_PER_JOBARRAY` one positive events-per-task count per type, even locally where the wrapper does array arithmetic first. Array size is the ceiling of event count divided by this value.
- Check `measure.<type>`, bands, components, channel codes, thresholds and observations together. Match `optimize.MODEL_TYPE`, `KERNEL_SET`, `MASK_VARS`, `SMOOTHING`, `MAX_PER`, method and preconditioning to the model. `prepare` rejects `DUMP_WAVEFIELDS=true` with `PRECOND_TYPE=default`.
- Supply mesh-generation `OUTPUT_FILES/`, `DATA/meshfem3D_files/Mesh_Par_file` and `DATA/Par_file.<type>` with matching mesh partitions, `NPROC`, `NSTEP` and `GPU_MODE`. Keep parameter keys at column one with a space before `=`. Check the model files for every rank. The postprocessor modifies shared parameter files and truncates `DATA/FORCESOLUTION`.
- Under `src_rec/` use `sources.dat.<type>` with one event per line, no headers or blanks. The documented columns are `NAME evla evlo evdp evbur`. Use distinct event and expanded solver names across concurrent work. Provide `rot_<event>` covering all stations.

| Type | Event inputs |
| --- | --- |
| tele, sks, rf | Supply `STATIONS_<event>`, `STATIONS_<event>_globe`, a matching event and time in `src_rec/injection_time`, and `DATA/axisem/<event>/`. Check the event phase prefix. Tele L2 forward also reads `src_rec/stf_<component>.sac.<event>`. |
| noise | For every `CC_COMPS` pair supply both `STATIONS_<event>_<pair>` and its `_globe` counterpart. Provide `FORCESOLUTION_<event>_Z` for a Z source and both E and N force files for R or T sources. Match per-band QC arrays to `FILTER_BANDS`. |

For station and force conversions consult `docs/_sources/markdown/fwat.md.txt` in the checkout. Resolve conflicts using `src/fwat/submit.py` and `src/fwat/measure/*_preproc.py`. In particular the RF template lacks `COMPS`, spells `MINERR` as `MINDERR` and supplies numeric 2 where RF checks string `'2'`. Verify scalar Gaussian widths and RF band naming across measurement and misfit aggregation before using RF.

After reviewing the installed environment, run the built-in checks from the run directory.

```bash
bash -ec 'source config.env; source utils.sh; SANITY_CHECK'
fwat-utils getparam simulation/types
fwat-utils getparam iter fwat_params/lbfgs.yaml
fwat-utils getparam flag fwat_params/lbfgs.yaml
```

The subshell does not retain modules in the parent. Use the activated FWAT environment for the CLI commands. `SANITY_CHECK` covers platform, solver directory, CLI availability and selected type/weight checks. It does not establish launch readiness.
