"""Inspect FWAT inputs without sourcing config.env, changing files or launching MPI."""
import argparse
import math
from pathlib import Path
import sys

import yaml


def inspect(root, mode):
    errors = []

    def require(path, pattern=None):
        target = root / path
        if pattern is None:
            if not target.is_file() or not target.stat().st_size:
                errors.append(f"Missing or empty file {path}")
        elif not any(p.is_file() for p in target.glob(pattern)):
            errors.append(f"No files matching {path}/{pattern}")

    def read_yaml(name):
        with (root / "fwat_params" / name).open() as stream:
            return yaml.safe_load(stream)

    forward = mode == "forward"
    big = mode == "big-job"
    if forward:
        print("WARNING  run_forward.sh overwrites matching observations in fwat_data/ with synthetics.")
    launcher, worker = {
        "forward": ("run_forward.sh", "sbash_forward.sh"),
        "fwi": ("run_fwi.sh", "sbash_measure.sh"),
        "big-job": ("run_fwi_big_job.sh", "sbash_or_local_fwi.sh"),
    }[mode]
    for path in (launcher, worker, "config.env", "utils.sh", "DATA/meshfem3D_files/Mesh_Par_file"):
        require(path)
    if not (root / "OUTPUT_FILES").is_dir():
        errors.append("Missing OUTPUT_FILES directory")
    if (root / "utils.sh").is_file() and "FWAT_SRC_REC=" not in (root / "utils.sh").read_text():
        print("Review utils.sh for missing installer constants")

    cfg = read_yaml("fwat.yaml")
    state = read_yaml("lbfgs.yaml")
    sim = cfg["simulation"]
    types = sim["types"]
    if not isinstance(types, list) or not types or not isinstance(sim["weights"], list) or len(types) != len(sim["weights"]):
        raise ValueError("Expected a nonempty simulation/types list with one weight per type")
    if len(types) > 1 and sim["norm_type"] not in ("misfit", "gradient"):
        errors.append("Invalid simulation/norm_type")
    if sim["DUMP_WAVEFIELDS"] and cfg["optimize"]["PRECOND_TYPE"] == "default":
        errors.append("prepare rejects DUMP_WAVEFIELDS with default preconditioning")

    iteration, flag = state["iter"], state["flag"]
    model = f"M{iteration:02d}"
    print(f"{mode}  model={model}  flag={flag}  iter_ls={state.get('iter_ls')}  alpha={state.get('alpha')}")
    if forward:
        require("DATABASES_MPI", "*")
    else:
        require("sbash_post.sh")
        if big or flag == "GRAD":
            require("DATA/Par_file")
        if flag not in ("INIT", "GRAD", "LS"):
            errors.append(f"Unrecognized inversion state {flag}")
        current = f"optimize/MODEL_{model}"
        if not big and iteration == 0 and not (root / current).exists():
            current = "initial_model"
        require(current, "*")
        if flag in ("GRAD", "LS"):
            require(f"optimize/SUM_KERNELS_{model}", "*.h5")
        if flag == "LS":
            require(f"optimize/MODEL_{model}.ls", "*")
            require(f"misfits/{model}", "*_window_chi")
            if len(types) > 1:
                require("optimize/weights.txt")

    src = root / "src_rec"
    injection = src / "injection_time"
    times = set()
    if injection.is_file():
        times = {row[0] for row in map(str.split, injection.read_text().splitlines()) if len(row) >= 2}
    seen = set()
    ranks = set()
    for kind in types:
        if kind not in ("noise", "tele", "sks", "rf"):
            errors.append(f"Unknown type {kind}")
            continue
        measure = cfg["measure"][kind]
        if kind == "rf":
            for key in ("COMPS", "MINERR"):
                if key not in measure:
                    errors.append(f"RF preprocessing reads measure/rf/{key}")
            if measure["ADJSRC_TYPE"] != "2":
                errors.append("RF preprocessing expects ADJSRC_TYPE as the string '2'")
        par = Path(f"DATA/Par_file.{kind}")
        require(par)
        if (root / par).is_file():
            counts = [line.split("=", 1)[1].strip() for line in (root / par).read_text().splitlines()
                      if line.startswith("NPROC ") and "=" in line]
            if len(counts) != 1 or not counts[0].isdigit() or int(counts[0]) < 1:
                errors.append(f"Check NPROC in {par} for shell parsing")
            else:
                ranks.add(int(counts[0]))
                print(f"{kind}  NPROC={counts[0]}")
        source = Path(f"src_rec/sources.dat.{kind}")
        require(source)
        if not (root / source).is_file():
            continue
        lines = (root / source).read_text().splitlines()
        print(f"{kind}  events={len(lines)}")
        if len(lines) == 1 and not forward:
            print("Review single-event misfit aggregation in cal_misfit.py before Wolfe")
        for number, line in enumerate(lines, 1):
            fields = line.split()
            try:
                event, lat, lon, depth = fields[:4]
                if event.startswith("#") or not all(math.isfinite(float(x)) for x in (lat, lon, depth)):
                    raise ValueError
            except ValueError:
                errors.append(f"Invalid event row {source} line {number}")
                continue
            if event in seen:
                errors.append(f"Repeated event ID {event} shares work paths")
            seen.add(event)
            require(f"src_rec/rot_{event}")
            if kind == "noise":
                components = measure["CC_COMPS"]
                if not components or any(len(pair) != 2 or set(pair) - set("ZRT") for pair in components):
                    raise ValueError("Expected CC_COMPS pairs using Z, R or T")
                channels = {pair[0] for pair in components}
                for pair in components:
                    for suffix in ("", "_globe"):
                        require(f"src_rec/STATIONS_{event}_{pair}{suffix}")
                forces = channels - {"R", "T"}
                if channels & {"R", "T"}:
                    forces.update(("E", "N"))
                for ch in sorted(forces):
                    require(f"src_rec/FORCESOLUTION_{event}_{ch}")
                data = [f"{event}_{ch}" for ch in sorted(channels)]
            else:
                if forward and kind == "tele" and str(measure["ADJSRC_TYPE"]) in ("2", "l2"):
                    for ch in measure["COMPS"]:
                        require(f"src_rec/stf_{ch}.sac.{event}")
                for suffix in ("", "_globe"):
                    require(f"src_rec/STATIONS_{event}{suffix}")
                require(f"DATA/axisem/{event}", "*")
                if event not in times:
                    errors.append(f"No src_rec/injection_time entry for {event}")
                data = [event]
            for name in data:
                path = Path("fwat_data") / name
                if forward:
                    destination = root / path
                    if destination.exists() or destination.is_symlink():
                        print(f"Existing observation destination  {path} -> {destination.resolve()}")
                elif kind == "sks" and measure["ADJSRC_TYPE"] == "SI" and (root / path / "si_obs.txt").is_file():
                    require(path / "si_obs.txt")
                else:
                    require(path, "*.rf.sac" if kind == "rf" else "*.sac")
    if not forward and len(ranks) > 1:
        errors.append("Check mixed NPROC values against the shared model and postprocessing")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("mode", choices=("forward", "fwi", "big-job"))
    args = parser.parse_args()
    try:
        issues = inspect(args.run_directory, args.mode)
    except (OSError, yaml.YAMLError, KeyError, TypeError, ValueError, IndexError, AttributeError) as exc:
        print(f"Cannot inspect run inputs ({type(exc).__name__}) {exc}", file=sys.stderr)
        return 2
    for issue in issues:
        print(f"ERROR  {issue}", file=sys.stderr)
    print(f"Static input issues={len(issues)}. Check environment, scratch and worker logic separately.")
    return int(bool(issues))


if __name__ == "__main__":
    sys.exit(main())
