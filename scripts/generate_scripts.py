import argparse
import random
import shutil
import subprocess
import sys
from pathlib import Path

from generate_aux import KINDS
TIME_BIN = "/usr/bin/time"
TIMEOUT_BIN = "/usr/bin/timeout"
CPUS = 4
QUANTISATIONS = ("1e3", "1e4", "1e5", "1e6")
DEFAULT_IBOUNDS = (16, 18, 20)


def _kind_suffix(kind):
    return f"_mmap_{kind}" if kind else ""


def _write_slurm_array(path, job_name, log_dir, prefix, params, command, memory):
    n = len(params["N"])
    lines = [
        "#!/bin/bash",
        f"#SBATCH --job-name={job_name}",
        f"#SBATCH --cpus-per-task={CPUS}",
        f"#SBATCH --mem={memory}G",
        f"#SBATCH --array=0-{n - 1}",
        "#SBATCH --output=/dev/null",
        "#SBATCH --error=/dev/null",
        "",
        f'mkdir -p "{log_dir}"',
        "",
    ]
    for key, values in params.items():
        if len(values) > 0:
            lines.append(f"{key}=(" + " ".join(f'"{v}"' for v in values) + ")")
    lines += [
        "",
        "T=$SLURM_ARRAY_TASK_ID",
        f'exec > "{log_dir}/{prefix}-${{N[$T]}}.out" 2> "{log_dir}/{prefix}-${{N[$T]}}.err"',
        "",
        "free -h | awk '/^Mem:/ {print $7}'",
        command,
        "",
    ]
    path.write_text("\n".join(lines))


def write_fabe_slurm(path, instance, map_files, args):
    params = {"N": [], "M": [], "O": [], "Q": []}
    if args.wcsp_dir:
        params["N"].append(instance.stem)
        params["O"].append(f"{instance.stem}.vo")
    else:
        for quantisation in QUANTISATIONS:
            for kind, map_file in map_files.items():
                params["N"].append(f"{instance.stem}_q{quantisation}{_kind_suffix(kind)}")
                params["M"].append(f"{map_file.stem}.map")
                params["O"].append(f"{map_file.stem}.vo")
                params["Q"].append(quantisation)

    map_arg = "" if args.wcsp_dir else f"-m {args.aux_dir}/${{M[$T]}} "
    q_arg = "" if args.wcsp_dir else "-q ${Q[$T]} "
    command = (
        f"{TIME_BIN} -v {TIMEOUT_BIN} {args.timeout}s {args.fabe} -f {instance} "
        f"{map_arg}-o {args.aux_dir}/${{O[$T]}} "
        f"{q_arg}-J {args.log_dir}/fabe-${{N[$T]}}.json"
    )
    _write_slurm_array(path, f"fabe-{instance.stem}", args.log_dir, "fabe", params, command, args.memory)


def write_aolib_slurm(path, instance, map_files, args):
    params = {"N": [], "M": [], "O": [], "I": []}
    for i in args.i_bounds:
        if args.wcsp_dir:
            params["N"].append(f"{instance.stem}_i{i}")
            params["O"].append(f"{instance.stem}.vo")
            params["I"].append(str(i))
        else:
            for kind, map_file in map_files.items():
                params["N"].append(f"{instance.stem}_i{i}{_kind_suffix(kind)}")
                params["M"].append(f"{map_file.stem}.map")
                params["O"].append(f"{map_file.stem}.vo")
                params["I"].append(str(i))

    map_arg = "" if args.wcsp_dir else f"-m {args.aux_dir}/${{M[$T]}} "
    command = (
        f"{TIME_BIN} -v {TIMEOUT_BIN} {args.timeout}s {args.aolib} -f {instance} "
        f"{map_arg}-a rbfaoo -C 10g -i ${{I[$T]}} "
        f"-E {args.aux_dir}/${{O[$T]}}"
    )
    _write_slurm_array(path, f"aolib-{instance.stem}", args.log_dir, "aolib", params, command, args.memory)


def _toulbar2_name(instance, args):
    return f"{instance.stem}_mmap_map" if args.uai_dir else instance.stem


def write_toulbar2_slurm(path, instance, args):
    params = {"N": [_toulbar2_name(instance, args)]}
    command = f"{TIME_BIN} -v {args.toulbar2} {instance} -timer={args.timeout}"
    _write_slurm_array(path, f"toulbar2-{instance.stem}", args.log_dir, "toulbar2", params, command, args.memory)


def write_cplex_slurm(path, instance, args):
    params = {"N": [instance.stem]}
    command = f"{TIME_BIN} -v {args.cplex} {instance.with_suffix('.lp')} {args.timeout}"
    _write_slurm_array(path, f"cplex-{instance.stem}", args.log_dir, "cplex", params, command, args.memory)


def _write_condor_script(path, lines, memory):
    header = [
        "universe = vanilla",
        "stream_output = True",
        "stream_error = True",
        f"request_Cpus = {CPUS}",
        f"request_Memory = {memory}GB",
        f"executable = {TIME_BIN}",
    ]
    path.write_text("\n".join(header + lines))


def write_fabe_condor(path, instance, map_files, args):
    map_arg = "" if args.wcsp_dir else "-m $(M) "
    q_arg = "" if args.wcsp_dir else "-q $(Q) "
    lines = [
        f"batch_name = fabe-{instance.stem}",
        f'arguments = "-v {TIMEOUT_BIN} {args.timeout}s {args.fabe} -f {instance} {map_arg}-o {args.aux_dir}/$(O) {q_arg}-J {args.log_dir}/fabe-$(N).json"',
        f'log = "{args.log_dir}/fabe-$(N).log"',
        f'output = "{args.log_dir}/fabe-$(N).out"',
        f'error = "{args.log_dir}/fabe-$(N).err"',
        "",
    ]

    if args.wcsp_dir:
        lines.append("queue N,O from (")
        lines.append(f"{instance.stem},{instance.stem}.vo")
    else:
        lines.append("queue N,M,O,Q from (")
        for quantisation in QUANTISATIONS:
            for kind, map_file in map_files.items():
                name = f"{instance.stem}_q{quantisation}{_kind_suffix(kind)}"
                lines.append(f"{name},{map_file.stem}.map,{map_file.stem}.vo,{quantisation}")

    lines += [")", ""]
    _write_condor_script(path, lines, args.memory)


def write_aolib_condor(path, instance, map_files, args):
    map_arg = "" if args.wcsp_dir else "-m $(M) "
    lines = [
        f"batch_name = aolib-{instance.stem}",
        f'arguments = "-v {TIMEOUT_BIN} {args.timeout}s {args.aolib} -f {instance} {map_arg}-a rbfaoo -C 10g -i $(I) -E {args.aux_dir}/$(O)"',
        f'log = "{args.log_dir}/aolib-$(N).log"',
        f'output = "{args.log_dir}/aolib-$(N).out"',
        f'error = "{args.log_dir}/aolib-$(N).err"',
        "",
    ]

    if args.wcsp_dir:
        lines.append("queue N,O,I from (")
        for i in args.i_bounds:
            name = f"{instance.stem}_i{i}"
            lines.append(f"{name},{instance.stem}.vo,{i}")
    else:
        lines.append("queue N,M,O,I from (")
        for i in args.i_bounds:
            for kind, map_file in map_files.items():
                name = f"{instance.stem}_i{i}{_kind_suffix(kind)}"
                lines.append(f"{name},{map_file.stem}.map,{map_file.stem}.vo,{i}")

    lines += [")", ""]
    _write_condor_script(path, lines, args.memory)


def write_toulbar2_condor(path, instance, args):
    name = _toulbar2_name(instance, args)
    lines = [
        f"batch_name = toulbar2-{instance.stem}",
        "universe = vanilla",
        "stream_output = True",
        "stream_error = True",
        f"request_Cpus = {CPUS}",
        f"request_Memory = {args.memory}GB",
        f"executable = {TIME_BIN}",
        f'arguments = "-v {args.toulbar2} {instance} -timer={args.timeout}"',
        f'log = "{args.log_dir}/toulbar2-{name}.log"',
        f'output = "{args.log_dir}/toulbar2-{name}.out"',
        f'error = "{args.log_dir}/toulbar2-{name}.err"',
        "queue",
        "",
    ]
    path.write_text("\n".join(lines))


def write_cplex_condor(path, instance, args):
    name = instance.stem
    lines = [
        f"batch_name = cplex-{instance.stem}",
        "universe = vanilla",
        "stream_output = True",
        "stream_error = True",
        f"request_Cpus = {CPUS}",
        f"request_Memory = {args.memory}GB",
        f"executable = {TIME_BIN}",
        f'arguments = "-v {args.cplex} {instance.with_suffix(".lp")} {args.timeout}"',
        f'log = "{args.log_dir}/cplex-{name}.log"',
        f'output = "{args.log_dir}/cplex-{name}.out"',
        f'error = "{args.log_dir}/cplex-{name}.err"',
        "queue",
        "",
    ]
    path.write_text("\n".join(lines))


def process_instance(path, args):
    instance = path.resolve()
    stem = path.stem
    map_files = {}
    if args.uai_dir:
        if args.kinds is None:
            map_file = (args.aux_dir / f"{path.name}.map").resolve()
            vo_file = (args.aux_dir / f"{path.name}.vo").resolve()
            for f in (map_file, vo_file):
                if not f.exists():
                    raise RuntimeError(f"missing file: {f}")
            map_files[None] = map_file
        else:
            for kind in args.kinds:
                map_files[kind] = (args.aux_dir / f"{stem}_mmap_{kind}.map").resolve()

    if shutil.which("squeue"):
        fabe_slurm = args.script_dir / f"{stem}-fabe.slurm"
        write_fabe_slurm(fabe_slurm, instance, map_files, args)
        aolib_slurm = args.script_dir / f"{stem}-aolib.slurm"
        write_aolib_slurm(aolib_slurm, instance, map_files, args)

    if shutil.which("condor_q"):
        fabe_condor = args.script_dir / f"{stem}-fabe.condor"
        write_fabe_condor(fabe_condor, instance, map_files, args)
        aolib_condor = args.script_dir / f"{stem}-aolib.condor"
        write_aolib_condor(aolib_condor, instance, map_files, args)

    if args.toulbar2:
        if shutil.which("squeue"):
            write_toulbar2_slurm(args.script_dir / f"{stem}-toulbar2.slurm", instance, args)
        if shutil.which("condor_q"):
            write_toulbar2_condor(args.script_dir / f"{stem}-toulbar2.condor", instance, args)

    if args.cplex:
        if shutil.which("squeue"):
            write_cplex_slurm(args.script_dir / f"{stem}-cplex.slurm", instance, args)
        if shutil.which("condor_q"):
            write_cplex_condor(args.script_dir / f"{stem}-cplex.condor", instance, args)

    print(f"Processed instance: {stem}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--uai-dir", type=Path, help="folder containing the .uai instances")
    group.add_argument("--wcsp-dir", type=Path, help="folder containing the .wcsp instances")
    ap.add_argument("--aux-dir", type=Path, default=None,
                     help="folder of the order, pseudo tree and MAP files (default: the folder of the instances)")
    ap.add_argument("--script-dir", type=Path, default=Path("scripts"),
                     help="folder of the HTCondor/Slurm scripts (default: ./scripts)")
    ap.add_argument("--log-dir", type=Path, default=Path("log"),
                     help="folder of the log, out and err files of the jobs (default: ./log)")
    ap.add_argument("--fabe", default="fabe", help="fabe executable (default: fabe)")
    ap.add_argument("--aolib", default="aolib-mmap", help="aolib executable (default: aolib-mmap)")
    ap.add_argument("--toulbar2", default=None, help="toulbar2 executable; if given, also generate toulbar2 scripts")
    ap.add_argument("--cplex", default=None, help="cplex executable; if given, also generate cplex scripts")
    ap.add_argument("--timeout", type=int, default=7200, help="job timeout in seconds (default: 7200)")
    ap.add_argument("--memory", type=int, default=16, help="job memory request in GB (default: 16)")
    ap.add_argument("--i-bounds", type=int, nargs="+", default=list(DEFAULT_IBOUNDS),
                    help="i-bounds for aolib (default: 16 18 20)")
    ap.add_argument("--kinds", choices=KINDS, nargs="+", default=None,
                    help="generate scripts for these kinds (default: none, i.e. single <instance>.uai.map/.uai.vo)")
    args = ap.parse_args()

    fabe = shutil.which(args.fabe)
    if fabe is None:
        ap.error(f"fabe executable not found: {args.fabe}")
    fabe = Path(fabe).resolve()

    aolib = shutil.which(args.aolib)
    if aolib is None:
        ap.error(f"aolib executable not found: {args.aolib}")
    aolib = Path(aolib).resolve()

    if args.toulbar2:
        toulbar2 = shutil.which(args.toulbar2)
        if toulbar2 is None:
            ap.error(f"toulbar2 executable not found: {args.toulbar2}")
        args.toulbar2 = str(Path(toulbar2).resolve())

    if args.cplex:
        cplex = shutil.which(args.cplex)
        if cplex is None:
            ap.error(f"cplex executable not found: {args.cplex}")
        args.cplex = str(Path(cplex).resolve())

    args.log_dir = args.log_dir.resolve()
    args.aux_dir = (args.aux_dir or args.uai_dir or args.wcsp_dir).resolve()
    if args.uai_dir:
        instances = sorted(args.uai_dir.glob("*.uai"))
    else:
        instances = sorted(args.wcsp_dir.glob("*.wcsp"))

    if not instances:
        instance_dir = args.uai_dir or args.wcsp_dir
        extension = ".uai" if args.uai_dir else ".wcsp"
        ap.error(f"no {extension} files found in {instance_dir}")

    for d in (args.script_dir, args.log_dir):
        d.mkdir(parents=True, exist_ok=True)

    failed = 0
    for path in instances:
        try:
            process_instance(path, args)
        except (RuntimeError, ValueError) as e:
            failed += 1
            print(f"{path.name}: skipped\n{e}", file=sys.stderr)

    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
