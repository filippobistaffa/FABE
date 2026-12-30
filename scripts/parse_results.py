#!/usr/bin/env python3

import argparse
import csv
import math
import random
import json
import re
import sys

from pathlib import Path
from collections import defaultdict
from contextlib import nullcontext

from generate_aux import KINDS

RUNTIME_RE = re.compile(r"Total runtime:\s*(\S+)")
VALUE_RE = re.compile(r"^\s*MMAP value:\s*(\S+)", re.MULTILINE)
REDUNDANCY_RE = re.compile(r"Value redundancy\s+.*?\(([\d.]+)\)")
VARIABLES_RE = re.compile(r"variables\s*\|\s*(?:\d+\s*/\s*)?(\d+)", re.IGNORECASE)
FABE_WIDTH_RE = re.compile(r"Induced width\s*\|\s*(\d+)", re.IGNORECASE)
AOLIB_WIDTH_RE = re.compile(r"Induced width:\s*(\d+)", re.IGNORECASE)
TOULBAR2_RE = re.compile(r"^Optimum:\s*(\S+).*?\bin\s+\d+\s+backtracks.*?and\s+([\d.]+)\s+seconds", re.MULTILINE)
CPLEX_RE = re.compile(r"Solution time\s*=\s*([\d.]+)\s*sec")
CPLEX_TIMEOUT_RE = re.compile(r"time limit exceeded", re.IGNORECASE)
MAXRSS_RE = re.compile(r"Maximum resident set size \(kbytes\):\s*(\d+)")
OOM_RE = re.compile(r"Killed|Command terminated by signal 9\b")

NO_KIND = ""
NO_Q = ""
OOM = "oom"

ALL_ALGORITHMS = ("aolib", "toulbar2", "cplex", "fabe")


def to_float(text, precision, clamp=False):
    try:
        value = round(float(text), precision)
    except ValueError:
        return None
    return max(value, 10 ** -precision) if clamp else value


def parse_err(out_path):
    err = out_path.with_suffix(".err")
    if not err.exists():
        return False, None
    text = err.read_text(errors="replace")
    matches = MAXRSS_RE.findall(text)
    return bool(OOM_RE.search(text)), (int(matches[-1]) if matches else None)


def parse_aolib(path, limit, precision):
    text = path.read_text(errors="replace")
    runtimes = RUNTIME_RE.findall(text)
    values = VALUE_RE.findall(text)
    runtime = to_float(runtimes[-1], precision, clamp=True) if runtimes else None

    if runtime is None or runtime > limit:
        return None, None

    return runtime, (to_float(values[-1], precision) if values else None)


def parse_fabe(path, limit, precision):
    if not path.exists():
        return None, None
    try:
        output = json.loads(path.read_text())["output"]
        runtime, solution = to_float(output["be_runtime"], precision, clamp=True), to_float(output["solution"], precision)
    except (ValueError, KeyError, TypeError) as e:
        newline = "\n" if sys.stderr.isatty() else ""
        print(f"{newline}{path.name}: {type(e).__name__}: {e}", file=sys.stderr)
        return None, None

    return (None, None) if runtime > limit else (runtime, solution)


def parse_toulbar2(path, limit, precision):
    matches = TOULBAR2_RE.findall(path.read_text(errors="replace"))

    if not matches:
        return None, None

    solution, runtime = to_float(matches[-1][0], precision), to_float(matches[-1][1], precision, clamp=True)
    if runtime is None or runtime > limit:
        return None, None

    return runtime, solution


def parse_cplex(path, limit, precision):
    text = path.read_text(errors="replace")

    if CPLEX_TIMEOUT_RE.search(text):
        return None, None

    matches = CPLEX_RE.findall(text)
    if not matches:
        return None, None

    runtime = to_float(matches[-1], precision, clamp=True)
    if runtime is None or runtime > limit:
        return None, None

    return runtime, None


def parse_redundancy(path, precision):
    m = REDUNDANCY_RE.search(path.read_text())
    return to_float(m.group(1), precision) if m else None


def parse_variables(path):
    m = VARIABLES_RE.search(path.read_text())
    return int(m.group(1))


def parse_width(path, regex):
    m = regex.search(path.read_text(errors="replace"))
    return int(m.group(1)) if m else None


def build_algorithms(hardnesses, quantization, enabled):
    h = rf"_mmap_(?P<hardness>{'|'.join(hardnesses)})" if hardnesses else ""
    q = r"_q(?P<i>[^_]+)" if quantization else ""
    t = r"_mmap_(?P<hardness>map)" if hardnesses else ""
    algorithms = {
        "aolib": (re.compile(rf"^aolib-(?P<instance>.+)_i(?P<i>\d+){h}\.out$"), parse_aolib),
        "toulbar2": (re.compile(rf"^toulbar2-(?P<instance>.+){t}\.out$"), parse_toulbar2),
        "fabe": (re.compile(rf"^fabe-(?P<instance>.+){q}{h}\.out$"), parse_fabe),
    }
    if hardnesses and "map" not in hardnesses:
        del algorithms["toulbar2"]
    if not hardnesses:
        algorithms["cplex"] = (re.compile(r"^cplex-(?P<instance>.+)\.out$"), parse_cplex)
    return {name: algorithms[name] for name in ALL_ALGORITHMS if name in enabled and name in algorithms}


def show_progress(done, total, width=30):
    if not sys.stderr.isatty():
        return
    filled = width * done // total
    sys.stderr.write(f"\r[{'#' * filled}{'.' * (width - filled)}] {100 * done // total:3d}% ({done}/{total} files)")
    if done == total:
        sys.stderr.write("\n")
    sys.stderr.flush()


def scan_folder(log_dir, limit, algorithms, prefix=None, precision=3):
    d = defaultdict(dict)
    raw_widths = defaultdict(lambda: defaultdict(lambda: defaultdict(lambda: defaultdict(list))))

    files = []
    for algorithm, (regex, parser) in algorithms.items():
        for path in sorted(log_dir.rglob(f"{algorithm}*.out")):
            m = regex.match(path.name)
            if m and not (prefix and not re.match(prefix, m["instance"])):
                files.append((algorithm, parser, path, m.groupdict()))

    for done, (algorithm, parser, path, groups) in enumerate(files, 1):
        instance = groups["instance"]
        i = groups.get("i") or NO_Q
        hardness = groups.get("hardness") or NO_KIND
        out_path = path
        if algorithm == "fabe":
            d[instance]["redundancy"] = parse_redundancy(path, precision)
            d[instance]["variables"] = parse_variables(path)
            w = parse_width(path, FABE_WIDTH_RE)
            if w is not None:
                raw_widths[instance][hardness]["fabe"][w].append(path.name)
            path = path.with_suffix(".json")
        elif algorithm == "aolib":
            w = parse_width(path, AOLIB_WIDTH_RE)
            if w is not None:
                raw_widths[instance][hardness]["aolib"][w].append(path.name)
        oom, memory = parse_err(out_path)
        if oom:
            result = (None, None, OOM, memory)
        else:
            result = (*parser(path, limit, precision), None, memory)
        data = d[instance].setdefault(hardness, {name: {} for name in algorithms})
        data[algorithm][i] = result
        show_progress(done, len(files))

    widths = defaultdict(dict)
    for instance, per_kind in raw_widths.items():
        for kind, per_tool in per_kind.items():
            values = {w for tool in per_tool.values() for w in tool}
            if len(values) > 1:
                details = "; ".join(
                    f"{tool}: {w} ({len(files)} files)"
                    for tool, ws in per_tool.items() for w, files in sorted(ws.items())
                )
                label = f"{instance} [{kind}]" if kind else instance
                print(f"WARNING: {label}: different induced widths ({details})", file=sys.stderr)
            source = per_tool.get("fabe") or per_tool.get("aolib")
            widths[instance][kind] = min(source)

    return d, widths


def columns(data, tool, kinds):
    keys = {k for entry in data.values() for kind in kinds for k in entry.get(kind, {}).get(tool, {})}
    return sorted(keys, key=lambda k: float(k) if k else 0.0)


def best_run(results):
    if not results:
        return {}
    solved = [r for r in results.values() if r[0] is not None]
    if solved:
        return {"best": min(solved, key=lambda r: r[0])}
    timeouts = [r for r in results.values() if r[2] != OOM]
    return {"best": timeouts[0] if timeouts else next(iter(results.values()))}


def selected_results(runs, kind, quantization):
    selected = {}
    for tool, results in runs.items():
        if tool == "aolib":
            results = best_run(results)
        elif tool == "toulbar2" and kind not in (NO_KIND, "map"):
            continue
        elif tool == "fabe":
            results = {name: result for name, result in results.items() if name == quantization}
        for result in results.values():
            selected[tool] = result
    return selected


def sgm(values, shift, precision):
    return round(math.exp(math.fsum(math.log(v + shift) for v in values) / len(values)) - shift, precision)


def shifted_geometric_means(instances, kinds, limit, shift, precision, quantization):
    times = defaultdict(list)
    memory = defaultdict(list)
    for instance, entry in instances.items():
        for kind in kinds:
            for tool, result in selected_results(entry.get(kind, {}), kind, quantization).items():
                times[tool].append(limit if result[0] is None else result[0])
                if result[3] is not None:
                    memory[tool].append(result[3] / 1024 ** 2)
    return ({tool: sgm(values, shift, precision) for tool, values in times.items()},
            {tool: sgm(values, shift, precision) for tool, values in memory.items()})


def winners_and_unsolved(instances, kinds, quantization, threshold, precision):
    winners = {}
    unsolved = []
    rng = random.Random(0)
    for instance, entry in sorted(instances.items()):
        for kind in kinds:
            results = selected_results(entry.get(kind, {}), kind, quantization)
            if not results:
                continue
            solved = {tool: result[0] for tool, result in results.items() if result[0] is not None}
            if not solved:
                unsolved.append((instance, kind))
                continue
            best = min(solved.values())
            tied = [tool for tool, runtime in solved.items() if round(runtime - best, precision) <= threshold]
            if len(tied) == 1:
                winners[instance, kind] = tied[0]
                continue
            rng.shuffle(tied)
            pair = sorted(sorted(tied, key=solved.get)[:2], key=ALL_ALGORITHMS.index)
            winners[instance, kind] = f"tie {pair[0]}+{pair[1]}"
    return winners, unsolved


def print_summary(out, instances, kinds, limit, shift, precision, quantization, threshold, show_memory=False):
    winners, unsolved = winners_and_unsolved(instances, kinds, quantization, threshold, precision)
    total = len(winners) + len(unsolved)
    if not total:
        return
    means, memory_means = shifted_geometric_means(instances, kinds, limit, shift, precision, quantization)
    print(f"{total} instances", file=out)
    rows = []
    for tool, mean in means.items():
        won = sum(winner == tool for winner in winners.values())
        row = [tool, f"won {100 * won / total:5.1f}%", f"{mean:.{precision}f}"]
        row.append(f"{mean / means['fabe']:.{precision}f}" if tool != "fabe" and means.get("fabe") else "")
        if show_memory:
            row.append(f"{memory_means[tool]:.{precision}f}" if tool in memory_means else "-")
        rows.append(row)
    rows.sort(key=lambda row: row[0] != "fabe")
    widths = [max(map(len, column)) for column in zip(*rows)]
    for row in rows:
        tool, won, mean, speedup, *memory = [value.ljust(width) if i == 0 else value.rjust(width)
                                             for i, (value, width) in enumerate(zip(row, widths))]
        line = f"{tool}   {won}   SGM runtime {mean} s"
        if widths[3]:
            line += f"   speedup {speedup}" if speedup.strip() else " " * (11 + widths[3])
        if memory:
            line += f"   SGM memory {memory[0]}" + (" GB" if memory[0].strip() != "-" else "")
        print(line.rstrip(), file=out)
    for tie in sorted({winner for winner in winners.values() if winner.startswith("tie ")}):
        count = sum(winner == tie for winner in winners.values())
        print(f"{tie}: {100 * count / total:.1f}%", file=out)
    print(f"unsolved by all: {100 * len(unsolved) / total:.1f}%", file=out)


def open_output(target):
    if target == "-":
        return nullcontext(sys.stdout)
    return open(target, "w", newline="", encoding="utf-8")


def to_rows(instances, widths, hours, sortby, kinds, show_kind, enabled, quantization=None, precision=3, show_memory=False):
    timeout = f"> {hours:g} h"
    aolib = ["best"] if columns(instances, "aolib", kinds) else []
    toulbar2 = columns(instances, "toulbar2", kinds)
    cplex = columns(instances, "cplex", kinds)
    if quantization is None:
        fabe = columns(instances, "fabe", kinds)
    else:
        fabe = [quantization] if "fabe" in enabled else []

    header = ["instance", "variables", "redundancy"]
    if show_kind:
        header.append("hardness")
    header.append("induced_width")
    header += ["aolib" for _ in aolib]
    header += ["toulbar2" for _ in toulbar2]
    header += ["cplex" for _ in cplex]
    header += [f"fabe_{q}" if q else "fabe" for q in fabe]
    if show_memory:
        first = header.index("induced_width") + 1
        header[first:] = [column for name in header[first:] for column in (name, f"{name}_mem_gb")]
    rows = [header]

    for instance, entry in sorted(instances.items(), key=lambda item: item[1].get(sortby) or 0):
        for kind in kinds:
            runs = entry.get(kind, {})
            no_toulbar2 = show_kind and kind != "map"
            redundancy = entry.get("redundancy")
            row = [instance, entry.get("variables", ""), "" if redundancy is None else f"{redundancy:.{precision}f}"]
            if show_kind:
                row.append(kind)
            row.append(widths.get(instance, {}).get(kind, ""))
            for tool, names in (("aolib", aolib), ("toulbar2", toulbar2), ("cplex", cplex), ("fabe", fabe)):
                results = runs.get(tool, {})
                if tool == "aolib":
                    results = best_run(results)
                for name in names:
                    if tool == "toulbar2" and no_toulbar2:
                        value, usage = "-", "-"
                    elif name not in results:
                        value, usage = "", "-"
                    else:
                        runtime, _, status, kbytes = results[name]
                        if status == OOM:
                            value, usage = OOM, "-"
                        else:
                            value = f"{runtime:.{precision}f}" if runtime is not None else timeout
                            usage = "-" if kbytes is None else f"{kbytes / 1024 ** 2:.{precision}f}"
                    row += [value, usage] if show_memory else [value]
            rows.append(row)

    return rows


def latex_escape(text):
    return re.sub(r"([_&%#$])", r"\\\1", text)


def to_latex(rows, hours, group_size):
    header, body = rows[0], rows[1:]
    macros = {f"> {hours:g} h": r"\timeout{}", OOM: r"\oom{}"}

    def is_runtime(name):
        return name.startswith(ALL_ALGORITHMS) and not name.endswith("_mem_gb")

    def is_memory(name):
        return name.endswith("_mem_gb")

    def to_number(value):
        try:
            return float(value)
        except ValueError:
            return None

    def cell(name, value, best, lowest):
        if is_runtime(name) and best is not None and to_number(value) == best:
            return rf"\fastest {value}"
        if is_memory(name) and lowest is not None and to_number(value) == lowest:
            return rf"\smallest{{{value}}}"
        if name == "instance":
            return rf"\texttt{{{latex_escape(value)}}}"
        if name == "hardness":
            return "\\gls{map}" if value == "map" else f"{{{latex_escape(value).capitalize()}}}"
        if value == "-":
            return "{--}"
        return macros.get(value, str(value))

    lines = []
    for start in range(0, len(body), group_size):
        group = body[start:start + group_size]
        cells = []
        for row in group:
            times = [to_number(v) for name, v in zip(header, row) if is_runtime(name)]
            solved = {i for i, name in enumerate(header) if is_memory(name) and to_number(row[i - 1]) is not None}
            sizes = [to_number(row[i]) for i in solved]
            best = min((t for t in times if t is not None), default=None)
            lowest = min((m for m in sizes if m is not None), default=None)
            cells.append([cell(name, value, best, lowest if i in solved else None)
                          for i, (name, value) in enumerate(zip(header, row))
                          if not (is_memory(name) and row[i - 1] == OOM)])
        if group_size > 1:
            for name in ("instance", "variables", "redundancy"):
                col = header.index(name)
                values = {row[col] for row in cells if row[col]}
                if len(values) > 1:
                    print(f"WARNING: {group[0][0]}: {name} differs across hardnesses, cells not merged",
                          file=sys.stderr)
                    continue
                merged = rf"{{\multirow{{{group_size}}}{{*}}{{{values.pop()}}}}}" if values else ""
                for k, row in enumerate(cells):
                    row[col] = merged if k == 0 else ""
        skip = header.index("induced_width")
        group_lines = [" & ".join(row[:skip] + row[skip + 1:]) + r" \\" for row in cells]
        lines += [line + r" \nopagebreak" for line in group_lines[:-1]] + group_lines[-1:]

    if group_size > 1:
        lines = [("\\midrule\n\\pagebreak[2]\n" if k and k % group_size == 0 else "") + line for k, line in enumerate(lines)]

    return "".join(line + "\n" for line in lines)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--log-dir", type=Path, required=True, help="folder with the aolib/toulbar2/cplex .out and fabe .json files")
    ap.add_argument("--algorithms", nargs="+", choices=ALL_ALGORITHMS, default=list(ALL_ALGORITHMS),
                    help="algorithms to include (default: all; cplex only applies without --hardness)")
    ap.add_argument("--prefix", type=str, help="keep instances whose name starts with a match of the PREFIX regex")
    ap.add_argument("--hours", type=float, default=2, help="time limit in hours (default: 2)")
    ap.add_argument("--precision", type=int, default=3, metavar="N",
                    help="decimal places for all rounded values; runtimes are at least 1e-N (default: 3)")
    ap.add_argument("--quantization", type=str, default="1e5", help="which quantization to consider for FABE (default: 1e5)")
    ap.add_argument("--sort", choices=("variables", "redundancy"), default="variables", help="sort table rows (default: variables; needs fabe)")
    ap.add_argument("--hardness", nargs="+", choices=list(KINDS),
                    help="hardnesses to include, in table order (default: file names have no _mmap_<hardness> component)")
    ap.add_argument("--no-quantization", action="store_true", help="FABE file names have no _q<quantization> component (e.g. WCSP)")
    ap.add_argument("--show-memory", action="store_true",
                    help="add the peak memory in GB next to each runtime in the CSV and LaTeX outputs")
    ap.add_argument("-o", "--output", metavar="FILE", help="save the CSV to FILE (- for stdout)")
    ap.add_argument("--latex", type=Path, metavar="FILE",
                    help="also save LaTeX rows to FILE, without header and with only the FABE results for --quantization (needs multirow)")
    ap.add_argument("--shift", type=float, default=1.0, metavar="S",
                    help="shift in seconds for the shifted geometric mean (default: 1)")
    ap.add_argument("--stats", metavar="FILE",
                    help="save wins, unsolved instances and shifted geometric means to FILE (- for stdout)")
    ap.add_argument("--tie-threshold", type=float, default=1.0, metavar="S",
                    help="runtimes within S seconds of the best one are a tie (default: 1)")
    args = ap.parse_args()

    if not args.log_dir.is_dir():
        ap.error(f"{args.log_dir} is not a folder")
    if args.prefix:
        try:
            re.compile(args.prefix)
        except re.error as e:
            ap.error(f"--prefix is not a valid regex: {e}")
    if args.hours <= 0:
        ap.error("--hours must be positive")
    if args.tie_threshold < 0:
        ap.error("--tie-threshold must be non-negative")
    if args.shift < 0:
        ap.error("--shift must be non-negative")
    hardnesses = tuple(dict.fromkeys(args.hardness or ()))
    kinds = hardnesses or (NO_KIND,)
    quantization = NO_Q if args.no_quantization else args.quantization
    algorithms = build_algorithms(hardnesses, not args.no_quantization, set(args.algorithms))
    enabled = set(algorithms)

    instances, widths = scan_folder(args.log_dir, args.hours * 3600, algorithms, args.prefix, args.precision)

    def make_rows(fabe_quantization=None):
        return to_rows(instances, widths, args.hours, args.sort, kinds, bool(hardnesses), enabled,
                       fabe_quantization, args.precision, args.show_memory)

    if args.output:
        with open_output(args.output) as f:
            csv.writer(f, lineterminator="\n" if args.output == "-" else "\r\n").writerows(make_rows())

    if args.latex:
        table = to_latex(make_rows(quantization), args.hours, len(kinds))
        args.latex.write_text(table, encoding="utf-8")

    if args.stats:
        with open_output(args.stats) as f:
            print_summary(f, instances, kinds, args.hours * 3600, args.shift, args.precision, quantization,
                          args.tie_threshold, args.show_memory)


if __name__ == "__main__":
    main()
