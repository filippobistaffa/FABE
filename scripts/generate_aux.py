import argparse
import random
import shutil
import subprocess
import sys
from pathlib import Path

KINDS = ("map", "easy", "hard")


def read_domains(path):
    toks = path.read_text().split()
    n = int(toks[1])
    return [int(t) for t in toks[2:2 + n]]


def run_fabe(fabe, instance, order_file=None, pt_file=None, map_file=None):
    cmd = [str(fabe), "-f", str(instance)]
    if order_file is not None:
        cmd += ["-O", str(order_file)]
    if pt_file is not None:
        cmd += ["-P", str(pt_file)]
    if map_file is not None:
        cmd += ["-m", str(map_file)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"'{' '.join(cmd)}' failed (exit code {res.returncode}):\n"
                           f"{(res.stderr or res.stdout).strip()}")


def read_pt(path):
    text = path.read_text()
    children = {}
    stack = []
    root = None
    i = 0

    while i < len(text):
        if text[i] == "(":
            j = i + 1
            while j < len(text) and text[j].isdigit():
                j += 1
            if j == i + 1:
                raise ValueError(f"{path}: expected a node number after '(' at position {i}")
            node = int(text[i + 1:j])
            children[node] = []
            if stack:
                children[stack[-1]].append(node)
            else:
                root = node
            stack.append(node)
            i = j
        elif text[i] == ")":
            if not stack:
                raise ValueError(f"{path}: unbalanced ')' at position {i}")
            stack.pop()
            i += 1
        else:
            i += 1

    if stack or root is None:
        raise ValueError(f"{path}: unbalanced parentheses")

    return root, children


def bfs_order(root, children, rng):
    visited = []
    layer = children[root][:]

    while layer:
        rng.shuffle(layer)
        visited.extend(layer)
        layer = [c for v in layer for c in children[v]]

    return visited


def write_map_file(path, map_vars, kind):
    body = "\n".join(str(v) for v in sorted(map_vars))
    path.write_text(f"#{kind} instance of {path}\n{len(map_vars)}\n{body}\n")


def process_instance(fabe, path, args):
    domains = read_domains(path)
    instance = path.resolve()
    stem = path.stem
    pt_file = args.aux_dir / f"{stem}.pt"
    order_file = args.aux_dir / f"{stem}.vo"
    run_fabe(fabe, path, pt_file=pt_file, order_file=order_file)

    if path.suffix == ".uai":
        original = [v for v, d in enumerate(domains) if d > 1]
        k = len(original)
        root, children = read_pt(pt_file)

        if root != k or set(children) != set(range(k + 1)):
            raise ValueError(f"{pt_file}: expected a virtual root {k} above the variables 0..{k - 1}")

        rng = random.Random(args.seed)
        m = k // 2
        n_random = round(m * args.hardness_percentage / 100)
        n_bfs_hard = m - n_random
        bfs_selected = bfs_order(root, children, rng)[:m]
        portion_bfs = bfs_selected[:n_bfs_hard]
        remaining = list(set(range(k)) - set(portion_bfs))

        map_vars = {
            KINDS[0]: list(range(len(domains))),
            KINDS[1]: [original[v] for v in bfs_selected],
            KINDS[2]: [original[v] for v in portion_bfs] + [original[v] for v in rng.sample(remaining, n_random)]
        }

        map_files = {}
        for kind, variables in map_vars.items():
            map_files[kind] = (args.aux_dir / f"{stem}_mmap_{kind}.map").resolve()
            write_map_file(map_files[kind], variables, kind)
            order_file_mmap = (args.aux_dir / f"{stem}_mmap_{kind}.vo").resolve()
            pt_file_mmap = (args.aux_dir / f"{stem}_mmap_{kind}.pt").resolve()
            run_fabe(fabe, path, pt_file=pt_file_mmap, order_file=order_file_mmap, map_file=map_files[kind])

    print(f"Processed instance: {stem}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--uai-dir", type=Path, help="folder containing the .uai instances")
    group.add_argument("--wcsp-dir", type=Path, help="folder containing the .wcsp instances")
    ap.add_argument("--aux-dir", type=Path, default=None,
                     help="folder of the order, pseudo tree and MAP files (default: the folder of the instances)")
    ap.add_argument("-s", "--seed", type=int, default=0,
                     help="random seed for the BFS tie-breaking and the hard MAP set")
    ap.add_argument("--hardness-percentage", type=int, default=100,
                     help="portion of MAP variables randomly selected (the other part is selected from the pseudo tree)")
    ap.add_argument("--fabe", default="fabe", help="fabe executable (default: fabe)")
    args = ap.parse_args()

    fabe = shutil.which(args.fabe)
    if fabe is None:
        ap.error(f"fabe executable not found: {args.fabe}")
    fabe = Path(fabe).resolve()

    args.aux_dir = (args.aux_dir or args.uai_dir or args.wcsp_dir).resolve()
    if args.uai_dir:
        instances = sorted(args.uai_dir.glob("*.uai"))
    else:
        instances = sorted(args.wcsp_dir.glob("*.wcsp"))

    if not instances:
        instance_dir = args.uai_dir or args.wcsp_dir
        extension = ".uai" if args.uai_dir else ".wcsp"
        ap.error(f"no {extension} files found in {instance_dir}")

    args.aux_dir.mkdir(parents=True, exist_ok=True)

    failed = 0
    for path in instances:
        try:
            process_instance(fabe, path, args)
        except (RuntimeError, ValueError) as e:
            failed += 1
            print(f"{path.name}: skipped\n{e}", file=sys.stderr)

    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
