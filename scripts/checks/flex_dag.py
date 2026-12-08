"""flex_dag -- FLEX source-unit boundaries, dependency layers and cycles."""

from pathlib import Path
import re

from fsrc import fortran_statements, source_units

NAME = "flex_dag"
SUMMARY = "FLEX modules: one unit per source, layered and acyclic"

LAYERS = {
    # L0: contracts and shared definitions.
    "simple_defs_flex": 0,
    "simple_flex_tree": 0,
    "simple_flex_pca_records": 0,
    "simple_flex_pca_stages": 0,
    "simple_flex_pca_artifacts": 0,
    "simple_flex_pca_rounds": 0,
    "simple_flex_pca_run_types": 0,
    "simple_flex_lattice_volume": 0,
    # L1: leaves, codecs and project I/O.
    "simple_flex_pca_plane_cache": 1,
    "simple_flex_pca_planes": 1,
    "simple_flex_reconstructor_latent_ops": 1,
    "simple_flex_pca_coupled_op": 1,
    "simple_flex_pca_polar": 1,
    "simple_flex_pca_crossfsc": 1,
    "simple_flex_pca_deconv": 1,
    "simple_flex_pca_gmm": 1,
    "simple_flex_pca_targets": 1,
    "simple_flex_pca_util": 1,
    "simple_flex_pca_plot": 1,
    "simple_umap": 1,
    "simple_flex_pca_project_gateway": 1,
    "simple_flex_tree_project_gateway": 1,
    "simple_flex_pca_embedding_io": 1,
    # L2: probe-fit state and services.
    "simple_flex_pca_fit_types": 2,
    "simple_flex_pca_mstep": 2,
    "simple_flex_pca_posterior": 2,
    "simple_flex_probe_fit": 2,
    "simple_flex_pca_basis": 2,
    "simple_flex_pca_embed": 2,
    "simple_flex_pca_pairmerge": 2,
    "simple_flex_pca_fit_driver": 2,
    # L3: state inference and reconstruction.
    "simple_flex_pca_weights": 3,
    "simple_flex_pca_merge": 3,
    # L4-L6: application services, application and strategy.
    "simple_flex_pca_state_service": 4,
    "simple_flex_pca_delivery_3d": 4,
    "simple_flex_pca_application": 5,
    "simple_flex_pca_strategy": 6,
    "simple_flex_tree_strategy": 6,
}

IGNORED = {
    "simple_flex_cls_expansion",  # A different program; outside the FLEX-PCA refactor.
    "simple_flex_cls_kernel",     # cls_expansion's kernel route; outside the FLEX-PCA refactor.
    "simple_flex_traj_denoise",   # trajectory_denoise; outside the FLEX-PCA refactor.
}

USE_RE = re.compile(
    r"^\s*use\b\s*(?:,\s*(?:intrinsic|non_intrinsic)\s*)?(?:::)?\s*([a-z]\w*)\b(.*)$",
    re.I,
)
ONLY_RE = re.compile(r"(?:^|,)\s*only\s*:", re.I)


def module_imports(lines):
    imports = set()
    for statement in fortran_statements(lines):
        match = USE_RE.match(statement)
        if match:
            imports.add(match.group(1).lower())
    return imports


def broad_core_imports(lines):
    """Return every core-API USE that lacks an explicit ONLY list."""
    broad = []
    for statement in fortran_statements(lines):
        match = USE_RE.match(statement)
        if not match or match.group(1).lower() != "simple_core_module_api":
            continue
        if not ONLY_RE.search(match.group(2)):
            broad.append(statement)
    return broad


def find_cycle(edges):
    state = {}
    stack = []

    def visit(node):
        state[node] = 1
        stack.append(node)
        for dep in sorted(edges.get(node, ())):
            if state.get(dep, 0) == 0:
                cycle = visit(dep)
                if cycle:
                    return cycle
            elif state.get(dep) == 1:
                start = stack.index(dep)
                return stack[start:] + [dep]
        stack.pop()
        state[node] = 2
        return None

    for node in sorted(edges):
        if state.get(node, 0) == 0:
            cycle = visit(node)
            if cycle:
                return cycle
    return None


def run(ctx):
    verbose = ctx.verbose
    root = Path(ctx.root)
    paths = sorted((root / "src/main/flex").rglob("*.f90"))
    paths += [
        root / "src/defs/simple_defs_flex.f90",
        root / "src/main/strategies/parallelization/simple_flex_pca_strategy.f90",
        root / "src/main/strategies/parallelization/simple_flex_tree_strategy.f90",
    ]
    problems = []
    edges = {name: set() for name in LAYERS}
    seen = set()
    for path in paths:
        if not path.is_file():
            problems.append(f"missing source: {path.relative_to(root)}")
            continue
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
        units = [(parent or name, body) for name, parent, body in source_units(lines)]
        if not units:
            problems.append(f"cannot identify module owner: {path.relative_to(root)}")
            continue
        if len(units) != 1:
            problems.append(
                f"multiple module units in one source: {path.relative_to(root)} ({len(units)})"
            )
        for owner, unit_lines in units:
            if owner in IGNORED or owner.endswith("_tester"):
                continue
            if owner not in LAYERS:
                problems.append(f"unmapped FLEX module {owner}: {path.relative_to(root)}")
                continue
            seen.add(owner)
            if broad_core_imports(unit_lines):
                problems.append(
                    f"broad simple_core_module_api import in {owner}: {path.relative_to(root)}"
                )
            for dep in module_imports(unit_lines):
                if dep in IGNORED:
                    continue
                if dep.startswith("simple_flex") and dep not in LAYERS:
                    problems.append(f"unmapped FLEX dependency {owner} -> {dep}")
                    continue
                if dep not in LAYERS:
                    continue
                edges[owner].add(dep)
                if LAYERS[dep] > LAYERS[owner]:
                    problems.append(
                        f"upward edge L{LAYERS[owner]} -> L{LAYERS[dep]}: {owner} -> {dep}"
                    )
    missing = sorted(set(LAYERS) - seen)
    if missing:
        problems.append("mapped modules without a source: " + ", ".join(missing))
    cycle = find_cycle(edges)
    if cycle:
        problems.append("dependency cycle: " + " -> ".join(cycle))
    if problems:
        print(f"flex_dag: {len(problems)} problem(s):")
        for problem in problems:
            print("   " + problem)
        return 1
    if verbose:
        print(
            f"flex_dag: {len(seen)} production modules, "
            f"{sum(map(len, edges.values()))} edges: one unit per source, layered and acyclic"
        )
    return 0

