#!/usr/bin/env python3
"""Compare thinned ngsDist distance matrices with the highest-site matrix."""

# User passes path to parent folder. Assumed structure is:
# parent_dir/
    # n_sites_1
        # rep0-offset0/
            # distance_analysis.txt
            # n_sites_thinned.txt
            # n_sites.txt
            # population.dist
        # rep1-offset1
            # ...
        # ...
    # n_sites_2
        # ...
    # ...

import argparse
import csv
from pathlib import Path

import numpy as np


def parse_distance_matrix(path: Path) -> tuple[list[str], np.ndarray]:
    """Read an ngsDist matrix: sample count followed by labeled matrix rows."""
    lines = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if not lines or len(lines[0]) != 1:
        raise ValueError(f"{path}: expected sample count on the first non-empty line")

    n = int(lines[0][0])
    rows = lines[1:]
    if len(rows) != n:
        raise ValueError(f"{path}: expected {n} matrix rows, found {len(rows)}")

    labels = []
    values = []
    for line in rows:
        if len(line) != n + 1:
            raise ValueError(
                f"{path}: expected a label and {n} distances per row, "
                f"found {len(line)} fields"
            )
        labels.append(line[0])
        values.append([float(value) for value in line[1:]])

    matrix = np.asarray(values, dtype=float)
    if len(set(labels)) != n:
        raise ValueError(f"{path}: sample labels are not unique")
    return labels, matrix


def species(sample: str) -> str:
    """Match the species rules used by the existing ngsDist analysis."""
    popcode = sample.split("_LP_", 1)[0]
    if "_" in popcode:
        prefix = popcode.split("_", 1)[0]
        if prefix == "CY":
            return "DUCY"
        if prefix in {"ABAB", "ABBE", "ABMU"}:
            return "DUAB"
    return "DUSE"


def effective_sites(run_dir: Path) -> int:
    """Use thinned-site count when present, otherwise the full-site count."""
    for name in ("n_sites_thinned.txt", "n_sites.txt"):
        path = run_dir / name
        if path.is_file():
            return int(path.read_text().strip())
    raise FileNotFoundError(f"No n_sites_thinned.txt or n_sites.txt in {run_dir}")


def run_dirs(group_dir: Path) -> list[Path]:
    """Find matrix-bearing runs, supporting a matrix directly in the group folder."""
    if (group_dir / "population.dist").is_file():
        return [group_dir]
    return sorted(
        path for path in group_dir.iterdir()
        if path.is_dir() and (path / "population.dist").is_file()
    )


def compare(
    reference_labels: list[str],
    reference: np.ndarray,
    target_path: Path,
) -> dict[str, float | int | str]:
    labels, target = parse_distance_matrix(target_path)
    if labels != reference_labels:
        raise ValueError(f"{target_path}: sample labels/order differ from the reference")
    if target.shape != reference.shape:
        raise ValueError(f"{target_path}: matrix shape differs from the reference")

    # Count each unordered pair once; exclude self-distances.
    i, j = np.triu_indices(len(labels), k=1)
    full = reference[i, j]
    thin = target[i, j]
    difference = thin - full

    within = np.array([species(labels[a]) == species(labels[b]) for a, b in zip(i, j)])
    if np.any(full == 0):
        raise ValueError(
            f"{target_path}: zero reference distance makes relative error undefined"
        )

    abs_difference = np.abs(difference)
    return {
        "rmse": float(np.sqrt(np.mean(difference**2))),
        "mae": float(np.mean(abs_difference)),
        "max_abs": float(np.max(abs_difference)),
        "bias": float(np.mean(difference)),
        "slope": float(np.polyfit(full, thin, 1)[0]),
        "rel_err_within": float(np.median(abs_difference[within] / full[within])),
        "rel_err_between": float(np.median(abs_difference[~within] / full[~within])),
        "n_pairs_within_species": int(np.sum(within)),
        "n_pairs_between_species": int(np.sum(~within)),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent_dir", type=Path, help="Parent directory containing site-count folders")
    parser.add_argument(
        "--output",
        type=Path,
        help="Output CSV path (default: <parent_dir>/ngsdist_thinning_comparison.csv)",
    )
    args = parser.parse_args()

    groups = []
    for group_dir in sorted(path for path in args.parent_dir.iterdir() if path.is_dir()):
        runs = run_dirs(group_dir)
        if runs:
            sites = max(effective_sites(run) for run in runs)
            groups.append((sites, group_dir, runs))

    if not groups:
        raise FileNotFoundError(f"No population.dist matrices found under {args.parent_dir}")

    max_sites = max(sites for sites, _, _ in groups)
    references = [(group, runs) for sites, group, runs in groups if sites == max_sites]
    if len(references) != 1:
        raise ValueError(
            f"Expected one highest-site group, found {len(references)} groups at {max_sites} sites"
        )

    reference_group, reference_runs = references[0]
    reference_run = max(reference_runs, key=effective_sites)
    reference_path = reference_run / "population.dist"
    reference_labels, reference_matrix = parse_distance_matrix(reference_path)

    rows = []
    for sites, group_dir, runs in sorted(groups, key=lambda item: item[0]):
        if group_dir == reference_group:
            continue
        for run in runs:
            result = compare(
                reference_labels, reference_matrix, run / "population.dist"
            )
            rows.append({
                "site_group": group_dir.name,
                "run": run.name,
                "n_sites": effective_sites(run),
                "reference_group": reference_group.name,
                "reference_run": reference_run.name,
                **result,
            })

    if not rows:
        raise ValueError("No lower-site replicate matrices found to compare")

    output = args.output or args.parent_dir / "ngsdist_thinning_comparison.csv"
    fieldnames = list(rows[0])
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Reference: {reference_path} ({max_sites:,} sites)")
    print(f"Compared {len(rows)} replicate matrix/matrices")
    print(f"Results: {output}")


if __name__ == "__main__":
    main()