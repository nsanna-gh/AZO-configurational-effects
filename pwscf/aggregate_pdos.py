
#!/usr/bin/env python3

import argparse
import re
from pathlib import Path
from collections import defaultdict

import numpy as np

# Compatibility with NumPy 1.x and 2.x
if hasattr(np, "trapezoid"):
    integrate_trapezoid = np.trapezoid
else:
    integrate_trapezoid = np.trapz



parser = argparse.ArgumentParser(
    description="Aggregate non-spin-polarized QE projected DOS"
)

parser.add_argument("prefix")
parser.add_argument("-o", "--output-dir", default="pdos_aggregated")

args = parser.parse_args()

prefix = args.prefix
outdir = Path(args.output_dir)
outdir.mkdir(parents=True, exist_ok=True)

files = sorted(Path(".").glob(f"{prefix}.pdos_atm#*_wfc#*"))

if not files:
    raise RuntimeError("No atomic PDOS files found")

pattern = re.compile(
    r"\.pdos_atm#(\d+)\(([^)]+)\)_wfc#(\d+)\(([spdf])\)$"
)

energy = None

by_element = defaultdict(list)
by_orbital = defaultdict(list)
by_element_orbital = defaultdict(list)
atoms = defaultdict(set)

for path in files:

    match = pattern.search(path.name)

    if match is None:
        raise RuntimeError(f"Unexpected filename: {path}")

    atom, element, wfc, orbital = match.groups()

    data = np.loadtxt(path)

    expected_columns = {
        "s": 3,
        "p": 5,
        "d": 7,
        "f": 9,
    }[orbital]

    if data.shape[1] != expected_columns:
        raise RuntimeError(
            f"Unexpected PDOS format in {path}"
        )

    e = data[:, 0]
    ldos = data[:, 1]

    if energy is None:
        energy = e.copy()

    if e.shape != energy.shape or not np.allclose(
        e, energy, rtol=0, atol=1e-8
    ):
        raise RuntimeError(
            f"Inconsistent energy grid: {path}"
        )

    by_element[element].append(ldos)
    by_orbital[orbital].append(ldos)
    by_element_orbital[(element, orbital)].append(ldos)

    atoms[element].add(int(atom))


def aggregate(values):
    return np.sum(values, axis=0)


# Element-resolved PDOS
for element, values in sorted(by_element.items()):

    total = aggregate(values)

    np.savetxt(
        outdir / f"pdos_element_{element}.dat",
        np.column_stack((energy, total)),
        header=f"Energy(eV) PDOS_{element}",
        fmt="%.8e",
    )

    print(
        f"{element}: {len(atoms[element])} atoms, "
        f"{len(values)} orbital contributions"
    )


# Orbital-resolved PDOS
spd = [
    aggregate(by_orbital[orb])
    if orb in by_orbital
    else np.zeros_like(energy)
    for orb in ("s", "p", "d")
]

np.savetxt(
    outdir / f"{prefix}_pdos_spd.dat",
    np.column_stack((energy, *spd)),
    header="Energy(eV) s_total p_total d_total",
    fmt="%.8e",
)


# Element- and orbital-resolved PDOS
for (element, orbital), values in sorted(
    by_element_orbital.items()
):

    np.savetxt(
        outdir / f"pdos_{element}_{orbital}.dat",
        np.column_stack((energy, aggregate(values))),
        header=f"Energy(eV) PDOS_{element}_{orbital}",
        fmt="%.8e",
    )


# Internal consistency checks
total_element = aggregate([
    aggregate(v) for v in by_element.values()
])

total_orbital = aggregate([
    aggregate(v) for v in by_orbital.values()
])

reference = np.loadtxt(f"{prefix}.pdos_tot")

if reference.shape[1] != 3:
    raise RuntimeError("Unexpected pdos_tot format")

if reference[:, 0].shape != energy.shape or not np.allclose(
    reference[:, 0], energy, rtol=0, atol=1e-8
):
    raise RuntimeError("Inconsistent pdos_tot energy grid")

reference_pdos = reference[:, 2]

norm = np.linalg.norm(reference_pdos)

if norm == 0:
    raise RuntimeError("Reference PDOS is zero")

print("\n=== VALIDATION ===")

print("Atomic PDOS files:", len(files))
print("Energy grid points:", len(energy))
print("Energy range (eV):", energy.min(), energy.max())

print(
    "Element/orbital maximum difference:",
    np.max(np.abs(total_element - total_orbital))
)

print(
    "Relative L2 error vs QE pdos_tot:",
    np.linalg.norm(total_element - reference_pdos) / norm
)

integral = integrate_trapezoid(reference_pdos, energy)

print(
    "Integrated closure vs QE pdos_tot:",
    integrate_trapezoid(total_element, energy) / integral
)

print("\nOutput directory:", outdir)

