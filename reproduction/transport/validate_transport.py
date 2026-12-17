
#!/usr/bin/env python3

import csv
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def read_csv(path):

    with path.open() as f:
        return {
            row["system"]: row
            for row in csv.DictReader(f)
        }


reference = read_csv(
    HERE / "transport_300K_reference.csv"
)

current = read_csv(
    HERE / "transport_300K.csv"
)

if set(reference) != set(current):
    raise ValueError("Different systems in CSV files")

metrics = [
    "native_xx",
    "native_yy",
    "native_zz",
    "native_avg",
    "sigma_xx",
    "sigma_yy",
    "sigma_zz",
    "sigma_avg",
]

max_error = 0.0

print(
    f"{'System':15s}"
    f"{'Max relative error (%)':>25s}"
    f"{'Result':>12s}"
)

for system in reference:

    old = np.array([
        float(reference[system][k])
        for k in metrics
    ])

    new = np.array([
        float(current[system][k])
        for k in metrics
    ])

    np.testing.assert_allclose(
        new, old, rtol=1e-5, atol=1e-10
    )

    mask = old != 0

    error = (
        100 * np.max(
            np.abs(new[mask] / old[mask] - 1)
        )
        if np.any(mask) else 0.0
    )

    max_error = max(max_error, error)

    print(
        f"{system:15s}"
        f"{error:25.8f}"
        f"{'PASS':>12s}"
    )

print(f"\nMaximum relative error: {max_error:.8f}%")
print("All conductivity tensors validated.")

