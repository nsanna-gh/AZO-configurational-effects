
#!/usr/bin/env python3
"""
Extract conductivity tensors from archived BoltzTraP2 CONDTENS files.

The chemical potential at charge neutrality, mu0(T), was previously
extracted from native BoltzTraP2 results (version 25.3.1).

No BoltzTraP2 installation is required for this post-processing step.
"""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

TEMPERATURE = 300.0
VOLUME_CM3 = 381.050739e-24

SYSTEMS = {
    "ZnO": 0,
    "AZO_6.25": 1,
    "AZO_12.50A": 2,
    "AZO_12.50B": 2,
    "AZO_18.75": 3,
    "AZO_25.00": 4,
}


def sha256_uncompressed(path):

    h = hashlib.sha256()

    opener = gzip.open if path.suffix == ".gz" else open

    with opener(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)

    return h.hexdigest()


def relaxation_time(n_al):

    if n_al == 0:
        return 0.0

    concentration = n_al / VOLUME_CM3

    return (
        2.53e-5 / TEMPERATURE
        * concentration ** (-1.0 / 3.0)
    )


def extract(root, metadata):

    with metadata.open() as f:
        records = list(csv.DictReader(f))

    names = [r["system"] for r in records]

    if len(names) != len(SYSTEMS) or set(names) != set(SYSTEMS):
        raise ValueError("Unexpected systems in metadata")

    rows = []

    for record in records:

        name = record["system"]
        n_al = int(record["n_al"])

        if n_al != SYSTEMS[name]:
            raise ValueError(f"{name}: inconsistent Al count")

        path = (
            root / "pdos_cond" / name / "btp2"
            / "interpolation.condtens.gz"
        )

        if not path.is_file():
            raise FileNotFoundError(path)

        digest = sha256_uncompressed(path)

        if digest != record["condtens_sha256"]:
            raise ValueError(f"{name}: SHA256 mismatch")

        temperature = float(record["T_K"])
        mu0 = float(record["mu0_Ha"])
        mu_reference = float(record["mu_Ha"])

        if not np.isclose(temperature, TEMPERATURE):
            raise ValueError(f"{name}: unexpected temperature")

        # NumPy reads gzip-compressed text files directly.
        ct = np.loadtxt(path)

        if ct.ndim != 2 or ct.shape[1] < 12:
            raise ValueError(f"{name}: invalid CONDTENS format")

        # Select the 300 K data.
        ct = ct[np.isclose(ct[:, 1], temperature)]

        if len(ct) == 0:
            raise ValueError(f"{name}: missing temperature")

        # CONDTENS chemical potentials are in Ry.
        # Native BoltzTraP2 metadata are in Ha.
        target_mu = 2.0 * mu0

        i = int(np.argmin(np.abs(ct[:, 0] - target_mu)))

        selected = ct[i]

        # Verify the same sampling point as the native BTJ audit.
        delta_mu = abs(selected[0] - 2.0 * mu_reference)

        if delta_mu > 1e-6:
            raise ValueError(
                f"{name}: chemical potential mismatch "
                f"({delta_mu:.6e} Ry)"
            )

        # Diagonal components of the conductivity tensor.
        diag = selected[[3, 7, 11]]

        if not np.all(np.isfinite(diag)):
            raise ValueError(f"{name}: non-finite conductivity")

        if np.any(diag < 0):
            raise ValueError(f"{name}: negative conductivity")

        if n_al == 0 and np.any(diag != 0):
            raise ValueError(
                "Pristine ZnO differs from the zero reference"
            )

        tau = relaxation_time(n_al)

        if not np.isclose(
            tau, float(record["tau_s"]),
            rtol=1e-10, atol=0
        ):
            raise ValueError(f"{name}: relaxation time mismatch")

        row = dict(
            system=name,
            n_al=n_al,
            T_K=temperature,
            mu_Ha=selected[0] / 2.0,
            mu0_Ha=mu0,
            EF_Ha=float(record["EF_Ha"]),
            n_plot_uc=float(record["n_plot_uc"]),
            tau_s=tau,
            condtens=str(path.relative_to(root)),
            condtens_sha256=digest,
            btp_version=record["btp_version"],
        )

        for label, value in zip(
            ("xx", "yy", "zz", "avg"),
            (*diag, diag.mean())
        ):

            row["native_" + label] = value

            # Units: 10^3 S/cm
            row["sigma_" + label] = value * tau / 1e5

        rows.append(row)

        print(
            f"{name:15s} "
            f"T={temperature:.0f} K  "
            f"mu={selected[0]:.6f} Ry  "
            f"tau={tau * 1e15:.6f} fs  "
            f"SHA256 OK"
        )

    return rows


if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--root", type=Path, default=ROOT
    )

    parser.add_argument(
        "--metadata", type=Path,
        default=HERE / "transport_metadata.csv"
    )

    parser.add_argument(
        "--output", type=Path,
        default=HERE / "transport_300K.csv"
    )

    args = parser.parse_args()

    rows = extract(
        args.root.resolve(),
        args.metadata.resolve()
    )

    args.output.parent.mkdir(
        parents=True, exist_ok=True
    )

    with args.output.open("w", newline="") as f:

        writer = csv.DictWriter(
            f, fieldnames=list(rows[0].keys())
        )

        writer.writeheader()
        writer.writerows(rows)

    print(f"\nResults saved to: {args.output}")

