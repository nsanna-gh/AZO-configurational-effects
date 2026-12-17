
#!/usr/bin/env python3
"""
Generate a file inventory and SHA-256 manifest
for the files staged or tracked by Git.
"""

import csv
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent

EXCLUDED = {
    "MANIFEST.tsv",
    "SHA256SUMS",
    "SHA256SUMS.sha256",
}


def sha256(path):
    digest = hashlib.sha256()

    with path.open("rb") as stream:
        for chunk in iter(
            lambda: stream.read(1024 * 1024), b""
        ):
            digest.update(chunk)

    return digest.hexdigest()


raw = subprocess.check_output(
    ["git", "ls-files", "-z"],
    cwd=ROOT
)

files = sorted({
    name.decode("utf-8")
    for name in raw.split(b"\0")
    if name
} - EXCLUDED)

rows = []
total = 0

for name in files:

    path = ROOT / name

    if path.is_symlink() or not path.is_file():
        raise RuntimeError(
            f"Missing or unsupported file: {name}"
        )

    size = path.stat().st_size
    digest = sha256(path)

    rows.append((name, size, digest))
    total += size

with (ROOT / "MANIFEST.tsv").open(
    "w", encoding="utf-8", newline=""
) as stream:

    writer = csv.writer(
        stream, delimiter="\t", lineterminator="\n"
    )

    writer.writerow(["path", "bytes", "sha256"])
    writer.writerows(rows)

with (ROOT / "SHA256SUMS").open(
    "w", encoding="utf-8"
) as stream:

    for name, size, digest in rows:
        stream.write(f"{digest}  {name}\n")

    stream.write(
        f"{sha256(ROOT / 'MANIFEST.tsv')}  MANIFEST.tsv\n"
    )

with (ROOT / "SHA256SUMS.sha256").open(
    "w", encoding="utf-8"
) as stream:

    stream.write(
        f"{sha256(ROOT / 'SHA256SUMS')}  SHA256SUMS\n"
    )

print(f"Files inventoried: {len(rows)}")
print(f"Total bytes:       {total}")
print(f"Total MiB:         {total / 1024**2:.2f}")
print()
print("Created MANIFEST.tsv")
print("Created SHA256SUMS")
print("Created SHA256SUMS.sha256")

