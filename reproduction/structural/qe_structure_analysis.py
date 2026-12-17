from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Sequence, Union
import math
import xml.etree.ElementTree as ET

import numpy as np

try:
    from ase.io import read as ase_read
except Exception:
    ase_read = None
import pandas as pd


@dataclass
class StructureData:
    label: str
    cell: np.ndarray              # 3x3, Cartesian vectors as rows
    symbols: List[str]
    positions: np.ndarray         # Nx3 Cartesian coordinates
    source: Path

    @property
    def n_atoms(self) -> int:
        return len(self.symbols)

    @property
    def volume(self) -> float:
        return float(abs(np.linalg.det(self.cell)))

    def fractional_positions(self) -> np.ndarray:
        # r_cart = r_frac @ cell
        return self.positions @ np.linalg.inv(self.cell)


# -------------------------
# XML parsing
# -------------------------

def _strip_ns(tag: str) -> str:
    return tag.split('}', 1)[-1]


def _float_triplet(text: str) -> np.ndarray:
    vals = [float(x.replace('D', 'E').replace('d', 'e')) for x in text.split()[:3]]
    return np.array(vals, dtype=float)


def read_qe_schema(path: str | Path, label: Optional[str] = None) -> StructureData:
    """Read cell and atomic Cartesian coordinates from QE data-file-schema.xml.

    Works with modern QE XML schema by namespace-insensitive tag matching.
    Coordinates in data-file-schema.xml are expected in atomic units unless a
    units attribute says otherwise. Cell and coordinates are converted to Angstrom.
    """
    path = Path(path)
    tree = ET.parse(path)
    root = tree.getroot()

    BOHR_TO_ANG = 0.529177210903

    # Find atomic_structure node
    atomic_structure = None
    for elem in next(e for e in root if _strip_ns(e.tag) == "output").iter():
        if _strip_ns(elem.tag) == 'atomic_structure':
            atomic_structure = elem
            break
    if atomic_structure is None:
        raise ValueError(f"No atomic_structure node found in {path}")

    # Cell
    cell_node = None
    for child in atomic_structure.iter():
        if _strip_ns(child.tag) == 'cell':
            cell_node = child
            break
    if cell_node is None:
        raise ValueError(f"No cell node found in {path}")

    vecs = {}
    for child in cell_node:
        tag = _strip_ns(child.tag)
        if tag in ('a1', 'a2', 'a3') and child.text:
            vecs[tag] = _float_triplet(child.text)
    if set(vecs) != {'a1', 'a2', 'a3'}:
        raise ValueError(f"Incomplete cell vectors in {path}")
    cell = np.vstack([vecs['a1'], vecs['a2'], vecs['a3']])

    # Atomic positions
    apos_node = None
    for child in atomic_structure.iter():
        if _strip_ns(child.tag) == 'atomic_positions':
            apos_node = child
            break
    if apos_node is None:
        raise ValueError(f"No atomic_positions node found in {path}")

    symbols: List[str] = []
    positions: List[np.ndarray] = []
    for atom in apos_node:
        if _strip_ns(atom.tag) != 'atom':
            continue
        name = atom.attrib.get('name') or atom.attrib.get('species') or atom.attrib.get('label')
        if not name:
            raise ValueError(f"Atom without species/name in {path}")
        if not atom.text:
            raise ValueError(f"Atom without coordinates in {path}")
        symbols.append(name.strip())
        positions.append(_float_triplet(atom.text))

    positions = np.vstack(positions)

    # QE schema typically stores these in bohr. Respect units hints if found.
    units_text = ''
    for elem in (atomic_structure, cell_node, apos_node):
        units_text += ' ' + ' '.join(str(v).lower() for v in elem.attrib.values())
    if 'angstrom' in units_text:
        factor = 1.0
    else:
        factor = BOHR_TO_ANG

    cell = cell * factor
    positions = positions * factor

    return StructureData(
        label=label or path.parent.name,
        cell=cell,
        symbols=symbols,
        positions=positions,
        source=path,
    )


# -------------------------
# Periodic geometry
# -------------------------

def minimum_image_displacement(struct: StructureData, i: int, j: int) -> np.ndarray:
    frac = struct.fractional_positions()
    df = frac[j] - frac[i]
    df -= np.round(df)
    from itertools import product
    shifts = np.array(list(product(range(-2, 3), repeat=3)))
    vectors = (df + shifts) @ struct.cell
    return vectors[np.argmin(np.sum(vectors**2, axis=1))]


def pbc_distance(struct: StructureData, i: int, j: int) -> float:
    return float(np.linalg.norm(minimum_image_displacement(struct, i, j)))


def distance_matrix(struct: StructureData) -> np.ndarray:
    n = struct.n_atoms
    dm = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            d = pbc_distance(struct, i, j)
            dm[i, j] = dm[j, i] = d
    return dm


def indices_of(struct: StructureData, symbol: str) -> List[int]:
    return [i for i, s in enumerate(struct.symbols) if s.lower() == symbol.lower()]


def nearest_neighbors(struct: StructureData, center_idx: int, symbol: Optional[str] = None, n: int = 4) -> List[Tuple[int, float]]:
    candidates = []
    for j, s in enumerate(struct.symbols):
        if j == center_idx:
            continue
        if symbol is not None and s.lower() != symbol.lower():
            continue
        candidates.append((j, pbc_distance(struct, center_idx, j)))
    return sorted(candidates, key=lambda x: x[1])[:n]


def angle_pbc(struct: StructureData, i: int, center: int, j: int) -> float:
    v1 = minimum_image_displacement(struct, center, i)
    v2 = minimum_image_displacement(struct, center, j)
    c = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    c = np.clip(c, -1.0, 1.0)
    return float(np.degrees(np.arccos(c)))


# -------------------------
# Local tetrahedral descriptors
# -------------------------

def tetrahedral_descriptors(struct: StructureData, al_idx: int) -> Dict[str, float]:
    nn_o = nearest_neighbors(struct, al_idx, symbol='O', n=4)
    if len(nn_o) < 4:
        raise ValueError(f"Could not find 4 O neighbors for Al atom {al_idx}")

    o_indices = [idx for idx, _ in nn_o]
    dists = np.array([d for _, d in nn_o], dtype=float)

    angles = []
    for a in range(4):
        for b in range(a + 1, 4):
            angles.append(angle_pbc(struct, o_indices[a], al_idx, o_indices[b]))
    angles = np.array(angles, dtype=float)

    ideal = 109.47122063449069
    return {
        'Al_index_0based': al_idx,
        'Al_index_1based': al_idx + 1,
        'AlO_mean_A': float(dists.mean()),
        'AlO_min_A': float(dists.min()),
        'AlO_max_A': float(dists.max()),
        'AlO_std_A': float(dists.std(ddof=0)),
        'AlO_rms_dev_A': float(np.sqrt(np.mean((dists - dists.mean())**2))),
        'OO_Al_angle_mean_deg': float(angles.mean()),
        'OO_Al_angle_min_deg': float(angles.min()),
        'OO_Al_angle_max_deg': float(angles.max()),
        'OO_Al_angle_std_deg': float(angles.std(ddof=0)),
        'OO_Al_angle_rms_from_tetra_deg': float(np.sqrt(np.mean((angles - ideal)**2))),
        'O_neighbors_1based': ','.join(str(i + 1) for i in o_indices),
        'AlO_distances_A': ','.join(f'{x:.6f}' for x in dists),
        'OAlO_angles_deg': ','.join(f'{x:.6f}' for x in angles),
    }


def shared_oxygen_count(struct: StructureData, al_indices: Sequence[int]) -> int:
    if len(al_indices) < 2:
        return 0
    neighbor_sets = []
    for idx in al_indices:
        neighbor_sets.append({i for i, _ in nearest_neighbors(struct, idx, symbol='O', n=4)})
    shared = neighbor_sets[0]
    for s in neighbor_sets[1:]:
        shared = shared.intersection(s)
    return len(shared)


def all_al_pair_distances(struct: StructureData) -> List[float]:
    al = indices_of(struct, 'Al')
    out = []
    for a in range(len(al)):
        for b in range(a + 1, len(al)):
            out.append(pbc_distance(struct, al[a], al[b]))
    return out


def radial_distribution_from_al(struct: StructureData, target_symbol: str) -> List[float]:
    """Return all minimum-image distances from each Al to atoms of target_symbol.
    Not normalized as a bulk g(r); this is a finite-cell radial distance distribution.
    """
    al = indices_of(struct, 'Al')
    target = indices_of(struct, target_symbol)
    vals = []
    for i in al:
        for j in target:
            if i == j:
                continue
            vals.append(pbc_distance(struct, i, j))
    return vals


# -------------------------
# Summary tables
# -------------------------

def summarize_structure(struct: StructureData) -> Dict[str, object]:
    al = indices_of(struct, 'Al')
    zn = indices_of(struct, 'Zn')
    o = indices_of(struct, 'O')

    pair_d = all_al_pair_distances(struct)

    tetra = [tetrahedral_descriptors(struct, i) for i in al]
    if tetra:
        mean_al_o = np.mean([t['AlO_mean_A'] for t in tetra])
        mean_al_o_std = np.mean([t['AlO_std_A'] for t in tetra])
        mean_angle_rms = np.mean([t['OO_Al_angle_rms_from_tetra_deg'] for t in tetra])
    else:
        mean_al_o = np.nan
        mean_al_o_std = np.nan
        mean_angle_rms = np.nan

    # Nearest Al-Zn and Al-O distances, averaged across Al atoms
    al_o_nn = []
    al_zn_nn = []
    for i in al:
        al_o_nn.extend([d for _, d in nearest_neighbors(struct, i, 'O', 4)])
        al_zn_nn.extend([d for _, d in nearest_neighbors(struct, i, 'Zn', 4)])

    return {
        'system': struct.label,
        'N_atoms': struct.n_atoms,
        'N_Zn': len(zn),
        'N_O': len(o),
        'N_Al': len(al),
        'cell_volume_A3': struct.volume,
        'Al_pair_min_A': min(pair_d) if pair_d else np.nan,
        'Al_pair_mean_A': float(np.mean(pair_d)) if pair_d else np.nan,
        'Al_pair_max_A': max(pair_d) if pair_d else np.nan,
        'shared_O_all_Al': shared_oxygen_count(struct, al),
        'AlO_mean_over_Al_A': float(mean_al_o) if np.isfinite(mean_al_o) else np.nan,
        'AlO_std_over_Al_A': float(mean_al_o_std) if np.isfinite(mean_al_o_std) else np.nan,
        'OAlO_rms_from_tetra_over_Al_deg': float(mean_angle_rms) if np.isfinite(mean_angle_rms) else np.nan,
        'AlO_nn_mean_A': float(np.mean(al_o_nn)) if al_o_nn else np.nan,
        'AlZn_nn_mean_A': float(np.mean(al_zn_nn)) if al_zn_nn else np.nan,
    }


def analyze_project(root: str | Path='.', system_dirs: Optional[Sequence[str]]=None):
    root = Path(root)
    if system_dirs is None:
        system_dirs = ['ZnO', 'AZO_6.25', 'AZO_12.50A', 'AZO_12.50B', 'AZO_18.75', 'AZO_25.00']

    structures: Dict[str, StructureData] = {}
    summary_rows = []
    tetra_rows = []

    for dname in system_dirs:
        xml = root / dname / 'data-file-schema.xml'
        if not xml.exists():
            raise FileNotFoundError(xml)
        struct = read_qe_schema(xml, label=dname)
        structures[dname] = struct
        summary_rows.append(summarize_structure(struct))
        for al_idx in indices_of(struct, 'Al'):
            row = {'system': dname}
            row.update(tetrahedral_descriptors(struct, al_idx))
            tetra_rows.append(row)

    summary = pd.DataFrame(summary_rows)
    tetra = pd.DataFrame(tetra_rows)
    return structures, summary, tetra


def save_structure_tables(summary: pd.DataFrame, tetra: pd.DataFrame, outdir: str | Path='structure_output'):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary.to_csv(outdir / 'AZO_structure_summary.csv', index=False)
    tetra.to_csv(outdir / 'AZO_AlO4_local_descriptors.csv', index=False)
    try:
        summary.to_excel(outdir / 'AZO_structure_summary.xlsx', index=False)
        tetra.to_excel(outdir / 'AZO_AlO4_local_descriptors.xlsx', index=False)
    except Exception:
        pass
    return {
        'summary_csv': outdir / 'AZO_structure_summary.csv',
        'tetra_csv': outdir / 'AZO_AlO4_local_descriptors.csv',
    }


# ----------------------------------------------------------------------
# Global lattice-distortion / RMSD analysis
# ----------------------------------------------------------------------

def kabsch_align(P: np.ndarray, Q: np.ndarray):
    """Return centered reference P and optimally rotated target Q."""
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    if P.shape != Q.shape or P.ndim != 2 or P.shape[1] != 3:
        raise ValueError("P and Q must both have shape (N,3)")

    P_cent = P - P.mean(axis=0)
    Q_cent = Q - Q.mean(axis=0)

    C = Q_cent.T @ P_cent
    V, S, Wt = np.linalg.svd(C)
    d = np.sign(np.linalg.det(V @ Wt))
    D = np.diag([1.0, 1.0, d])
    U = V @ D @ Wt
    Q_rot = Q_cent @ U
    return P_cent, Q_rot, U


def kabsch_rmsd_components(P: np.ndarray, Q: np.ndarray) -> Dict[str, float]:
    """
    Full Kabsch RMSD plus directional components after the SAME 3D alignment.

    By construction:
        RMSD_total^2 = RMSD_xy^2 + RMSD_z^2
    """
    P_cent, Q_rot, _ = kabsch_align(P, Q)
    diff = P_cent - Q_rot
    dx, dy, dz = diff[:, 0], diff[:, 1], diff[:, 2]
    d2 = np.sum(diff**2, axis=1)

    return {
        "RMSD_total_A": float(np.sqrt(np.mean(d2))),
        "RMSD_xy_A": float(np.sqrt(np.mean(dx**2 + dy**2))),
        "RMSD_z_A": float(np.sqrt(np.mean(dz**2))),
        "RMSD_x_A": float(np.sqrt(np.mean(dx**2))),
        "RMSD_y_A": float(np.sqrt(np.mean(dy**2))),
        "mean_abs_dx_A": float(np.mean(np.abs(dx))),
        "mean_abs_dy_A": float(np.mean(np.abs(dy))),
        "mean_abs_dz_A": float(np.mean(np.abs(dz))),
        "max_displacement_A": float(np.sqrt(np.max(d2))),
    }


def rmsd_table_from_xyz(
    xyz_file: Union[str, Path],
    system_names: Sequence[str],
    reference_frame: int = 0,
) -> pd.DataFrame:
    """
    Reproduce the original six-frame Kabsch RMSD protocol and decompose the
    global lattice distortion into xy and z components.

    For the AZO comparison XYZ, substituted Al sites are intentionally written
    as Zn so that all frames have identical species/order and RMSD measures
    geometric lattice distortion only.
    """
    if ase_read is None:
        raise ImportError("ASE is required. Install it with: pip install ase")

    traj = ase_read(str(xyz_file), index=":")
    if len(traj) != len(system_names):
        raise ValueError(
            f"XYZ contains {len(traj)} frames but {len(system_names)} names were supplied."
        )

    ref = traj[reference_frame]
    ref_pos = ref.get_positions()
    symbols_ref = ref.get_chemical_symbols()

    rows = []
    for i, (name, atoms) in enumerate(zip(system_names, traj)):
        if atoms.get_chemical_symbols() != symbols_ref:
            raise ValueError(f"Atom order/species differ at frame {i+1}: {name}")
        metrics = kabsch_rmsd_components(ref_pos, atoms.get_positions())
        metrics.update({
            "system": name,
            "frame_1based": i + 1,
            "reference_frame_1based": reference_frame + 1,
        })
        rows.append(metrics)

    return pd.DataFrame(rows)


def rmsd_species_components_from_xyz(
    xyz_file: Union[str, Path],
    system_names: Sequence[str],
    reference_frame: int = 0,
) -> pd.DataFrame:
    """
    Species-resolved RMSD after ONE global all-atom Kabsch alignment.

    Zn and O displacements are evaluated in the common aligned crystal frame;
    each sublattice is NOT independently realigned.
    """
    if ase_read is None:
        raise ImportError("ASE is required. Install it with: pip install ase")

    traj = ase_read(str(xyz_file), index=":")
    ref = traj[reference_frame]
    ref_pos = ref.get_positions()
    symbols_ref = np.asarray(ref.get_chemical_symbols())

    rows = []
    for i, (name, atoms) in enumerate(zip(system_names, traj)):
        symbols = np.asarray(atoms.get_chemical_symbols())
        if list(symbols) != list(symbols_ref):
            raise ValueError(f"Atom order/species differ at frame {i+1}: {name}")

        P_cent, Q_rot, _ = kabsch_align(ref_pos, atoms.get_positions())
        diff = P_cent - Q_rot

        for species in sorted(set(symbols_ref)):
            mask = symbols_ref == species
            ds = diff[mask]
            dx, dy, dz = ds[:, 0], ds[:, 1], ds[:, 2]
            rows.append({
                "system": name,
                "species": species,
                "N_species": int(mask.sum()),
                "RMSD_total_A": float(np.sqrt(np.mean(np.sum(ds**2, axis=1)))),
                "RMSD_xy_A": float(np.sqrt(np.mean(dx**2 + dy**2))),
                "RMSD_z_A": float(np.sqrt(np.mean(dz**2))),
                "RMSD_x_A": float(np.sqrt(np.mean(dx**2))),
                "RMSD_y_A": float(np.sqrt(np.mean(dy**2))),
            })
    return pd.DataFrame(rows)
