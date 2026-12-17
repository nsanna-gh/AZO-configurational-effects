from __future__ import annotations
from pathlib import Path
from typing import Mapping, Optional, Union, Dict
import numpy as np
import pandas as pd

try:
    from ase.units import Ry
except Exception:
    Ry = 13.605693122994

TENSOR_LABELS = ("xx","xy","xz","yx","yy","yz","zx","zy","zz")

DEFAULT_SYSTEM_FILESTEMS = {
    "ZnO": "zno",
    "AZO_6.25": "19",
    "AZO_12.50A": "1923",
    "AZO_12.50B": "1925",
    "AZO_18.75": "192325",
    "AZO_25.00": "19232529",
}

DEFAULT_TAU_S = {
    "ZnO": 1.00e-15,
    "AZO_6.25": 6.12e-15,
    "AZO_12.50A": 4.87e-15,
    "AZO_12.50B": 4.87e-15,
    "AZO_18.75": 4.25e-15,
    "AZO_25.00": 3.86e-15,
}

def read_condtens(path: Union[str, Path], volume_A3: float = 381.0) -> pd.DataFrame:
    path = Path(path)
    arr = np.genfromtxt(path, comments="#")
    if arr.ndim == 1:
        arr = arr.reshape(1, -1)
    if arr.shape[1] < 30:
        raise ValueError(f"{path} has {arr.shape[1]} columns; expected >=30")

    df = pd.DataFrame({
        "Ef_Ry": arr[:,0],
        "Ef_eV": arr[:,0] * Ry,
        "T_K": arr[:,1],
        "N_raw_uc": arr[:,2],
    })
    for i, lab in enumerate(TENSOR_LABELS):
        df[f"sigma_{lab}_over_tau"] = arr[:,3+i]
    for i, lab in enumerate(TENSOR_LABELS):
        df[f"S_{lab}_V_per_K"] = arr[:,12+i]
    for i, lab in enumerate(TENSOR_LABELS):
        df[f"kappae_{lab}_over_tau"] = arr[:,21+i]

    volume_cm3 = volume_A3 * 1e-24
    df["N_raw_cm3"] = df["N_raw_uc"] / volume_cm3

    df["sigma_avg_over_tau"] = (
        df["sigma_xx_over_tau"] + df["sigma_yy_over_tau"] + df["sigma_zz_over_tau"]
    ) / 3.0
    df["sigma_xyplane_over_tau"] = (
        df["sigma_xx_over_tau"] + df["sigma_yy_over_tau"]
    ) / 2.0
    df["sigma_inplane_anisotropy_pct"] = (
        100.0 * np.abs(df["sigma_xx_over_tau"] - df["sigma_yy_over_tau"])
        / np.maximum(np.abs(df["sigma_xyplane_over_tau"]), 1e-300)
    )
    df["sigma_z_over_xy"] = (
        df["sigma_zz_over_tau"] /
        df["sigma_xyplane_over_tau"].replace(0.0, np.nan)
    )
    off = np.vstack([
        df["sigma_xy_over_tau"], df["sigma_xz_over_tau"],
        df["sigma_yx_over_tau"], df["sigma_yz_over_tau"],
        df["sigma_zx_over_tau"], df["sigma_zy_over_tau"],
    ])
    df["sigma_offdiag_rms_over_tau"] = np.sqrt(np.mean(off**2, axis=0))

    df["S_avg_V_per_K"] = (
        df["S_xx_V_per_K"] + df["S_yy_V_per_K"] + df["S_zz_V_per_K"]
    ) / 3.0
    df["kappae_avg_over_tau"] = (
        df["kappae_xx_over_tau"] + df["kappae_yy_over_tau"] + df["kappae_zz_over_tau"]
    ) / 3.0
    df["kappae_xyplane_over_tau"] = (
        df["kappae_xx_over_tau"] + df["kappae_yy_over_tau"]
    ) / 2.0
    return df

def discover_condtens(directory, filestem=None):
    d = Path(directory)
    preferred = []
    if filestem:
        preferred.append(d / f"{filestem}_interpolation.condtens")
    preferred.append(d / "interpolation.condtens")
    for p in preferred:
        if p.exists():
            return p
    for pat in ("*_interpolation.condtens", "*.condtens"):
        m = sorted(d.glob(pat))
        if m:
            return m[0]
    raise FileNotFoundError(f"No condtens file found in {d}")

def load_transport_series(system_dirs, filestems=DEFAULT_SYSTEM_FILESTEMS, volume_A3=381.0):
    out = {}
    for system, directory in system_dirs.items():
        p = discover_condtens(directory, filestems.get(system))
        df = read_condtens(p, volume_A3=volume_A3)
        df.insert(0, "system", system)
        df.attrs["source_file"] = str(p)
        out[system] = df
    return out

def nearest_temperature_row(df, target_T=300.0):
    idx = (df["T_K"] - target_T).abs().idxmin()
    return df.loc[idx]

def build_transport_summary(
    series,
    target_T=300.0,
    pristine_system="ZnO",
    n_al_map=None,
    tau_map=DEFAULT_TAU_S,
    volume_A3=381.0,
):
    rows = []
    for system, df in series.items():
        r = nearest_temperature_row(df, target_T).to_dict()
        r["source_file"] = df.attrs.get("source_file", "")
        rows.append(r)
    s = pd.DataFrame(rows)

    n0 = float(s.loc[s["system"] == pristine_system, "N_raw_uc"].iloc[0])
    s["N_excess_uc"] = s["N_raw_uc"] - n0
    s["N_excess_cm3"] = s["N_excess_uc"] / (volume_A3 * 1e-24)

    if n_al_map is not None:
        s["N_Al_nominal"] = s["system"].map(n_al_map)
        den = s["N_Al_nominal"].replace(0, np.nan)
        for c in ("xx","yy","zz"):
            s[f"eta_sigma_{c}_per_Al"] = s[f"sigma_{c}_over_tau"] / den
        s["eta_sigma_avg_per_Al"] = s["sigma_avg_over_tau"] / den
        s["eta_sigma_xyplane_per_Al"] = s["sigma_xyplane_over_tau"] / den

    denN = s["N_excess_uc"].where(s["N_excess_uc"].abs() > 1e-12, np.nan)
    for c in ("xx","yy","zz"):
        s[f"eta_sigma_{c}_per_excess_carrier"] = s[f"sigma_{c}_over_tau"] / denN
    s["eta_sigma_avg_per_excess_carrier"] = s["sigma_avg_over_tau"] / denN
    s["eta_sigma_xyplane_per_excess_carrier"] = s["sigma_xyplane_over_tau"] / denN

    if tau_map is not None:
        s["tau_s"] = s["system"].map(tau_map)
        for c in ("xx","yy","zz"):
            s[f"sigma_{c}_S_per_cm"] = s[f"sigma_{c}_over_tau"] * s["tau_s"] / 100.0
        s["sigma_avg_S_per_cm"] = s["sigma_avg_over_tau"] * s["tau_s"] / 100.0
        s["sigma_xyplane_S_per_cm"] = s["sigma_xyplane_over_tau"] * s["tau_s"] / 100.0

    order = {"ZnO":0,"AZO_6.25":1,"AZO_12.50A":2,"AZO_12.50B":3,"AZO_18.75":4,"AZO_25.00":5}
    return s.sort_values("system", key=lambda x: x.map(order).fillna(99)).reset_index(drop=True)

def save_transport_tables(series, summary, outdir="analysis_output"):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    long_df = pd.concat(series.values(), ignore_index=True)
    paths = {
        "transport_long_csv": out / "AZO_BTP2_transport_long.csv",
        "transport_summary_csv": out / "AZO_BTP2_transport_summary.csv",
        "transport_summary_xlsx": out / "AZO_BTP2_transport_summary.xlsx",
    }
    long_df.to_csv(paths["transport_long_csv"], index=False)
    summary.to_csv(paths["transport_summary_csv"], index=False)
    try:
        summary.to_excel(paths["transport_summary_xlsx"], index=False)
    except Exception:
        paths.pop("transport_summary_xlsx", None)
    return paths

def merge_transport_descriptors(descriptor_database, transport_summary):
    return descriptor_database.merge(
        transport_summary, on="system", how="inner", validate="one_to_one",
        suffixes=("", "_btp")
    )
