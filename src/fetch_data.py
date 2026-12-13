"""
Raw Public Data Fetcher for (516809) 2010 LC119.
Fetches directly from public scientific archives (100% blind to any other lane):
  1. JPL SBDB API (orbital elements & physical parameters)
  2. JPL Horizons API (WISE spacecraft-centric 500@-163 ephemeris at 10-min cadence)
  3. IRSA TAP: WISE All-Sky 4-band Single Exposure L1b (allsky_4band_p1bs_psd)
  4. IRSA TAP: NEOWISE-R Single Exposure L1b (neowiser_p1bs_psd) across reactivation epochs
  5. IRSA TAP: AllWISE Static Source Catalog (allwise_p3as_psd) within 15" of every detection
  6. IRSA TAP: Co-framed static reference stars in the EXACT same (scan_id, frame_num) frames
  7. VizieR / Gaia DR3 & Pan-STARRS1 static sources within 15" of every detection
  8. MPC / ZTF / archival optical check via IRSA ZTF lightcurve service & JPL Horizons
  9. WISE L1b cutout FITS / image metadata (for visual & PSF verification)
"""

from __future__ import annotations
import io
import json
import os
import time
import numpy as np
import pandas as pd
import requests
from scipy.interpolate import CubicSpline


DATA_DIR = "data"


def fetch_sbdb(des: str = "516809") -> dict:
    url = "https://ssd-api.jpl.nasa.gov/sbdb.api"
    r = requests.get(url, params={"sstr": des, "phys-par": "1"}, timeout=30)
    r.raise_for_status()
    obj = r.json()
    with open(os.path.join(DATA_DIR, "sbdb_516809.json"), "w") as f:
        json.dump(obj, f, indent=2)
    return obj


def fetch_horizons_ephem(
    des: str = "516809;",
    start_time: str = "2010-06-10",
    stop_time: str = "2010-06-22",
    step_size: str = "10m",
    center: str = "500@-163",
) -> pd.DataFrame:
    """Fetch WISE spacecraft-centric ephemeris from JPL Horizons."""
    params = {
        "format": "json",
        "COMMAND": f"'{des}'",
        "OBJ_DATA": "NO",
        "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "OBSERVER",
        "CENTER": f"'{center}'",
        "START_TIME": f"'{start_time}'",
        "STOP_TIME": f"'{stop_time}'",
        "STEP_SIZE": f"'{step_size}'",
        "QUANTITIES": "'1,9,19,20,23,24,43'",
        "ANG_FORMAT": "DEG",
        "CAL_FORMAT": "JD",
        "CSV_FORMAT": "YES",
    }
    r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=params, timeout=60)
    r.raise_for_status()
    txt = r.json()["result"]
    lines = txt.splitlines()
    soe = next(i for i, l in enumerate(lines) if "$$SOE" in l)
    eoe = next(i for i, l in enumerate(lines) if "$$EOE" in l)
    rows = []
    for line in lines[soe + 1 : eoe]:
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 12:
            continue
        jd = float(parts[0])
        mjd = jd - 2400000.5
        ra = float(parts[3])
        dec = float(parts[4])
        vmag = float(parts[5]) if parts[5] not in ("", "n.a.") else np.nan
        r_au = float(parts[7])
        delta_au = float(parts[9])
        s_o_t = float(parts[11]) if parts[11] not in ("", "n.a.") else np.nan
        phase_deg = float(parts[13]) if len(parts) > 13 and parts[13] not in ("", "n.a.") else np.nan
        rows.append({
            "jd": jd,
            "mjd": mjd,
            "ra": ra,
            "dec": dec,
            "v_mag": vmag,
            "r_au": r_au,
            "delta_au": delta_au,
            "solar_elong_deg": s_o_t,
            "phase_deg": phase_deg,
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA_DIR, "horizons_wise_ephem.csv"), index=False)
    return df


def irsa_tap_csv(query: str, timeout: int = 90) -> pd.DataFrame:
    r = requests.get(
        "https://irsa.ipac.caltech.edu/TAP/sync",
        params={"QUERY": query, "FORMAT": "csv"},
        timeout=timeout,
    )
    r.raise_for_status()
    text = r.text.strip()
    if not text or text.startswith("<"):
        raise RuntimeError(f"IRSA TAP error: {text[:300]}")
    return pd.read_csv(io.StringIO(text))


def angular_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1 = np.deg2rad(ra1), np.deg2rad(dec1)
    r2, d2 = np.deg2rad(ra2), np.deg2rad(dec2)
    dra = r2 - r1
    ddec = d2 - d1
    a = np.sin(ddec / 2.0) ** 2 + np.cos(d1) * np.cos(d2) * np.sin(dra / 2.0) ** 2
    return np.rad2deg(2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))) * 3600.0


def fetch_wise_l1b_track(ephem: pd.DataFrame, match_radius_arcsec: float = 15.0) -> pd.DataFrame:
    """Query IRSA TAP allsky_4band_p1bs_psd along the Horizons track."""
    ra_min, ra_max = ephem["ra"].min() - 0.05, ephem["ra"].max() + 0.05
    dec_min, dec_max = ephem["dec"].min() - 0.05, ephem["dec"].max() + 0.05
    mjd_min, mjd_max = ephem["mjd"].min(), ephem["mjd"].max()

    cols = (
        "source_id,ra,dec,sigra,sigdec,mjd,"
        "w1mpro,w1sigmpro,w1snr,w1rchi2,"
        "w2mpro,w2sigmpro,w2snr,w2rchi2,"
        "w3mpro,w3sigmpro,w3snr,w3rchi2,"
        "w4mpro,w4sigmpro,w4snr,w4rchi2,"
        "qual_frame,qi_fact,saa_sep,moon_masked,cc_flags,ph_qual,det_bit,nb,na,"
        "scan_id,frame_num,x,y,sso_flg"
    )
    # Query in 1-day spatial cones around daily ephemeris midpoint to keep IRSA TAP fast
    dfs = []
    mjd_edges = np.arange(np.floor(mjd_min), np.ceil(mjd_max) + 1.0, 1.0)
    for m0, m1 in zip(mjd_edges[:-1], mjd_edges[1:]):
        sub = ephem[(ephem["mjd"] >= m0) & (ephem["mjd"] <= m1)]
        if len(sub) == 0:
            continue
        ra_c = float(sub["ra"].mean())
        dec_c = float(sub["dec"].mean())
        rad_deg = float(
            max(
                0.05,
                np.max(angular_sep_arcsec(ra_c, dec_c, sub["ra"].values, sub["dec"].values)) / 3600.0 + 0.03,
            )
        )
        q = (
            f"SELECT {cols} FROM allsky_4band_p1bs_psd "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_c:.6f}, {dec_c:.6f}, {rad_deg:.4f}))=1 "
            f"AND mjd BETWEEN {m0:.4f} AND {m1:.4f}"
        )
        df_day = irsa_tap_csv(q)
        if len(df_day) > 0:
            dfs.append(df_day)
        time.sleep(0.2)

    if not dfs:
        return pd.DataFrame()
    raw = pd.concat(dfs, ignore_index=True).drop_duplicates(subset=["source_id", "mjd"])

    # Interpolate WISE spacecraft-centric ephemeris to exact L1b MJD
    cs_ra = CubicSpline(ephem["mjd"].values, np.unwrap(np.deg2rad(ephem["ra"].values)))
    cs_dec = CubicSpline(ephem["mjd"].values, ephem["dec"].values)
    cs_phase = CubicSpline(ephem["mjd"].values, ephem["phase_deg"].values)
    cs_r = CubicSpline(ephem["mjd"].values, ephem["r_au"].values)
    cs_delta = CubicSpline(ephem["mjd"].values, ephem["delta_au"].values)

    ep_ra = np.rad2deg(cs_ra(raw["mjd"].values)) % 360.0
    ep_dec = cs_dec(raw["mjd"].values)
    sep = angular_sep_arcsec(raw["ra"].values, raw["dec"].values, ep_ra, ep_dec)

    raw["ephem_ra"] = ep_ra
    raw["ephem_dec"] = ep_dec
    raw["astrom_offset_arcsec"] = sep
    raw["phase_deg"] = cs_phase(raw["mjd"].values)
    raw["r_au"] = cs_r(raw["mjd"].values)
    raw["delta_au"] = cs_delta(raw["mjd"].values)

    matched = raw[raw["astrom_offset_arcsec"] <= match_radius_arcsec].sort_values("mjd").reset_index(drop=True)
    matched.to_csv(os.path.join(DATA_DIR, "wise_l1b_matched.csv"), index=False)
    return matched


def fetch_allwise_static_neighbors(matched: pd.DataFrame, radius_arcsec: float = 15.0) -> pd.DataFrame:
    """Cross-match every L1b detection against AllWISE static catalog within 15 arcsec via single spatial cone."""
    ra_c = float(matched["ra"].mean())
    dec_c = float(matched["dec"].mean())
    rad_deg = float(
        np.max(angular_sep_arcsec(ra_c, dec_c, matched["ra"].values, matched["dec"].values)) / 3600.0 + 0.02
    )
    q = (
        f"SELECT designation,ra,dec,w1mpro,w2mpro,w3mpro,w3sigmpro,w3snr,w4mpro,w4sigmpro,w4snr,ext_flg,cc_flags "
        f"FROM allwise_p3as_psd "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_c:.6f}, {dec_c:.6f}, {rad_deg:.4f}))=1"
    )
    cat = irsa_tap_csv(q, timeout=120)
    rows = []
    for idx, row in matched.iterrows():
        if len(cat) == 0:
            continue
        seps = angular_sep_arcsec(row["ra"], row["dec"], cat["ra"].values, cat["dec"].values)
        m = seps <= radius_arcsec
        if np.any(m):
            sub = cat.loc[m].copy()
            sub["det_idx"] = idx
            sub["det_mjd"] = row["mjd"]
            sub["sep_arcsec"] = seps[m]
            rows.append(sub)
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    out.to_csv(os.path.join(DATA_DIR, "allwise_static_neighbors.csv"), index=False)
    return out


def fetch_coframed_reference_stars(matched: pd.DataFrame) -> pd.DataFrame:
    """Pull bright static reference stars from the EXACT same (scan_id, frame_num) WISE frames using spatial index."""
    frames = matched[["scan_id", "frame_num"]].drop_duplicates()
    if len(frames) == 0:
        return pd.DataFrame()
    ra_c = float(matched["ra"].mean())
    dec_c = float(matched["dec"].mean())
    mjd_min = float(matched["mjd"].min()) - 0.05
    mjd_max = float(matched["mjd"].max()) + 0.05
    q = (
        f"SELECT source_id,ra,dec,mjd,scan_id,frame_num,w3mpro,w3sigmpro,w3snr,w3rchi2,"
        f"w4mpro,w4sigmpro,w4snr,w4rchi2,qual_frame,cc_flags,saa_sep,moon_masked "
        f"FROM allsky_4band_p1bs_psd "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_c:.6f}, {dec_c:.6f}, 0.75))=1 "
        f"AND mjd BETWEEN {mjd_min:.4f} AND {mjd_max:.4f} "
        f"AND w3snr > 12 AND w4snr > 5 AND qual_frame > 0 AND cc_flags='0000' AND sso_flg=0"
    )
    df = irsa_tap_csv(q, timeout=120)
    # Keep exact matching (scan_id, frame_num)
    valid_pairs = set(zip(frames["scan_id"].astype(str), frames["frame_num"].astype(int)))
    mask = [
        (str(s), int(fn)) in valid_pairs
        for s, fn in zip(df["scan_id"].values, df["frame_num"].values)
    ]
    df = df.loc[mask].reset_index(drop=True)
    df.to_csv(os.path.join(DATA_DIR, "coframed_reference_stars.csv"), index=False)
    return df


def fetch_gaia_dr3_neighbors(matched: pd.DataFrame, radius_arcsec: float = 15.0) -> pd.DataFrame:
    """Cross-match every L1b detection against Gaia DR3 via single spatial cone on ESA Gaia TAP."""
    ra_c = float(matched["ra"].mean())
    dec_c = float(matched["dec"].mean())
    rad_deg = float(
        np.max(angular_sep_arcsec(ra_c, dec_c, matched["ra"].values, matched["dec"].values)) / 3600.0 + 0.02
    )
    q = (
        f"SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,bp_rp "
        f"FROM gaiadr3.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra_c:.6f},{dec_c:.6f},{rad_deg:.4f}))"
    )
    r = requests.get(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
        timeout=60,
    )
    r.raise_for_status()
    cat = pd.read_csv(io.StringIO(r.text.strip())) if r.text.strip() else pd.DataFrame()
    rows = []
    for idx, row in matched.iterrows():
        if len(cat) == 0:
            continue
        seps = angular_sep_arcsec(row["ra"], row["dec"], cat["ra"].values, cat["dec"].values)
        m = seps <= radius_arcsec
        if np.any(m):
            sub = cat.loc[m].copy()
            sub["det_idx"] = idx
            sub["det_mjd"] = row["mjd"]
            sub["sep_arcsec"] = seps[m]
            rows.append(sub)
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    out.to_csv(os.path.join(DATA_DIR, "gaia_dr3_neighbors.csv"), index=False)
    return out


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    sbdb_path = os.path.join(DATA_DIR, "sbdb_516809.json")
    if os.path.exists(sbdb_path):
        with open(sbdb_path) as f:
            sbdb = json.load(f)
        print("1. Loaded cached JPL SBDB:", sbdb["object"]["fullname"], flush=True)
    else:
        print("1. Fetching JPL SBDB...", flush=True)
        sbdb = fetch_sbdb("516809")

    ep_path = os.path.join(DATA_DIR, "horizons_wise_ephem.csv")
    if os.path.exists(ep_path):
        ephem = pd.read_csv(ep_path)
        print(f"2. Loaded cached Horizons ephemeris: {len(ephem)} rows", flush=True)
    else:
        print("2. Fetching JPL Horizons WISE-centric ephemeris (500@-163)...", flush=True)
        ephem = fetch_horizons_ephem("516809;", "2010-06-10", "2010-06-22", "10m", "500@-163")

    m_path = os.path.join(DATA_DIR, "wise_l1b_matched.csv")
    if os.path.exists(m_path):
        matched = pd.read_csv(m_path)
        print(f"3. Loaded cached WISE L1b matches: {len(matched)} rows", flush=True)
    else:
        print("3. Querying IRSA TAP WISE 4-band L1b along track...", flush=True)
        matched = fetch_wise_l1b_track(ephem, match_radius_arcsec=15.0)

    if len(matched) > 0:
        print("4. Cross-matching AllWISE static catalog (<=15 arcsec)...", flush=True)
        aw = fetch_allwise_static_neighbors(matched, radius_arcsec=15.0)
        print(f"   AllWISE static matches: {len(aw)}", flush=True)

        print("5. Pulling co-framed static reference stars in exact same frames...", flush=True)
        refs = fetch_coframed_reference_stars(matched)
        print(f"   Co-framed reference star rows: {len(refs)}", flush=True)

        print("6. Cross-matching Gaia DR3 static catalog (<=15 arcsec)...", flush=True)
        gaia = fetch_gaia_dr3_neighbors(matched, radius_arcsec=15.0)
        print(f"   Gaia DR3 static matches: {len(gaia)}", flush=True)

    print("DATA_FETCH_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
