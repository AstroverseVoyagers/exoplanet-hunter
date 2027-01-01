import csv
import os
import signal
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import lightkurve as lk
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.mast import Observations, Catalogs
from astroquery.gaia import Gaia

INPUT_CSV = "potential_discoveries.csv"
OUTPUT_CSV = "vetted_discoveries.csv"
PLOT_DIR = "candidate_plots"
PER_STAR_TIMEOUT_SEC = 90
os.makedirs(PLOT_DIR, exist_ok=True)

HEADERS = [
    "Star", "TIC", "Radius_Rsun", "Teff_K", "Distance_pc",
    "TESS_TPF_Count", "Kepler_Count", "K2_Count",
    "JWST_Count", "HST_Count", "Gaia_RUWE", "Binary_Flag",
    "SDE", "Centroid_Shift_px", "Centroid_Flag",
    "SIMBAD_Type", "Auto_Verdict",
    "TPF_Plot", "ExoFOP_URL"
]

EXCLUDED_STARS = {"HD 222326", "TIC 176860064", "HD 17685", "TIC 201938311"}
SIMBAD_BAD_TOKENS = ("EB", "MIRA", "PULS", "LPV", "CEP", "RR", "SB", "**", "RG", "V*", "VAR", "AGB")

class StarTimeout(Exception):
    pass

def _handle_timeout(signum, frame):
    raise StarTimeout("Per-star timeout exceeded")

def _to_float(val):
    try:
        v = float(val)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None

def vet_star(star):
    row = {h: "" for h in HEADERS}
    row["Star"] = star
    ra, dec = None, None

    try:
        tic = Catalogs.query_object(star, catalog="TIC")
        if len(tic) > 0:
            t = tic[0]
            tid = str(t["ID"])
            row["TIC"] = tid
            row["ExoFOP_URL"] = f"https://exofop.ipac.caltech.edu/tess/target.php?id={tid}"
            ra, dec = float(t["ra"]), float(t["dec"])
            row["Radius_Rsun"] = str(t["rad"]) if "rad" in tic.colnames else ""
            row["Teff_K"] = str(t["Teff"]) if "Teff" in tic.colnames else ""
            row["Distance_pc"] = str(t["d"]) if "d" in tic.colnames else ""
    except Exception as e:
        print(f"[{star}] TIC error: {e}")

    try:
        tpf_search = lk.search_targetpixelfile(star, mission="TESS")
        row["TESS_TPF_Count"] = len(tpf_search)
        if len(tpf_search) > 0:
            tpf = tpf_search[0].download()
            if tpf is not None:
                mask = tpf.pipeline_mask
                if mask is not None and mask.any():
                    ax = tpf.plot(aperture_mask=mask, mask_color="red", show_colorbar=True)
                else:
                    ax = tpf.plot(show_colorbar=True)
                ax.set_title(f"{star} — TESS Camera Pixels")
                safe = star.replace(" ", "_")
                path = os.path.join(PLOT_DIR, f"tpf_{safe}.png")
                plt.savefig(path, dpi=120, bbox_inches="tight")
                plt.close("all")
                row["TPF_Plot"] = path
                try:
                    if mask is not None and mask.any():
                        ap_flux = tpf.flux.value[:, mask]
                        total_flux = np.nansum(ap_flux, axis=1)
                        valid = np.isfinite(total_flux)
                        if valid.sum() > 20:
                            col_c, row_c = tpf.estimate_centroids(aperture_mask=mask)
                            cx = col_c.value
                            cy = row_c.value
                            thresh = np.nanpercentile(total_flux[valid], 5)
                            in_transit = valid & (total_flux <= thresh)
                            out_transit = valid & (total_flux > thresh)
                            dx = np.nanmedian(cx[in_transit]) - np.nanmedian(cx[out_transit])
                            dy = np.nanmedian(cy[in_transit]) - np.nanmedian(cy[out_transit])
                            shift = float(np.hypot(dx, dy))
                            if np.isfinite(shift):
                                row["Centroid_Shift_px"] = f"{shift:.3f}"
                                row["Centroid_Flag"] = "BG_EB_RISK" if shift > 0.5 else "CENTER_OK"
                except Exception as e:
                    print(f"[{star}] Centroid error: {e}")
    except Exception as e:
        print(f"[{star}] TPF error: {e}")

    try:
        lc_search = lk.search_lightcurve(star, mission="TESS")
        if len(lc_search) > 0:
            lc = lc_search[0].download()
            if lc is not None:
                lc = lc.remove_nans().normalize()
                bls = lc.to_periodogram(method="bls")
                power = np.asarray(bls.power.value, dtype=float)
                power = power[np.isfinite(power)]
                if len(power) > 0:
                    max_power = float(np.max(power))
                    median_power = float(np.median(power))
                    std_power = float(np.std(power))
                    if std_power > 0:
                        sde = (max_power - median_power) / std_power
                        row["SDE"] = f"{sde:.2f}"
    except Exception as e:
        print(f"[{star}] SDE error: {e}")

    for mission, key in (("Kepler", "Kepler_Count"), ("K2", "K2_Count")):
        try:
            row[key] = len(lk.search_lightcurve(star, mission=mission))
        except Exception:
            row[key] = ""

    try:
        obs = Observations.query_object(star, radius=0.01 * u.deg)
        cols = [str(c).upper() for c in obs["obs_collection"]] if len(obs) > 0 else []
        row["JWST_Count"] = cols.count("JWST")
        row["HST_Count"] = cols.count("HST")
    except Exception:
        row["JWST_Count"], row["HST_Count"] = "", ""

    try:
        if ra is not None and dec is not None:
            Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"
            Gaia.ROW_LIMIT = 1
            coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
            g = Gaia.cone_search_async(coord, radius=5 * u.arcsec).get_results()
            cname = {c.lower(): c for c in g.colnames}
            if len(g) > 0 and "ruwe" in cname:
                ruwe = float(g[0][cname["ruwe"]])
                row["Gaia_RUWE"] = f"{ruwe:.2f}"
                row["Binary_Flag"] = "POSSIBLE_BINARY" if ruwe > 1.4 else "SINGLE_OK"
    except Exception as e:
        print(f"[{star}] Gaia error: {e}")

    try:
        from astroquery.simbad import Simbad
        s = Simbad()
        s.add_votable_fields("otype")
        res = s.query_object(star)
        if res is not None and len(res) > 0:
            cname = {c.lower(): c for c in res.colnames}
            if "otype" in cname:
                row["SIMBAD_Type"] = str(res[0][cname["otype"]]).strip()
            elif "main_id" in cname:
                row["SIMBAD_Type"] = str(res[0][cname["main_id"]]).strip()
    except Exception as e:
        print(f"[{star}] SIMBAD error: {e}")

    rad = _to_float(row.get("Radius_Rsun"))
    simbad_upper = str(row.get("SIMBAD_Type", "")).upper()
    sde_val = _to_float(row.get("SDE"))
    if rad is not None and rad > 3.0:
        row["Auto_Verdict"] = "FAIL_RED_GIANT"
    elif any(tok in simbad_upper for tok in SIMBAD_BAD_TOKENS):
        row["Auto_Verdict"] = "FAIL_VARIABLE_OR_BINARY"
    elif row.get("Binary_Flag") == "POSSIBLE_BINARY":
        row["Auto_Verdict"] = "FAIL_BINARY_GAIA"
    elif row.get("Centroid_Flag") == "BG_EB_RISK":
        row["Auto_Verdict"] = "FAIL_BG_EB"
    elif row.get("Binary_Flag") == "SINGLE_OK" and row.get("Centroid_Flag") == "CENTER_OK" and sde_val is not None and sde_val >= 7.0:
        row["Auto_Verdict"] = "AUTO_PASS"
    else:
        row["Auto_Verdict"] = "NEEDS_CHECK"

    return row

def _is_goldmine_candidate(c):
    star = c.get("Star", "").strip().upper()
    if not star or star in EXCLUDED_STARS:
        return False
    r_earth = _to_float(c.get("R_earth"))
    odd_even = _to_float(c.get("OddEven_sig"))
    sec_snr = _to_float(c.get("Sec_SNR"))
    power = _to_float(c.get("Power"))
    period = _to_float(c.get("Period_d"))
    if None in (r_earth, odd_even, sec_snr, power, period):
        return False
    if not (0.8 <= r_earth <= 15.0):
        return False
    if abs(odd_even) >= 3.0:
        return False
    if abs(sec_snr) >= 4.0:
        return False
    if power < 100.0:
        return False
    if 10.60 <= period <= 10.70:
        return False
    return True

def _write_merged_csv(existing_rows):
    with open(OUTPUT_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=HEADERS)
        w.writeheader()
        for r in existing_rows.values():
            w.writerow({h: r.get(h, "") for h in HEADERS})
        f.flush()

def main():
    if not os.path.exists(INPUT_CSV):
        print(f"No {INPUT_CSV} yet — skipping deep vetting.")
        return
    with open(INPUT_CSV, newline="", encoding="utf-8") as f:
        candidates = list(csv.DictReader(f))
    if not candidates:
        print("No candidates to vet.")
        return

    existing_rows = {}
    if os.path.exists(OUTPUT_CSV):
        with open(OUTPUT_CSV, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                key = r.get("Star", "").strip().upper()
                if key:
                    merged = {h: r.get(h, "") for h in HEADERS}
                    existing_rows[key] = merged

    candidates = [c for c in candidates if _is_goldmine_candidate(c)]
    candidates.sort(key=lambda c: float(c.get("Power") or 0), reverse=True)

    use_alarm = hasattr(signal, "SIGALRM")
    if use_alarm:
        signal.signal(signal.SIGALRM, _handle_timeout)

    saved = 0
    for c in candidates:
        star = c.get("Star", "").strip()
        key = star.upper()
        if not star:
            continue
        if key in existing_rows and str(existing_rows[key].get("Auto_Verdict", "")).strip():
            print(f"[{star}] already vetted with verdict {existing_rows[key]['Auto_Verdict']} — skipping.", flush=True)
            continue
        print(f"Vetting {star}...", flush=True)
        try:
            if use_alarm:
                signal.alarm(PER_STAR_TIMEOUT_SEC)
            row = vet_star(star)
            if use_alarm:
                signal.alarm(0)
        except StarTimeout:
            if use_alarm:
                signal.alarm(0)
            print(f"[{star}] skipped after {PER_STAR_TIMEOUT_SEC}s timeout", flush=True)
            row = {h: "" for h in HEADERS}
            row["Star"] = star
            row["Binary_Flag"] = "TIMEOUT"
        except Exception as e:
            if use_alarm:
                signal.alarm(0)
            print(f"[{star}] unexpected error: {e}", flush=True)
            row = {h: "" for h in HEADERS}
            row["Star"] = star
        existing_rows[key] = row
        _write_merged_csv(existing_rows)
        saved += 1
    if saved == 0 and existing_rows:
        _write_merged_csv(existing_rows)
    print(f"Saved {saved} newly vetted candidate(s) ({len(existing_rows)} total) to {OUTPUT_CSV}.")

if __name__ == "__main__":
    main()
