import csv
import os
import requests
from urllib.parse import quote

RESULTS_CSV = "exoplanet_results.csv"
OUTPUT_CSV = "potential_discoveries.csv"
MIN_POWER = 100.0
TAP_BASE = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="

def tap_has_hit(adql):
    try:
        r = requests.get(TAP_BASE + quote(adql) + "&format=json", timeout=15)
        if r.ok:
            data = r.json()
            return isinstance(data, list) and len(data) > 0
    except Exception:
        pass
    return False

def is_known_anywhere(star, tic, ra="", dec=""):
    tic_clean = str(tic or "").replace("TIC", "").strip().split(".")[0]
    star_esc = str(star or "").replace("'", "''").strip()

    # 1) Confirmed planets by TIC ID
    if tic_clean.isdigit() and tap_has_hit(f"select top 1 pl_name from ps where tic_id = 'TIC {tic_clean}'"):
        return True, "NASA_PS_TIC"

    # 2) Confirmed planets by hostname
    if star_esc and tap_has_hit(f"select top 1 pl_name from ps where upper(hostname) = upper('{star_esc}')"):
        return True, "NASA_PS_NAME"

    # 3) TESS Objects of Interest (TOI candidates, even unconfirmed!)
    if tic_clean.isdigit() and tap_has_hit(f"select top 1 toi from toi where tid = {tic_clean}"):
        return True, "NASA_TOI"

    # 4) Sky-position cone search (catches ALL aliases like HIP 64725 = HD 115202 or K2-138)
    try:
        ra_f = float(ra)
        dec_f = float(dec)
        q_ps = f"select top 1 pl_name from ps where CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra_f},{dec_f},0.005))=1"
        if tap_has_hit(q_ps):
            return True, "NASA_PS_CONE"
        q_toi = f"select top 1 toi from toi where CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra_f},{dec_f},0.005))=1"
        if tap_has_hit(q_toi):
            return True, "NASA_TOI_CONE"
    except Exception:
        pass

    return False, "UNLISTED"

def main():
    if not os.path.exists(RESULTS_CSV):
        print(f"No {RESULTS_CSV} found.")
        return

    with open(RESULTS_CSV, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    out_headers = ["Star", "TIC", "Period_d", "Depth", "Power", "R_earth", "Teq_K", "OddEven_sig", "Sec_SNR", "Priority", "ExoFOP_Link"]
    kept = []

    for r in rows:
        status = (r.get("Status") or "").upper()
        if "PASS" not in status:
            continue
        star = (r.get("Star") or "").strip()
        tic = (r.get("TIC") or "").strip().split(".")[0]
        ra = (r.get("RA") or "").strip()
        dec = (r.get("Dec") or "").strip()
        try:
            power = float(r.get("Power") or 0)
            period = float(r.get("Period_d") or 0)
            re = float(r.get("R_earth") or 0)
        except Exception:
            continue

        # Skip obvious TESS 10.64d gap artifacts and non-planet sizes
        if 10.60 <= period <= 10.70 or re < 0.8 or re > 15.0:
            continue

        known, reason = is_known_anywhere(star, tic, ra, dec)
        if known:
            print(f"[SKIP KNOWN - {reason}] {star} (TIC {tic})")
            continue

        prio = "HIGH (check plot + 3 sectors)" if power >= MIN_POWER else "LOW (weak power)"
        kept.append({
            "Star": star,
            "TIC": tic,
            "Period_d": r.get("Period_d", ""),
            "Depth": r.get("Depth", ""),
            "Power": r.get("Power", ""),
            "R_earth": r.get("R_earth", ""),
            "Teq_K": r.get("Teq_K", ""),
            "OddEven_sig": r.get("OddEven_sig", ""),
            "Sec_SNR": r.get("Sec_SNR", ""),
            "Priority": prio,
            "ExoFOP_Link": f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}" if tic else ""
        })

    with open(OUTPUT_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=out_headers)
        w.writeheader()
        w.writerows(kept)
    print(f"Saved {len(kept)} truly unlisted candidate(s) to {OUTPUT_CSV}.")

if __name__ == "__main__":
    main()
