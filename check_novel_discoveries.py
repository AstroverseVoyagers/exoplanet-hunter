import csv
import os
import urllib.parse
import urllib.request
import json

RESULTS_CSV = "exoplanet_results.csv"
NOVEL_CSV = "potential_discoveries.csv"
MIN_POWER = 100.0  # Filters out ultra-weak noise spikes from the top watchlist

def check_nasa_archive(tic_id):
    """Returns count of confirmed planets in NASA Exoplanet Archive for a TIC ID."""
    if not tic_id or not str(tic_id).isdigit():
        return -1
    query = f"select count(*) as cnt from ps where tic_id='TIC {tic_id}'"
    url = (
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="
        + urllib.parse.quote(query)
        + "&format=json"
    )
    try:
        with urllib.request.urlopen(url, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            return int(data[0]["cnt"]) if data else 0
    except Exception:
        return -1

if not os.path.exists(RESULTS_CSV):
    print("No exoplanet_results.csv found yet.")
    raise SystemExit(0)

novel_rows = []
with open(RESULTS_CSV, "r", newline="") as f:
    reader = csv.DictReader(f)
    for row in reader:
        status = (row.get("Status") or "").strip()
        if status != "PASS (CANDIDATE)":
            continue
        star = (row.get("Star") or "").strip()
        tic = (row.get("TIC") or "").strip()
        try:
            power = float(row.get("Power") or 0)
        except ValueError:
            power = 0.0

        nasa_count = check_nasa_archive(tic)
        if nasa_count == 0:
            priority = "HIGH (check plot + 3 sectors)" if power >= MIN_POWER else "LOW (weak power — likely noise)"
            novel_rows.append([
                star, tic, row.get("Period_d", ""), row.get("Depth", ""),
                f"{power:.2f}", row.get("R_earth", ""), row.get("Teq_K", ""),
                row.get("OddEven_sig", ""), row.get("Sec_SNR", ""),
                priority,
                f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}"
            ])

with open(NOVEL_CSV, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow([
        "Star", "TIC", "Period_d", "Depth", "Power", "R_earth",
        "Teq_K", "OddEven_sig", "Sec_SNR", "Priority", "ExoFOP_Link"
    ])
    w.writerows(novel_rows)

print(f"Saved {len(novel_rows)} unlisted candidate(s) to {NOVEL_CSV}.")
