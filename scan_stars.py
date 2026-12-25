import csv
import os
import random
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import lightkurve as lk
from astropy import constants as const, units as u

TARGETS_FILE = "targets.txt"
CSV_FILE = "exoplanet_results.csv"
PLOTS_DIR = "candidate_plots"

MAX_MINUTES = 330  # 5.5 hours safe limit per 6-hour block (18 hrs/day across 3 blocks)
deadline = time.time() + (MAX_MINUTES * 60)

os.makedirs(PLOTS_DIR, exist_ok=True)

HEADERS = [
    "Star", "TIC", "Pipeline", "Period_d", "Depth", "Power",
    "R_earth", "Teq_K", "OddEven_sig", "Sec_SNR", "Status", "RA", "Dec"
]

# Load already-scanned stars (and preserve existing CSV rows)
done = set()
if os.path.exists(CSV_FILE):
    with open(CSV_FILE, "r", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row.get("Star") and row.get("Status") not in ("ERROR", ""):
                done.add(row["Star"].strip())
else:
    with open(CSV_FILE, "w", newline="") as f:
        csv.writer(f).writerow(HEADERS)

# Load targets from targets.txt
queue = []
if os.path.exists(TARGETS_FILE):
    with open(TARGETS_FILE, "r") as f:
        queue = [line.strip() for line in f if line.strip() and not line.startswith("#") and line.strip() not in done]

def next_star():
    while queue:
        s = queue.pop(0)
        if s not in done:
            return s
    # Extra safety: if all 350 finish early, keep pulling fresh random stars until 5.5 hrs end
    while True:
        roll = random.random()
        if roll < 0.45:
            s = f"HD {random.randint(1, 225300)}"
        elif roll < 0.85:
            s = f"HIP {random.randint(1, 118322)}"
        else:
            s = f"TIC {random.randint(1, 470000000)}"
        if s not in done:
            return s

scanned = 0
print(f"Starting 5.5-hour block (MAX_MINUTES={MAX_MINUTES})...")

while time.time() < deadline:
    star = next_star()
    done.add(star)
    scanned += 1
    print(f"[#{scanned}] Scanning {star}...")

    try:
        search = lk.search_lightcurve(star, author="SPOC", exptime=120)
        pipeline = "SPOC"
        if len(search) == 0:
            search = lk.search_lightcurve(star, author="QLP")
            pipeline = "QLP"
        if len(search) == 0:
            row = [star, "", "NONE", "", "", "", "", "", "", "", "NO_DATA", "", ""]
        else:
            lc = search[0:1].download_all().stitch().remove_nans()
            flat = lc.flatten(window_length=401).remove_outliers(sigma_upper=4, sigma_lower=np.inf)

            tic_id = str(lc.meta.get("TICID", "unknown"))
            r_sun = float(lc.meta.get("RADIUS") or 1.0)
            t_star = float(lc.meta.get("TEFF") or 5778)
            ra_deg = lc.meta.get("RA_OBJ", "")
            dec_deg = lc.meta.get("DEC_OBJ", "")

            grid = np.linspace(0.5, 12.0, 5000)
            bls = flat.to_periodogram(method="bls", period=grid, frequency_factor=500)
            period = float(bls.period_at_max_power.value)
            t0 = bls.transit_time_at_max_power
            depth = float(bls.depth_at_max_power)
            power = float(bls.max_power)

            folded = flat.fold(period=bls.period_at_max_power, epoch_time=t0)
            t_arr, f_arr = np.asarray(folded.time.value), np.asarray(folded.flux.value)
            noise = np.nanstd(f_arr[np.abs(t_arr) > 0.15]) if np.any(np.abs(t_arr) > 0.15) else np.nanstd(f_arr)

            in_tr = np.abs(t_arr) < 0.05
            odd_pts = f_arr[in_tr & np.asarray(folded.odd_mask)]
            even_pts = f_arr[in_tr & np.asarray(folded.even_mask)]
            if len(odd_pts) >= 5 and len(even_pts) >= 5:
                d_odd, d_even = 1.0 - np.nanmean(odd_pts), 1.0 - np.nanmean(even_pts)
                err = np.sqrt((np.nanstd(odd_pts)**2 / len(odd_pts)) + (np.nanstd(even_pts)**2 / len(even_pts)))
                odd_even_sigma = abs(d_odd - d_even) / err if err > 0 else 0.0
            else:
                odd_even_sigma = 0.0

            half = flat.fold(period=bls.period_at_max_power, epoch_time=t0 + bls.period_at_max_power / 2)
            sec_pts = np.asarray(half.flux.value)[np.abs(np.asarray(half.time.value)) < 0.05]
            sec_snr = (1.0 - np.nanmean(sec_pts)) / (noise / np.sqrt(len(sec_pts))) if (len(sec_pts) >= 5 and noise > 0) else 0.0

            flags = []
            if depth >= 0.03: flags.append("TOO_DEEP")
            if odd_even_sigma > 3.0: flags.append("ODD_EVEN_FAIL")
            if sec_snr > 4.0: flags.append("SECONDARY_ECLIPSE")
            status = "PASS (CANDIDATE)" if not flags else f"FAIL ({', '.join(flags)})"

            r_earth = r_sun * np.sqrt(max(depth, 0.0)) * 109.2
            p_sec = (period * u.day).to(u.s)
            a_m = ((const.G * const.M_sun * p_sec**2) / (4 * np.pi**2)) ** (1 / 3)
            t_eq = t_star * np.sqrt((r_sun * const.R_sun).to(u.m).value / (2 * a_m.to(u.m).value)) * (0.7 ** 0.25)

            row = [
                star, tic_id, pipeline, f"{period:.4f}", f"{depth:.5f}",
                f"{power:.2f}", f"{r_earth:.2f}", f"{t_eq:.0f}",
                f"{odd_even_sigma:.2f}", f"{sec_snr:.2f}", status, ra_deg, dec_deg
            ]

            if status == "PASS (CANDIDATE)":
                fig, axes = plt.subplots(1, 2, figsize=(11, 4))
                folded.scatter(ax=axes[0], s=1)
                folded.bin(time_bin_size=10 / 60 / 24).plot(ax=axes[0], color="red", lw=2)
                axes[0].set_title(f"{star} | P={period:.4f}d | D={depth*100:.3f}%")
                half.scatter(ax=axes[1], s=1)
                half.bin(time_bin_size=10 / 60 / 24).plot(ax=axes[1], color="orange", lw=2)
                axes[1].set_title("Secondary Eclipse Check (Phase 0.5)")
                plt.tight_layout()
                plt.savefig(f"{PLOTS_DIR}/{star.replace(' ', '_')}.png", dpi=150, bbox_inches="tight")
                plt.close(fig)
            print(f"   -> {status} | P={period:.4f}d | R={r_earth:.2f} R_earth")
    except Exception as e:
        print(f"   -> ERROR: {e}")
        row = [star, "", "", "", "", "", "", "", "", "", "ERROR", "", ""]

    with open(CSV_FILE, "a", newline="") as f:
        csv.writer(f).writerow(row)
    time.sleep(2)

print(f"Block complete! Scanned {scanned} stars.")
