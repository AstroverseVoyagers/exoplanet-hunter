import csv
import os
import random

TARGETS_FILE = "targets.txt"
CSV_FILE = "exoplanet_results.csv"
NEW_COUNT = 350  # Plenty of fresh stars per 5.5-hour block (never runs dry)

done = set()
if os.path.exists(CSV_FILE):
    with open(CSV_FILE, "r", newline="") as f:
        for row in csv.DictReader(f):
            if row.get("Star"):
                done.add(row["Star"].strip())

new_stars = []
seen = set(done)

while len(new_stars) < NEW_COUNT:
    roll = random.random()
    if roll < 0.45:
        star = f"HD {random.randint(1, 225300)}"
    elif roll < 0.85:
        star = f"HIP {random.randint(1, 118322)}"
    else:
        star = f"TIC {random.randint(1, 470000000)}"

    if star not in seen:
        seen.add(star)
        new_stars.append(star)

with open(TARGETS_FILE, "w") as f:
    f.write("\n".join(new_stars) + "\n")

print(f"Refreshed {TARGETS_FILE} with {len(new_stars)} new stars (skipped {len(done)} already scanned).")

