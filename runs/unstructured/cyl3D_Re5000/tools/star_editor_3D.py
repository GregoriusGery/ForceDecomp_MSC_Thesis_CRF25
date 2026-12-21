import os
import glob
import csv
import math

# =====================================================================
# USER SETTINGS
# =====================================================================
URANS_MAX_TIME = 0.2        # [s] physical time at which URANS stopped / IDDES started
DT_URANS       = 0.0000606   # [s] timestep used during the URANS phase
DT_IDDES       = 0.000042   # [s] timestep used during the IDDES phase
TIME_COLUMN    = "Physical Time (s)"
# =====================================================================

# Enough decimals to resolve the smaller timestep (+4 guard digits)
DECIMALS = int(math.ceil(-math.log10(min(DT_URANS, DT_IDDES)))) + 4

# Anchor the IDDES grid on the last URANS step that actually exists.
# STAR-CCM+ stops at the first step with time >= max time, so round UP
# (small tolerance so an exact multiple isn't pushed one step further).
T_SWITCH = round(math.ceil(URANS_MAX_TIME / DT_URANS - 1e-6) * DT_URANS, DECIMALS)


def snap(t):
    """Snap a raw time to the correct timestep grid for its phase."""
    if t <= T_SWITCH + 0.5 * DT_IDDES:
        return round(round(t / DT_URANS) * DT_URANS, DECIMALS)
    n = round((t - T_SWITCH) / DT_IDDES)
    return round(T_SWITCH + n * DT_IDDES, DECIMALS)


def step_at(t):
    """Timestep that follows time t."""
    return DT_URANS if t < T_SWITCH else DT_IDDES


def process_csv_file(input_filepath, output_dir):
    with open(input_filepath, 'r', newline='') as f:
        reader = csv.reader(f)
        try:
            headers = next(reader)
        except StopIteration:
            print(f"  -> Error: {input_filepath} is empty.")
            return False
        data_rows = list(reader)

    if not data_rows:
        print(f"  -> Warning: No data rows found in {input_filepath}.")
        return False

    # Delete 2nd column if total columns > 2
    if len(headers) > 2:
        del headers[1]
        for row in data_rows:
            if len(row) > 2:
                del row[1]

    time_idx = next((i for i, c in enumerate(headers) if c.strip() == TIME_COLUMN), -1)
    if time_idx == -1:
        print(f"  -> Error: '{TIME_COLUMN}' column not found in {input_filepath}.")
        return False

    n_urans = n_iddes = n_bumped = 0
    prev = None
    for row in data_rows:
        if len(row) <= time_idx:
            continue
        try:
            raw = float(row[time_idx])
        except ValueError:
            continue

        t = snap(raw)

        # Enforce strictly increasing time with the phase-correct step
        if prev is not None and t <= prev:
            t = round(prev + step_at(prev), DECIMALS)
            n_bumped += 1

        if t <= T_SWITCH:
            n_urans += 1
        else:
            n_iddes += 1

        row[time_idx] = repr(t)
        prev = t

    output_filepath = os.path.join(output_dir, os.path.basename(input_filepath))
    with open(output_filepath, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(headers)
        writer.writerows(data_rows)

    print(f"  -> Saved. URANS rows: {n_urans}, IDDES rows: {n_iddes}, "
          f"rows bumped to fix duplicates/order: {n_bumped}")
    if n_bumped > 0.01 * max(1, n_urans + n_iddes):
        print("  -> WARNING: >1% of rows needed bumping. Check URANS_MAX_TIME and timesteps.")
    return True


if __name__ == "__main__":
    print(f"Switch time (snapped to URANS grid): {T_SWITCH}")
    if abs(T_SWITCH - URANS_MAX_TIME) > 1e-3 * DT_URANS:
        print(f"WARNING: URANS_MAX_TIME ({URANS_MAX_TIME}) is not a multiple of DT_URANS; "
              f"using {T_SWITCH} (first URANS step >= max time) as the switch time.\n"
              f"         Check this against the last URANS time in your raw CSV.")

    output_directory = os.path.join(os.getcwd(), "edited")
    csv_files = glob.glob("*.csv")

    if not csv_files:
        print("No .csv files found in the current directory.")
    else:
        print(f"Found {len(csv_files)} .csv file(s). Starting batch process...\n")
        os.makedirs(output_directory, exist_ok=True)
        ok = 0
        for file in csv_files:
            print(f"Processing '{file}'...")
            ok += process_csv_file(file, output_directory)
        print(f"\nDone: {ok}/{len(csv_files)} files processed successfully.")