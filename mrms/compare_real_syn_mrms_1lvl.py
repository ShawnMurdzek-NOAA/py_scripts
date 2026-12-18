#!/usr/bin/env python3
"""
compare_real_syn_mrms_1lvl.py

Compare two sets of MRMS GRIB2 reflectivity observations at a given height ASL.

- Set A: Subdirectories per analysis time (YYYYMMDD-HH0000), files at top of hour.
- Set B: Single flat directory with near-top-of-hour timestamps plus extraneous
  ~15, ~30, and ~45 minute files.

Google Gemini Carbon 4 Medium with edits by Shawn Murdzek
"""

# --------------------------------------------------------------------------------------------------
# Import Modules
# --------------------------------------------------------------------------------------------------

import argparse
from datetime import datetime, timedelta
from pathlib import Path
import re
import sys

import grib2io
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np

# --------------------------------------------------------------------------------------------------
# Main Program
# --------------------------------------------------------------------------------------------------

# Matches standard MRMS timestamp token: YYYYMMDD-HHMMSS
TIMESTAMP_RE = re.compile(r"(\d{8}-\d{6})")
SUBDIR_TOP_HOUR_RE = re.compile(r"^\d{8}-\d{2}0000$")
GRIB_SUFFIXES = (".grib2", ".grb2", ".grib2.gz", ".grb2.gz")


def normalize_height_asl(height_input):
    """
    Convert user height ASL input into both meters (int) and MRMS filename token (km).

    Values <= 30 are interpreted as kilometers (e.g., 1.5 -> 1500 m, '01.50').
    Values > 30 are interpreted as meters (e.g., 1500 -> 1500 m, '01.50').
    """

    # Ensure heights are positive
    if height_input <= 0:
        raise ValueError(f"Height ASL must be positive, got {height_input}.")

    # Convert heights to m and km
    if height_input <= 30.0:
        height_km = float(height_input)
        height_m = int(round(height_km * 1000.0))
    else:
        height_m = int(round(height_input))
        height_km = height_m / 1000.0

    # Return a zero-padded string ("token") that matches MRMS convention
    height_token_km = f"{height_km:05.2f}"  # MRMS convention, e.g., '00.50', '01.50'

    return height_m, height_token_km


def parse_user_time(time_str):
    """
    Parse a user-supplied timestamp string into a datetime object.
    Supports YYYYMMDDHH, YYYYMMDD-HHMMSS, YYYYMMDDHHMMSS, and YYYYMMDD-HHMM.
    """

    cleaned = time_str.strip()
    formats = ("%Y%m%d%H", "%Y%m%d-%H%M%S", "%Y%m%d%H%M%S", "%Y%m%d-%H%M")
    for fmt in formats:
        try:
            return datetime.strptime(cleaned, fmt)
        except ValueError:
            continue

    raise ValueError(
        f"Unrecognized time format '{time_str}'. Expected YYYYMMDDHH (e.g., 2022042915) "
        f"or YYYYMMDD-HHMMSS."
    )


def is_grib2_file(path):
    """
    Return True if path is a file ending with a recognized GRIB2 suffix.
    """

    name_lower = path.name.lower()

    return path.is_file() and any(name_lower.endswith(sfx) for sfx in GRIB_SUFFIXES)


def select_file_for_height(candidates, height_token_km):
    """
    Pick the GRIB2 file matching the target height token (e.g. '_01.50_') when
    single-level files are present; fall back to a single multi-level file if only one exists.
    """

    # Find all files with the given height token
    token_matches = [
        p for p in candidates
        if f"_{height_token_km}_" in p.name or f"_{height_token_km}." in p.name
    ]

    # Return a single file or None if no files
    if len(token_matches) == 1:
        return token_matches[0]
    elif len(token_matches) > 1:
        return sorted(token_matches)[0]
    elif len(candidates) == 1:
        return candidates[0]
    else:
        return None


def discover_set_a(set_a_dir, height_token_km):
    """
    Scan Set A subdirectories formatted as YYYYMMDD-HH0000 and map valid
    top-of-the-hour datetimes to their corresponding GRIB2 file path.
    """

    found = {}

    # Check that directory exists
    if not set_a_dir.is_dir():
        raise FileNotFoundError(f"Set A directory not found: {set_a_dir}")

    # Loop over subdirectories and check for valid GRIB2 files
    for subdir in sorted(set_a_dir.iterdir()):
        if not subdir.is_dir() or not SUBDIR_TOP_HOUR_RE.match(subdir.name):
            continue

        valid_dt = datetime.strptime(subdir.name, "%Y%m%d-%H%M%S")
        candidates = [p for p in subdir.iterdir() if is_grib2_file(p)]
        if not candidates:
            continue

        chosen = select_file_for_height(candidates, height_token_km)
        if chosen is not None:
            found[valid_dt] = chosen

    return found


def discover_set_b(set_b_dir, height_token_km, tolerance_minutes=2.0):
    """
    Scan Set B single directory, filter for the target height (if encoded in filename),
    exclude ~15, ~30, and ~45 min files using tolerance_minutes around :00, and keep
    the file closest to each top of the hour.
    """

    # Check that directory exists
    if not set_b_dir.is_dir():
        raise FileNotFoundError(f"Set B directory not found: {set_b_dir}")

    # Find all GRIB2 files
    all_grib = [p for p in set_b_dir.iterdir() if is_grib2_file(p)]

    # If filenames encode height tokens (e.g. _01.50_), pre-filter to those files
    height_filtered = [
        p for p in all_grib
        if f"_{height_token_km}_" in p.name or f"_{height_token_km}." in p.name
    ]
    pool = height_filtered if height_filtered else all_grib

    # Find files closest to the analysis time
    # best_match stores the best match for each analysis time
    max_offset_sec = tolerance_minutes * 60.0
    best_match = {}
    for path in sorted(pool):

        # Extract timestamp
        match = TIMESTAMP_RE.search(path.name)
        if not match:
            continue

        file_dt = datetime.strptime(match.group(1), "%Y%m%d-%H%M%S")
        nearest_hour = (file_dt + timedelta(minutes=30)).replace(
            minute=0, second=0, microsecond=0
        )
        offset_sec = abs((file_dt - nearest_hour).total_seconds())

        # Keep only near-top-of-hour files; reject ~15, ~30, ~45 min files
        if offset_sec <= max_offset_sec:
            prev = best_match.get(nearest_hour)
            if prev is None or offset_sec < prev[0]:
                best_match[nearest_hour] = (offset_sec, path)

    return {dt: item[1] for dt, item in best_match.items()}


def read_mrms_level_1d(filepath, height_m):
    """
    Read the target height ASL GRIB2 message using grib2io and return a flattened
    1D float32 array of spatial values.
    """

    level_str = f"{height_m} m above mean sea level"

    with grib2io.open(str(filepath), mode="r", use_index=False, save_index=False) as grb:
        selected = grb.select(level=level_str)

        # Try other ways to read field
        if not selected:
            # Fallback: match numeric surface value directly or single-message file
            selected = [msg for msg in grb
                        if getattr(msg, "valueOfFirstFixedSurface", None) == height_m]
        if not selected and len(grb) == 1:
            selected = [grb[0]]
        if not selected:
            raise ValueError(f"No GRIB2 message at {height_m} m ASL found in {filepath}.")

        # Extract data
        msg = selected[0]
        raw = msg.data

        if np.ma.isMaskedArray(raw):
            # Preserve underlying -999/-99 values if present in raw.data
            underlying = np.asarray(raw.data, dtype=np.float32)
            return underlying.ravel()

        return np.asarray(raw, dtype=np.float32).ravel()


def load_paired_arrays(common_times, files_a, files_b, height_m, verbose=1):
    """
    Read paired top-of-the-hour files into 2D float32 arrays of shape (times, space).
    Pre-allocates memory after inspecting the first valid timestamp.
    """

    n_times = len(common_times)
    first_dt = common_times[0]

    # Read sample fields
    if verbose > 0:
        print(f"Reading {first_dt.strftime('%Y%m%d %H:%M:%S')}")
    sample_a = read_mrms_level_1d(files_a[first_dt], height_m)
    sample_b = read_mrms_level_1d(files_b[first_dt], height_m)

    # Check grid sizes (should be equal)
    if sample_a.size != sample_b.size:
        raise ValueError(f"Grid size mismatch at {first_dt}: "
                         f"Set A has {sample_a.size} points, Set B has {sample_b.size} points.")

    # Set up arrays to fill
    n_space = sample_a.size
    refl_a = np.empty((n_times, n_space), dtype=np.float32)
    refl_b = np.empty((n_times, n_space), dtype=np.float32)

    # Fill initial time
    refl_a[0] = sample_a
    refl_b[0] = sample_b

    # Fill all other times
    for idx in range(1, n_times):
        dt = common_times[idx]
        if verbose > 0:
            print(f"Reading {dt.strftime('%Y%m%d %H:%M:%S')}")
        arr_a = read_mrms_level_1d(files_a[dt], height_m)
        arr_b = read_mrms_level_1d(files_b[dt], height_m)

        if arr_a.size != n_space or arr_b.size != n_space:
            raise ValueError(f"Grid size changed at {dt}: expected {n_space}, "
                             f"got A={arr_a.size}, B={arr_b.size}.")
        refl_a[idx] = arr_a
        refl_b[idx] = arr_b

    return refl_a, refl_b


def count_and_mask_values(arr, sentinels=(-999), clear_air_thresh=5.0, atol=1e-4):
    """
    Count occurrences of sentinel values and clear-air values (< clear_air_thresh) in arr,
    and replace all of them with NaN in-place. Sentinels are masked first so they are not
    double-counted in the clear-air total.
    """

    sentinel_counts = {}
    for val in sentinels:
        mask = np.isclose(arr, float(val), atol=atol, rtol=0.0)
        sentinel_counts[val] = int(np.count_nonzero(mask))
        arr[mask] = np.nan

    # Remaining finite values strictly below clear_air_thresh are counted as clear-air
    with np.errstate(invalid="ignore"):
        clear_air_mask = arr < float(clear_air_thresh)
    clear_air_count = int(np.count_nonzero(clear_air_mask))
    arr[clear_air_mask] = np.nan

    return sentinel_counts, clear_air_count


def format_counts_summary(sentinel_vals, counts_a, counts_b, clear_a, clear_b, clear_air_thresh):
    """
    Build a monospaced multi-line text summary of sentinel and clear-air counts for plotting.
    """

    clear_lbl = f"< {clear_air_thresh:g} dBZ"
    lines = [
        f"{'Category':<14} {'Synthetic (Set A)':>18} {'Real (Set B)':>18}",
        "-" * 52,
    ]
    for val in sentinel_vals:
        val_str = f"Sentinel {val:g}"
        lines.append(f"{val_str:<14} {counts_a[val]:>18,d} {counts_b[val]:>18,d}")

    lines.append("-" * 52)
    lines.append(f"{'Clear-Air':<14} {clear_a:>18,d} {clear_b:>18,d}")
    lines.append(f"{f'({clear_lbl})':<14}")

    return "\n".join(lines)


def plot_histograms(refl_a, refl_b, height_m, common_times, min_dt, max_dt, sentinel_vals,
                    counts_a, counts_b, clear_a, clear_b, clear_air_thresh, output_tag,
                    bin_width=1.0):
    """
    Plot linear- and log-scale reflectivity distribution histograms for Set A and Set B,
    along with a summary panel displaying sentinel and clear-air value counts and the
    examined time range in the title.
    """

    valid_a = refl_a[np.isfinite(refl_a)]
    valid_b = refl_b[np.isfinite(refl_b)]

    if valid_a.size == 0 and valid_b.size == 0:
        raise RuntimeError("No valid finite reflectivity values remain after masking.")

    # Determine bins
    min_vals = [v.min() for v in (valid_a, valid_b) if v.size > 0]
    max_vals = [v.max() for v in (valid_a, valid_b) if v.size > 0]
    lo = np.floor(min(min_vals) / bin_width) * bin_width
    hi = np.ceil(max(max_vals) / bin_width) * bin_width + bin_width
    bins = np.arange(lo, hi + bin_width, bin_width)

    # Compute histogram
    hist_a, edges = np.histogram(valid_a, bins=bins)
    hist_b, _ = np.histogram(valid_b, bins=bins)

    # Create plot with 2 histogram panels + 1 counts summary panel
    fig = plt.figure(figsize=(16.5, 5.8), constrained_layout=True)
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.15, 1.15, 0.9], figure=fig)
    ax_lin = fig.add_subplot(gs[0, 0])
    ax_log = fig.add_subplot(gs[0, 1])
    ax_txt = fig.add_subplot(gs[0, 2])

    panels = zip((ax_lin, ax_log), (False, True), ("Linear Frequency", "Log Frequency"))
    for ax, use_log, panel_title in panels:
        ax.stairs(hist_a, edges,
                  fill=True,
                  alpha=0.35,
                  color="#1f77b4",
                  label=f"Synthetic MRMS (N={valid_a.size:,})")
        ax.stairs(hist_a, edges,
                  linewidth=1.5,
                  color="#1f77b4")
        ax.stairs(hist_b, edges,
                  fill=True,
                  alpha=0.35,
                  color="#ff7f0e",
                  label=f"Real MRMS (N={valid_b.size:,})")
        ax.stairs(hist_b, edges,
                  linewidth=1.5,
                  linestyle="--",
                  color="#d95f02")

        if use_log:
            ax.set_yscale("log")
        ax.set_title(panel_title)
        ax.set_xlabel("Reflectivity (dBZ)")
        ax.set_ylabel("Grid Point Count")
        ax.grid(True, which="both", linestyle=":", alpha=0.5)
        ax.legend(loc="upper right")

    # Populate masked counts summary panel
    ax_txt.axis("off")
    ax_txt.set_title("Masked Grid Point Counts")
    summary_text = format_counts_summary(
        sentinel_vals=sentinel_vals,
        counts_a=counts_a,
        counts_b=counts_b,
        clear_a=clear_a,
        clear_b=clear_b,
        clear_air_thresh=clear_air_thresh
    )
    ax_txt.text(
        0.5, 0.52,
        summary_text,
        transform=ax_txt.transAxes,
        fontfamily="monospace",
        fontsize=9.5,
        verticalalignment="center",
        horizontalalignment="center",
        bbox=dict(boxstyle="round,pad=0.6", facecolor="#f8f9fa", edgecolor="#cccccc")
    )

    if len(output_tag) > 0:
        ttl_tag = f" — Tag: {output_tag}"
    else:
        ttl_tag = ""

    n_times = len(common_times)
    t_start_str = common_times[0].strftime("%Y-%m-%d %H:%MZ")
    t_end_str = common_times[-1].strftime("%Y-%m-%d %H:%MZ")
    window_str = f"{min_dt.strftime('%Y%m%d%H')} to {max_dt.strftime('%Y%m%d%H')}"

    fig.suptitle(
        f"MRMS Reflectivity Distribution (>= {clear_air_thresh:g} dBZ) at {height_m} m ASL{ttl_tag}\n"
        f"Time Range: {t_start_str} to {t_end_str} "
        f"(Window: {window_str} | {n_times} Matched Hourly Analyses)",
        fontsize=11.5,
        fontweight="bold"
    )

    if len(output_tag) > 0:
        file_tag = f"_{output_tag}"
    else:
        file_tag = ""
    out_path = Path(f"mrms_refl_hist_{height_m}m{file_tag}.png")
    fig.savefig(out_path, dpi=200)
    plt.close(fig)

    return out_path


def parse_in_args(argv):
    """
    Parse CLI arguments
    """

    parser = argparse.ArgumentParser(
        description="Compare two sets of top-of-the-hour MRMS GRIB2 reflectivity observations."
    )

    # Required arguments
    parser.add_argument("--height-asl",
                        type=float,
                        required=True,
                        help="MRMS height ASL to analyze. Accepts meters (e.g., 1500) or "
                             "kilometers if <= 30 (e.g., 1.5 or 01.50).")

    parser.add_argument("--set-a",
                        type=Path,
                        required=True,
                        help="Path to MRMS Set A (synthetic MRMS) root directory containing "
                             "YYYYMMDD-HH0000 subdirectories.")

    parser.add_argument("--set-b",
                        type=Path,
                        required=True,
                        help="Path to MRMS Set B (real MRMS) single directory with near-hourly "
                             "and sub-hourly files.")

    # Optional arguments
    parser.add_argument("--min-time",
                        type=str,
                        default="2022042915",
                        help="[Optional] Minimum analysis time to examine (inclusive), formatted "
                             "as YYYYMMDDHH or YYYYMMDD-HHMMSS (default: 2022042915).")

    parser.add_argument("--max-time",
                        type=str,
                        default="2022050612",
                        help="[Optional] Maximum analysis time to examine (inclusive), formatted "
                             "as YYYYMMDDHH or YYYYMMDD-HHMMSS (default: 2022050611).")

    parser.add_argument("--clear-air-thresh",
                        type=float,
                        default=5.0,
                        help="[Optional] Clear-air reflectivity threshold in dBZ. Values strictly "
                             "less than this threshold (excluding sentinels) are counted as "
                             "clear-air and set to NaN prior to plotting (default: 5.0).")

    parser.add_argument("--output-tag",
                        type=str,
                        default="",
                        help="[Optional] Tag appended to the output histogram filename.")

    parser.add_argument("--tolerance-minutes",
                        type=float,
                        default=2.0,
                        help="[Optional] Maximum offset (minutes) from :00:00 for Set B "
                             "top-of-hour matching (default: 2.0, which excludes ~15, ~30, and "
                             "~45 min files).")

    parser.add_argument("--save-arrays",
                        action="store_true",
                        help="[Optional] Save masked (times, space) arrays to a compressed .npz "
                             "file.")

    return parser.parse_args(argv)


if __name__ == '__main__':

    start = datetime.now()
    print('\nStarting compare_real_syn_mrms_1lvl.py')
    print(f"{start.strftime('%Y%m%d %H:%M:%S')}\n")

    # Read CLI, height in m ASL, and time bounds
    args = parse_in_args(sys.argv[1:])
    height_m, height_token_km = normalize_height_asl(args.height_asl)
    min_dt = parse_user_time(args.min_time)
    max_dt = parse_user_time(args.max_time)

    if min_dt > max_dt:
        raise ValueError(
            f"--min-time ({min_dt:%Y-%m-%d %H:%MZ}) cannot be greater than "
            f"--max-time ({max_dt:%Y-%m-%d %H:%MZ})."
        )

    print(f"Examining time window: {min_dt:%Y-%m-%d %H:%MZ} to {max_dt:%Y-%m-%d %H:%MZ}")

    # Get list of files for MRMS sets A and B
    files_a = discover_set_a(args.set_a, height_token_km)
    files_b = discover_set_b(args.set_b, height_token_km, args.tolerance_minutes)

    # Determine overlapping times within [min_dt, max_dt]
    all_common_times = sorted(set(files_a.keys()) & set(files_b.keys()))
    common_times = [dt for dt in all_common_times if min_dt <= dt <= max_dt]

    if not common_times:
        print(f"No overlapping top-of-the-hour timestamps found for {height_m} m ASL "
              f"({height_token_km} km) between {min_dt:%Y-%m-%d %H:%MZ} and "
              f"{max_dt:%Y-%m-%d %H:%MZ}. "
              f"(Total discovered: Set A={len(files_a)}, Set B={len(files_b)}, "
              f"Unfiltered overlap={len(all_common_times)}).")
        raise ValueError("No overlapping timestamps in requested time window")

    print(f"Matched {len(common_times)} top-of-the-hour analyses at {height_m} m ASL "
          f"({common_times[0]:%Y-%m-%d %H:%MZ} to {common_times[-1]:%Y-%m-%d %H:%MZ}).")

    # Read reflectivity data
    refl_a, refl_b = load_paired_arrays(common_times, files_a, files_b, height_m)
    print(f"Loaded 2D arrays — Set A shape: {refl_a.shape}, Set B shape: {refl_b.shape}")

    # Count and mask sentinel values first, then clear-air values (< clear_air_thresh)
    sentinel_vals = [-999]
    counts_a, clear_a = count_and_mask_values(
        refl_a,
        sentinels=sentinel_vals,
        clear_air_thresh=args.clear_air_thresh
    )
    counts_b, clear_b = count_and_mask_values(
        refl_b,
        sentinels=sentinel_vals,
        clear_air_thresh=args.clear_air_thresh
    )

    print("\nSentinel and clear-air value counts (prior to setting to NaN):")
    print(f"{'Category':>16} | {'Set A Count':>15} | {'Set B Count':>15}")
    print("-" * 52)
    for val in sentinel_vals:
        print(f"{val:>16g} | {counts_a[val]:>15,d} | {counts_b[val]:>15,d}")
    clear_label = f"< {args.clear_air_thresh:g} dBZ"
    print("-" * 52)
    print(f"{clear_label:>16} | {clear_a:>15,d} | {clear_b:>15,d}")

    # Save arrays if desired
    if args.save_arrays:
        tag_sfx = f"_{args.output_tag}" if len(args.output_tag) > 0 else ""
        npz_path = Path(f"mrms_refl_arrays_{height_m}m{tag_sfx}.npz")
        np.savez_compressed(npz_path,
                            times=np.array([dt.strftime("%Y%m%d-%H%M%S") for dt in common_times]),
                            refl_a=refl_a,
                            refl_b=refl_b)
        print(f"\nSaved (times, space) arrays to: {npz_path}")

    # Create histogram plots
    fig_path = plot_histograms(refl_a=refl_a,
                               refl_b=refl_b,
                               height_m=height_m,
                               common_times=common_times,
                               min_dt=min_dt,
                               max_dt=max_dt,
                               sentinel_vals=sentinel_vals,
                               counts_a=counts_a,
                               counts_b=counts_b,
                               clear_a=clear_a,
                               clear_b=clear_b,
                               clear_air_thresh=args.clear_air_thresh,
                               output_tag=args.output_tag)
    print(f"\nSaved histogram comparison plot to: {fig_path}")

    end = datetime.now()
    print(f"\nDone (elapsed time = {(end - start).total_seconds()} s)")


"""
End compare_real_syn_mrms_1lvl.py
"""
