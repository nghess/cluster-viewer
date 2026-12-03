"""Place-field math: spike alignment, occupancy/rate maps and display
upsampling. SI and SSI come from cbm-ssi's ssi.csv (session_data.py). Ported from
reference/place_field_basics.py, adapted to work directly on position
arrays (frame_ms/x/y) instead of a mtrack DataFrame, since session_data.py
already has those arrays on hand. Pure numpy/scipy - no plotting here.
"""
import numpy as np


def make_bin_edges(x_range, y_range, bin_size_px):
    """
    Spatial bin edges tiling a fixed physical extent exactly (e.g. the known
    arena bounds in config.ARENA_X_RANGE_PX/ARENA_Y_RANGE_PX), rather than
    the tracked positions' own min/max - which run slightly outside the
    arena in places (tracking noise) and would otherwise shift bin edges off
    the true (0, 0) corner and stretch them past the far wall.
    """
    def edges_for(lo, hi):
        n_bins = max(1, round((hi - lo) / bin_size_px))
        return np.linspace(lo, hi, n_bins + 1)

    return edges_for(*x_range), edges_for(*y_range)


def align_spikes(spike_times, frame_ms, x, y):
    """Nearest-tracked-frame (x, y) for each spike time."""
    idx = np.searchsorted(frame_ms, spike_times)
    idx = np.clip(idx, 1, len(frame_ms) - 1)
    left_diff = np.abs(spike_times - frame_ms[idx - 1])
    right_diff = np.abs(spike_times - frame_ms[idx])
    closest = np.where(left_diff < right_diff, idx - 1, idx)
    return x[closest], y[closest]


def compute_occupancy(frame_ms, x, y, x_edges, y_edges):
    """
    Time spent per spatial bin (seconds), from tracked positions.

    Assumes a roughly constant frame interval (uses the median of the first
    100 inter-frame gaps to convert frame counts to seconds).
    """
    occ_hist, _, _ = np.histogram2d(x, y, bins=[x_edges, y_edges])
    median_interval_ms = np.median(np.diff(frame_ms[:100]))
    time_per_frame_s = median_interval_ms / 1000.0
    occupancy_time = occ_hist * time_per_frame_s
    return occupancy_time, time_per_frame_s


def compute_rate_map(spike_x, spike_y, occupancy_time, x_edges, y_edges, min_occupancy_s):
    """
    Firing rate map (spikes/sec): spike count per bin / occupancy time per bin.
    Bins visited less than min_occupancy_s are set to NaN.
    """
    spike_hist, _, _ = np.histogram2d(spike_x, spike_y, bins=[x_edges, y_edges])
    rate_map = np.divide(
        spike_hist, occupancy_time,
        out=np.full_like(spike_hist, np.nan, dtype=float),
        where=occupancy_time >= min_occupancy_s
    )
    return rate_map, spike_hist


def upsample_rate_map(rate_map, factor=8, order=3):
    """
    Smooth zoom of a rate map for display. NaN regions stay NaN (a bin is
    considered valid in the output only if the upsampled mask is >= 0.5).
    """
    from scipy.ndimage import zoom

    valid_mask = ~np.isnan(rate_map.T)
    rate_filled = np.nan_to_num(rate_map.T, nan=0.0)
    rate_upsampled = zoom(rate_filled, factor, order=order)
    mask_upsampled = zoom(valid_mask.astype(float), factor, order=order)
    rate_upsampled[mask_upsampled < 0.5] = np.nan
    return rate_upsampled
