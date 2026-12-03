"""Discovers sessions and loads one session's position tracking + Kilosort/phy
cluster data (both brain regions). Place fields themselves are computed by
place_field_worker.py, since that's slow enough to want a background thread.
"""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import config, place_field


@dataclass
class ClusterInfo:
    cluster_id: int      # original Kilosort/phy cluster id
    region: str            # 'hc' or 'ob'
    label: str              # 'good' or 'mua'
    best_channel: int | None
    n_spikes: int           # whole-session spike count
    spike_times_ms: np.ndarray  # ephys-clock ms, whole session (not yet window-restricted)

    # from cbm-ssi's ssi.csv (NaN if absent):
    si: float = float('nan')           # bits/spike, search epoch
    ssi: float = float('nan')          # z-score of si against the circular shuffles
    p_value: float = float('nan')      # empirical p from the shuffles
    null_mean: float = float('nan')    # of the shuffles' SI
    null_sd: float = float('nan')

    # filled in by place_field_worker.py (whole session, for the plots):
    rate_map: np.ndarray | None = None
    rate_map_upsampled: np.ndarray | None = None
    spike_hist: np.ndarray | None = None      # raw spike-count histogram (reference's panel [0,2])
    spike_x: np.ndarray | None = None
    spike_y: np.ndarray | None = None


def discover_sessions(data_root: Path):
    """(animal, session, events_path, hc_dir, ob_dir) tuples for every
    session with events.csv and at least one region's spike_times.npy.
    hc_dir/ob_dir are None when that region has no kilosort output here."""
    sessions = []
    events_root = data_root / config.EVENTS_SUBDIR
    if not events_root.is_dir():
        return sessions
    for animal_dir in sorted(events_root.iterdir()):
        if not animal_dir.is_dir():
            continue
        for sess_dir in sorted(animal_dir.iterdir()):
            events_path = sess_dir / config.EVENTS_GLOB
            if not events_path.exists():
                continue

            region_dirs = {}
            for key, subdir, _label in config.REGIONS:
                region_dir = data_root / subdir / animal_dir.name / sess_dir.name
                if (region_dir / 'spike_times.npy').exists():
                    region_dirs[key] = region_dir

            if not region_dirs:
                continue
            sessions.append((animal_dir.name, sess_dir.name, events_path,
                              region_dirs.get('hc'), region_dirs.get('ob')))
    return sessions


def _read_label_column(path: Path) -> dict:
    """Read a phy cluster_*.tsv label file into {cluster_id: label}, using
    whichever of 'group'/'KSLabel' is actually the header - cluster_group.tsv
    is headed 'KSLabel' (and lists every cluster) until someone actually
    curates in phy, at which point it's headed 'group' and lists only the
    clusters that were manually reviewed."""
    df = pd.read_csv(path, sep='\t')
    label_col = 'group' if 'group' in df.columns else 'KSLabel'
    return dict(zip(df['cluster_id'].astype(int), df[label_col]))


def load_region_clusters(region_dir: Path, region_key: str) -> list[ClusterInfo]:
    """Load one region's Kilosort/phy output, keeping only clusters labeled
    per config.INCLUDE_LABELS with at least config.MIN_SPIKES spikes.

    Deliberately does not use cluster_info.tsv - that file is only written
    once a session has been manually opened in phy (verified: several
    sessions here never have it). cluster_KSLabel.tsv (automatic, always
    present) is the base label; cluster_group.tsv overrides it per-cluster
    wherever that file is actually headed 'group' (i.e. curation happened),
    so every cluster ends up labeled good/mua/noise with 'noise' only ever
    coming from manual curation.
    """
    spike_times = np.load(region_dir / 'spike_times.npy').flatten()
    spike_clusters = np.load(region_dir / 'spike_clusters.npy').flatten()
    templates = np.load(region_dir / 'templates.npy')

    labels = _read_label_column(region_dir / 'cluster_KSLabel.tsv')
    group_path = region_dir / 'cluster_group.tsv'
    if group_path.exists():
        group_df = pd.read_csv(group_path, sep='\t')
        if 'group' in group_df.columns:
            labels.update(dict(zip(group_df['cluster_id'].astype(int), group_df['group'])))

    clusters = []
    for cluster_id, label in labels.items():
        if label not in config.INCLUDE_LABELS:
            continue

        mask = spike_clusters == cluster_id
        n_spikes = int(mask.sum())
        if n_spikes < config.MIN_SPIKES:
            continue

        cluster_spike_times_ms = spike_times[mask] / (config.SAMPLING_RATE_HZ / 1000.0)

        best_channel = None
        if cluster_id < len(templates):
            template = templates[cluster_id]
            best_channel = int(np.argmax(np.max(np.abs(template), axis=0)))

        clusters.append(ClusterInfo(
            cluster_id=cluster_id, region=region_key, label=label,
            best_channel=best_channel, n_spikes=n_spikes,
            spike_times_ms=cluster_spike_times_ms,
        ))
    return clusters


def _load_ssi(events_path: Path, animal: str, session: str, region: str) -> dict | None:
    """{cluster_id: scores} of one region from cbm-ssi's ssi.csv, or None if
    it isn't there (e.g. the session hasn't been scored yet)."""
    data_root = events_path.parent.parents[2]
    path = data_root / f'{region}{config.STATS_SUFFIX}' / animal / session / config.SSI_FILE
    if not path.exists():
        return None
    columns = {'si': 'si', 'ssi': 'ssi', 'p_empirical': 'p_value',
               'si_null_mean': 'null_mean', 'si_null_sd': 'null_sd'}
    df = pd.read_csv(path)
    table = df[[c + config.SSI_SUFFIX for c in columns]].set_axis(list(columns.values()), axis=1)
    table['n_spikes'] = df['n_spikes']
    return dict(zip(df['unit_id'].astype(int), table.to_dict('records')))


def _has_phy_curation_file(region_dir: Path) -> bool:
    """cluster_info.tsv is only written once a session has been manually
    opened in phy - its absence means the region's cluster labels are
    Kilosort's automatic KSLabel only, never reviewed by a person."""
    return (region_dir / 'cluster_info.tsv').exists()


class ClusterSessionData:
    def __init__(self, animal: str, session: str, events_path: Path,
                 hc_dir: Path | None, ob_dir: Path | None):
        self.animal = animal
        self.session = session
        self.events_path = events_path

        x_col, y_col = f'{config.POSITION_POINT}_x', f'{config.POSITION_POINT}_y'
        events = pd.read_csv(events_path, usecols=lambda c: c in
                              {config.TIMESTAMP_COLUMN, x_col, y_col})
        events = events.dropna(subset=[config.TIMESTAMP_COLUMN, x_col, y_col])
        events = events.sort_values(config.TIMESTAMP_COLUMN)

        self.frame_ms = events[config.TIMESTAMP_COLUMN].to_numpy(dtype=float)
        self.x = events[x_col].to_numpy(dtype=float)
        self.y = events[y_col].to_numpy(dtype=float)

        # Bin edges tile the known fixed arena extent (not the tracked
        # positions' own min/max), so they're the same across every session
        # and shared across every cluster here.
        self.x_edges, self.y_edges = place_field.make_bin_edges(
            config.ARENA_X_RANGE_PX, config.ARENA_Y_RANGE_PX, config.BIN_SIZE_PX)
        self.occupancy_time, _ = place_field.compute_occupancy(
            self.frame_ms, self.x, self.y, self.x_edges, self.y_edges)

        # Region keys present but missing phy's manually-curated cluster_info.tsv
        # (labels for these come from Kilosort's automatic KSLabel only) -
        # surfaced as a flag in the UI.
        self.uncurated_regions: list[str] = []

        # Regions without an ssi.csv, or with one from another spike sorting
        # (a cluster missing from it, or with another spike count).
        self.unscored_regions: list[str] = []
        self.stale_regions: list[str] = []

        self.clusters: list[ClusterInfo] = []
        for key, region_dir in (('hc', hc_dir), ('ob', ob_dir)):
            if region_dir is None:
                continue
            clusters = load_region_clusters(region_dir, key)
            self.clusters += clusters
            self._attach_ssi(clusters, key)
            if not _has_phy_curation_file(region_dir):
                self.uncurated_regions.append(key)

    def _attach_ssi(self, clusters: list[ClusterInfo], region: str):
        """Fill in the clusters' SI/SSI from ssi.csv. A cluster whose spike
        count differs from the file's keeps NaN rather than an old score."""
        scores = _load_ssi(self.events_path, self.animal, self.session, region)
        if scores is None:
            if clusters:
                self.unscored_regions.append(region)
            return
        stale = False
        for cluster in clusters:
            row = scores.get(cluster.cluster_id)
            if row is None or row['n_spikes'] != cluster.n_spikes:
                stale = True
                continue
            for name in ('si', 'ssi', 'p_value', 'null_mean', 'null_sd'):
                setattr(cluster, name, float(row[name]))
        if stale:
            self.stale_regions.append(region)
