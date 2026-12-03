# cluster-viewer

Desktop viewer for cbm-odor sessions' spike-sorted clusters: loads a
session's hippocampus (`hc-ks`) and olfactory-bulb (`ob-ks`) Kilosort/phy
output, computes each cluster's spatial place field, and shows them in a
sortable table (by spatial information and shuffle-corrected significance).

## Setup

```
.venv\Scripts\python.exe -m pip install -r requirements.txt
```

## Run

```
.venv\Scripts\python.exe src\cluster_viewer\main.py
```

Pick an animal/session and click Load. Sessions are discovered from
`<DATA_ROOT>/<EVENTS_SUBDIR>/<animal>/<session>/events.csv` (position
tracking) paired with `<DATA_ROOT>/<HC_SUBDIR|OB_SUBDIR>/<animal>/<session>/`
(Kilosort/phy output for each brain region) - a session needs events.csv
and at least one region present. Data root and subdirectory names are set
in `src/cluster_viewer/config.py`.

## What it shows

- On Load, every `good`/`mua` cluster (per phy's `group` label, falling
  back to Kilosort's automatic `KSLabel` for clusters nobody's manually
  reviewed; `noise` is always excluded) from both regions has its place
  field computed for display: occupancy map and spatial firing-rate map, over
  the whole session, on a background thread with a progress label.
- SI (bits/spike), SSI (z-score) and p are read from cbm-ssi's master tables,
  `<DATA_ROOT>/<region>-stats/<animal>/<session>/ssi.csv`
  (`d:/code/cbm-ssi/ssi.py`), not computed here. They are for the search epoch
  only, moving >= 3 cm/s, without the water ports (`config.SSI_SUFFIX`), so
  they differ from the whole-session maps plotted beside them. A cluster
  without a row there, or whose spike count has changed since, shows `-`,
  and the status line says which region needs `ssi.py --overwrite`.
- A sortable table (Cluster, Region, Label, Channel, N Spikes, SI, SSI, p) -
  click a row to plot that cluster's trajectory+spike-position overlay and
  its rate-map heatmap.

Position tracking uses `events.csv`'s sleap-tracked `centroid_x/y` and its
`timestamp_ms` column - the *ephys*-clock timestamp (not `bonsai_ts`, which
is Bonsai's own wall clock), since spike times from `spike_times.npy` are on
the ephys/Kilosort sample clock and need to be compared against something
in that same clock domain.

## Known limitations / next steps

- `ssi.csv` holds the shuffles' mean and SD, not the shuffles, so the last
  panel draws the null as a normal curve.
- Spatial bins use a fixed pixel size (`config.BIN_SIZE_PX`, ~1cm) with
  arena bounds auto-derived from the tracked positions, rather than a fixed
  bin count or a hand-set arena rectangle.
- No cross-region or cross-session comparison views; one session's clusters
  at a time.
# cluster-viewer
