from pathlib import Path

# Root directory containing all session data: <DEFAULT_BASE_DIR>/<experiment>/.
# Both are editable in the GUI's data-source row; these are just the defaults.
DEFAULT_BASE_DIR = Path('E:/')

# Experiments selectable in the GUI - each a subdirectory of the base dir.
EXPERIMENTS = ['cbm-odor', 'cbm-vision', 'cbm-multisensory', 'cbm-null']
DEFAULT_EXPERIMENT = 'cbm-odor'

# Subdirectories of the data root, mirrored by <animal>/<session>/.
BONSAI_SUBDIR = 'bonsai'  # unused directly (no video needed here) - kept for parity
EVENTS_SUBDIR = 'events'  # <data_root>/events/<animal>/<session>/events.csv
HC_SUBDIR = 'hc-ks'        # <data_root>/hc-ks/<animal>/<session>/ (hippocampus)
OB_SUBDIR = 'ob-ks'        # <data_root>/ob-ks/<animal>/<session>/ (olfactory bulb)

# Brain regions to load clusters from: (key, subdir, display label).
REGIONS = [
    ('hc', HC_SUBDIR, 'HC'),
    ('ob', OB_SUBDIR, 'OB'),
]

EVENTS_GLOB = 'events.csv'

# events.csv column prefix (<POSITION_POINT>_x/_y) used for place-field
# spatial binning - the sleap-tracked centroid, not Bonsai's real-time
# bonsai_centroid (that one's for cbm-viewer's video overlay instead).
POSITION_POINT = 'nose'

# events.csv column holding position timestamps, in the *ephys* clock -
# not 'bonsai_ts' (Bonsai's wall clock). spike_times.npy is recorded on the
# ephys/Kilosort sample clock, so alignment must go through this column.
TIMESTAMP_COLUMN = 'timestamp_ms'

# Kilosort spike_times.npy sample rate (Hz), for converting samples -> ms.
SAMPLING_RATE_HZ = 30000.0

# Clusters below this whole-session spike count are excluded before place
# fields are even computed (too few spikes for a meaningful rate map).
MIN_SPIKES = 250

# Cluster labels to include (from cluster_info.tsv's 'group', falling back
# to 'KSLabel' when a cluster hasn't been manually reviewed in phy).
# 'noise' is always excluded.
INCLUDE_LABELS = ('good', 'mua')

# Known physical arena extent (pixels), used as fixed spatial bin edges.
# Tracked positions occasionally jitter slightly outside this envelope
# (SLEAP noise near the arena walls), but bins should tile the actual
# arena rather than stretch to whatever the noisy tracked extent happens
# to be for a given session.
#
# The nominal arena is 888x1968, but the tracked nose rarely reaches the
# top/bottom wall - checked across 152 sessions, the Y margin is at least
# ~28px in 151 of them (median ~41px at the bottom, ~61px at the top; one
# outlier session comes within 6px). Y is cropped by a fixed amount on each
# side (25px bottom, 35px top) so the arena box is tight to where the animal
# actually goes, without making the box itself session-dependent - X already
# fills its own bounds to within ~5-24px, so it's left uncropped.
ARENA_X_RANGE_PX = (0, 888)
ARENA_Y_RANGE_PX = (25, 1933)

# Spatial bin size in pixels for occupancy/rate maps.
BIN_SIZE_PX = 129 # 129/2.54cm 50.7/cm

# Spatial bins visited less than this many seconds are excluded (NaN in the rate map).
MIN_OCCUPANCY_S = 0.1

# Per-unit SI/SSI, from cbm-ssi's master tables (d:/code/cbm-ssi/ssi.py):
# <data_root>/<region><STATS_SUFFIX>/<animal>/<session>/<SSI_FILE>, one row per
# unit_id. Search epoch only, frames moving >= 3 cm/s. The viewer computes no
# shuffles itself. Missing file/row -> '-' in the table.
STATS_SUFFIX = '-stats'
SSI_FILE = 'ssi.csv'
# Which of ssi.csv's two sets of columns to show: '_noports' leaves out the
# water-port bins and every frame with a port poked; '' includes them.
SSI_SUFFIX = '_noports'

# Zoom factor for the display-only upsampled/smoothed rate map.
UPSAMPLE_FACTOR = 8

# colorcet colormap used for rate-map panels (see colorcet.cm for the full
# list of names, e.g. 'fire', 'bmy', 'kbc').
RATE_MAP_CMAP = 'fire'

# Trajectory & Spike Positions panel marker styling.
TRAJECTORY_COLOR = 'C0'
TRAJECTORY_MARKER_ALPHA = 0.1
SPIKE_COLOR = 'red'
SPIKE_MARKER_ALPHA = TRAJECTORY_MARKER_ALPHA  # matches the trajectory markers

# Spacing (pixels) between tick marks on every spatial Head-X/Head-Y panel -
# kept equal on both axes so distances read the same regardless of which
# axis you're looking at.
TICK_SPACING_PX = 250
