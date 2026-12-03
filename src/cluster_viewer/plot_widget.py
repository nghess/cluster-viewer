"""Matplotlib-backed display for one cluster's place field: the same
6-panel figure as reference/place_field_basics.py's plot_place_field
(trajectory+spikes, occupancy, spike counts, rate map, upsampled rate map,
SI against its shuffles), embedded in the app instead of saved to a file."""
import colorcet as cc
import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MultipleLocator
from mpl_toolkits.axes_grid1 import make_axes_locatable
from PySide6.QtWidgets import QVBoxLayout, QWidget

from . import config

# Fixed colorbar width/padding, used for every panel (real colorbar or not) -
# see _colorbar/_reserve_colorbar_space.
_COLORBAR_SIZE = '4%'
_COLORBAR_PAD = 0.08


def _colorbar(fig, ax, im, label):
    """Attaches a colorbar of a fixed width via make_axes_locatable, rather
    than fig.colorbar's own auto-sizing, so every subplot in a column
    reserves identical horizontal space - whether or not it actually has a
    colorbar. Otherwise an aspect-equal panel without one (e.g. the
    trajectory scatter or the SSI histogram) ends up wider than its
    column-mates and visually misaligned with them. Pair with
    _reserve_colorbar_space on panels with no image."""
    cax = make_axes_locatable(ax).append_axes('right', size=_COLORBAR_SIZE, pad=_COLORBAR_PAD)
    fig.colorbar(im, cax=cax, label=label)


def _reserve_colorbar_space(ax):
    """Reserves the same width a real colorbar would take (see _colorbar)
    for a panel that has none, so it still aligns with its column-mates."""
    cax = make_axes_locatable(ax).append_axes('right', size=_COLORBAR_SIZE, pad=_COLORBAR_PAD)
    cax.axis('off')


def _style_spatial_axes(ax, col, fontsize):
    """Column-based tick/label tidy-up for the 5 Head-X/Head-Y spatial
    panels (everything except the SSI histogram, which has its own distinct
    units): numeric tick labels (both axes) only appear in column 0 - every
    column keeps its tick marks, just not the numbers - the y-axis label
    only appears in column 0, and the x-axis label only in column 1 (all
    panels share the same fixed arena bounds, so repeating the numbers/
    labels on every column is redundant)."""
    ax.xaxis.set_major_locator(MultipleLocator(config.TICK_SPACING_PX))
    ax.yaxis.set_major_locator(MultipleLocator(config.TICK_SPACING_PX))
    ax.tick_params(labelsize=fontsize - 1, labelleft=(col == 0), labelbottom=(col == 0))
    ax.set_ylabel('Head Y' if col == 0 else '', fontsize=fontsize)
    ax.set_xlabel('Head X' if col == 1 else '', fontsize=fontsize)


class PlaceFieldPlot(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.figure = Figure(figsize=(12, 8))
        self.canvas = FigureCanvasQTAgg(self.figure)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.canvas)

        self._draw_placeholder()

    def _new_grid(self):
        # The figure is cleared and rebuilt from scratch on every redraw
        # (rather than reusing persistent Axes) because matplotlib's
        # colorbar keeps its own companion Axes tied to the image's Axes -
        # manually tracking/removing it across repeated clear()+imshow()
        # calls on reused Axes is fragile (breaks on the 2nd+ redraw).
        self.figure.clear()
        return GridSpec(2, 3, figure=self.figure, hspace=0.45, wspace=0.4)

    def _draw_placeholder(self):
        gs = self._new_grid()
        ax = self.figure.add_subplot(gs[:, :])
        ax.set_axis_off()
        ax.text(0.5, 0.5, "Select a cluster", ha='center', va='center',
                 transform=ax.transAxes, color='gray')
        self.canvas.draw_idle()

    def set_cluster(self, session, cluster, title: str = ""):
        if cluster is None or cluster.rate_map is None:
            self._draw_placeholder()
            return

        fontsize = 9
        extent = [session.x_edges[0], session.x_edges[-1],
                  session.y_edges[0], session.y_edges[-1]]
        gs = self._new_grid()
        fig = self.figure

        ax0 = fig.add_subplot(gs[0, 0])
        ax0.plot(session.x, session.y, 'o', ms=1, alpha=config.TRAJECTORY_MARKER_ALPHA, color=config.TRAJECTORY_COLOR)
        ax0.scatter(cluster.spike_x, cluster.spike_y, s=2, color=config.SPIKE_COLOR,
                    alpha=config.SPIKE_MARKER_ALPHA, zorder=2)
        ax0.set_xlim(extent[0], extent[1])
        ax0.set_ylim(extent[2], extent[3])
        ax0.set_aspect('equal', adjustable='box')
        ax0.set_title('Trajectory & Spike Positions', fontsize=fontsize, pad=8)
        _style_spatial_axes(ax0, col=0, fontsize=fontsize)
        _reserve_colorbar_space(ax0)

        ax1 = fig.add_subplot(gs[0, 1])
        im1 = ax1.imshow(session.occupancy_time.T, origin='lower', aspect='equal',
                          cmap='viridis', extent=extent)
        ax1.set_title('Occupancy Histogram', fontsize=fontsize, pad=8)
        _style_spatial_axes(ax1, col=1, fontsize=fontsize)
        _colorbar(fig, ax1, im1, 'Seconds')

        ax2 = fig.add_subplot(gs[0, 2])
        im2 = ax2.imshow(cluster.spike_hist.T, origin='lower', aspect='equal',
                          cmap='hot', extent=extent)
        ax2.set_title('Spike Count Histogram', fontsize=fontsize, pad=8)
        _style_spatial_axes(ax2, col=2, fontsize=fontsize)
        _colorbar(fig, ax2, im2, 'Spike Counts')

        ax3 = fig.add_subplot(gs[1, 0])
        im3 = ax3.imshow(cluster.rate_map.T, origin='lower', aspect='equal',
                          cmap=cc.cm[config.RATE_MAP_CMAP], extent=extent)
        ax3.set_title('Spike Rate Map', fontsize=fontsize, pad=8)
        _style_spatial_axes(ax3, col=0, fontsize=fontsize)
        _colorbar(fig, ax3, im3, 'Spikes/Sec')

        ax4 = fig.add_subplot(gs[1, 1])
        im4 = ax4.imshow(cluster.rate_map_upsampled, origin='lower', aspect='equal',
                          cmap=cc.cm[config.RATE_MAP_CMAP], extent=extent, interpolation='bilinear')
        ax4.set_title(f'Spike Rate Map (Upsampled {config.UPSAMPLE_FACTOR}x)', fontsize=fontsize, pad=8)
        _style_spatial_axes(ax4, col=1, fontsize=fontsize)
        _colorbar(fig, ax4, im4, 'Spikes/Sec')

        # The shuffles themselves aren't saved, only their mean and SD, so the
        # null is drawn as a normal curve with those.
        ax5 = fig.add_subplot(gs[1, 2])
        if np.isfinite(cluster.ssi) and cluster.null_sd > 0:
            mean, sd = cluster.null_mean, cluster.null_sd
            grid = np.linspace(mean - 4 * sd, mean + 4 * sd, 200)
            ax5.fill_between(grid, np.exp(-0.5 * ((grid - mean) / sd) ** 2), color='gray', alpha=0.7,
                             label='Shuffles (normal, their mean and SD)')
            ax5.axvline(cluster.si, color='red', lw=2, ls='--', label=f'SI = {cluster.si:.3f}')
            ax5.axvline(mean, color='blue', lw=1, ls=':', label=f'Null Mean = {mean:.3f}')
            ax5.axvline(mean + 3 * sd, color='green', lw=1, ls=':', label=f'3σ = {mean + 3 * sd:.3f}')
            ax5.legend(fontsize=fontsize - 2)
            frames = 'search epoch' + (', no ports' if config.SSI_SUFFIX == '_noports' else '')
            ax5.set_title(f'SSI, {frames}\n(z={cluster.ssi:.2f}, p={cluster.p_value:.3f})', fontsize=fontsize, pad=8)
        else:
            ax5.text(0.5, 0.5, 'No SSI for this cluster\n(ssi.csv)', ha='center', va='center',
                     transform=ax5.transAxes, color='gray')
            ax5.set_title('SSI', fontsize=fontsize, pad=8)
        ax5.set_xlabel('Spatial Information (bits/spike)', fontsize=fontsize)
        ax5.set_yticks([])
        ax5.tick_params(labelsize=fontsize - 1)
        _reserve_colorbar_space(ax5)

        if title:
            fig.suptitle(title, fontsize=13, fontweight='bold')
        self.canvas.draw_idle()
