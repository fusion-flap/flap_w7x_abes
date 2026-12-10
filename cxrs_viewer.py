"""Browse individual CXRS spectra with a Matplotlib GUI."""

import argparse
from pathlib import Path
import re

import flap
import matplotlib.pyplot as plt
from matplotlib.widgets import Button, CheckButtons, RangeSlider, RectangleSelector, Slider, TextBox
import numpy as np

from flap_w7x_abes.cxrs import wavelength_grid_generator_op21, wavelength_grid_generator_op22
from flap_w7x_abes.cxrs_main import (
    _read_camera_roi_config,
    _read_shot_spectra,
    _read_spectrometer_settings,
)
from flap_w7x_abes.spatcal import ShotSpatCalCXRS


_CXRS_DATA_PATH = str(Path(__file__).resolve().with_name('cxrs_util_data'))


def _positive_wavelength(value):
    wavelength = float(value)
    if not np.isfinite(wavelength) or wavelength <= 0:
        raise ValueError('Enter a positive wavelength in nm.')
    return wavelength


def _read_spatial_calibration(data, exp_id):
    packaged_dir = Path(__file__).resolve().with_name('spatcal')
    configured_dir = Path(flap.config.get('Module W7X_ABES', 'Spatial calibration directory',
                                          default=packaged_dir)).expanduser().resolve()
    files = [path for directory in {packaged_dir, configured_dir}
             for path in directory.glob('*_cxrs_spat.cal')
             if re.fullmatch(r'\d{8}\.\d+_cxrs_spat\.cal', path.name)]
    if not files:
        raise FileNotFoundError('No CXRS spatial calibration files found.')
    latest = max(files, key=lambda path: (*map(int, path.name.split('_')[0].split('.')),
                                          path.parent == configured_dir))
    reference_shot = latest.name.split('_', 1)[0]
    calibration = ShotSpatCalCXRS(reference_shot)
    calibration.read(options={'Shot spatcal dir': str(latest.parent)})

    roi_config = _read_camera_roi_config(data, exp_id)
    roi_names = re.findall(r'\{\s*([^,{}]+?)\s*,\s*Enabled\s*,', roi_config, re.IGNORECASE)
    if len(roi_names) != data.shape[1]:
        raise ValueError(f'Archive lists {len(roi_names)} enabled ROIs for {data.shape[1]} camera rows.')
    radius_by_name = dict(zip(calibration.data['Channel name'], calibration.data['Device R']))
    radii = []
    for name in roi_names:
        number = re.fullmatch(r'(?:channel\s+|P)(\d+)', name, re.IGNORECASE)
        calibration_name = f'A.{int(number[1]):02d}' if number else name.upper()
        radii.append(radius_by_name.get(calibration_name, np.nan))
    return reference_shot, np.asarray(radii)


class CXRSSpectrumViewer:
    """Display one camera frame at a time without averaging over the shot."""

    def __init__(self, exp_id, *, wavelength_setting=None, defer_figure=False):
        self.exp_id = exp_id
        data = _read_shot_spectra(exp_id, cache_data=True, object_name=None)
        self.frames = data.data
        if self.frames.ndim != 3 or self.frames.shape[0] == 0 or self.frames.shape[2] != 1024:
            raise ValueError(f'Expected CXRS frames with 1024 pixels. Got {self.frames.shape}.')
        time_index = (slice(0, len(self.frames)), 0, 0)
        self.times = data.coordinate('Time', index=time_index)[0].reshape(-1)
        self.times = self.times - self.times[0]
        intervals = np.diff(self.times)
        # At the loop boundary, hold the last frame for one typical camera interval.
        loop_delay = np.median(intervals) if intervals.size else 0
        self.frame_delays_ms = np.maximum(1, np.rint(1000 * np.append(intervals, loop_delay))).astype(int)
        settings = _read_spectrometer_settings(data, exp_id)
        self.grating = settings['Grating']
        self.archived_wavelength = settings['Central wavelength']
        self.calibration_year = 2023 if int(exp_id[:4]) <= 2023 else 2024
        wavelength = self.archived_wavelength if wavelength_setting is None else wavelength_setting
        self.wavelength = _positive_wavelength(wavelength)
        self.channels = np.arange(1, self.frames.shape[1] + 1)
        self.spatial_order = np.array([], dtype=int)
        try:
            reference, self.radii = _read_spatial_calibration(data, exp_id)
            order = np.argsort(self.radii)
            order = order[np.isfinite(self.radii[order])]
            if len(order) < 2 or np.any(np.diff(self.radii[order]) <= 0):
                raise ValueError(f'Calibration {reference} needs at least two distinct ROI radii.')
            self.spatial_order = order
            self.spatial_note = f'R calibration {reference} ({len(self.spatial_order)}/{len(self.channels)} ROIs)'
        except (OSError, ValueError, KeyError) as error:
            self.spatial_note = f'R unavailable: {error}'

        # Fixed color limits keep changes in intensity visible during playback.
        step = max(1, len(self.frames) // 30)
        sample = self.frames[::step].astype(float)
        self.raw_limits = tuple(np.nanpercentile(sample, (1, 99)))
        previous = np.arange(0, len(self.frames) - 1, step)
        differences = self.frames[previous + 1].astype(float) - self.frames[previous]
        self.difference_limit = max(float(np.nanpercentile(abs(differences), 99)), 1.0) if previous.size else 1.0

        self.figure = None
        if not defer_figure:
            self.attach_figure()

    def attach_figure(self, figure=None):
        """Build the controls on the GUI thread, using an existing canvas if supplied."""
        if self.figure is not None:
            raise RuntimeError('The CXRS viewer already has a figure.')
        self.figure = figure if figure is not None else plt.figure(figsize=(11, 9))
        grid = self.figure.add_gridspec(2, 2, width_ratios=(30, 1), height_ratios=(2.7, 1),
                                        left=0.11, right=0.91, top=0.89, bottom=0.29,
                                        hspace=0.48, wspace=0.12)
        self.axes = self.figure.add_subplot(grid[0, 0])
        self.colorbar_axes = self.figure.add_subplot(grid[0, 1])
        self.trace_axes = self.figure.add_subplot(grid[1, 0])
        self.trace_axes.set_xlabel('Time from first frame [s]')
        self.trace_axes.set_ylabel('Sum [counts]')
        self.trace_axes.grid(alpha=0.25)
        self.trace_line, = self.trace_axes.plot([], [], color='tab:blue')
        self.time_marker = self.trace_axes.axvline(0, color='tab:orange', linewidth=1.5)
        self.scale_window_span = self.trace_axes.axvspan(0, 0, color='tab:blue', alpha=0.10, zorder=0)
        if self.figure.canvas.manager is not None:
            self.figure.canvas.manager.set_window_title(f'CXRS {self.exp_id}')
        self.figure.suptitle(f'CXRS {self.exp_id}')

        midpoint = int(np.argmin(abs(self.times - self.times[-1] / 2)))
        self.slider = Slider(self.figure.add_axes([0.17, 0.145, 0.65, 0.035]), 'Frame', 1,
                             max(2, len(self.frames)), valinit=midpoint + 1, valstep=1,
                             valfmt='%d')
        duration = self.times[-1] if self.times[-1] > 0 else 1
        self.trace_axes.set_xlim(0, duration)
        scale_window = (0.2 * duration, 0.8 * duration) if len(self.frames) >= 5 else (0, duration)
        self.scale_slider = RangeSlider(self.figure.add_axes([0.21, 0.201, 0.59, 0.029]),
                                        'Scale window [s]', 0, duration, valinit=scale_window,
                                        valfmt='%.2f')
        self.play_button = Button(self.figure.add_axes([0.1, 0.045, 0.10, 0.055]), 'Play')
        self.clear_roi_button = Button(self.figure.add_axes([0.53, 0.045, 0.09, 0.055]), 'Clear ROI')
        self.full_scale_button = Button(self.figure.add_axes([0.875, 0.045, 0.10, 0.055]), 'Full scale')
        mode_labels = ['Frame difference', 'Pixel axis']
        mode_defaults = [False, False]
        if self.spatial_order.size:
            mode_labels.append('Device R axis')
            mode_defaults.append(True)
        self.modes = CheckButtons(self.figure.add_axes([0.24, 0.025, 0.27, 0.10]),
                                  mode_labels, mode_defaults)
        self.wavelength_input = TextBox(self.figure.add_axes([0.725, 0.045, 0.12, 0.055]),
                                        'Center [nm]  ', initial=f'{self.wavelength:g}')
        self.status = self.figure.text(0.08, 0.005, '', fontsize=9)
        self.timer = self.figure.canvas.new_timer()
        self.timer.add_callback(self._advance, 1, wrap=True)
        self.playing = False
        self.mesh = None
        self.fit_band = None
        self.colorbar = None
        self.roi_bounds = None
        self.roi_axes = None
        self.roi_selector = RectangleSelector(
            self.axes, self._select_roi, button=[1], interactive=True, minspanx=3, minspany=3,
            spancoords='pixels', useblit=True,
            props={'facecolor': 'orange', 'edgecolor': 'orange', 'linewidth': 1.5, 'alpha': 0.35},
        )

        self._draw_spectrum()
        self.slider.on_changed(self._update_frame)
        self.scale_slider.on_changed(self._update_trace_scale)
        self.play_button.on_clicked(self._toggle_play)
        self.clear_roi_button.on_clicked(self._clear_roi)
        self.full_scale_button.on_clicked(lambda event: self.scale_slider.set_val((0, duration)))
        self.modes.on_clicked(self._draw_spectrum)
        self.wavelength_input.on_submit(self._set_wavelength)
        self.figure.canvas.mpl_connect('key_press_event', self._handle_key)
        self.figure.canvas.mpl_connect('button_press_event', self._seek_from_trace)
        self.figure.canvas.mpl_connect('close_event', lambda event: self.timer.stop())

    @property
    def frame_index(self):
        return min(int(self.slider.val) - 1, len(self.frames) - 1)

    def _frame(self):
        index = self.frame_index
        frame = self.frames[index]
        if self.modes.get_status()[0]:
            if index == 0:
                frame = np.ma.masked_all(frame.shape)
            else:
                frame = frame.astype(float) - self.frames[index - 1]
        if self._show_radius():
            frame = frame[self.spatial_order]
        return frame

    def _show_radius(self):
        return bool(self.spatial_order.size and self.modes.get_status()[2])

    def _draw_spectrum(self, _label=None):
        difference, pixels = self.modes.get_status()[:2]
        if pixels:
            horizontal = np.arange(self.frames.shape[2])
        elif self.calibration_year == 2023:
            horizontal = np.array([
                wavelength_grid_generator_op21(self.grating, self.wavelength, roi, _CXRS_DATA_PATH)
                for roi in self.channels
            ])
        else:
            horizontal = wavelength_grid_generator_op22(self.grating, self.wavelength, _CXRS_DATA_PATH)

        if self.mesh is not None:
            self.mesh.remove()
        if self.fit_band is not None:
            self.fit_band.remove()
            self.axes.get_legend().remove()
            self.fit_band = None
        # The older calibration can give each ROI its own wavelength grid.
        vertical = self.channels
        if self._show_radius():
            vertical = self.radii[self.spatial_order]
            if horizontal.ndim == 2:
                horizontal = horizontal[self.spatial_order]
        self.roi_rows = self.spatial_order if self._show_radius() else slice(None)
        self.roi_horizontal = horizontal
        self.roi_vertical = vertical[:, None]
        axis_mode = (pixels, self._show_radius())
        if self.roi_axes != axis_mode:
            self.roi_bounds = None
            self.roi_selector.clear()
            self.roi_axes = axis_mode
        if horizontal.ndim == 2:
            vertical = np.broadcast_to(vertical[:, None], horizontal.shape)
        low, high = (-self.difference_limit, self.difference_limit) if difference else self.raw_limits
        self.mesh = self.axes.pcolormesh(horizontal, vertical, self._frame(), shading='nearest',
                                         cmap='RdBu_r' if difference else 'viridis',
                                         vmin=low, vmax=high)
        bounds = self.mesh.get_datalim(self.axes.transData)
        x_left, x_right = bounds.intervalx
        self.axes.set_xlim(x_left, x_right)
        if not pixels and x_left < 529.75 and x_right > 528.25:
            self.fit_band = self.axes.axvspan(528.25, 529.75, facecolor='none', edgecolor='white',
                                              linestyle='--', label='C VI fit band')
            self.axes.legend(loc='upper right')
        self.axes.set_ylim(bounds.intervaly)
        self.axes.set_xlabel('Camera pixel' if pixels else 'Calibrated wavelength [nm]')
        self.axes.set_ylabel('Device R [m]' if self._show_radius() else 'Camera channel (1-based)')
        if self.colorbar is None:
            self.colorbar = self.figure.colorbar(self.mesh, cax=self.colorbar_axes)
        else:
            self.colorbar.update_normal(self.mesh)
        self.colorbar.set_label('Change from previous frame [counts]' if difference else 'Intensity [counts]')
        self._update_roi_trace()
        self._update_frame()

    def _select_roi(self, _press, _release):
        self.roi_bounds = self.roi_selector.extents
        self._update_roi_trace()

    def _clear_roi(self, _event=None):
        self.roi_bounds = None
        self.roi_selector.clear()
        self._update_roi_trace()

    def _update_roi_trace(self):
        mask = np.zeros(self.frames.shape[1:], dtype=bool)
        if self.roi_bounds is None:
            mask[self.roi_rows] = True
            title = 'All displayed pixels · drag on the spectrum to select an ROI'
        else:
            left, right, bottom, top = self.roi_bounds
            mask[self.roi_rows] = ((left <= self.roi_horizontal) & (self.roi_horizontal <= right)
                                   & (bottom <= self.roi_vertical) & (self.roi_vertical <= top))
            count = np.count_nonzero(mask)
            title = f'Selected ROI · {count:,} pixels' if count else 'Selected ROI contains no pixel centers'

        if mask.any():
            trace = np.sum(self.frames, axis=(1, 2), dtype=float, where=mask[None, :, :])
        else:
            trace = np.full(len(self.frames), np.nan)
        difference = self.modes.get_status()[0]
        if difference:
            trace = np.diff(trace, prepend=np.nan)
        self.trace_line.set_data(self.times, trace)
        self.trace_axes.set_title(title, fontsize=11)
        self.trace_axes.set_ylabel('Δ sum [counts]' if difference else 'Sum [counts]')
        self._update_trace_scale(self.scale_slider.val)

    def _update_trace_scale(self, window):
        start, stop = window
        self.scale_window_span.set_x(start)
        self.scale_window_span.set_width(stop - start)
        self.scale_window_span.set_visible(start > 0 or stop < self.scale_slider.valmax)
        trace = self.trace_line.get_ydata()
        finite = np.isfinite(trace)
        values = trace[finite & (start <= self.times) & (self.times <= stop)]
        if not values.size:
            values = trace[finite]
        if values.size:
            low, high = values.min(), values.max()
            padding = 0.08 * (high - low) if high > low else 1.0
            self.trace_axes.set_ylim(low - padding, high + padding)
        else:
            self.trace_axes.set_ylim(-1, 1)
        self.figure.canvas.draw_idle()

    def _seek_from_trace(self, event):
        if event.inaxes is self.trace_axes and event.button == 1 and not self.trace_axes.get_navigate_mode():
            self.slider.set_val(int(np.argmin(abs(self.times - event.xdata))) + 1)

    def _update_frame(self, _value=None):
        index = self.frame_index
        self.timer.interval = int(self.frame_delays_ms[index])
        self.mesh.set_array(self._frame().ravel())
        self.time_marker.set_xdata([self.times[index], self.times[index]])
        title = f'Frame {index + 1}/{len(self.frames)} · {self.times[index]:.3f} s from first frame'
        if index:
            gap_ms = 1000 * (self.times[index] - self.times[index - 1])
            title += f' · {gap_ms:g} ms since previous frame'
        self.axes.set_title(title)
        if index == 0 and self.modes.get_status()[0]:
            self.status.set_text('Frame 1 has no preceding frame.')
        else:
            self.status.set_text(f'Archive center {self.archived_wavelength:g} nm · {self.grating}'
                                 f' · Wavelength calibration {self.calibration_year} · {self.spatial_note}')
        self.figure.canvas.draw_idle()

    def _set_wavelength(self, value):
        try:
            self.wavelength = _positive_wavelength(value)
        except ValueError:
            self.status.set_text('Enter a positive wavelength in nm.')
            self.figure.canvas.draw_idle()
            return
        self._draw_spectrum()

    def _toggle_play(self, _event):
        if len(self.frames) == 1:
            return
        if self.playing:
            self.pause()
            return
        self.playing = True
        self.play_button.label.set_text('Pause')
        self.timer.start()
        self.figure.canvas.draw_idle()

    def pause(self):
        """Stop playback and leave the current frame selected."""
        if not self.playing:
            return
        self.playing = False
        self.timer.stop()
        self.play_button.label.set_text('Play')
        self.figure.canvas.draw_idle()

    def _advance(self, step, *, wrap=False):
        index = self.frame_index + step
        if wrap:
            index %= len(self.frames)
        else:
            index = min(max(index, 0), len(self.frames) - 1)
        self.slider.set_val(index + 1)

    def _handle_key(self, event):
        if self.wavelength_input.capturekeystrokes:
            return
        if event.key in ('left', 'right'):
            self._advance(-1 if event.key == 'left' else 1)
        elif event.key == ' ':
            self._toggle_play(event)
        elif event.key == 'escape':
            self._clear_roi()


def main():
    parser = argparse.ArgumentParser(description='Browse the CXRS camera frames of a W7-X shot.')
    parser.add_argument('exp_id', help='W7-X shot ID, e.g. 20261209.027')
    parser.add_argument('--wavelength-setting', type=_positive_wavelength, metavar='NM',
                        help='Initial wavelength center in nm; defaults to the archive setting')
    args = parser.parse_args()
    viewer = CXRSSpectrumViewer(args.exp_id, wavelength_setting=args.wavelength_setting)
    plt.show()
    return viewer


if __name__ == '__main__':
    main()
