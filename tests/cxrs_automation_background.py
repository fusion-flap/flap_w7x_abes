#!/usr/bin/env python3
"""Run CXRS temperature fits with sideband and optional beam-off controls."""

import argparse
import warnings

import matplotlib.pyplot as plt
import numpy as np

from flap_w7x_abes import spectra
from flap_w7x_abes.tests.test_cxrs_automation import automated_cxrs_calculation


def _full_windows(start, stop, duration):
    count = int(np.floor((stop - start) / duration + 1e-10))
    edges = start + duration * np.arange(max(count, 0) + 1)
    return np.column_stack((edges[:-1], edges[1:]))


def _window_means(times, residuals, windows, valid_frames=None):
    """Average each band over common half-open windows and require two samples."""
    if valid_frames is None:
        valid_frames = np.ones(times.size, dtype=bool)
    means = np.full((len(windows), residuals.shape[1]), np.nan)
    for i, (start, stop) in enumerate(windows):
        samples = residuals[valid_frames & (times >= start) & (times < stop)]
        if len(samples) >= 2:
            means[i] = samples.mean(axis=0)
    return means


def _interpolated_residuals(times, intensities):
    """Subtract interpolated odd-index backgrounds from bracketed even frames."""
    signal = np.arange(2, len(times) - 1, 2)
    left = signal - 1
    right = signal + 1
    weight = (times[signal] - times[left]) / (times[right] - times[left])
    background = intensities[left] + weight[:, None] * (
        intensities[right] - intensities[left]
    )
    return times[signal], intensities[signal] - background, times[left], times[right]


def _band_intensities(raw, wavelength, bands):
    intensities = np.full((len(raw), len(bands)), np.nan)
    for index, (start, stop) in enumerate(bands):
        pixels = (wavelength >= start) & (wavelength <= stop)
        if wavelength.min() <= start < stop <= wavelength.max() and pixels.sum() >= 2:
            intensities[:, index] = raw[:, pixels].mean(axis=1)
    return intensities


def _range(values, name):
    start, stop = values
    if not np.all(np.isfinite(values)) or start >= stop:
        raise ValueError(f"{name} requires finite bounds in increasing order.")
    return start, stop


class CXRSBackgroundAnalysis(automated_cxrs_calculation):
    """Screen temperature fits against background residuals in the same windows."""

    def __init__(
        self, exp_id, *, control_bands=None, beam_off=None, background_limit=1.0,
        signal_threshold=3.0, time_resolution=1.0, plot=True, diagnostics_only=False,
        wavelength_setting=None,
    ):
        for name, value in (
            ("background_limit", background_limit),
            ("signal_threshold", signal_threshold),
            ("time_resolution", time_resolution),
        ):
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive.")
        self.control_bands = (
            None if control_bands is None
            else tuple(_range(band, "Control band") for band in control_bands)
        )
        self.beam_off = None if beam_off is None else _range(beam_off, "Beam-off interval")
        self.background_limit = background_limit
        self.plot = plot
        self.diagnostics_only = diagnostics_only
        self.signal_threshold = signal_threshold
        super().__init__(exp_id, temp_resolution=time_resolution, wavelength_setting=wavelength_setting)

    def plot_lightprofile(self):
        self._spectra = spectra(self.exp_id, campaign=self.campaign, spatcal=True)
        self._spectra.wavelength_calibration(
            man=True, grid=self.grating, wavelength_setting=self.wavelength_setting
        )
        data = self._spectra.dataobj
        times = data.coordinate("Time", options={"Change only": True})[0].reshape(-1)
        if len(times) < 5 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
            raise ValueError("CXRS requires at least five frames with increasing timestamps.")
        wavelengths = data.get_coordinate_object("Wavelength").values
        roi_labels = data.get_coordinate_object("ROI").values
        self.active_roi = [int(str(roi).removeprefix("P0")) for roi in roi_labels]

        if self.control_bands is None:
            width = self.wstop - self.wstart
            gap = 0.25
            self.control_bands = (
                (self.wstart - gap - width, self.wstart - gap),
                (self.wstop + gap, self.wstop + gap + width),
            )
        if not self.control_bands or any(
            start <= self.wstop and stop >= self.wstart
            for start, stop in self.control_bands
        ):
            raise ValueError("Provide control bands outside the fitted line interval.")
        bands = ((self.wstart, self.wstop), *self.control_bands)
        print(f"Line band (nm): {bands[0]}; control bands (nm): {self.control_bands}")

        self.windows = _full_windows(
            max(self.eval_tstart, times[0]), min(self.eval_tstop, times[-1]),
            self.temp_resolution,
        )
        if not len(self.windows):
            raise ValueError("There is no full evaluation window within the CXRS recording.")
        self.time_values = self.windows.mean(axis=1)
        self.beam_off_windows = None
        if self.beam_off is not None:
            start, stop = self.beam_off
            self.beam_off_windows = _full_windows(
                max(start, times[0]), min(stop, times[-1]), self.temp_resolution
            )
            if not len(self.beam_off_windows):
                raise ValueError("The beam-off range contains no full recorded evaluation window.")
        else:
            print("Beam-off reference: no interval supplied.")

        measurements, references = [], []
        for index, wavelength in enumerate(wavelengths):
            intensities = _band_intensities(data.data[:, index, :], wavelength, bands)
            sample_times, residuals, left, right = _interpolated_residuals(times, intensities)
            measurements.append(_window_means(sample_times, residuals, self.windows))
            if self.beam_off_windows is not None:
                # Both interpolation frames must also belong to the beam-off range.
                inside = (left >= self.beam_off[0]) & (right < self.beam_off[1])
                reference = _window_means(
                    sample_times, residuals[:, :1], self.beam_off_windows, inside
                )
                references.append(reference[:, 0])

        measurements = np.asarray(measurements)
        self.signal_matrix = measurements[:, :, 0]
        self.control_signal_matrix = measurements[:, :, 1:]
        self.background_residual = np.max(np.abs(self.control_signal_matrix), axis=2)
        self.beam_off_residual_matrix = None
        if self.beam_off_windows is not None:
            self.beam_off_residual_matrix = np.asarray(references)
            reference = np.max(
                np.where(np.isfinite(self.beam_off_residual_matrix),
                         np.abs(self.beam_off_residual_matrix), -np.inf),
                axis=1,
            )
            reference[~np.isfinite(reference)] = np.nan
            self.background_residual = np.maximum(self.background_residual, reference[:, None])
        self.background_ratio = np.full_like(self.signal_matrix, np.nan)
        np.divide(
            self.background_residual, np.abs(self.signal_matrix),
            out=self.background_ratio, where=self.signal_matrix != 0,
        )

    def calc_temperature_profile(self):
        self.temp_matrix = np.full_like(self.signal_matrix, np.nan)
        self.fit_status = np.full(self.signal_matrix.shape, "low signal", dtype="<U24")
        self.fit_status[~np.isfinite(self.signal_matrix)] = "missing line signal"
        candidates = self.signal_matrix > self.signal_threshold
        assessed = np.isfinite(self.background_ratio)
        suspect = assessed & (self.background_ratio >= self.background_limit)
        self.fit_status[candidates & ~assessed] = "control unavailable"
        self.fit_status[candidates & suspect] = "background comparable"
        eligible = candidates & assessed & ~suspect
        if self.beam_off is not None:
            overlaps = (self.windows[:, 0] < self.beam_off[1]) & (
                self.windows[:, 1] > self.beam_off[0]
            )
            eligible[:, overlaps] = False
            self.fit_status[:, overlaps] = "beam-off reference"

        if self.fittype is None:
            self.fit_status[eligible] = "no fit model"
            print(f"No ion temperature fit model for the {self.wavelength_setting:g} nm preset.")
        elif self.diagnostics_only:
            self.fit_status[eligible] = "ready to fit"
        else:
            self._fit_eligible_windows(eligible)
        for status, count in zip(*np.unique(self.fit_status, return_counts=True)):
            print(f"{status}: {count}")
        if self.plot:
            self.plot_background_diagnostics()

    def _fit_eligible_windows(self, eligible):
        for row, column in np.argwhere(eligible):
            roi = self.active_roi[row]
            start, stop = self.windows[column]
            self.fit_status[row, column] = "fit failed"
            try:
                solution, _ = self._spectra.tempfit(
                    self.fittype, roi, self.wstart, self.wstop,
                    self.mu, self.kbt, self.A, self.dslit,
                    start, stop, self.backg, self.itern, plots=False, calc_err=False,
                )
                center, temperature, _ = solution.x
                if not solution.success or not np.isfinite(solution.x).all():
                    warnings.warn(f"ROI {roi}, {start:g}–{stop:g} s: {solution.message}")
                elif not self.wstart <= center <= self.wstop:
                    self.fit_status[row, column] = "line center outside band"
                    warnings.warn(
                        f"ROI {roi}, {start:g}–{stop:g} s: fitted center {center:g} nm "
                        "lies outside the fitted wavelength band."
                    )
                else:
                    self.temp_matrix[row, column] = temperature
                    self.fit_status[row, column] = "fitted"
            except Exception as error:
                warnings.warn(f"ROI {roi}, {start:g}–{stop:g} s: {error}")

    def plot_background_diagnostics(self):
        extent = (self.windows[0, 0], self.windows[-1, 1], -0.5, len(self.active_roi) - 0.5)
        ratio = np.where(self.signal_matrix > self.signal_threshold, self.background_ratio, np.nan)
        limit = np.max(np.abs(self.signal_matrix[np.isfinite(self.signal_matrix)]), initial=0) or 1
        panels = [
            (self.signal_matrix, "Line residual [a.u.]",
             {"cmap": "coolwarm", "vmin": -limit, "vmax": limit}),
            (ratio, "Background / line residual",
             {"cmap": "magma", "vmin": 0, "vmax": 2 * self.background_limit}),
        ]
        if not self.diagnostics_only and self.fittype is not None:
            panels.append((self.temp_matrix, "Ion temperature [eV]", {"cmap": "viridis"}))
        fig, axes = plt.subplots(len(panels), 1, figsize=(10, 3 * len(panels)),
                                 sharex=True, sharey=True, layout="constrained")
        for axis, (values, label, options) in zip(axes, panels):
            image = axis.imshow(values, origin="lower", extent=extent, aspect="auto",
                                interpolation="nearest", **options)
            fig.colorbar(image, ax=axis, label=label, extend="max" if axis is axes[1] else "neither")
            rows = np.arange(0, len(self.active_roi), max(1, len(self.active_roi) // 10))
            axis.set_yticks(rows, [self.active_roi[row] for row in rows])
            axis.set_ylabel("ROI")
        axes[-1].set_xlabel("Time [s]")
        fig.suptitle(self.exp_id)
        plt.show()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exp_id", help="W7-X experiment ID")
    parser.add_argument("--wavelength-setting", type=float, metavar="NM",
                        help="Override the archived spectrometer wavelength setting")
    parser.add_argument("--control-band", nargs=2, type=float, action="append",
                        metavar=("START_NM", "STOP_NM"), help="Repeat for each line-free band")
    parser.add_argument("--beam-off", nargs=2, type=float, metavar=("START_S", "STOP_S"),
                        help="Independently verified interval with plasma and no beam")
    parser.add_argument("--background-limit", type=float, default=1.0,
                        help="Maximum allowed background-to-line ratio (default: 1)")
    parser.add_argument("--signal-threshold", type=float, default=3.0)
    parser.add_argument("--time-resolution", type=float, default=1.0, metavar="SECONDS")
    parser.add_argument("--diagnostics-only", action="store_true",
                        help="Calculate background diagnostics without fitting temperatures")
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    CXRSBackgroundAnalysis(
        args.exp_id, control_bands=args.control_band, beam_off=args.beam_off,
        background_limit=args.background_limit, signal_threshold=args.signal_threshold,
        time_resolution=args.time_resolution, plot=not args.no_plot,
        diagnostics_only=args.diagnostics_only, wavelength_setting=args.wavelength_setting,
    )


if __name__ == "__main__":
    main()
