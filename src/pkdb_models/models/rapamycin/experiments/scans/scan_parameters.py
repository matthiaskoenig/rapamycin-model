"""Parameter scans rapamycin."""

from collections.abc import Mapping
from dataclasses import replace
from typing import Any, ClassVar, NamedTuple, NotRequired, TypedDict, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.engine import import_core
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlsim.result import ScanResult
from sbmlsim.result.scan import (
    point_band,
    point_timecourse,
    scan_dimensions,
    start_values,
)
from sbmlsim.simulation import Dimension, Scan, Simulation
from sbmlsim.units import Quantity

from pkdb_models.models.rapamycin import MODEL
from pkdb_models.models.rapamycin.experiments.base_experiment import (
    RapamycinSimulationExperiment,
)
from pkdb_models.models.rapamycin.rapamycin_pk import summarize


class ScanSpec(TypedDict):
    """Definition of a single parameter scan.

    The parameters are scanned together, with the same values (e.g. the
    activity of CYP3A4 in the intestine and in the liver); the first one is
    the x axis of the figures.
    """

    parameters: tuple[str, ...]
    default: float
    range: np.ndarray
    scale: str
    units: str
    label: str
    #: the colormap, a matplotlib colormap or the colors at positions from 0
    #: to 1 along the range
    colormap: str | list[tuple[float, str]]
    #: the labels of the ticks of the colorbar, the minimum, the default and
    #: the maximum of the range without
    ticks: NotRequired[dict[float, str]]
    #: only the metabolites depend on the parameter
    metabolites_only: NotRequired[bool]


class Panel(NamedTuple):
    """A panel of the timecourses of a scan."""

    sid: str
    #: the end of the time axis [hr]
    tend: float
    #: the distance of the ticks of the time axis [hr]
    tick: float
    #: a logarithmic axis
    log: bool


def _position(value: float, vmin: float, vmax: float) -> float:
    """Get the position of a value on a logarithmic axis from vmin to vmax."""
    return float((np.log10(value) - np.log10(vmin)) / (np.log10(vmax) - np.log10(vmin)))


def _with(values: np.ndarray, *extra: float) -> np.ndarray:
    """Get the sorted values of a scan with the values `extra` added."""
    return np.unique(np.concatenate([values, np.asarray(extra, dtype=float)]))


_CIRRHOSIS = RapamycinSimulationExperiment.cirrhosis_map
_CIRRHOSIS_COLORS = RapamycinSimulationExperiment.cirrhosis_colors
_RENAL = RapamycinSimulationExperiment.renal_map
_RENAL_COLORS = RapamycinSimulationExperiment.renal_colors
#: the diverging colormaps, whose light center is left out
_DIVERGING = {"RdBu", "PuOr"}


class RapamycinParameterScan(RapamycinSimulationExperiment):
    """Scan the effect of parameters on the pharmacokinetics of an oral dose.

    A single oral dose of 5 mg rapamycin, simulated for 28 days: the terminal
    half-life is 60 hr, and about 150 hr at the strongest CYP3A4 inhibition
    and cirrhosis of the scans, where 38 % of the AUC remain after 14 days and
    8 % after 28 days. The figures show the first day and the 14 days after
    the dose, rapamycin in whole blood (the readout of the studies) and plasma,
    its metabolites and their excretion, and the pharmacokinetic parameters of
    the non-compartmental analysis (`rapamycin_pk`) of rapamycin in whole
    blood and of the metabolites over the scanned parameter.

    In a run over the draws of the fitted parameters (`run_simulation
    pkdb_models.models.rapamycin --uncertainty`) every point of a scan is
    simulated for every draw; the figures draw the median of the draws with
    the band of their quantiles.
    """

    #: the end of the simulations [hr], 28 days
    tend = 28 * 24
    #: the end of the timecourses of the first day and of the later phase
    #: [hr]; the scan is simulated to `tend` for the pharmacokinetic parameters
    tend_day = 24
    tend_plot = 14 * 24
    #: the output times of a run over the draws [hr]: every 0.05 hr in the
    #: first day (absorption and maximum, tmax about 1 hr), every hour after
    #: it. The grid of `steps` for every draw of every point would need about
    #: 13 GB, this grid 1.1 GB.
    times_uncertainty: ClassVar[tuple[float, ...]] = tuple(
        np.unique(
            np.concatenate([np.linspace(0, 24, 481), np.linspace(24, tend, 649)])
        ).tolist()
    )
    #: the decades of the logarithmic axes of the concentrations: an
    #: induction of CYP3A4 lowers rapamycin by eight decades in 14 days, far
    #: below a limit of quantification
    log_decades = 5
    #: the oral dose of the scans [mg]
    dose_rap = 5
    #: the opacity of the bands of the draws of the fitted parameters
    band_alpha = 0.15
    #: the share of the AUC which is extrapolated above which the analysis of
    #: a point is marked
    auc_extrap_warning = 0.2

    #: the variables of the figures and of the pharmacokinetic parameters
    selections = (
        "time",
        "PODOSE_rap",
        "Carm_blood_rap",
        "Carm_rap",
        "Carm_blood_rap_m",
        "Aurine_rap_m",
        "Afeces_rap",
        "Afeces_rap_m",
        "CP_severity",
        "f_renal_function",
        "FED",
        "GU__f_abcb1",
        "GU__f_cyp3a4",
        "LI__f_cyp3a4",
        "GU__f_cyp3a5",
        "LI__f_cyp3a5",
        # the functional CYP3A5 alleles, which the CYP3A5 scan scans and the
        # figure of the scan reads back from the result
        "g_cyp3a5",
    )
    #: the concentrations of the timecourses, rapamycin in whole blood first
    concentrations: ClassVar[tuple[str, ...]] = (
        "Carm_blood_rap",
        "Carm_rap",
        "Carm_blood_rap_m",
    )
    #: the excreted amounts of the timecourses
    amounts: ClassVar[tuple[str, ...]] = ("Aurine_rap_m", "Afeces_rap", "Afeces_rap_m")

    #: the pharmacokinetic parameters of the analytes of `rapamycin_pk`
    pk_parameters: ClassVar[dict[str, tuple[str, ...]]] = {
        "rap": ("auc_inf_obs", "cmax", "tmax", "thalf", "cl_f", "vz_f"),
        "rap_m": ("auc_inf_obs", "cmax", "tmax", "thalf"),
    }
    pk_names: ClassVar[dict[str, str]] = {
        "rap": "rapamycin blood",
        "rap_m": "rapamycin metabolites blood",
    }
    pk_labels: ClassVar[Mapping[str, str]] = {
        "auc_inf_obs": "AUC",
        "cmax": "Cmax",
        "tmax": "Tmax",
        "thalf": "Half-life",
        "cl_f": "CL/F",
        "vz_f": "Vz/F",
    }
    pk_units: ClassVar[Mapping[str, str]] = {
        "auc_inf_obs": "nmole/l*hr",
        "cmax": "nmole/l",
        "tmax": "hr",
        "thalf": "hr",
        "cl_f": "l/hr",
        "vz_f": "l",
    }

    num_points = 10
    scan_map: ClassVar[dict[str, ScanSpec]] = {
        "dose_scan": {
            "parameters": ("PODOSE_rap",),
            "default": dose_rap,
            # the doses of the studies
            "range": np.array([1, 2, 3, 5, 7.5, 10, 15, 20, 25, 30, 40]),
            "scale": "linear",
            "units": "mg",
            "label": "rapamycin dose [mg]",
            "colormap": "Purples",
        },
        "food_scan": {
            "parameters": ("FED",),
            "default": 0.0,
            # fasted (0) to a high fat meal (1)
            "range": np.linspace(0, 1, num=11),
            "scale": "linear",
            "units": "dimensionless",
            "label": "fed state [-]",
            "colormap": "YlOrBr",
            "ticks": {0.0: "0\nfasted", 0.5: "0.5", 1.0: "1\nfed"},
        },
        "hepatic_scan": {
            "parameters": ("CP_severity",),
            "default": 0.0,
            # healthy and the Child-Pugh classes A, B, C (1, 2, 3) of the
            # library, 10 points as the old scan of the cirrhosis degree
            "range": np.linspace(0, 3, 10),
            "scale": "linear",
            "units": "dimensionless",
            "label": "Child-Pugh severity [-]",
            # the colors of the classes at their severity (of 0 to 3)
            "colormap": [
                (0.0, "#d0e1f2"),
                *(
                    (_CIRRHOSIS[key] / 3, _CIRRHOSIS_COLORS[key])
                    for key in (
                        "Mild cirrhosis",
                        "Moderate cirrhosis",
                    )
                ),
                (1.0, _CIRRHOSIS_COLORS["Severe cirrhosis"]),
            ],
            "ticks": {
                0.0: "0",
                _CIRRHOSIS["Mild cirrhosis"]: "CPT A",
                _CIRRHOSIS["Moderate cirrhosis"]: "CPT B",
                _CIRRHOSIS["Severe cirrhosis"]: "CPT C",
            },
        },
        "renal_scan": {
            "parameters": ("f_renal_function",),
            "default": 1.0,
            # 0.1 to 2, with the limits of the classes of the GFR
            "range": _with(
                np.array([0.1, 0.14, 0.27, 0.7, 1.4, 2.0]),
                *(v for k, v in _RENAL.items() if k != "End stage renal disease"),
            ),
            "scale": "log",
            "units": "dimensionless",
            "label": "renal function [-]",
            # the colors of the classes at their renal function (of 0.1 to 2),
            # light greens for a normal and an increased renal function
            "colormap": [
                (0.0, _RENAL_COLORS["End stage renal disease"]),
                *(
                    (_position(_RENAL[key], 0.1, 2), _RENAL_COLORS[key])
                    for key in (
                        "Severe renal impairment",
                        "Moderate renal impairment",
                        "Mild renal impairment",
                    )
                ),
                (_position(1.0, 0.1, 2), "#a1d99b"),
                (1.0, "#d9f0d3"),
            ],
            "ticks": {0.1: "0.1", 1.0: "1", 2.0: "2"},
            # rapamycin is not excreted by the kidneys
            "metabolites_only": True,
        },
        "cyp3a4_scan": {
            "parameters": ("GU__f_cyp3a4", "LI__f_cyp3a4"),
            "default": 1.0,
            # inhibition (< 1) and induction (> 1), intestine and liver
            "range": _with(np.logspace(-1, 1, num=num_points), 1.0),
            "scale": "log",
            "units": "dimensionless",
            "label": "CYP3A4 activity [-]",
            "colormap": "RdBu",
            "ticks": {0.1: "0.1\ninhibition", 1.0: "1", 10.0: "10\ninduction"},
        },
        "cyp3a5_scan": {
            "parameters": ("g_cyp3a5",),
            "default": 0.0,
            # the fraction of functional alleles of the model, *3/*3 (0) to
            # *1/*1 (1), in the intestine and the liver
            "range": np.linspace(0, 1, num=11),
            "scale": "linear",
            "units": "dimensionless",
            "label": "CYP3A5 functional alleles [-]",
            "colormap": "YlGn",
            "ticks": {0.0: "0\n*3/*3", 0.5: "0.5\n*1/*3", 1.0: "1\n*1/*1"},
        },
        "pgp_scan": {
            "parameters": ("GU__f_abcb1",),
            "default": 1.0,
            "range": _with(np.logspace(-1, 1, num=num_points), 1.0),
            "scale": "log",
            "units": "dimensionless",
            "label": "intestinal ABCB1 activity [-]",
            "colormap": "PuOr",
            "ticks": {0.1: "0.1\ninhibition", 1.0: "1", 10.0: "10\ninduction"},
        },
    }

    @override
    def simulations(self) -> dict[str, Scan]:
        scans = {}
        grid: dict[str, Any] = (
            {} if self.uncertainty is None else {"times": self.times_uncertainty}
        )
        for scan_key, scan_data in self.scan_map.items():
            # the simulation does not set what the dimension scans (the dose
            # of the dose scan), the dimension would replace it
            preinit_changes = {
                **self.default_changes(),
                "PODOSE_rap": Q(self.dose_rap, "mg"),
            }
            for parameter in scan_data["parameters"]:
                preinit_changes.pop(parameter, None)
            scans[f"scan_po_{scan_key}"] = Scan(
                simulation=Simulation(
                    time_unit="hr",
                    end=self.tend,
                    preinit_changes=preinit_changes,
                    **grid,
                ),
                dimensions=[
                    Dimension(
                        "dim_scan",
                        values={
                            parameter: Q(scan_data["range"], scan_data["units"])
                            for parameter in scan_data["parameters"]
                        },
                    ),
                ],
            )

        return scans

    def _across(self) -> str | None:
        """Get the dimension of the draws of the fitted parameters, `None` without."""
        return None if self.uncertainty is None else self.uncertainty.id

    def _scanned(self, res: ScanResult, parameter_id: str) -> Quantity:
        """Get the values of the scanned parameter at the points of the scan."""
        values = start_values(res, parameter_id)
        across = self._across()
        if across is not None:
            values = values.isel({across: 0})
        return Q(values.values, res.units[parameter_id])

    def _color_map(self, scan: ScanSpec) -> list[tuple[float, str]]:
        """Get the colormap of a scan, its colors at positions from 0 to 1.

        The scans of the cirrhosis and of the renal function have the colors
        of the classes of the impairments (`pkpdsim.impairment`) at the values
        of the classes. The colormaps of matplotlib leave out their lightest
        colors, so that every curve is visible on white: the start of a
        sequential colormap (the part 0.3 to 1), the center of a diverging one
        (0.4 to 0.6).
        """
        colormap = scan["colormap"]
        if not isinstance(colormap, str):
            return list(colormap)
        positions = (
            np.concatenate([np.linspace(0, 0.4, 128), np.linspace(0.6, 1, 128)])
            if colormap in _DIVERGING
            else np.linspace(0.3, 1.0, 256)
        )
        colors = import_core().color_scale(
            colormap.lower(), 0.0, 1.0, positions.tolist()
        )
        return list(zip(np.linspace(0, 1, len(colors)).tolist(), colors, strict=True))

    def _colors(self, scan: ScanSpec, values: np.ndarray) -> list[str]:
        """Get the colors of values of a scan, the default black."""
        colors = import_core().color_scale(
            self._color_map(scan),
            float(scan["range"][0]),
            float(scan["range"][-1]),
            [float(v) for v in values],
            log=scan["scale"] == "log",
        )
        return [
            "black" if np.isclose(value, scan["default"]) else color
            for value, color in zip(values, colors, strict=True)
        ]

    @staticmethod
    def _log_ticks(values: np.ndarray) -> ChartAxis:
        """Get the ticks of a logarithmic axis of a scan: 0.1, 1 and 10 instead of the powers of ten."""
        decades = np.arange(
            np.floor(np.log10(np.min(values))), np.ceil(np.log10(np.max(values))) + 1
        )
        ticks = [float(10.0**d) for d in decades]
        return ChartAxis(ticks=ticks, tick_labels=[f"{t:g}" for t in ticks])

    def _timecourse(
        self, res: ScanResult, panel: Panel, point: dict[str, int]
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]:
        """Get the timecourse of a point of a scan until the end of its panel.

        Returns:
            The time and the values (the median of the draws in a run over
            them), and the lower and the upper quantile of the draws, `None`
            without draws.
        """
        sid = panel.sid
        run = self.uncertainty
        if run is None:
            time, values = point_timecourse(res, sid, **point)
            lower = upper = None
        else:
            time, lower, values, upper = point_band(
                res, sid, across=run.id, quantiles=run.quantiles, **point
            )
        t = Q(time, res.units["time"]).to(self.units["time"]).magnitude
        shown = t <= panel.tend

        def convert(v: np.ndarray) -> np.ndarray:
            """Get the values until the end of the panel in the unit of the figure."""
            return Q(v[shown], res.units[sid]).to(self.units[sid]).magnitude

        if lower is None or upper is None:
            return t[shown], convert(values), None, None
        return t[shown], convert(values), convert(lower), convert(upper)

    def _panels(self, scan: ScanSpec) -> tuple[list[Panel], int]:
        """Get the panels of the timecourses of a scan and the number of columns.

        The concentrations in the first day (linear) and in the 14 days after
        the dose (logarithmic), the excreted amounts in the 14 days; only the
        metabolites for a parameter which only they depend on.
        """
        concentrations = list(self.concentrations)
        amounts = list(self.amounts)
        if scan.get("metabolites_only", False):
            concentrations = ["Carm_blood_rap_m"]
            amounts = ["Aurine_rap_m", "Afeces_rap_m"]
        panels = [
            *(Panel(sid, self.tend_day, 4, log=False) for sid in concentrations),
            *(Panel(sid, self.tend_plot, 48, log=True) for sid in concentrations),
            *(Panel(sid, self.tend_plot, 48, log=False) for sid in amounts),
        ]
        return panels, 2 if len(concentrations) == 1 else 3

    @override
    def charts(self) -> dict[str, Chart]:
        """Get the figures of the scans, charts of sbmlsim."""
        # the pharmacokinetic parameters, per draw in a run over the draws
        self.pk_dfs = self.calculate_rapamycin_pk()

        return {
            **self._charts_timecourses(),
            **self._charts_pharmacokinetics(),
        }

    def _fonts(self, font: Mapping[str, Any]) -> dict[str, float | str]:
        """Get the fonts of a chart with the labels and the titles in a font."""
        return {
            "plot_title": font["size"],
            "title_weight": font["weight"],
            "label": font["size"],
            "label_weight": font["weight"],
            "tick": self.tick_font_size,
            "legend": self.tick_font_size - 3,
        }

    def _colorbar(self, plot: ChartPlot, scan: ScanSpec) -> None:
        """Add the colorbar of a scan above the panels of a row, the default in black."""
        rmin, rmax = float(scan["range"][0]), float(scan["range"][-1])
        ticks = scan.get(
            "ticks",
            {value: f"{value:g}" for value in sorted({rmin, rmax, scan["default"]})},
        )
        plot.colorbar(
            self._color_map(scan),
            rmin,
            rmax,
            label=scan["label"],
            log=scan["scale"] == "log",
            ticks=list(ticks),
            tick_labels=list(ticks.values()),
            marks=[{"value": scan["default"], "color": "black", "width": 4.0}],
            placement="top",
            length=0.4,
        )

    def _charts_timecourses(self) -> dict[str, Chart]:
        """Timecourses of the variables for the values of every scan.

        The default of the scanned parameter is black and drawn on top; the
        axes include the bands of the draws.
        """
        figures = {}
        for scan_key, scan_data in self.scan_map.items():
            panels, ncols = self._panels(scan_data)
            nrows = len(panels) // ncols
            chart = Chart(
                6 * 72 * ncols,
                (5 * nrows + 1) * 72,
                rows=nrows,
                columns=ncols,
                fonts=self._fonts(self.font),
            )
            res = self.results[f"task_scan_po_{scan_key}"]
            (scandim,) = scan_dimensions(res, self._across())
            par_vec = self._scanned(res, scan_data["parameters"][0]).magnitude
            colors = self._colors(scan_data, par_vec)
            # the default on top
            default = np.isclose(scan_data["default"], par_vec)
            order = [
                int(k) for k in (*np.flatnonzero(~default), *np.flatnonzero(default))
            ]

            for kp, panel in enumerate(panels):
                curves = {
                    k_par: self._timecourse(res, panel, {scandim: k_par})
                    for k_par in order
                }
                top = max(
                    float(np.max(c if upper is None else upper))
                    for _, c, _, upper in curves.values()
                )
                # the lowest value at the end of the panel
                ends = [
                    float((c if lower is None else lower)[-1])
                    for _, c, lower, _ in curves.values()
                ]
                bottom = min((end for end in ends if end > 0), default=np.inf)
                if panel.log and np.isfinite(bottom):
                    # from the lowest value at the end to the highest value,
                    # at most `log_decades` below it
                    y = ChartAxis(
                        scale="log",
                        min=max(0.5 * bottom, 10.0 ** (-self.log_decades) * top),
                        max=2.0 * top,
                    )
                else:
                    y = ChartAxis(min=0.0, max=1.05 * top if top > 0 else 1.0)
                plot = chart.plot(
                    kp // ncols,
                    kp % ncols,
                    x=ChartAxis(
                        label=f"{self.label_time} [{self.units['time']}]",
                        min=0.0,
                        max=float(panel.tend),
                        ticks=np.arange(0, panel.tend + 1, panel.tick).tolist(),
                    ),
                    y=replace(
                        y, label=f"{self.labels[panel.sid]} [{self.units[panel.sid]}]"
                    ),
                    legend=False,
                )
                for k_par, (t, c, lower, upper) in curves.items():
                    if lower is not None and upper is not None:
                        plot.band(
                            t,
                            lower,
                            upper,
                            color=colors[k_par],
                            fill_opacity=self.band_alpha,
                            line="none",
                        )
                    plot.curve(t, c, color=colors[k_par], width=2.0)
                if kp == 0:
                    self._colorbar(plot, scan_data)

            figures[f"timecourse__{scan_key}"] = chart

        return figures

    def _summary(
        self, df: pd.DataFrame, key: str, unit: str, target: str
    ) -> tuple[Quantity, Quantity, Quantity]:
        """Get a parameter at the points of a scan, the median and the band of the draws.

        Returns:
            The values (the median of the draws in a run over them), and the
            lower and the upper quantile, the values without draws.
        """
        run = self.uncertainty
        if run is None:
            values = Q(df[key].to_numpy(dtype=float), unit).to(target)
            return values, values, values
        summary = summarize(df, key, run.quantiles)
        median, lower, upper = (
            Q(summary[column].to_numpy(), unit).to(target)
            for column in ["median", "lower", "upper"]
        )
        return median, lower, upper

    def _charts_pharmacokinetics(self) -> dict[str, Chart]:
        """Pharmacokinetic parameters over the scanned parameter.

        A row per analyte, rapamycin in whole blood and its metabolites. A
        point whose AUC is extrapolated by more than `auc_extrap_warning` (in
        a run over the draws in any draw) is a diamond.
        """
        figures = {}
        ncols = max(len(keys) for keys in self.pk_parameters.values())
        warning_label = f"AUC extrapolated > {100 * self.auc_extrap_warning:g} %"
        for scan_key, scan_data in self.scan_map.items():
            substances = (
                ["rap_m"]
                if scan_data.get("metabolites_only", False)
                else ["rap", "rap_m"]
            )
            chart = Chart(
                5 * 72 * ncols,
                5 * 72 * len(substances),
                rows=len(substances),
                columns=ncols,
                fonts=self._fonts(self.scan_font),
            )
            sim_key = f"scan_po_{scan_key}"
            res = self.results[f"task_{sim_key}"]
            df_all = self.pk_dfs[sim_key]
            x = self._scanned(res, scan_data["parameters"][0]).magnitude
            # the default black, as in the timecourses
            colors = self._colors(scan_data, x)
            log = scan_data["scale"] == "log"
            x_axis = (
                replace(self._log_ticks(x), scale="log", label=scan_data["label"])
                if log
                else ChartAxis(label=scan_data["label"])
            )

            for krow, substance in enumerate(substances):
                df = df_all[df_all.substance == substance]
                warning = (
                    (df["auc_extrap_fraction"] > self.auc_extrap_warning)
                    .groupby(df["point"])
                    .any()
                    .to_numpy()
                )
                for k, pk_key in enumerate(self.pk_parameters[substance]):
                    y, y_lower, y_upper = self._summary(
                        df,
                        pk_key,
                        df[f"{pk_key}_unit"].iloc[0],
                        self.pk_units[pk_key],
                    )
                    legend = k == 0 and bool(warning.any())
                    plot = chart.plot(
                        krow,
                        k,
                        title=self.pk_names[substance],
                        x=x_axis,
                        y=ChartAxis(
                            label=f"{self.pk_labels[pk_key]} [{self.pk_units[pk_key]}]",
                            min=0.0,
                            max=1.1 * float(np.nanmax(y_upper.magnitude)),
                        ),
                        legend=legend,
                        legend_swatches={
                            "auc_extrap": {
                                "line": "none",
                                "marker": "diamond",
                                "size": 9.0,
                                "marker_fill": "white",
                                "marker_edge": "black",
                                "marker_edge_width": 1.5,
                            }
                        }
                        if legend
                        else None,
                    )
                    plot.rule(
                        scan_data["default"],
                        orientation="vertical",
                        color="grey",
                        line="dashed",
                        width=1.5,
                    )
                    if self.uncertainty is not None:
                        plot.band(
                            x,
                            y_lower.magnitude,
                            y_upper.magnitude,
                            color="black",
                            fill_opacity=self.band_alpha,
                            line="none",
                        )
                    plot.curve(x, y.magnitude, color="black", width=2.0)
                    labelled = False
                    for xp, yp, color, warned in zip(
                        x, y.magnitude, colors, warning, strict=True
                    ):
                        label = None
                        if warned and legend and not labelled:
                            label = warning_label
                            labelled = True
                        plot.curve(
                            [xp],
                            [yp],
                            line="none",
                            marker="diamond" if warned else "circle",
                            size=_MARKER_SIZE,
                            color=color,
                            marker_edge="black",
                            marker_edge_width=1.5,
                            label=label,
                            legend="auc_extrap" if label is not None else None,
                        )

            figures[f"pk_{scan_key}"] = chart

        return figures


#: the size of the markers of the pharmacokinetic parameters, the diameter of
#: the markers of matplotlib of the area 80
_MARKER_SIZE = float(np.sqrt(80.0))


if __name__ == "__main__":
    MODEL.run_experiments(
        RapamycinParameterScan, output_dir=RapamycinParameterScan.__name__
    )
