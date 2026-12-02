"""Simulation experiment of the study Kelly1999."""

from typing import ClassVar, override

from pkpdsim.metadata import (
    ApplicationForm,
    Coadministration,
    Dosing,
    Fasting,
    Health,
    PKPDMappingMetaData,
    Route,
    Tissue,
)
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.fit import FitData, FitMapping
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.rapamycin import MODEL
from pkdb_models.models.rapamycin.experiments.base_experiment import (
    RapamycinSimulationExperiment,
)


class Kelly1999(RapamycinSimulationExperiment):
    """Simulation experiment of Kelly1999.

    Stable renal transplant recipients (n = 21, 75.8 kg) on the oral solution of
    sirolimus once daily for more than a year (mean 3.6 mg/day) and on
    cyclosporine (Neoral, twice daily, the morning dose taken together with
    sirolimus) were converted mg to mg to the 1 mg tablet. The 12 h profiles at
    steady state after the last dose of the solution and after 2 (n = 12), 4
    and 8 weeks of tablets are shown (Fig1, mean and SD; the liquid profile is
    the same in the three panels of the figure, the panel of week 4 is
    labelled week 6). Fasting is not reported.

    The doses are simulated once daily for 8 weeks, i.e., at steady state (more
    than 5 half-lives); the profile is the one of the last dose (time 0). The
    model has no difference between the solution and the tablet, both are
    simulated alike.

    8 of the 21 recipients were women, so the study runs on the male build
    of the model (D18).
    """

    #: the liquid profile and the tablet profiles at 2, 4 and 8 weeks
    interventions: ClassVar[list[str]] = [
        "RAP_L_CSA",
        "RAP_T2_CSA",
        "RAP_T4_CSA",
        "RAP_T8_CSA",
    ]
    formulations: ClassVar[dict[str, str]] = {
        "RAP_L_CSA": "L",
        "RAP_T2_CSA": "T",
        "RAP_T4_CSA": "T",
        "RAP_T8_CSA": "T",
    }
    colors: ClassVar[dict[str, str]] = {
        "L": "black",
        "T": "#D2691E",
    }
    labels_formulation: ClassVar[dict[str, str]] = {
        "L": "3.6 mg solution",
        "T": "3.6 mg tablet",
    }
    #: the panels of the figure: the liquid profile and the tablet of the week
    panels: ClassVar[dict[str, str]] = {
        "week 2": "RAP_T2_CSA",
        "week 4": "RAP_T4_CSA",
        "week 8": "RAP_T8_CSA",
    }
    dose = 3.6  # [mg/day]
    n_days = 56  # once daily doses until steady state

    #: the perpetrator of every arm (`INTERACTIONS`): the morning dose of
    #: cyclosporine (about 120 mg of the 240.5 mg/day) was taken together with
    #: sirolimus, as the 300 mg of Zimmerman2003
    perpetrator: ClassVar[str] = "cyclosporine"

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)

                # unit conversion
                if label.startswith("rapamycin_"):
                    dset.unit_conversion("mean", 1 / self.Mr["rap"])

                dsets[label] = dset

        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        # once daily doses, the data is reported from the last dose
        dose_times = [24 * k for k in range(self.n_days)]
        end = 24 * (self.n_days - 1) + 14
        for formulation in sorted(set(self.formulations.values())):
            simulations[f"rap_{formulation}"] = Simulation(
                time_unit="hr",
                end=end,
                # every 10 min
                time_shift=-24 * (self.n_days - 1),
                preinit_changes={
                    # the genotypes are not reported, the reference *3/*3
                    **self.interaction_changes(self.perpetrator),
                    "BW": Q(75.8, "kg"),
                    "FED": Q(self.fasting_map["not reported"], "dimensionless"),
                },
                changes=[
                    self.add_doses(dose_times, {"PODOSE_rap": Q(self.dose, "mg")})
                ],
            )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:

        mappings = {}

        for intervention in self.interventions:
            formulation = self.formulations[intervention]
            mappings[f"fm_rap_{intervention}"] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=f"rapamycin_{intervention}",
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=f"task_rap_{formulation}",
                    xid="time",
                    yid="Carm_blood_rap",
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.BLOOD,
                    route=Route.PO,
                    application_form=ApplicationForm.SOLUTION
                    if formulation == "L"
                    else ApplicationForm.TABLET,
                    dosing=Dosing.MULTIPLE,
                    health=Health.RENAL_TRANSPLANT,
                    fasting=Fasting.NR,
                    coadministration=Coadministration.CYCLOSPORINE,
                ),
            )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1",
            num_cols=len(self.panels),
            name=f"{self.__class__.__name__}",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, min=-1, max=13),
            legend=True,
        )
        for kp, (title, tablet) in enumerate(self.panels.items()):
            plots[kp].set_title(title)
            plots[kp].set_yaxis(self.label_rap_blood, unit=self.unit_rap)
            for intervention in ["RAP_L_CSA", tablet]:
                formulation = self.formulations[intervention]
                # simulation (the same for both formulations, the tablet dashed)
                plots[kp].add_data(
                    task=f"task_rap_{formulation}",
                    xid="time",
                    yid="Carm_blood_rap",
                    label=self.labels_formulation[formulation],
                    color=self.colors[formulation],
                    linestyle="solid" if formulation == "L" else "dashed",
                )
                # data
                plots[kp].add_data(
                    dataset=f"rapamycin_{intervention}",
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                    label=self.labels_formulation[formulation],
                    color=self.colors[formulation],
                )

        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Kelly1999, output_dir=Kelly1999.__name__)
