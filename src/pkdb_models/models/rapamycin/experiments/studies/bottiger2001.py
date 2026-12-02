"""Simulation experiment of the study Bottiger2001."""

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


class Bottiger2001(RapamycinSimulationExperiment):
    """Simulation experiment of Bottiger2001.

    Healthy subjects (12 men of 82 kg, 6 women of 64 kg) took a single dose of
    10 mg of the oral solution of sirolimus alone or 1 h after a single dose of
    120 mg diltiazem (two 60 mg tablets) in a randomized crossover, fasted from
    the evening before until 4 h after the dose (Fig1, mean and SD). Diltiazem
    increased the AUC of sirolimus 1.60-fold and its Cmax 1.43-fold, the
    half-life did not increase (79 h alone, 67 h with diltiazem, Table I):
    diltiazem inhibits the first pass of sirolimus (intestinal CYP3A and
    P-glycoprotein), not its elimination.
    """

    interventions: ClassVar[list[str]] = ["RAP10", "RAP10_DIL120"]
    colors: ClassVar[dict[str, str]] = {
        "RAP10": "black",
        "RAP10_DIL120": "#e3256b",
    }
    labels_intervention: ClassVar[dict[str, str]] = {
        "RAP10": "10 mg",
        "RAP10_DIL120": "10 mg 1 h after diltiazem 120 mg",
    }
    #: the perpetrator of an arm, the activities of `INTERACTIONS`
    perpetrators: ClassVar[dict[str, str | None]] = {
        "RAP10": None,
        "RAP10_DIL120": "diltiazem",
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)

                if label.startswith("rapamycin_"):
                    dset.unit_conversion("mean", 1 / self.Mr["rap"])

                dsets[label] = dset

        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        for intervention in self.interventions:
            perpetrator = self.perpetrators[intervention]
            # the genotypes are not reported, the reference *3/*3 of the model
            changes = (
                self.default_changes()
                if perpetrator is None
                else self.interaction_changes(perpetrator)
            )
            simulations[f"rap_{intervention}"] = Simulation(
                time_unit="hr",
                end=150,
                preinit_changes={
                    **changes,
                    # mean of 12 men (82 kg) and 6 women (64 kg)
                    "BW": Q((82 * 12 + 64 * 6) / 18, "kg"),
                    "PODOSE_rap": Q(10, "mg"),
                    "FED": Q(self.fasting_map["fasted"], "dimensionless"),
                },
            )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:

        mappings = {}

        for intervention in self.interventions:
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
                    task=f"task_rap_{intervention}",
                    xid="time",
                    yid="Carm_blood_rap",
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.BLOOD,
                    route=Route.PO,
                    application_form=ApplicationForm.SOLUTION,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    fasting=Fasting.FASTED,
                    coadministration=Coadministration.NONE
                    if intervention == "RAP10"
                    else Coadministration.DILTIAZEM,
                ),
            )

        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1",
            num_cols=2,
            name=f"{self.__class__.__name__}",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_xaxis(self.label_time, unit=self.unit_time, min=0, max=24)
        plots[0].set_yaxis(self.label_rap_blood, unit=self.unit_rap, scale="linear")
        plots[1].set_yaxis(
            self.label_rap_blood, unit=self.unit_rap, scale="log", min=0.5
        )

        for plot in plots:
            for intervention in self.interventions:
                plot.add_data(
                    task=f"task_rap_{intervention}",
                    xid="time",
                    yid="Carm_blood_rap",
                    label=self.labels_intervention[intervention],
                    color=self.colors[intervention],
                )
                plot.add_data(
                    dataset=f"rapamycin_{intervention}",
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                    label=self.labels_intervention[intervention],
                    color=self.colors[intervention],
                )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Bottiger2001, output_dir=Bottiger2001.__name__)
