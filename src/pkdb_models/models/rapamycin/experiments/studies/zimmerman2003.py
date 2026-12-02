"""Simulation experiment of the study Zimmerman2003."""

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


class Zimmerman2003(RapamycinSimulationExperiment):
    """Simulation experiment of Zimmerman2003.

    Healthy subjects (21 completed, 74.6 kg) took 10 mg of the oral solution of
    sirolimus alone, together with 300 mg cyclosporine (Neoral) or 4 h after
    the cyclosporine (randomized crossover), after an overnight fast and a clear
    liquid breakfast. Cyclosporine increased the AUC of sirolimus 3.30-fold
    when taken together and 1.80-fold when taken 4 h before, the half-life and
    the mean residence time were unchanged (Table I): cyclosporine inhibits the
    first pass of sirolimus (intestinal CYP3A and P-glycoprotein), not its
    elimination.

    6 of the 21 subjects were women, so the study runs on the male build of
    the model (D18).
    """

    interventions: ClassVar[list[str]] = ["RAP10", "RAP10_CSA300", "RAP10_CSA300B"]
    #: the labels of the arms in the data
    dataset_ids: ClassVar[dict[str, str]] = {
        "RAP10": "rapa_RAP10",
        "RAP10_CSA300": "rapa_RAP10_CSA300",
        "RAP10_CSA300B": "rapa_RAP10_CSA300_4h_before",
    }
    colors: ClassVar[dict[str, str]] = {
        "RAP10": "black",
        "RAP10_CSA300": "#e3256b",
        "RAP10_CSA300B": "#d65282",
    }
    labels_intervention: ClassVar[dict[str, str]] = {
        "RAP10": "10 mg",
        "RAP10_CSA300": "10 mg + cyclosporine 300 mg",
        "RAP10_CSA300B": "10 mg 4 h after cyclosporine 300 mg",
    }
    #: the perpetrator of an arm, the activities of `INTERACTIONS`:
    #: cyclosporine taken together with sirolimus and 4 h before it
    perpetrators: ClassVar[dict[str, str | None]] = {
        "RAP10": None,
        "RAP10_CSA300": "cyclosporine",
        "RAP10_CSA300B": "cyclosporine_apart",
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                if not label.startswith("rapa_"):
                    continue
                # the predose samples (time 0) are below the limit of
                # quantification
                df_label = df_label[df_label.time > 0]
                dset = DataSet.from_df(df_label, self.ureg)
                dset.unit_conversion("mean", 1 / self.Mr["rap"])
                dsets[label] = dset

        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        for intervention in self.interventions:
            perpetrator = self.perpetrators[intervention]
            changes = (
                self.default_changes()
                if perpetrator is None
                else self.interaction_changes(perpetrator)
            )
            simulations[f"rap_{intervention}"] = Simulation(
                time_unit="hr",
                end=150,
                preinit_changes={
                    # the genotypes are not reported, the reference *3/*3
                    **changes,
                    "BW": Q(74.6, "kg"),
                    "PODOSE_rap": Q(10, "mg"),
                    # fasted (clear liquid breakfast)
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
                    dataset=self.dataset_ids[intervention],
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
                    else Coadministration.CYCLOSPORINE,
                ),
            )

        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1",
            name=f"{self.__class__.__name__}",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_rap_blood, unit=self.unit_rap, scale="linear")

        for intervention in self.interventions:
            # simulation
            plots[0].add_data(
                task=f"task_rap_{intervention}",
                xid="time",
                yid="Carm_blood_rap",
                label=self.labels_intervention[intervention],
                color=self.colors[intervention],
            )
            # data
            plots[0].add_data(
                dataset=self.dataset_ids[intervention],
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=self.labels_intervention[intervention],
                color=self.colors[intervention],
            )

        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Zimmerman2003, output_dir=Zimmerman2003.__name__)
