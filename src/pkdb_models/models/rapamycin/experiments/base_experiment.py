"""Base class of the rapamycin simulation experiments.

The studies measure rapamycin in whole blood (`Carm_blood_rap`, the default
fit target), the mass balance study of Leung2006 also in plasma (`Carm_rap`)
and as total radioactivity (`Carm_blood_raptot`, `Carm_raptot`). The
perpetrators of the studies inhibit or induce CYP3A4, CYP3A5 and ABCB1 of the
gut wall and of the liver, which the experiments set as the activities of the
library (`INTERACTIONS`); the CYP3A5 genotype is the parameter `g_cyp3a5` of
the model (ruling P32), which the experiments set for the genotype groups.
"""

from collections.abc import Iterable, Mapping
from typing import Any, ClassVar, NamedTuple, override

import pandas as pd
from pkpdsim.pbpk import PBPKSimulationExperiment, molecular_weights
from sbmlsim import Q
from sbmlsim.units import Quantity

from pkdb_models.models.rapamycin import MODEL
from pkdb_models.models.rapamycin.models.definition import DEFINITION
from pkdb_models.models.rapamycin.rapamycin_pk import calculate_rapamycin_pk


class Interaction(NamedTuple):
    """The activities of a perpetrator in the gut wall and in the liver (R7).

    The activities multiply the reference activities of CYP3A4, CYP3A5 and
    ABCB1 of the library (`GU__f_cyp3a4`, `GU__f_cyp3a5`, `GU__f_abcb1`,
    `LI__f_cyp3a4`, `LI__f_cyp3a5`, 1 without a perpetrator); the CYP3A5
    genotype of the subjects stays the parameter `g_cyp3a5` of the model.
    Every perpetrator of the studies of rapamycin acts on the first pass of
    the gut wall, which the ratio of the oral AUC of rapamycin with and
    without it measures (`auc_ratio`, the measured input of the derivation,
    with the hepatic activity `liver` and the activity of ABCB1 `abcb1` which
    the source of the perpetrator gives). The activity of CYP3A in the gut
    wall is solved for that ratio on the built model (`solve_activity` of
    `models/solve.py`): the first pass of the library model is not the one of
    the hand-written model, on which the activities of the studies were
    chosen. `tests/models/test_rapamycin.py` asserts the ratio of the oral
    AUC of the model at the activities against `auc_ratio`, so a refit solves
    them again. The activities are never fitted, the arms with a perpetrator
    are validation data.
    """

    #: the ratio of the oral AUC of rapamycin with and without the
    #: perpetrator which the study measured
    auc_ratio: float
    #: the activity of CYP3A4 and CYP3A5 in the gut wall, solved for the
    #: ratio (with ABCB1 where the perpetrator acts on it, `abcb1` None)
    gut: float
    #: the activity of CYP3A4 and CYP3A5 in the liver, from the source
    liver: float
    #: the activity of ABCB1 in the gut wall, `None` for the activity of
    #: CYP3A (a perpetrator which acts on both)
    abcb1: float | None
    note: str

    @property
    def efflux(self) -> float:
        """The activity of ABCB1 in the gut wall."""
        return self.gut if self.abcb1 is None else self.abcb1

    def changes(self) -> dict[str, Quantity]:
        """Get the activities of the perpetrator as changes of a simulation."""
        return {
            "GU__f_cyp3a4": Q(self.gut, "dimensionless"),
            "GU__f_cyp3a5": Q(self.gut, "dimensionless"),
            "GU__f_abcb1": Q(self.efflux, "dimensionless"),
            "LI__f_cyp3a4": Q(self.liver, "dimensionless"),
            "LI__f_cyp3a5": Q(self.liver, "dimensionless"),
        }


#: the perpetrators of the studies with their activities (`Interaction`)
INTERACTIONS: Mapping[str, Interaction] = {
    "diltiazem": Interaction(
        auc_ratio=1.60,
        gut=0.4497478440771623,
        liver=1.0,
        abcb1=None,
        note=(
            "120 mg diltiazem 1 h before 10 mg sirolimus: AUC ratio 1.60 (90 %"
            " CI 1.35-1.90), Cmax ratio 1.43, half-life 79 h alone and 67 h"
            " with diltiazem (Bottiger2001), so diltiazem (a mechanism based"
            " inhibitor of CYP3A4 and an inhibitor of P-glycoprotein) inhibits"
            " the first pass and not the hepatic clearance"
        ),
    ),
    "cyclosporine": Interaction(
        auc_ratio=3.30,
        gut=0.0,
        liver=1.0,
        abcb1=None,
        note=(
            "300 mg cyclosporine (Neoral) together with 10 mg sirolimus: AUC"
            " ratio 3.30, half-life and mean residence time unchanged"
            " (Zimmerman2003). The gut wall is exposed to the luminal"
            " concentration of the cyclosporine dose, far above its inhibitory"
            " constants for CYP3A4 and P-glycoprotein, a near complete"
            " inhibition of the first pass. The arms of the transplant"
            " recipients on cyclosporine (Kelly1999) take the same activity."
            " The ratio is above the one a complete inhibition of the gut"
            " wall reaches (the intestinal availability over 1, 3.2), so the"
            " activity is 0 and the model gives 3.27"
        ),
    ),
    "cyclosporine_apart": Interaction(
        auc_ratio=1.80,
        gut=0.35011783506055394,
        liver=1.0,
        abcb1=None,
        note=(
            "300 mg cyclosporine (Neoral) 4 h before 10 mg sirolimus: AUC"
            " ratio 1.80 (Zimmerman2003). Cyclosporine is absorbed (tmax 1.5"
            " h) and only its blood concentration reaches the gut wall, half"
            " of the joint effect on a log scale. The transplant recipients"
            " of Zimmerman1997, who took cyclosporine 3 h after sirolimus,"
            " take the same activity"
        ),
    ),
    "rifampin": Interaction(
        auc_ratio=0.18,
        gut=8.470441904522898,
        liver=1.1,
        abcb1=3.5,
        note=(
            "600 mg rifampin once daily for 14 days, sirolimus 20 mg on day 9:"
            " AUCinf ratio 0.18 (90 % CI 0.16-0.21), Cmax ratio 0.29,"
            " half-life ratio 0.92 (Tortorici2014), so the induction is on the"
            " first pass. The intestinal CYP3A4 is induced several fold"
            " (duodenal biopsies, Kolars1992), P-glycoprotein 3.5-fold"
            " (Greiner1999) and the hepatic CYP3A4 little (the half-life is"
            " almost unchanged, a factor of 1.1)"
        ),
    ),
    "ritonavir": Interaction(
        auc_ratio=38.0,
        gut=0.0,
        liver=0.05,
        abcb1=1.0,
        note=(
            "ritonavir 100 mg once daily (the 3D regimen) at steady state,"
            " sirolimus 0.5 mg on day 15: dose normalised AUCinf ratio 38,"
            " half-life 96 -> 249 h (Zha2022), so the inhibition is on the"
            " first pass and on the hepatic clearance. Ritonavir is a strong"
            " mechanism based inactivator of CYP3A4 and CYP3A5 which inhibits"
            " CYP3A by more than 90 % (oral midazolam AUC ratios of 20 to 30"
            " with 100 mg ritonavir), the hepatic activity 0.05;"
            " P-glycoprotein is not changed. The ratio is above the one the"
            " complete inhibition of the gut wall reaches with that hepatic"
            " activity, so the activity is 0 and the model gives 25.6 (the"
            " hand-written model gave 24.5): the hepatic inhibition of"
            " ritonavir is the open question of TODO.md"
        ),
    ),
}


class RapamycinSimulationExperiment(PBPKSimulationExperiment):
    """Base class of the rapamycin simulation experiments.

    Every study runs on the male build of the model (`SEXES` of the
    definition, the only build): no group of the studies is mostly women,
    the mixed groups are men and women in the counts of the docstrings of
    the studies (D18).
    """

    pkpd_model = MODEL
    selections = (
        "time",
        # dosing
        "IVDOSE_rap",
        "PODOSE_rap",
        # arm vein blood and plasma
        "Carm_blood_rap",
        "Carm_rap",
        "Carm_blood_rap_m",
        "Carm_blood_raptot",
        "Carm_raptot",
        # urine and feces
        "Aurine_rap_m",
        "Afeces_rap",
        "Afeces_rap_m",
        "Afeces_raptot",
        # cases
        "f_renal_function",
        "CP_severity",
        "FED",
        "g_cyp3a5",
        "GU__f_abcb1",
        "GU__f_cyp3a4",
        "GU__f_cyp3a5",
        "LI__f_cyp3a4",
        "LI__f_cyp3a5",
        # covariates
        "BW",
    )

    font: ClassVar[dict[str, Any]] = {"weight": "bold", "size": 22}
    scan_font: ClassVar[dict[str, Any]] = {"weight": "bold", "size": 15}
    tick_font_size = 15
    legend_font_size = 9
    suptitle_font_size = 25

    # labels
    label_time = "time"

    # rapamycin
    label_rap = "rapamycin"
    label_rx = "rapamycin metabolites \n"
    label_raptot = "rapamycin and metabolites \n"
    label_rap_plasma = label_rap + " plasma"
    label_rap_blood = label_rap + " blood"
    label_raptot_plasma = label_raptot + " plasma"
    label_raptot_blood = label_raptot + " blood"

    label_rx_urine = label_rx + "urine"
    label_rx_feces = label_rx + "feces"
    label_rap_feces = label_rap + " feces"
    label_raptot_feces = label_raptot + "feces"

    labels: ClassVar[Mapping[str, str]] = {
        "time": "time",
        # rapamycin
        "Carm_rap": label_rap_plasma,
        "Carm_blood_rap_m": label_rx + " blood",
        "Carm_raptot": label_raptot_plasma,
        "Carm_blood_rap": label_rap_blood,
        "Carm_blood_raptot": label_raptot_blood,
        "Aurine_rap_m": label_rx_urine,
        "Afeces_rap": label_rap_feces,
        "Afeces_rap_m": label_rx_feces,
        "Afeces_raptot": label_raptot_feces,
    }

    # units
    unit_time = "hr"
    unit_metabolite = "nM"
    unit_metabolite_urine = "µmole"
    unit_metabolite_feces = "µmole"
    unit_rap = unit_metabolite
    unit_rx = unit_metabolite
    unit_raptot = unit_metabolite
    unit_rx_urine = unit_metabolite_urine
    unit_rx_feces = unit_metabolite_feces

    units: ClassVar[Mapping[str, str]] = {
        "time": unit_time,
        "Carm_rap": unit_rap,
        "Carm_blood_rap_m": unit_rx,
        "Carm_raptot": unit_raptot,
        "Carm_blood_rap": unit_rap,
        "Carm_blood_raptot": unit_raptot,
        "Aurine_rap_m": unit_rx_urine,
        "Afeces_rap": unit_rx_feces,
        "Afeces_rap_m": unit_rx_feces,
        "Afeces_raptot": unit_rx_feces,
    }
    # ----------- Food effect --------------
    #: the fed state of the library (`FED`): the effects of a high fat meal on
    #: the dissolution and on the fraction absorbed are parameters of the
    #: model (`f_dis_fed_rap`, `f_fabs_fed_rap`), the gastric emptying of the
    #: fed state is the library's; a light breakfast is assumed to have half
    #: the effect
    fasting_map: ClassVar[dict[str, float]] = {
        "not reported": 0.0,  # assuming fasted state if nothing is reported
        "fasted": 0.0,
        "light breakfast": 0.5,
        "fed": 1.0,
    }

    # ----------- Variant activities --------------
    #: the activity of CYP3A4 per allele (`f_cyp3a4`, *1/*1 = 1): *1G has an
    #: increased activity, CL/F of *1G/*1G is 1.66 times the one of *1/*1
    #: (Zhang2017)
    cyp3a4_allele_activity: ClassVar[dict[str, float]] = {
        "*1": 1.0,
        "*1G": 1.66,
    }
    #: the functional CYP3A5 per allele (`g_cyp3a5`, the genotype of the
    #: model): *3 is a null allele (a splicing defect, no functional protein),
    #: *3/*3 is the reference of the model (0); the capacity of CYP3A5 *1/*1
    #: relative to CYP3A4 is the model parameter `r_cyp3a5_rap`
    cyp3a5_allele_activity: ClassVar[dict[str, float]] = {
        "*1": 1.0,
        "*3": 0.0,
    }
    cyp3a4_activity: ClassVar[dict[str, float]] = {
        "*1/*1": (cyp3a4_allele_activity["*1"] + cyp3a4_allele_activity["*1"]) / 2,
        "*1/*1G": (cyp3a4_allele_activity["*1"] + cyp3a4_allele_activity["*1G"]) / 2,
        "*1G/*1G": (cyp3a4_allele_activity["*1G"] + cyp3a4_allele_activity["*1G"]) / 2,
    }

    #: the CYP3A5 genotype of the model (`g_cyp3a5`), the fraction of
    #: functional alleles
    cyp3a5_genotype: ClassVar[dict[str, float]] = {
        "*1/*1": (cyp3a5_allele_activity["*1"] + cyp3a5_allele_activity["*1"]) / 2,
        "*1/*3": (cyp3a5_allele_activity["*1"] + cyp3a5_allele_activity["*3"]) / 2,
        "*3/*3": (cyp3a5_allele_activity["*3"] + cyp3a5_allele_activity["*3"]) / 2,
    }

    #: the molecular weights of the model by the id of the substance (`rap`,
    #: `rap_m`), for the conversion of the data; the data of the metabolites
    #: are rapamycin equivalents
    Mr: ClassVar[Mapping[str, Quantity]] = molecular_weights(DEFINITION)

    @override
    def default_changes(self) -> dict[str, Quantity]:
        """Changes of every simulation of the experiments, none at the moment.

        The fitted parameters are part of the model and are not changed in
        the simulations: a parameter which is fitted must not be set by a
        simulation, it would override the value of the fit.
        """
        return {}

    def interaction_changes(self, perpetrator: str) -> dict[str, Quantity]:
        """Get the changes of the activities of a perpetrator.

        Args:
            perpetrator: the perpetrator, a key of `INTERACTIONS`.

        Returns:
            The activities of CYP3A4, CYP3A5 and ABCB1 in the gut wall and in
            the liver.
        """
        changes: dict[str, Quantity] = dict(self.default_changes())
        changes.update(INTERACTIONS[perpetrator].changes())
        return changes

    # --- Pharmacokinetic parameters ---
    def calculate_rapamycin_pk(
        self, scans: Iterable[str] | None = None
    ) -> dict[str, pd.DataFrame]:
        """Calculate the pharmacokinetic parameters of the scans.

        Args:
            scans: keys of the simulations, all simulations by default.

        Returns:
            The parameters of every scan by simulation key, per draw of the
            fitted parameters in a run over them (`uncertainty`).
        """
        keys = self._simulations if scans is None else scans
        across = None if self.uncertainty is None else self.uncertainty.id
        return {
            key: calculate_rapamycin_pk(
                experiment=self, res=self.results[f"task_{key}"], across=across
            )
            for key in keys
        }
