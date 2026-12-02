"""The fit parameters of the rapamycin model.

The pharmacokinetics are fitted on whole blood concentrations after oral
doses. No study has intravenous data, so the clearance and the
bioavailability cannot be separated: the fraction absorbed (`fabs_ref_rap`)
and the first pass of the gut wall (`GU__RAP2RXGU_k` with the efflux by ABCB1
in its fixed ratio) are fixed to an oral bioavailability of about 14 %
(Rapamune label), the fit adjusts the hepatic clearance, the tissue
distribution and its slow pool, the dissolution, the effects of food, the
capacity of CYP3A5 and the exchange of the mucosa with its blood.

The start values and the bounds are those of the adopted fit of the
hand-written model (`OLD` of `models/definition.py`), converted to the
unbound plasma concentrations of the library with the same conversions as the
values of the definition: a rate of the liver times `Vli_old*BP/(Vli*fu)`, a
tissue to blood coefficient times `BP`, the exchange of the tissues times
`Kp*BP/fu`.
"""

from sbmlsim.fit import FitParameter

from pkdb_models.models.rapamycin.models.definition import (
    BP_RAP,
    FU_RAP,
    OLD,
    PS_MU_BOUNDS,
    SOLVED,
    ftissue_unbound,
    kp_plasma,
    per_unbound,
)

#: the pharmacokinetics
parameters_pk: list[FitParameter] = [
    # rate of dissolution and gastric emptying, tmax about 1 hr
    FitParameter(
        pid="Ka_dis_rap",
        start_value=OLD["GU__Ka_dis_rap"],
        lower_bound=0.1,
        upper_bound=20,
        unit="1/hr",
    ),
    # hepatic clearance of whole blood (about 3 l/hr in total)
    FitParameter(
        pid="LI__RAP2RX_k",
        start_value=per_unbound(OLD["LI__RAP2RX_k"], BP_RAP, FU_RAP),
        lower_bound=per_unbound(1e-3, BP_RAP, FU_RAP),
        upper_bound=per_unbound(1.0, BP_RAP, FU_RAP),
        unit="1/min",
    ),
    # tissue distribution: the fast distribution of the first day
    FitParameter(
        pid="Kp_rap",
        start_value=kp_plasma(OLD["Kp_rap"], BP_RAP),
        lower_bound=kp_plasma(0.3, BP_RAP),
        upper_bound=kp_plasma(30.0, BP_RAP),
        unit="dimensionless",
    ),
    FitParameter(
        pid="ftissue_rap",
        start_value=ftissue_unbound(OLD["ftissue_rap"], OLD["Kp_rap"], BP_RAP, FU_RAP),
        lower_bound=ftissue_unbound(1e-3, OLD["Kp_rap"], BP_RAP, FU_RAP),
        upper_bound=ftissue_unbound(10.0, OLD["Kp_rap"], BP_RAP, FU_RAP),
        unit="l/min",
    ),
    # the slow pool of the tissue: the terminal phase after the distribution
    # of the first day
    FitParameter(
        pid="Kpslow_rap",
        start_value=OLD["Kpdeep_rap"],
        lower_bound=0.1,
        upper_bound=100,
        unit="dimensionless",
    ),
    FitParameter(
        pid="kslow_rap",
        start_value=OLD["kdeep_rap"],
        lower_bound=1e-5,
        upper_bound=0.1,
        unit="1/min",
    ),
    # food: a high fat meal increases the AUC by 35 % and delays tmax
    # (Zimmerman1999)
    FitParameter(
        pid="f_fabs_fed_rap",
        start_value=OLD["GU__FED_f_absorption"],
        lower_bound=1.0,
        upper_bound=1.9,
        unit="dimensionless",
    ),
    FitParameter(
        pid="f_dis_fed_rap",
        start_value=OLD["GU__FED_f_dissolution"],
        lower_bound=0.01,
        upper_bound=1.0,
        unit="dimensionless",
    ),
    # CYP3A5 *1/*1 relative to CYP3A4 (Zhang2017, Renders2007)
    FitParameter(
        pid="r_cyp3a5_rap",
        start_value=OLD["r_cyp3a5"],
        lower_bound=0.01,
        upper_bound=5.0,
        unit="dimensionless",
    ),
    # the exchange of the mucosa of the small intestine with its blood, which
    # sets how fast the enterocytes release the absorbed rapamycin and how
    # much systemic rapamycin the gut wall extracts: the peak times of the
    # oral studies constrain it, its bounds are those of its source (the
    # permeability clearance of the Qgut model on the smooth cylinder of the
    # small intestine and the same permeability on its mucosal surface,
    # `PS_MU_BOUNDS` of the definition)
    FitParameter(
        pid="GU__PS_mu_ref_rap",
        start_value=SOLVED["GU__PS_mu_ref_rap"],
        lower_bound=PS_MU_BOUNDS[0],
        upper_bound=PS_MU_BOUNDS[1],
        unit="l/min",
    ),
]
