"""The definition of the rapamycin model on the PBPK library `pkpdsim.pbpk`.

Rapamycin (sirolimus) is a macrolide inhibitor of mTOR. It is about 92 %
bound to the plasma proteins and partitions almost completely into the
erythrocytes (blood to plasma ratio 142), so the studies measure it in whole
blood (`Carm_blood_rap`). It is absorbed incompletely, metabolized by CYP3A4
and CYP3A5 in the gut wall and the liver into a group of demethylated and
hydroxylated metabolites (`rap_m`, lumped, in rapamycin equivalents) and
effluxed back into the lumen by ABCB1 (P-glycoprotein); the metabolites leave
the hepatocytes into the bile and are filtered into the urine, the dose is
recovered mainly in the feces. Rapamycin distributes into the tissues and
slowly into a deep pool of them (`SlowPool`), which gives the terminal
half-life of 60 to 80 hr.

The gut wall of rapamycin is permeability limited (`mucosa_ps`, the Qgut
model): the absorbed drug enters the enterocytes from the lumen, systemic
rapamycin reaches them only through the barrier, so the first pass of the
gut wall does not clear systemic rapamycin, whose blood clearance is only 1.5
to 4 l/hr (a flow-limited mucosa with the gut availability of the
hand-written model costs about 20 l/hr of systemic blood clearance).

The library builds the whole body, the segmented intestine with the
dissolution of the tablet and the oral solution, the gut wall with CYP3A4,
CYP3A5 and ABCB1, the liver with the metabolism and the biliary excretion and
the kidney with the filtration of the metabolites. The interactions are the
activities of CYP3A4, CYP3A5 and ABCB1 in the gut wall and the liver
(`GU__f_cyp3a4`, `GU__f_cyp3a5`, `GU__f_abcb1`, `LI__f_cyp3a4`,
`LI__f_cyp3a5`), which the experiments set; the CYP3A5 genotype is the
parameter `g_cyp3a5` of the model (0 for the reference `*3/*3`), so a bare
simulation is the reference genotype as in the hand-written model.

The hand-written model ran on whole-blood concentrations without an unbound
fraction: its rates are converted to the unbound plasma concentrations of the
library (a rate of the liver times `BP/fu` and the ratio of the liver
volumes, a tissue to blood coefficient times `BP`, a tissue exchange times
`Kp*BP/fu`), with the fraction unbound and the blood to plasma ratios of the
sources named below. The values of the fitted parameters are bootstrapped
from the adopted fit of the hand-written model (`OLD`) with the
conversions of the migration (Task R1) until the refit of the library model
(Task R2).
"""

import math

from pkpdsim.pbpk import (
    FRACTION,
    NONNEGATIVE,
    Binding,
    Direction,
    Erythrocytes,
    Excretion,
    FirstOrder,
    FirstOrderDissolution,
    Formula,
    Kp,
    Membrane,
    Metabolism,
    ModelParameter,
    Observer,
    Organ,
    Part,
    PBPKDefinition,
    RateOf,
    Route,
    SegmentedIntestine,
    Sex,
    SlowPool,
    Substance,
    Transport,
    U,
    Value,
    Variants,
    reference_individual,
)
from sbmlutils.factory.units import UnitType

from pkdb_models.models.rapamycin.models import annotations, templates

#: the builds of the model: the male reference individual of the library. No
#: group of the studies is mostly women (the counts are in the docstrings of
#: the experiments), so every study runs on the male build.
SEXES: tuple[Sex, ...] = (Sex.MALE,)

#: the adopted values of the PK fit of the hand-written model
#: (PK_20261017_094949__24b18, whose record went with the hand-written model),
#: from which the values of the fitted parameters are bootstrapped (Task R1)
#: and which the next PK fit starts from (`fitting/parameters.py`), refitted
#: in Task R2
OLD: dict[str, float] = {
    "GU__Ka_dis_rap": 3.6464577183417197,  # 1/hr
    "LI__RAP2RX_k": 0.026150504562382288,  # 1/min
    "Kp_rap": 0.6481355564328245,
    "ftissue_rap": 3.715703198093926,  # l/min
    "Kpdeep_rap": 3.5021154443406233,
    "kdeep_rap": 0.0006484108664485607,  # 1/min
    "GU__FED_f_absorption": 1.2003532288545409,
    "GU__FED_f_dissolution": 0.17134844328346824,
    "r_cyp3a5": 0.45762893802923926,
}
#: the fixed values of the hand-written model which the model converts: the
#: fraction of the rapamycin leaving the lumen which is absorbed, its
#: absorption from the lumen [1/min], the exchange of the liver with its blood
#: [1/min], the metabolism and the efflux of the gut wall [1/min], the biliary
#: excretion of the metabolites [1/min], their renal excretion [1/min] and the
#: release of the metabolites of the gut wall into the lumen [1/min]
OLD_FIXED: dict[str, float] = {
    "GU__F_rap_abs": 0.5,
    "GU__RAPABS_k": 0.05,
    "LI__RAPIM_k": 100.0,
    "GU__RAP2RX_k": 0.1,
    "GU__RAPPG_k": 0.02,
    "GU__RAPBASO_k": 0.05,
    "LI__RXBEX_k": 0.15,
    "KI__RXEX_k": 0.12,
    "GU__RXEFF_k": 1.0,
}

#: the molecular weight of rapamycin [g/mole]; the data of the metabolites are
#: rapamycin equivalents and are converted with it as well
MR_RAP = 914.1719

#: the liver tissue of the hand-written model at its 75 kg (`Vli_tissue`,
#: `BW*FVli*(1 - Fblood)` = 75 * 0.021 * 0.98), whose whole-blood
#: concentration its rates of the liver read [l]
_VLI_OLD = 75 * 0.021 * (1 - 0.02)
#: the male reference individual of the library (ICRP 89)
_REF = reference_individual(Sex.MALE)
#: the liver of the reference individual [l]
_VLI_REF = _REF.volumes[Organ.LIVER]
#: the hematocrit of the male reference individual of the library (ICRP 89),
#: at which the blood to plasma ratios give the blood cell to plasma
#: coefficients of the model. The library exposes no accessor for it
#: (`reference_individual` has the volumes, the flows and the GFR), so it is
#: copied here; `test_the_blood_is_the_plasma_times_the_blood_to_plasma_ratio`
#: measures `BP_rap` of the build against the 142 of the source, which fails
#: if the hematocrit of the library moves.
_HCT_MALE = 0.43

#: the fraction unbound of rapamycin in plasma: 8 % (MacDonald2000, the
#: clinical pharmacokinetics of sirolimus; the same value in the PBPK model of
#: Emoto2013). It is fixed and never fitted: with the blood to plasma ratio of
#: 142 every rate of the model is a rate on `C_blood*fu/BP`, so the fraction
#: unbound and the clearances of the fit are not identifiable against each
#: other (the survey of the migration, section 8).
FU_RAP = 0.08
#: the source of the fraction unbound and of the binding proteins
MACDONALD2000 = (
    "MacDonald A, Scarola J, Burke JT, Zimmerman JJ. Clinical pharmacokinetics "
    "and therapeutic drug monitoring of sirolimus. Clin Ther 22 Suppl B:B101-"
    "B121, 2000, PMID 10823378, doi:10.1016/s0149-2918(00)89027-x"
)
#: the blood to plasma ratio of rapamycin, 142 +- 39 in six healthy men
#: (Leung2006, the mass balance study of 14C-sirolimus)
BP_RAP = 142.0
#: the blood to plasma ratio of the metabolites: the total radioactivity of
#: Leung2006 has 2.7 (blood over plasma, Tab. 2), which is the metabolites
#: (they are 56 % of the blood radioactivity and nearly all of the plasma
#: radioactivity); the hand-written model assumed 1
BP_RAP_M = 2.7
#: the source of the blood to plasma ratios, of the excretion in feces and
#: urine and of the plasma concentrations
LEUNG2006 = (
    "Leung LY, Lim HK, Abell MW, Zimmerman JJ. Pharmacokinetics and metabolic "
    "disposition of sirolimus in healthy male volunteers after a single oral "
    "dose. Ther Drug Monit 28(1):51-61, 2006, PMID 16418694, "
    "doi:10.1097/01.ftd.0000179839.99988.ab"
)


def _kbc(bp: float) -> float:
    """Get the blood cell to plasma coefficient of a blood to plasma ratio.

    `BP = 1 - HCT + HCT*Kbc` at the hematocrit of the male reference
    individual, so the blood to plasma ratio of the build follows its
    hematocrit (ruling P23: a ratio above `1 - HCT` is the uptake into the
    erythrocytes).
    """
    return (bp - (1 - _HCT_MALE)) / _HCT_MALE


def per_unbound(value: float, bp: float, fu: float) -> float:
    """Convert a first order constant of the hand-written liver to the unbound.

    The hand-written model had `k*Vli_tissue*C` with the concentration of its
    liver tissue, which its fast exchange held at the whole-blood
    concentration `BP*C_p`; the library has `k*Vli*fu*C_p` per litre of its
    liver on the unbound concentration: `k*Vli_tissue*BP/(Vli*fu)`.
    """
    return value * _VLI_OLD * bp / (_VLI_REF * fu)


def kp_plasma(kp_blood: float, bp: float) -> float:
    """Convert a tissue to blood coefficient of the hand-written model to tissue to plasma."""
    return kp_blood * bp


def ftissue_unbound(ftissue: float, kp_blood: float, bp: float, fu: float) -> float:
    """Convert a tissue exchange on the blood concentration to the unbound plasma.

    The hand-written model exchanged `ftissue*BW/BW_ref*(C_b*Kp - C_t)` on the
    whole-blood concentration, the library `ftissue*fu*(C_p - C_t/Kp_p)` with
    the tissue to plasma coefficient `Kp_p = Kp*BP`: `ftissue*Kp*BP/fu`.
    """
    return ftissue * kp_blood * bp / fu


#: the apparent permeability of sirolimus in Caco-2 cells [1e-6 cm/s], the
#: permeability of the gut wall of the Qgut model (Gertz2010, the data set of
#: 25 CYP3A substrates; the sirolimus PBPK model of Emoto2013 takes it from
#: there)
PAPP_CACO2 = 3.1
#: the radius [cm] and the length [cm] of the small intestine as the smooth
#: cylinder of the scaling of Yang2007, with which the effective permeability
#: becomes the permeability clearance of the small intestine
_SI_RADIUS = 1.75
_SI_LENGTH = 600.0
#: the source of the apparent permeability
GERTZ2010 = (
    "Gertz M, Harrison A, Houston JB, Galetin A. Prediction of human "
    "intestinal first-pass metabolism of 25 CYP3A substrates from in vitro "
    "clearance and permeability data. Drug Metab Dispos 38(7):1147-1158, 2010, "
    "PMID 20368326, doi:10.1124/dmd.110.032649"
)
#: the source of the scaling of the apparent permeability to the permeability
#: clearance of the small intestine and of its application to sirolimus
EMOTO2013 = (
    "Emoto C, Fukuda T, Cox S, Christians U, Vinks AA. Development of a "
    "physiologically-based pharmacokinetic model for sirolimus: predicting "
    "bioavailability based on intestinal CYP3A content. CPT Pharmacometrics "
    "Syst Pharmacol 2:e59, 2013, PMID 23884207, doi:10.1038/psp.2013.33"
)
#: the source of the Qgut model of the permeability-limited gut wall
YANG2007 = (
    "Yang J, Jamei M, Rowland Yeo K, Tucker GT, Rostami-Hodjegan A. Prediction "
    "of intestinal first-pass drug metabolism. Curr Drug Metab 8(7):676-684, "
    "2007, PMID 17979655, doi:10.2174/138920007782109733"
)
#: the blood flow of the mucosa of the small intestine of the male reference
#: individual [l/min]: the sum of its five segments of the build
#: (`GU__Qmu_du` to `GU__Qmu_ile2`, `f_mucosa_flow` 0.7 of the flow of the
#: small intestine), the segments over which `GU__PS_mu_ref_rap` is
#: normalised (`Vmu_si`); a test asserts it against the built model. The
#: mucosa of all eleven segments carries 0.6883 l/min, the colon included,
#: which is not the flow of the exchange this value belongs to.
QMU_SI = 0.4916267379794694
#: the share of the blood clearance of rapamycin which the gut wall may take
#: at the upper bound of the exchange of the mucosa. The gut wall of the
#: hand-written model took none of it, and the studies of the perpetrators of
#: the gut wall bound it: a perpetrator which removes the first pass of the
#: gut wall would lower a systemic clearance which sits there and lengthen
#: the half-life, while diltiazem leaves it at 79 and 67 hr (Bottiger2001)
#: and cyclosporine leaves the half-life and the mean residence time
#: unchanged (Zimmerman2003). A tenth of the blood clearance would lengthen
#: the half-life by about a tenth under a near complete inhibition, which
#: those studies would not have separated from their scatter; more would
#: show.
MAX_GUT_SHARE = 0.10
#: the blood clearance of rapamycin at the lower end of its measured window
#: [l/hr] (1.5 to 4 l/hr, the window of
#: `test_the_pharmacokinetics_are_those_of_the_literature`), at which a share
#: of the clearance is the smallest exchange of the mucosa: the bound is the
#: tightest of the window.
CL_BLOOD_LOW = 1.5


def mucosa_permeability(papp: float = PAPP_CACO2) -> float:
    """Get the permeability clearance of the small intestine of sirolimus [l/min].

    The scaling of the Qgut model (Yang2007) as Emoto2013 applies it to
    sirolimus: the effective intestinal permeability from the apparent
    permeability in Caco-2 cells, `log Peff = 0.4926*log Papp - 0.1454` with
    `Peff` in 1e-4 cm/s and `Papp` in 1e-6 cm/s, times the surface of the
    small intestine as a smooth cylinder, `2*pi*radius*length` with a radius
    of 1.75 cm and a length of 6 m.

    Args:
        papp: the apparent permeability in Caco-2 cells [1e-6 cm/s].

    Returns:
        The permeability clearance `CLperm` of the small intestine [l/min].
    """
    peff = 10 ** (0.4926 * math.log10(papp) - 0.1454) * 1e-4  # [cm/s]
    area = 2 * math.pi * _SI_RADIUS * _SI_LENGTH  # [cm2]
    return peff * area * 60 / 1000  # [cm3/s] -> [l/min]


#: the permeability clearance of the small intestine of sirolimus [l/min],
#: derived from the apparent permeability of Gertz2010 (`mucosa_permeability`,
#: 2.967 l/hr): the lower bound of the exchange of the enterocytes with the
#: mucosal blood
CLPERM_RAP = mucosa_permeability()

#: the solved values of the model (`models/solve.py`), the start values of the
#: fit of Task R2: the exchange of the mucosa of the small intestine with its
#: blood [l/min] and the metabolism of rapamycin by CYP3A4 in the gut wall per
#: litre of small intestine [1/min]
SOLVED: dict[str, float] = {
    "GU__PS_mu_ref_rap": 2.274665380715492,
    "GU__RAP2RXGU_k": 4.647469517522554,
}
#: the targets of `SOLVED`: the share of the systemic blood clearance of
#: rapamycin which the gut wall takes and its intestinal availability. The
#: share of 2 % is a modelling choice and no literature value: the gut wall
#: of the hand-written model took none of the systemic clearance (systemic
#: rapamycin never entered its enterocytes) and 2 % is the small share which
#: keeps that structure in a perfused mucosa; what the data bound is
#: `MAX_GUT_SHARE`, which the test asserts. The intestinal availability is
#: the one the three fixed rates of the hand-written model give
#: (`F_G = 0.05/(0.05 + 0.1 + 0.02*(1 - 0.5))`, the basolateral transport
#: over the sum of the basolateral transport, the metabolism and the share of
#: the efflux which is not absorbed again).
SOLVED_TARGETS: dict[str, float] = {
    "GU__PS_mu_ref_rap": 0.02,
    "GU__RAP2RXGU_k": 0.3125,
}


def permeability_for_share(
    share: float,
    clearance: float = CL_BLOOD_LOW,
    availability: float = SOLVED_TARGETS["GU__RAP2RXGU_k"],
) -> float:
    """Get the exchange of the mucosa at which the gut wall takes a share of the clearance.

    The gut wall of the library is perfused: the mucosal blood carries
    systemic rapamycin to the enterocytes with `Qmu_si*BP` (on the plasma
    concentration) and the barrier lets `fu*PS` of it through, so the
    enterocytes see the hybrid flow of the Qgut model, which the build writes
    as `Qgut = Qmu*BP*fu*PS/(Qmu*BP + fu*PS)` (the initial assignment of
    `GU__Qgut_<seg>_rap`). The gut wall extracts the share `1 - F_G` of what
    enters it, so its clearance of the whole blood is
    `Qgut*(1 - F_G)/BP`, and the share of the blood clearance it takes is
    that over the blood clearance of rapamycin. Inverted for `PS`:

        CLgut = share*CL,  Qgut = CLgut*BP/(1 - F_G),
        PS = A*Qgut/((A - Qgut)*fu)  with  A = Qmu_si*BP.

    The intestinal availability is the one of the solve (the metabolism of
    the gut wall is solved for it): when the exchange rises with the
    metabolism fixed, more of the absorbed dose escapes the gut wall and the
    extraction falls, so the exchange this returns is a conservative bound
    (the model takes less than `share` there, which a test measures).

    Args:
        share: the share of the blood clearance which the gut wall takes.
        clearance: the blood clearance of rapamycin [l/hr].
        availability: the intestinal availability of the gut wall.

    Returns:
        The exchange of the mucosa of the small intestine [l/min].

    Raises:
        ValueError: if no exchange gives the share, i.e. if the share needs
            more than the mucosal blood flow can carry.
    """
    a = QMU_SI * BP_RAP  # the mucosal blood flow on the plasma concentration
    qgut = share * clearance / 60 * BP_RAP / (1 - availability)
    if qgut >= a:
        raise ValueError(
            f"A share of {share} of a blood clearance of {clearance} l/hr "
            f"needs {qgut:.4g} l/min of the mucosal blood flow, which carries "
            f"{a:.4g} l/min."
        )
    return a * qgut / ((a - qgut) * FU_RAP)


#: the exchange of the mucosa at which the gut wall takes `MAX_GUT_SHARE` of
#: the blood clearance of rapamycin [l/min] (ruling P39), the upper bound of
#: its fit. It is not the exchange at which the mucosa becomes flow limited:
#: that one is `Qmu_si*BP/fu`, about 872 l/min, where the barrier stops
#: limiting the uptake, and the mucosa is permeability limited over the whole
#: range of the fit (the mucosal extraction `fu*PS/(Qmu_si*BP + fu*PS)` is
#: 0.26 % at the solved value and 0.74 % here).
PS_MU_CEILING = permeability_for_share(MAX_GUT_SHARE)
#: the bounds of the fit of the exchange of the mucosa (Task R2): the
#: permeability clearance of the Qgut model (`CLPERM_RAP`, the measured
#: apparent permeability scaled on the small intestine as a smooth cylinder,
#: which is the surface the regression of Yang2007 is defined on; its
#: villous amplification is already inside the measured permeabilities the
#: regression was fitted to, so it is never multiplied by the anatomical
#: surface again) and the exchange at which the gut wall would take
#: `MAX_GUT_SHARE` of the blood clearance (`PS_MU_CEILING`). The data demand
#: a value far above the measured permeability (TODO.md), which is why the
#: range is wide.
PS_MU_BOUNDS: tuple[float, float] = (CLPERM_RAP, PS_MU_CEILING)

#: the fraction of the filtered metabolites which is reabsorbed
#: (`models/solve.py`), solved for the 2.2 % of an oral dose which Leung2006
#: recovers in the urine
F_REABSORBED_RAP_M = 0.6224319248286534
#: the urinary recovery of an oral dose of 14C-sirolimus (Leung2006), the
#: target of the solve
URINE_FRACTION = 0.022

#: the organs of the slow pool of rapamycin: the tissues which drain into the
#: venous blood, the rest compartment of the hand-written model (every tissue
#: but the liver, the kidneys, the lung and the gut); the spleen, the pancreas
#: and the stomach drain into the portal vein of the library and are left out
DEEP_ORGANS: frozenset[Organ] = frozenset(
    {
        Organ.ADIPOSE,
        Organ.BONE,
        Organ.BRAIN,
        Organ.HEART,
        Organ.MUSCLE,
        Organ.SKIN,
        Organ.GONADS,
    }
)


def _bootstrap(value: float, unit: UnitType, notes: str) -> Value:
    """Get a value bootstrapped from the adopted fit of the hand-written model."""
    return Value(
        value,
        unit,
        notes=f"{notes} Bootstrap from the fit of the hand-written model, refitted in Task R2.",
    )


RAPAMYCIN = Substance(
    "rap",
    name="rapamycin",
    mr=MR_RAP,
    annotations=annotations.species["rap"],
    # no excretion (`urine=False`, the default): the hand-written model
    # filtered no rapamycin and less than 2.2 % of a dose are recovered in
    # the urine, all of it as metabolites (Leung2006). The filtration of the
    # unbound rapamycin would be `fu*GFR` = 0.6 l/hr of plasma, which is
    # 0.004 l/hr of whole blood (`fu*GFR/BP`) against a blood clearance of
    # 1.5 to 4 l/hr.
    binding=Binding(
        fu=Value(
            FU_RAP,
            U.dimensionless,
            notes=(
                "The fraction unbound of sirolimus in plasma, 8 % (about 92 % "
                "bound to albumin, alpha-1-acid glycoprotein and the "
                f"lipoproteins; MacDonald2000: {MACDONALD2000}). It is not "
                "fitted: with the blood to plasma ratio of 142 the rates of the "
                "model act on `C_blood*fu/BP`, so the fraction unbound and the "
                "clearances are not identifiable against each other. The "
                "hand-written model had no fraction unbound and ran on the "
                "whole-blood concentration."
            ),
        ),
        protein="albumin",
    ),
    erythrocytes=Erythrocytes(
        "equilibrium",
        kbc=Value(
            _kbc(BP_RAP),
            U.dimensionless,
            notes=(
                "The blood cell to plasma coefficient of rapamycin from its "
                f"blood to plasma ratio {BP_RAP:g} +- 39 in six healthy men "
                f"(Leung2006: {LEUNG2006}); 84.5 to 117 in the controls of "
                "Zimmerman2008, 36 +- 12 in transplant patients on cyclosporine "
                "(Brattstrom2000). Rapamycin binds to the FKBP12 of the "
                "erythrocytes, which holds almost all of it in the blood cells; "
                "the binding is linear at the therapeutic doses. `Kbc = (BP - (1 "
                f"- HCT))/HCT` at the hematocrit {_HCT_MALE} of the male "
                "reference individual, so the blood to plasma ratio of a build "
                "follows its hematocrit (TODO.md: the blood to plasma ratio of "
                "the populations). The hand-written model had the ratio as a "
                "readout of its whole-blood concentrations (`BP_rap`)."
            ),
        ),
    ),
    distribution=Kp(
        value=_bootstrap(
            kp_plasma(OLD["Kp_rap"], BP_RAP),
            U.dimensionless,
            "The tissue to plasma coefficient of rapamycin in every organ: the "
            "distribution of the first day after a dose, which lowers the blood "
            "concentration about tenfold; the tissue to blood coefficient of the "
            f"hand-written model, {OLD['Kp_rap']:.4g}, times its blood to plasma "
            f"ratio {BP_RAP:g}.",
        ),
        ftissue=_bootstrap(
            ftissue_unbound(OLD["ftissue_rap"], OLD["Kp_rap"], BP_RAP, FU_RAP),
            U.l_per_min,
            "The whole-body exchange of the unbound rapamycin, shared over every "
            "tissue by volume: the exchange of the hand-written model on the "
            "whole-blood concentration, `ftissue*Kp*BP/fu` on the unbound plasma "
            "concentration of the library. The exchange is not identifiable "
            "upwards (the profile of the fit of the hand-written model is flat "
            "above its value, the distribution is limited by the blood flow).",
        ),
        # per litre of liver (`LI__kps_rap`, the organ has `kps*Vli`)
        ps={
            Organ.LIVER: Value(
                per_unbound(OLD_FIXED["LI__RAPIM_k"], BP_RAP, FU_RAP),
                U.per_min,
                notes=(
                    "The fast exchange of the unbound rapamycin with the liver "
                    "per litre of liver (not fitted): the exchange of the "
                    "hand-written model with the blood of its liver, "
                    f"{OLD_FIXED['LI__RAPIM_k']:g} 1/min on the whole-blood "
                    f"concentration of its liver tissue of {_VLI_OLD} l, on the "
                    "unbound concentration of the library "
                    f"`k*{_VLI_OLD}*BP/({_VLI_REF}*fu)`: the liver equilibrates "
                    "with its plasma within seconds."
                ),
            )
        },
    ),
)
"""Rapamycin (sirolimus), metabolized by CYP3A4 and CYP3A5 in the gut wall and
the liver."""

METABOLITES = Substance(
    "rap_m",
    name="rapamycin metabolites",
    # the metabolites are lumped into one species in rapamycin equivalents
    # (the assays of the studies report rapamycin equivalents), so they carry
    # the molecular weight of rapamycin
    mr=MR_RAP,
    annotations=annotations.species["rap_m"],
    erythrocytes=Erythrocytes(
        "equilibrium",
        kbc=Value(
            _kbc(BP_RAP_M),
            U.dimensionless,
            notes=(
                "The blood cell to plasma coefficient of the metabolites from "
                f"the blood to plasma ratio {BP_RAP_M:g} of the total "
                "radioactivity after 14C-sirolimus (Leung2006, Tab. 2: the "
                "metabolites are 56 % of the radioactivity of the blood and "
                f"nearly all of the radioactivity of the plasma; {LEUNG2006}). "
                "The hand-written model assumed 1 (TODO.md: the metabolites are "
                "lumped and their excretion is not curated)."
            ),
        ),
    ),
    distribution=Kp(
        # the metabolites stay in the blood: the liver is the only organ they
        # enter, which their biliary efflux needs (the efflux crosses the
        # apical membrane of the hepatocytes)
        organs=frozenset({Organ.LIVER}),
        value=Value(
            BP_RAP_M,
            U.dimensionless,
            notes=(
                "The liver tissue to plasma coefficient of the metabolites: the "
                "fast exchange of the hand-written model held its liver tissue "
                "at the whole-blood concentration (a tissue to blood "
                "coefficient of 1), which is the blood to plasma ratio "
                f"{BP_RAP_M:g} times the plasma concentration. The metabolites "
                "enter no other tissue, as in the hand-written model."
            ),
        ),
        ps={
            Organ.LIVER: Value(
                per_unbound(OLD_FIXED["LI__RAPIM_k"], BP_RAP_M, 1.0),
                U.per_min,
                notes=(
                    "The fast exchange of the metabolites with the liver per "
                    "litre of liver (not fitted): the export of the hand-written "
                    f"model, {OLD_FIXED['LI__RAPIM_k']:g} 1/min of its liver "
                    "tissue, converted as the exchange of rapamycin; the liver "
                    "equilibrates with its plasma within seconds."
                ),
            )
        },
    ),
    excretion=Excretion(
        urine=True,
        fraction_reabsorbed=Value(
            F_REABSORBED_RAP_M,
            U.dimensionless,
            notes=(
                "The fraction of the filtered metabolites which is reabsorbed, "
                "solved (`models/solve.py`) for the 2.2 % of an oral dose of "
                f"14C-sirolimus which Leung2006 recovers in the urine; the "
                "hand-written model had a renal clearance of its metabolites of "
                f"{OLD_FIXED['KI__RXEX_k']:g} 1/min per litre of kidney, well "
                "below the filtration. The transporters of the metabolites are "
                "not known and their excretion is not curated (TODO.md)."
            ),
        ),
    ),
)
"""The metabolites of rapamycin, lumped into one species in rapamycin
equivalents: formed by CYP3A4 and CYP3A5 in the liver and the gut wall,
excreted into the bile and the urine."""


#: the parameters of the model which no field of the library holds: the
#: fraction of the rapamycin leaving the lumen which is absorbed in the fasted
#: state and its factor in the fed state (the `fabs` of the intestine is their
#: formula over `FED`), the capacity of CYP3A5 relative to CYP3A4 and the
#: CYP3A5 genotype
PARAMETERS: list[ModelParameter] = [
    ModelParameter(
        "fabs_ref_rap",
        Value(
            OLD_FIXED["GU__F_rap_abs"],
            U.dimensionless,
            notes=(
                "The fraction of the rapamycin leaving the lumen which is "
                "absorbed in the fasted state, the rest passes into the feces: "
                "the fixed `F_rap_abs` of the hand-written model, not fitted. "
                "The split between the fraction absorbed and the first pass of "
                "the gut wall is not identifiable without intravenous data "
                "(TODO.md), both together give the oral bioavailability of "
                "about 14 % of the Rapamune label."
            ),
        ),
        U.dimensionless,
        name="fraction absorbed rapamycin (fasted)",
        domain=FRACTION,
    ),
    ModelParameter(
        "f_fabs_fed_rap",
        _bootstrap(
            OLD["GU__FED_f_absorption"],
            U.dimensionless,
            "The factor of the fraction absorbed in the fed state (`FED` 1): a "
            "high fat meal increases the exposure of a dose about 1.35-fold "
            "(Zimmerman1999).",
        ),
        U.dimensionless,
        name="fed effect on the fraction absorbed rapamycin",
        domain=NONNEGATIVE,
    ),
    ModelParameter(
        "r_cyp3a5_rap",
        _bootstrap(
            OLD["r_cyp3a5"],
            U.dimensionless,
            "The capacity of CYP3A5 of the genotype `*1/*1` relative to the one "
            "of CYP3A4, in the liver and the gut wall (Zhang2017, Renders2007).",
        ),
        U.dimensionless,
        name="capacity of CYP3A5 relative to CYP3A4",
        domain=NONNEGATIVE,
    ),
    ModelParameter(
        "g_cyp3a5",
        Value(
            0.0,
            U.dimensionless,
            notes=(
                "The fraction of functional CYP3A5 alleles: `*3/*3` = 0 (no "
                "functional CYP3A5, the reference of the model and the genotype "
                "of most Caucasians), `*1/*3` = 0.5, `*1/*1` = 1, which the "
                "experiments set (ruling P32). The activities `GU__f_cyp3a5` "
                "and `LI__f_cyp3a5` of the library stay 1 and carry the "
                "inhibitors and inducers, so a bare simulation of the model is "
                "the reference genotype as in the hand-written model."
            ),
        ),
        U.dimensionless,
        name="CYP3A5 genotype (fraction of functional alleles)",
        domain=FRACTION,
    ),
]


def _cyp3a5(process: str) -> RateOf:
    """Get the capacity of the CYP3A5 branch of a CYP3A4 metabolism.

    The capacity of CYP3A5 relative to CYP3A4 times the genotype, 0 for the
    reference `*3/*3` (ruling P32).
    """
    return RateOf(
        process,
        Formula(
            "r_cyp3a5_rap * g_cyp3a5",
            U.dimensionless,
            notes=(
                "The capacity of CYP3A5 relative to CYP3A4 of the genotype "
                "(`g_cyp3a5`, 0 for the reference `*3/*3`), which the "
                "experiments set."
            ),
        ),
    )


CHEMISTRY = [
    Metabolism(
        "RAP2RX",
        Organ.LIVER,
        "rap",
        {"rap_m": 1.0},
        FirstOrder(
            k=_bootstrap(
                per_unbound(OLD["LI__RAP2RX_k"], BP_RAP, FU_RAP),
                U.per_min,
                "The metabolism of the unbound rapamycin by CYP3A4 in the liver "
                "per litre of liver: the blood clearance of rapamycin is 1.5 to "
                "4 l/hr, almost all of it hepatic (no intravenous study, so the "
                "clearance and the bioavailability cannot be separated, "
                "TODO.md). The metabolism is linear, the Km of the microsomes "
                "(8.07 uM, Sattler1992) is far above the concentrations of the "
                "therapeutic doses. The rate of the hand-written model on the "
                "whole-blood concentration of its liver, times `Vli_old*BP/(Vli*"
                "fu)`.",
            ),
            per_volume=True,
        ),
        protein="CYP3A4",
    ),
    Metabolism(
        "RAP2RX5",
        Organ.LIVER,
        "rap",
        {"rap_m": 1.0},
        FirstOrder(k=_cyp3a5("RAP2RX"), per_volume=True),
        protein="CYP3A5",
    ),
    Metabolism(
        "RAP2RXGU",
        Organ.SMALL_INTESTINE,
        "rap",
        {"rap_m": 1.0},
        FirstOrder(
            k=Value(
                SOLVED["GU__RAP2RXGU_k"],
                U.per_min,
                notes=(
                    "The metabolism of the unbound rapamycin by CYP3A4 in the "
                    "mucosa of the small intestine per litre of small intestine, "
                    "placed along the intestine by the expression of CYP3A4 "
                    "(Paine 1997): solved (`models/solve.py`) for the intestinal "
                    "availability of the hand-written model "
                    f"({SOLVED_TARGETS['GU__RAP2RXGU_k']:.4g}), which with its "
                    "fraction absorbed gives the oral bioavailability of about "
                    "14 % of the Rapamune label. The start value of the fit of "
                    "Task R2."
                ),
            ),
            per_volume=True,
        ),
        protein="CYP3A4",
    ),
    Metabolism(
        "RAP2RX5GU",
        Organ.SMALL_INTESTINE,
        "rap",
        {"rap_m": 1.0},
        FirstOrder(k=_cyp3a5("RAP2RXGU"), per_volume=True),
        protein="CYP3A5",
    ),
    Transport(
        "RAPPG",
        Organ.SMALL_INTESTINE,
        "rap",
        Direction.EFFLUX,
        Membrane.APICAL,
        FirstOrder(
            k=RateOf(
                "RAP2RXGU",
                Value(
                    OLD_FIXED["GU__RAPPG_k"] / OLD_FIXED["GU__RAP2RX_k"],
                    U.dimensionless,
                    notes=(
                        "The efflux of rapamycin by ABCB1 (P-glycoprotein) back "
                        "into the lumen relative to the metabolism of the gut "
                        "wall by CYP3A4, the ratio of the two fixed rates of the "
                        f"hand-written model ({OLD_FIXED['GU__RAPPG_k']:g} and "
                        f"{OLD_FIXED['GU__RAP2RX_k']:g} 1/min): the two are not "
                        "identifiable against each other from oral data, their "
                        "ratio is kept and the metabolism is solved for the "
                        "intestinal availability."
                    ),
                ),
            ),
            per_volume=True,
        ),
        protein="ABCB1",
    ),
    Transport(
        "RXEFF",
        Organ.SMALL_INTESTINE,
        "rap_m",
        Direction.EFFLUX,
        Membrane.APICAL,
        FirstOrder(
            k=Value(
                100.0,
                U.per_min,
                notes=(
                    "The release of the metabolites which the gut wall forms "
                    "into the lumen per litre of small intestine, not fitted; "
                    "they reach the feces with the transit of the lumen. The "
                    "hand-written model released all of them into the lumen "
                    f"({OLD_FIXED['GU__RXEFF_k']:g} 1/min of its enterocytes, "
                    "which had no other exit); in the library they can also "
                    "leave the mucosa into the portal blood, so the release "
                    "decides the share which reaches the lumen, "
                    "`k*Vsi*w/(k*Vsi*w + Qgut)` per segment with the share `w` "
                    "of the segment. Measured on the build (the duodenum): "
                    "6.133 l/min against the 0.0036 l/min of the mucosa, 99.94 "
                    "% into the lumen at this value and 94.5 % at the 1 1/min "
                    "of the hand-written model, because the mucosa of the "
                    "metabolites is permeability limited as well. With a "
                    "flow-limited mucosa the duodenum would carry them away "
                    "with `Qmu_du*BP` = 0.0989 l/min and the same two values "
                    "would be 98.4 % and 38.3 %: the release is fast so that "
                    "the lumen gets them whatever the barrier is."
                ),
            ),
            per_volume=True,
        ),
    ),
    Transport(
        "RXBEX",
        Organ.LIVER,
        "rap_m",
        Direction.EFFLUX,
        Membrane.APICAL,
        FirstOrder(
            k=Value(
                per_unbound(OLD_FIXED["LI__RXBEX_k"], BP_RAP_M, 1.0) / BP_RAP_M,
                U.per_min,
                notes=(
                    "The biliary excretion of the metabolites per litre of liver "
                    "(not fitted): after an oral dose of 14C-sirolimus 91 % of "
                    "the radioactivity is recovered in the feces and 2.2 % in "
                    f"the urine (Leung2006: {LEUNG2006}). The transporters are "
                    "not known (ABCB1 and ABCC2 are the candidates, the "
                    "hand-written model named none, TODO.md). The rate of the "
                    "hand-written model of its liver tissue, times the ratio of "
                    "the liver volumes; the metabolites follow the bile into the "
                    "duodenum and are not reabsorbed."
                ),
            ),
            per_volume=True,
        ),
    ),
]
"""The metabolism of rapamycin by CYP3A4 and CYP3A5 in the liver and the gut
wall, the efflux of rapamycin by ABCB1 back into the lumen, the release of the
metabolites of the gut wall into the lumen and their biliary excretion."""

SLOW_POOLS = [
    SlowPool(
        "rap",
        DEEP_ORGANS,
        k=_bootstrap(
            OLD["kdeep_rap"],
            U.per_min,
            "The exchange of rapamycin between the tissue and its slow pool per "
            "litre of tissue: after the distribution of the first day the "
            "concentration falls with the terminal half-life of 60 to 80 hr, "
            "which the release from the pool limits.",
        ),
        kp=_bootstrap(
            OLD["Kpdeep_rap"],
            U.dimensionless,
            "The concentration of the slow pool of rapamycin to the "
            "concentration of its tissue at equilibrium.",
        ),
        source=Part.TISSUE,
    )
]
"""The slow distribution of rapamycin into a deep pool of the tissues which
drain into the venous blood (the rest compartment of the hand-written
model)."""

OBSERVERS = [
    Observer(
        "Carm_blood_raptot",
        "Carm_blood_rap + Carm_blood_rap_m",
        U.mM,
        name="rapamycin and metabolites (arm vein blood)",
        notes=(
            "Rapamycin and its metabolites in whole blood, in rapamycin "
            "equivalents, for the comparison with the total radioactivity of "
            "the blood after 14C-sirolimus (Leung2006)."
        ),
    ),
    Observer(
        "Carm_raptot",
        "Carm_rap + Carm_rap_m",
        U.mM,
        name="rapamycin and metabolites (arm vein plasma)",
        notes=(
            "Rapamycin and its metabolites in plasma, in rapamycin equivalents, "
            "for the comparison with the total radioactivity of the plasma "
            "after 14C-sirolimus (Leung2006)."
        ),
    ),
    Observer(
        "Afeces_raptot",
        "Afeces_rap + Afeces_rap_m",
        U.mmole,
        name="rapamycin and metabolites (feces)",
        notes=(
            "Rapamycin and its metabolites in the feces, in rapamycin "
            "equivalents: the unabsorbed rapamycin and the metabolites of the "
            "bile and of the gut wall."
        ),
    ),
]
"""The sums of rapamycin and its metabolites which the studies measure."""

DEFINITION = PBPKDefinition(
    sid="rapamycin_body",
    substances=[RAPAMYCIN, METABOLITES],
    chemistry=CHEMISTRY,
    slow_pools=SLOW_POOLS,
    parameters=PARAMETERS,
    variants=Variants(
        organs={
            Organ.SMALL_INTESTINE: SegmentedIntestine(
                ka={
                    "rap": Value(
                        60 * OLD_FIXED["GU__RAPABS_k"],
                        U.per_hr,
                        notes=(
                            "The absorption of the dissolved rapamycin from the "
                            "lumen of every segment: the fixed "
                            f"{OLD_FIXED['GU__RAPABS_k']:g} 1/min of the "
                            "hand-written model, not fitted."
                        ),
                    )
                },
                fabs={
                    "rap": Formula(
                        "fabs_ref_rap * (1 dimensionless + FED * "
                        "(f_fabs_fed_rap - 1 dimensionless))",
                        U.dimensionless,
                        notes=(
                            "The fraction of the absorbed flux of rapamycin "
                            "which enters the enterocytes, the rest passes into "
                            "the feces: the fraction of the fasted state times "
                            "the factor of the fed state (`FED` 0 fasted, 0.5 a "
                            "light breakfast, 1 a high fat meal), the two "
                            "factors of food of the hand-written model."
                        ),
                    )
                },
                mucosa_ps={
                    "rap": Value(
                        SOLVED["GU__PS_mu_ref_rap"],
                        U.l_per_min,
                        notes=(
                            "The exchange of the mucosa of the small intestine "
                            "with its blood, which makes the gut wall of "
                            "rapamycin permeability limited (the Qgut model, "
                            f"Yang2007: {YANG2007}). Rapamycin has a blood "
                            "clearance of 1.5 to 4 l/hr and a gut wall which "
                            "extracts about 70 % of the absorbed dose: with the "
                            "flow-limited mucosa of the library that first pass "
                            "would clear about 20 l/hr of systemic rapamycin, "
                            "which the data exclude. Its value is solved "
                            "(`models/solve.py`) so that the gut wall takes 2 % "
                            "of the systemic blood clearance, a modelling "
                            "choice which keeps the structure of the "
                            "hand-written model (it let no systemic rapamycin "
                            "into its enterocytes); it is fitted in Task R2 "
                            "between the permeability clearance of the Qgut "
                            f"model ({CLPERM_RAP:.4g} l/min, the apparent "
                            "permeability of sirolimus in Caco-2 cells of "
                            f"Gertz2010 ({GERTZ2010}) scaled as Emoto2013 "
                            f"scales it ({EMOTO2013})) and the exchange at "
                            "which the gut wall would take a tenth of the "
                            f"blood clearance ({PS_MU_CEILING:.4g} l/min, "
                            "`permeability_for_share`, which the perpetrators "
                            "of the gut wall bound: they do not lengthen the "
                            "half-life of rapamycin). The mucosa is "
                            "permeability limited over that whole range: it "
                            "becomes flow limited at `Qmu_si*BP/fu`, about 873 "
                            "l/min, and the share of the mucosal blood which "
                            "reaches the enterocytes is 0.26 % at this value. "
                            "At the lower end the mucosa holds the absorbed "
                            "rapamycin for about a day (its coefficient "
                            "`K_mu_rap` is the Kp of the small intestine), "
                            "which the peak times of 1 to 2 hr exclude: the "
                            "data demand an exchange about "
                            f"{SOLVED['GU__PS_mu_ref_rap'] / CLPERM_RAP:.0f} "
                            "times the measured permeability (TODO.md)."
                        ),
                    ),
                    "rap_m": Value(
                        CLPERM_RAP,
                        U.l_per_min,
                        notes=(
                            "The exchange of the mucosa with its blood of the "
                            "metabolites, which the gut wall forms and effluxes "
                            "into the lumen: it keeps the systemic metabolites "
                            "out of the enterocytes, as in the hand-written "
                            "model. With the flow-limited mucosa of the library "
                            "the fast efflux into the lumen would clear 1.86 "
                            "l/min of plasma of the systemic metabolites, eight "
                            "times their biliary and fifteen times their renal "
                            "clearance, and less than half of the metabolites "
                            "which Leung2006 recovers in the urine would reach "
                            "it. No permeability is measured for the "
                            "metabolites: the model takes the permeability "
                            "clearance of the Qgut model of sirolimus "
                            f"({CLPERM_RAP:.4g} l/min, Gertz2010 and Emoto2013, "
                            "the lower bound of the exchange of rapamycin), "
                            "which leaves the gut wall 12 % of their systemic "
                            "clearance; their own exchange is not identifiable "
                            "from the data (TODO.md)."
                        ),
                    ),
                },
                mucosa_ps_per_volume=False,
            )
        }
    ),
    routes=[
        Route.iv("rap"),
        Route.oral(
            "rap",
            FirstOrderDissolution(
                k=_bootstrap(
                    OLD["GU__Ka_dis_rap"],
                    U.per_hr,
                    "The dissolution of rapamycin, of the oral solution as of "
                    "the tablets (the oral solution of Rapamune is an oily "
                    "solution which is diluted in water or juice before it is "
                    "taken, and the two formulations are bioequivalent): the "
                    "maximum is reached after 1 to 2 hr. The library has the "
                    "gastric emptying of the stomach apart.",
                ),
                fed=_bootstrap(
                    OLD["GU__FED_f_dissolution"],
                    U.dimensionless,
                    "The factor of the dissolution in the fed state (`FED` 1): a "
                    "high fat meal delays the maximum of rapamycin by about 1 hr "
                    "(Zimmerman1999). The library slows the gastric emptying of "
                    "the fed state as well, which comes on top.",
                ),
            ),
        ),
    ],
    observers=OBSERVERS,
    name="Rapamycin body model",
    notes="""
    # Physiologically based pharmacokinetic (PBPK) model rapamycin (body model)

    Whole-body physiologically based pharmacokinetic (PBPK) model of rapamycin
    (sirolimus) and its metabolites, built with the PBPK library
    `pkpdsim.pbpk`: the dissolution and the absorption of rapamycin in the
    intestine, its first pass metabolism by CYP3A4 and CYP3A5 in the
    permeability-limited gut wall with the efflux by ABCB1, its metabolism in
    the liver, its distribution into the tissues with a slow deep pool, and
    the excretion of the metabolites into the bile and the urine, with the
    effects of the inhibitors and inducers of CYP3A, of the CYP3A5 genotype,
    of cirrhosis and of renal impairment. The readouts are the whole-blood and
    plasma concentrations of the arm vein and the amounts in urine and feces.
    """
    + templates.terms_of_use,
    creators=templates.creators,
)
"""The rapamycin model."""
