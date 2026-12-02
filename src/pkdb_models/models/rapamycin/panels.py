"""The interactive panels of the rapamycin model, the pages of the rapamycin app.

The panels are declared as data, which the factory writes into the SBML of the
model (`pkpdsim.pbpk.create_archive(..., panels=)`, `models/factory.py`), and
the service and the web app read them from the SBML. The module imports
`sbmlsim.panel` and the helper of the body figure of pkpdsim, no model and no
simulator, so the package imports it at once; the values it takes from the
experiments (the activities of the perpetrators, the genotypes, the doses of
the studies) are written here and compared with the experiments by
`tests/models/test_rapamycin.py`.

Rapamycin (sirolimus) is taken orally and monitored by its trough in whole
blood, so every panel draws the whole blood concentration of an arm vein,
`Carm_blood_rap`, the observable of every fit, in `ng/ml`: every study reports
it in ng/ml and so does the therapeutic range of transplantation (about 5 to
15 ng/ml), so the unit of the panels is the unit of the clinic and of the data,
not the house unit of the app (`pkpdsim.webapp.readout_unit`, uM, which the
panels of the body figure keep). The model carries it in mM; the curve converts
it to nM and multiplies by the molecular weight of the model (914.17 g/mole, 1
nM is 0.914 ng/ml). The panels run the reference individual of the model, a
man of 73 kg and 176 cm, which the subtitles name since no knob moves it, and
start from its initial state; the model has no adopted fit yet (the refit of
Task R2, `TODO.md`), so its parameters carry no distribution and the panels
draw no band of the fit.

The pages answer the questions of the model:

- **Dose and food**: what does a single oral dose give, and what does a meal
  change? The knobs are the dose (0 to 45 mg, every milligram, the doses of
  the studies 0.5 to 42 mg as its stops, starting at 15 mg; the value axis of
  a panel follows the drawn curves, so the curve of every dose fills its
  axis) and the food (fasted, a light breakfast and a high-fat meal, `FED` 0,
  0.5 and 1 of `fasting_map`). 15 mg
  fasted peak at 41.4 ng/ml after 1.5 hr with a terminal half-life of 69 hr; a
  high-fat meal lowers the peak to 37.7 ng/ml, delays it to 3.6 hr and raises
  the AUC over six days by 60 %. The data are the healthy fasted and fed arms
  without an interacting drug, which train the fit: Zimmerman1999 (15 mg,
  fasted and fed), Tortorici2013 (15 mg), Zha2022 (2 mg), Korth-Bradley2012 (5
  mg, the Rapamune tablet, its two figures), Leelahavanichkul2005 (6 mg),
  Böttiger2001 and Zimmerman2003 (10 mg), Tortorici2014 (20 mg) and Leung2006
  (42 mg of the oral solution, whose peak of 151 ng/ml the model reaches to
  116 ng/ml). Left out are Brattstrom2000 (doses per body surface area of
  groups of their own) and BasaDenes2019 (a nano-amorphous formulation, a
  limitation of the model).
- **CYP3A and drugs**: how do the genotypes of CYP3A4 and CYP3A5 and the
  drugs which inhibit or induce CYP3A and ABCB1 change the exposure? The knobs
  are the dose (as above, starting at 10 mg, the dose of the interaction
  studies), the comedication (none, diltiazem, cyclosporine together with and 4
  hr before rapamycin, rifampin, ritonavir and tacrolimus), the CYP3A4
  genotype (*1/*1, *1/*1G, *1G/*1G, the activity 1, 1.33 and 1.66 of
  `cyp3a4_activity`) and the CYP3A5 genotype (*3/*3, *1/*3, *1/*1, `g_cyp3a5`
  0, 0.5 and 1); each genotype knob also offers the mean of the cohort of
  Zhang2017, which a group of the other gene has (`Zhang2017.mean_activity`).
  The drug sets the activities of CYP3A4, CYP3A5 and ABCB1 of the gut wall and
  of the liver of `INTERACTIONS` of the experiments (none for tacrolimus, which
  does not interact, Tortorici2013), the CYP3A4 genotype multiplies CYP3A4 in
  both. At 10 mg cyclosporine taken together raises the AUC over 20 days 3.3
  fold, 4 hr before 1.8 fold, diltiazem 1.6 fold, ritonavir 15 fold (and
  prolongs the half-life), rifampin lowers it to 0.18; CYP3A5 *1/*1 lowers it
  to 0.56 and CYP3A4 *1G/*1G to 0.43. The data are the genotype groups of
  Zhang2017 (5 mg) and the arms with and without the drug of Böttiger2001,
  Zimmerman2003, Tortorici2014, Zha2022 and Tortorici2013; the arms with an
  interacting drug are validation data, held out of the fit.
- **Liver and kidney**: how do liver cirrhosis and renal impairment change the
  exposure? The knobs are the dose (starting at 15 mg, the dose of
  Zimmerman2008), the cirrhosis (the Child-Pugh severity `CP_severity` of the
  library, 0 to 3, with the classes as its stops) and the creatinine clearance
  (0 to 150 ml/min, with the classes of renal impairment of
  `pkpdsim.impairment.RENAL_FUNCTION_GFR`, the reference individual and its
  healthy GFR in Child-Pugh C as its stops). The clearance is absolute, the
  renal function of the model is the clearance over the healthy GFR of the
  reference individual in its class of cirrhosis (`FCP_GFR`, as the
  glimepiride panels), so the condition of Zimmerman2008 Child-Pugh C, whose
  experiment runs the healthy kidney of the class, is the stop of 45 ml/min.
  Child-Pugh C raises the AUC over 13 days 1.9 fold and lowers the peak by a
  quarter (the AUC x3.1 and an unchanged Cmax of the study, `TODO.md`). Renal
  impairment lowers the whole blood concentration (the AUC to 0.45 at the end
  stage) although rapamycin is hardly excreted by the kidney (2.2 % of the
  radioactivity in the urine, Leung2006): the library lowers the hematocrit
  of chronic kidney disease (to 71 % at the end stage), and with the
  erythrocytes the capacity of the blood, which holds most of rapamycin. The
  data are Zimmerman2008 (15 mg, the controls and Child-Pugh C, a limitation
  of the model); Zimmerman2005 (Child-Pugh A and B) reports no timecourse and
  Rogers2008 (end stage renal disease after a gastric bypass) is a limitation.
- **Repeated doses**: how do the dose and the regimen reach the steady state
  of the therapeutic drug monitoring? The knobs are the dose of every
  administration (0 to 13 mg, every milligram, starting at the 3.6 mg once
  daily of Kelly1999), the dosing (once or twice daily), the loading dose (the
  first dose in mg in place of the dose of every administration: none, or the
  6 mg and the 15 mg of the label of Rapamune, which loads with 6 mg and then
  gives 2 mg daily, or up to 15 mg and then 5 mg daily), the comedication
  (cyclosporine of the transplant studies among the drugs), the food and the
  CYP3A5 genotype. Both panels draw the therapeutic range of the trough in
  transplantation, 5 to 15 ng/ml (`Panel.bands`). The panel of the first weeks gives the
  doses of 13 days and the morning of day 14 (the 27 twice daily doses of
  Zimmerman1997, 14 once daily doses) and shows their wash out until day 20;
  the panel of the steady state shows the day after the last of 8 weeks of
  doses (Kelly1999), when the accumulation of rapamycin, whose half-life is
  about 3 days, is complete. At 3.6 mg once daily with cyclosporine the trough
  rises from 4.9 ng/ml after the first dose to 20.8 ng/ml on day 13 and is 21.7
  ng/ml at the steady state, a loading dose of 15 mg gives a trough of 20.5
  ng/ml after the first day. The regimen of the label, 6 mg and then 2 mg once
  daily with cyclosporine together, reaches the range on the first day (a
  trough of 8.2 ng/ml, 2.7 ng/ml without the loading dose) and stays in it,
  12.1 ng/ml at the steady state; 2 mg once daily without cyclosporine gives a
  trough of 3.7 ng/ml at the steady state, 1.8 ng/ml in CYP3A5 *1/*1. The data
  are the dose groups of Zimmerman1997 (twice daily per body surface area,
  0.5 to 6.5 mg/m2, cyclosporine 3 hr after rapamycin and a light breakfast)
  and Kelly1999 (the solution and the tablet after 2, 4 and 8 weeks,
  cyclosporine together with rapamycin), validation data. The first dose is a
  derived target of the knobs (`FIRST_DOSE`, the loading dose where there is
  one), every further dose a timed change of the oral dose (`PanelChange`),
  since the protocol of `PanelDosing` gives every dose alike.
- **Whole-body model**: the body figure of the model, whose places open the
  time courses of the organs, the samples and the processes at the dose and
  the food of the first page (`pkpdsim.webapp.body_figure`).

A series is drawn at the state of the knobs its experiment runs
(`PanelData.at`), and every page offers these states as its scenarios, named by
what differs from the start of the page. The panels run the reference
individual and the experiments the body of the group: the peak of a panel at
the state of a series is within 22 % of the peak of its group in its own
experiment, the largest differences being the lighter groups of
Leelahavanichkul2005 (65 kg, 160 cm), Zhang2017 (63 to 65 kg) and the
controls of Zimmerman2008 (64 kg), which `tests/models/test_panels.py`
checks. A page of a single dose has two panels of one simulation: the first
two days on a linear axis, the absorption and the peak, and the whole
simulation on a logarithmic axis, the terminal phase, with the
pharmacokinetic parameters of the curve (`Panel.pk`). The error bars are the
standard deviation or the standard error which the study reports.
"""

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import NamedTuple

from pkpdsim.webapp import body_figure
from sbmlsim.panel import (
    AppPage,
    Choice,
    Knob,
    LinearConversion,
    PageScan,
    Panel,
    PanelBand,
    PanelChange,
    PanelCurve,
    PanelData,
    PanelSimulation,
    Scenario,
)

#: the no-break space which joins a number and its unit in a label, so that a
#: line never breaks between them
NBSP = "\u00a0"

#: the minutes of an hour and of a day, the time unit of the model is the minute
HOUR = 60.0
DAY = 24 * HOUR

#: the molecular weight of rapamycin as the model has it [g/mole], `Mr_rap`
MR_RAP = 914.1719

#: the whole blood concentration of rapamycin in an arm vein, the observable of
#: every fit and the matrix of therapeutic drug monitoring, delivered in `ng/ml`
#: (the unit of every study and of the therapeutic range): the concentration of
#: the model in `nM` times the molecular weight over 1000, 1 nM is 0.914 ng/ml
BLOOD = PanelCurve(
    id="Carm_blood_rap",
    label="whole blood",
    unit="ng/ml",
    conversion=LinearConversion(unit="nM", factor=MR_RAP / 1000.0),
)
#: the same curve on a logarithmic axis, for the terminal phase of weeks
BLOOD_LOG = BLOOD.model_copy(update={"scale": "log"})

#: the label of the value axis of every panel of the whole blood
BLOOD_AXIS = "blood conc."
#: the subtitle of the panels of the whole blood: the sample and the reference
#: individual of the model, which no knob moves
SUBTITLE = f"rapamycin in whole blood, a man of 73{NBSP}kg"


def mg(value: float) -> str:
    """Get the text of a dose in mg, joined to its unit by a no-break space."""
    return f"{value:g}{NBSP}mg"


def series(
    series_id: str,
    label: str,
    dataset: str,
    sel: str,
    at: Mapping[str, float],
    yerr: str | None = "mean_sd",
) -> PanelData:
    """Get a series of the mean whole blood concentration of a study group.

    Args:
        series_id: the id of the series.
        label: the study and the group as far as the knobs do not name it.
        dataset: the figure or table of the study.
        sel: the label of the rows of the series in the dataset.
        at: the state of the knobs the series was measured under.
        yerr: the column of the error the study reports, its standard
            deviation or its standard error.

    Returns:
        The series under the whole blood, in ng/ml as the data.
    """
    return PanelData(
        id=series_id,
        label=label,
        curve=BLOOD.id,
        dataset=dataset,
        x="time",
        y="mean",
        yerr=yerr,
        sel={"label": sel},
        at=dict(at),
    )


# ---------------------------------------------------------------------------
# the knobs
# ---------------------------------------------------------------------------

#: the single oral doses of the study data [mg], the stops of the dose knob
SINGLE_DOSES = (0.5, 2.0, 5.0, 6.0, 10.0, 15.0, 20.0, 42.0)
#: the largest single dose of the knob [mg], above the 42 mg of Leung2006
SINGLE_DOSE_MAX = 45.0


def dose_knob(default: float) -> Knob:
    """Get the knob of a single oral dose.

    Args:
        default: the dose the knob starts at [mg], a dose of the study data of
            the page.

    Returns:
        The oral dose from 0 to 45 mg, every milligram, with the doses of the
        study data as its stops.
    """
    return Knob(
        id="dose",
        label="dose",
        target="PODOSE_rap",
        unit="mg",
        kind="range",
        min=0.0,
        max=SINGLE_DOSE_MAX,
        steps=int(SINGLE_DOSE_MAX) + 1,
        choices=tuple(Choice(label=mg(dose), value=dose) for dose in SINGLE_DOSES),
        default=default,
    )


#: the fed state of the model, `FED`, the values of `fasting_map` of the
#: experiments: a high-fat meal is the fed state of Zimmerman1999, a light
#: breakfast half of its effect
FOOD = Knob(
    id="food",
    label="food",
    target="FED",
    kind="choice",
    choices=(
        Choice(label="fasted", value=0.0),
        Choice(label="light breakfast", value=0.5),
        Choice(label="high-fat meal", value=1.0),
    ),
    default=0.0,
)


class Comedication(NamedTuple):
    """A coadministered drug of the studies and its activities.

    The activities are the ones of `INTERACTIONS` of the experiments, which
    `tests/models/test_rapamycin.py` compares: CYP3A4 and CYP3A5 of the gut
    wall (`gut`) and of the liver (`liver`) and ABCB1 of the gut wall
    (`abcb1`).
    """

    label: str
    gut: float
    liver: float
    abcb1: float


#: the coadministered drugs by the value of the knob: none, the perpetrators of
#: the studies (`INTERACTIONS` of the experiments, the key of each in the
#: comment) and tacrolimus, which does not interact (Tortorici2013)
COMEDICATIONS: dict[int, Comedication] = {
    0: Comedication("none", 1.0, 1.0, 1.0),
    # diltiazem
    1: Comedication(
        f"diltiazem 120{NBSP}mg", 0.4497478440771623, 1.0, 0.4497478440771623
    ),
    # cyclosporine
    2: Comedication("cyclosporine together", 0.0, 1.0, 0.0),
    # cyclosporine_apart
    3: Comedication(
        f"cyclosporine 4{NBSP}h before", 0.35011783506055394, 1.0, 0.35011783506055394
    ),
    # rifampin
    4: Comedication(f"rifampin 600{NBSP}mg daily", 8.470441904522898, 1.1, 3.5),
    # ritonavir
    5: Comedication(f"ritonavir 100{NBSP}mg daily", 0.0, 0.05, 1.0),
    6: Comedication(f"tacrolimus 10{NBSP}mg", 1.0, 1.0, 1.0),
}
#: the keys of `INTERACTIONS` of the experiments by the value of the knob
INTERACTION_KEYS: dict[int, str] = {
    1: "diltiazem",
    2: "cyclosporine",
    3: "cyclosporine_apart",
    4: "rifampin",
    5: "ritonavir",
}
NONE, DILTIAZEM, CYCLOSPORINE, CYCLOSPORINE_APART, RIFAMPIN, RITONAVIR, TACROLIMUS = (
    range(7)
)


def comedication_knob(values: tuple[int, ...]) -> Knob:
    """Get the knob of the coadministered drug, without a target.

    Args:
        values: the drugs of the knob, keys of `COMEDICATIONS`.

    Returns:
        The choice of the drug, from which the activities are derived
        (`activity_formula`).
    """
    return Knob(
        id="comedication",
        label="comedication",
        kind="choice",
        choices=tuple(
            Choice(label=COMEDICATIONS[value].label, value=float(value))
            for value in values
        ),
        default=float(NONE),
    )


def activity_formula(field: str, factor: str = "") -> str:
    """Get the formula of an activity of the comedication knob.

    Args:
        field: the activity, `gut`, `liver` or `abcb1` of `Comedication`.
        factor: a knob the activity is multiplied by, the activity of CYP3A4 of
            the genotype; none without.

    Returns:
        A formula of the math of PEtab over the knob `comedication`: the
        activity of the drug the knob is at, 1 without a drug.
    """
    pieces = [
        f"{getattr(drug, field)!r}, comedication == {value}"
        for value, drug in COMEDICATIONS.items()
        if value != NONE and getattr(drug, field) != 1.0
    ]
    activity = f"piecewise({', '.join(pieces)}, 1)"
    return f"{factor} * {activity}" if factor else activity


#: the activity of CYP3A4 of the genotypes of Zhang2017, `cyp3a4_activity` of
#: the experiments: *1G has 1.66 times the activity of *1
CYP3A4_GENOTYPES = {"*1/*1": 1.0, "*1/*1G": 1.33, "*1G/*1G": 1.66}
#: the functional CYP3A5 of the genotypes, `g_cyp3a5` (`cyp3a5_genotype` of the
#: experiments): *3 is a null allele, *3/*3 the reference of the model
CYP3A5_GENOTYPES = {"*3/*3": 0.0, "*1/*3": 0.5, "*1/*1": 1.0}
#: the subjects of Zhang2017 per genotype, of whom a group of one gene has the
#: mean activity of the other gene (`Zhang2017.mean_activity`)
ZHANG2017_CYP3A4 = (18 * 1.0 + 10 * 1.33 + 3 * 1.66) / 31
ZHANG2017_CYP3A5 = (2 * 1.0 + 14 * 0.5 + 15 * 0.0) / 31


def genotype_knob(
    knob_id: str, gene: str, genotypes: Mapping[str, float], cohort: float | None
) -> Knob:
    """Get the choice of a genotype of CYP3A4 or CYP3A5.

    Args:
        knob_id: the id of the knob.
        gene: the gene.
        genotypes: the activity of every genotype.
        cohort: the mean activity of the cohort of Zhang2017, which its groups
            of the other gene have; none for a knob without it.

    Returns:
        The knob, starting at the reference genotype.
    """
    choices = [Choice(label=label, value=value) for label, value in genotypes.items()]
    if cohort is not None:
        choices.append(Choice(label="Zhang 2017 cohort", value=cohort))
    return Knob(
        id=knob_id,
        label=f"{gene} genotype",
        kind="choice",
        choices=tuple(choices),
        default=next(iter(genotypes.values())),
    )


#: the derived activities of the comedication and the CYP3A4 genotype: the
#: genotype multiplies CYP3A4 in the gut wall and in the liver, the drug
#: CYP3A4 and CYP3A5 of both and ABCB1 of the gut wall, as the experiments set
#: them (`Interaction.changes`, `Zhang2017.f_cyp3a`)
CYP3A_DERIVED = {
    "GU__f_cyp3a4": activity_formula("gut", "cyp3a4"),
    "GU__f_cyp3a5": activity_formula("gut"),
    "GU__f_abcb1": activity_formula("abcb1"),
    "LI__f_cyp3a4": activity_formula("liver", "cyp3a4"),
    "LI__f_cyp3a5": activity_formula("liver"),
}
#: the derived activities of the comedication alone, the reference CYP3A4
DRUG_DERIVED = {
    target: formula.removeprefix("cyp3a4 * ")
    for target, formula in CYP3A_DERIVED.items()
}

#: the Child-Pugh severity of the classes of cirrhosis, `CP_severity`
#: (`cirrhosis_map` of the experiments), linear in between
CIRRHOSIS = {
    "healthy": 0.0,
    "Child-Pugh A": 1.0,
    "Child-Pugh B": 2.0,
    "Child-Pugh C": 3.0,
}
CIRRHOSIS_KNOB = Knob(
    id="cirrhosis",
    label="cirrhosis",
    target="CP_severity",
    kind="range",
    min=0.0,
    max=3.0,
    steps=7,
    choices=tuple(
        Choice(label=label, value=value) for label, value in CIRRHOSIS.items()
    ),
    default=0.0,
)

#: the healthy GFR of the reference individual [ml/min], `GFR_base`
REFERENCE_GFR = 125.0
#: the factor of the GFR of the Child-Pugh classes, `fcp_gfr` of the model (1
#: up to the class A, 0.7 at B, 0.36 at C), linear in between
FCP_GFR = (
    "piecewise(1, cirrhosis < 1, 1 - 0.3 * (cirrhosis - 1), cirrhosis < 2, "
    "0.7 - 0.34 * (cirrhosis - 2), cirrhosis < 3, 0.36)"
)
#: the healthy GFR of the reference individual in Child-Pugh C [ml/min]
CP_C_GFR = REFERENCE_GFR * 0.36


def gfr_text(gfr: float) -> str:
    """Get the text of a GFR in ml/min: whole, but below 15 to a tenth."""
    return f"{gfr:.0f}" if gfr >= 15.0 else f"{gfr:.1f}"


#: the GFR of the classes of renal impairment [ml/min], the classes of
#: `pkpdsim.impairment.RENAL_FUNCTION_GFR`, the reference individual and its
#: healthy GFR in Child-Pugh C, the condition of Zimmerman2008
RENAL = {
    "reference": REFERENCE_GFR,
    "normal": 101.0,
    "Child-Pugh C": CP_C_GFR,
    "mild": 50.0,
    "moderate": 35.0,
    "severe": 20.0,
    "end stage": 10.5,
}
CRCL = Knob(
    id="crcl",
    label="creatinine clearance",
    unit="ml/min",
    kind="range",
    min=0.0,
    max=150.0,
    steps=31,
    choices=tuple(
        Choice(label=f"{label}, {gfr_text(value)}{NBSP}ml/min", value=value)
        for label, value in RENAL.items()
    ),
    default=REFERENCE_GFR,
)

#: the end of the time axis of the first panel of a page of a single dose [hr]
EARLY_X_MAX = 48.0


def blood_panels(
    page: str,
    knobs: tuple[Knob, ...],
    data: tuple[PanelData, ...],
    simulation: PanelSimulation,
) -> tuple[Panel, Panel]:
    """Get the two panels of the whole blood of a page of a single dose.

    Both run one simulation, so a state of the knobs is one run: the first
    panel shows its first two days on a linear axis, the peak and the
    absorption, the second the whole simulation on a logarithmic axis, the
    terminal phase of weeks, with the pharmacokinetic parameters of its curve.

    Args:
        page: the id of the page, the prefix of the ids of the panels.
        knobs: the knobs of both panels.
        data: the study data of both panels.
        simulation: the simulation of both panels.

    Returns:
        The panel of the first two days and the one of the terminal phase.
    """
    early = Panel(
        id=f"{page}_early",
        title="The first two days",
        subtitle=SUBTITLE,
        y_label=BLOOD_AXIS,
        x_max=EARLY_X_MAX,
        knobs=knobs,
        curves=(BLOOD,),
        data=data,
        simulation=simulation,
    )
    terminal = Panel(
        id=f"{page}_terminal",
        title="The terminal phase",
        subtitle=SUBTITLE,
        y_label=BLOOD_AXIS,
        knobs=knobs,
        curves=(BLOOD_LOG,),
        data=data,
        simulation=simulation,
        pk=True,
    )
    return early, terminal


# ---------------------------------------------------------------------------
# page 1: the dose and the food
# ---------------------------------------------------------------------------

#: the end of a single dose [min]: six days, the last sample of most studies
SINGLE_END = 144 * HOUR
SINGLE_SIMULATION = PanelSimulation(end=SINGLE_END, points=1440, x_unit="hr")

DOSE_KNOB = dose_knob(15.0)

DOSE_DATA = (
    series(
        "zimmerman1999_fasted",
        "Zimmerman 1999",
        "Zimmerman1999_Fig1",
        "rapamycin_RAP15_FASTED",
        {"dose": 15.0, "food": 0.0},
        yerr="mean_se",
    ),
    series(
        "zimmerman1999_fed",
        "Zimmerman 1999",
        "Zimmerman1999_Fig1",
        "rapamycin_RAP15_FED",
        {"dose": 15.0, "food": 1.0},
        yerr="mean_se",
    ),
    series(
        "tortorici2013",
        "Tortorici 2013",
        "Tortorici2013_Fig1",
        "rapamycin_RAP15",
        {"dose": 15.0, "food": 0.0},
    ),
    series(
        "zha2022",
        "Zha 2022",
        "Zha2022_Fig2",
        "rapamycin_RAP2",
        {"dose": 2.0, "food": 0.0},
    ),
    series(
        "korthbradley2012",
        "Korth-Bradley 2012",
        "KorthBradley2012_Fig1",
        "rapamycin_RAP_T5",
        {"dose": 5.0, "food": 0.0},
    ),
    series(
        "korthbradley2012_early",
        "Korth-Bradley 2012, early",
        "KorthBradley2012_Fig2",
        "rapamycin2_RAP_T5",
        {"dose": 5.0, "food": 0.0},
    ),
    series(
        "leelahavanichkul2005",
        "Leelahavanichkul 2005",
        "Leelahavanichkul2005_Tab3",
        "rapamycin_RAP6",
        {"dose": 6.0, "food": 0.0},
    ),
    series(
        "bottiger2001",
        "Böttiger 2001",
        "Bottiger2001_Fig1",
        "rapamycin_RAP10",
        {"dose": 10.0, "food": 0.0},
    ),
    series(
        "zimmerman2003",
        "Zimmerman 2003",
        "Zimmerman2003_Fig1",
        "rapa_RAP10",
        {"dose": 10.0, "food": 0.0},
    ),
    series(
        "tortorici2014",
        "Tortorici 2014",
        "Tortorici2014_Fig1",
        "rapamycin_RAP20",
        {"dose": 20.0, "food": 0.0},
    ),
    series(
        "leung2006",
        "Leung 2006",
        "Leung2006_Fig2",
        "rapamycin_blood",
        {"dose": 42.0, "food": 0.0},
    ),
)

DOSE_EARLY, DOSE_TERMINAL = blood_panels(
    "dose", (DOSE_KNOB, FOOD), DOSE_DATA, SINGLE_SIMULATION
)

# ---------------------------------------------------------------------------
# page 2: CYP3A, the genotypes and the interacting drugs
# ---------------------------------------------------------------------------

CYP3A_DOSE = dose_knob(10.0)
CYP3A4_KNOB = genotype_knob("cyp3a4", "CYP3A4", CYP3A4_GENOTYPES, ZHANG2017_CYP3A4)
CYP3A5_KNOB = genotype_knob(
    "cyp3a5", "CYP3A5", CYP3A5_GENOTYPES, ZHANG2017_CYP3A5
).model_copy(update={"target": "g_cyp3a5"})
CYP3A_COMEDICATION = comedication_knob(tuple(COMEDICATIONS))
CYP3A_KNOBS = (CYP3A_DOSE, CYP3A_COMEDICATION, CYP3A4_KNOB, CYP3A5_KNOB)

#: the end of the simulation of the terminal phase [min]: 20 days, the last
#: sample of Zha2022 (480 hr), whose ritonavir prolongs the half-life to 249 hr
CYP3A_END = 480 * HOUR
CYP3A_SIMULATION = PanelSimulation(
    end=CYP3A_END, points=1920, x_unit="hr", derived=CYP3A_DERIVED
)

#: the reference genotypes, which every study but Zhang2017 runs
REFERENCE_GENOTYPE = {"cyp3a4": 1.0, "cyp3a5": 0.0}


def drug_series(
    series_id: str,
    label: str,
    dataset: str,
    sel: str,
    dose: float,
    comedication: int,
    yerr: str | None = "mean_sd",
) -> PanelData:
    """Get a series of a study of an interaction, at the reference genotypes."""
    return series(
        series_id,
        label,
        dataset,
        sel,
        {"dose": dose, "comedication": float(comedication), **REFERENCE_GENOTYPE},
        yerr=yerr,
    )


ZHANG2017_GROUPS = {
    "CYP3A4_1_1": (CYP3A4_GENOTYPES["*1/*1"], ZHANG2017_CYP3A5),
    "CYP3A4_1_1G": (CYP3A4_GENOTYPES["*1/*1G"], ZHANG2017_CYP3A5),
    "CYP3A4_1G_1G": (CYP3A4_GENOTYPES["*1G/*1G"], ZHANG2017_CYP3A5),
    "CYP3A5_1_1": (ZHANG2017_CYP3A4, CYP3A5_GENOTYPES["*1/*1"]),
    "CYP3A5_1_3": (ZHANG2017_CYP3A4, CYP3A5_GENOTYPES["*1/*3"]),
    "CYP3A5_3_3": (ZHANG2017_CYP3A4, CYP3A5_GENOTYPES["*3/*3"]),
}

CYP3A_DATA = (
    *(
        series(
            f"zhang2017_{group.lower()}",
            "Zhang 2017",
            f"Zhang2017_Fig1{'A' if group.startswith('CYP3A4') else 'B'}",
            f"rapamycin_RAP5_{group}",
            {
                "dose": 5.0,
                "comedication": float(NONE),
                "cyp3a4": cyp3a4,
                "cyp3a5": cyp3a5,
            },
        )
        for group, (cyp3a4, cyp3a5) in ZHANG2017_GROUPS.items()
    ),
    drug_series(
        "bottiger2001",
        "Böttiger 2001",
        "Bottiger2001_Fig1",
        "rapamycin_RAP10",
        10.0,
        NONE,
    ),
    drug_series(
        "bottiger2001_diltiazem",
        "Böttiger 2001",
        "Bottiger2001_Fig1",
        "rapamycin_RAP10_DIL120",
        10.0,
        DILTIAZEM,
    ),
    drug_series(
        "zimmerman2003",
        "Zimmerman 2003",
        "Zimmerman2003_Fig1",
        "rapa_RAP10",
        10.0,
        NONE,
    ),
    drug_series(
        "zimmerman2003_cyclosporine",
        "Zimmerman 2003",
        "Zimmerman2003_Fig1",
        "rapa_RAP10_CSA300",
        10.0,
        CYCLOSPORINE,
    ),
    drug_series(
        "zimmerman2003_cyclosporine_apart",
        "Zimmerman 2003",
        "Zimmerman2003_Fig1",
        "rapa_RAP10_CSA300_4h_before",
        10.0,
        CYCLOSPORINE_APART,
    ),
    drug_series(
        "tortorici2014",
        "Tortorici 2014",
        "Tortorici2014_Fig1",
        "rapamycin_RAP20",
        20.0,
        NONE,
    ),
    drug_series(
        "tortorici2014_rifampin",
        "Tortorici 2014",
        "Tortorici2014_Fig1",
        "rapamycin_RAP20_RIF600",
        20.0,
        RIFAMPIN,
    ),
    drug_series("zha2022", "Zha 2022", "Zha2022_Fig2", "rapamycin_RAP2", 2.0, NONE),
    drug_series(
        "zha2022_ritonavir",
        "Zha 2022",
        "Zha2022_Fig2",
        "rapamycin_RAP05_RTV",
        0.5,
        RITONAVIR,
    ),
    drug_series(
        "tortorici2013",
        "Tortorici 2013",
        "Tortorici2013_Fig1",
        "rapamycin_RAP15",
        15.0,
        NONE,
    ),
    drug_series(
        "tortorici2013_tacrolimus",
        "Tortorici 2013, together",
        "Tortorici2013_Fig1",
        "rapamycin_RAP15_TAC10",
        15.0,
        TACROLIMUS,
        yerr=None,
    ),
    drug_series(
        "tortorici2013_tacrolimus_apart",
        f"Tortorici 2013, 4{NBSP}h apart",
        "Tortorici2013_Fig1",
        "rapamycin_RAP15_TAC10_4H",
        15.0,
        TACROLIMUS,
        yerr=None,
    ),
)

CYP3A_EARLY, CYP3A_TERMINAL = blood_panels(
    "cyp3a", CYP3A_KNOBS, CYP3A_DATA, CYP3A_SIMULATION
)

# ---------------------------------------------------------------------------
# page 3: the liver and the kidney
# ---------------------------------------------------------------------------

#: the end of the simulation of the impairment [min]: 13 days, the last
#: sample of Zimmerman2008
IMPAIRMENT_END = 312 * HOUR
IMPAIRMENT_SIMULATION = PanelSimulation(
    end=IMPAIRMENT_END,
    points=1560,
    x_unit="hr",
    derived={"f_renal_function": f"crcl / ({REFERENCE_GFR:g} * {FCP_GFR})"},
)
IMPAIRMENT_KNOBS = (dose_knob(15.0), CIRRHOSIS_KNOB, CRCL)

IMPAIRMENT_DATA = (
    series(
        "zimmerman2008_control",
        "Zimmerman 2008",
        "Zimmerman2008_Fig1",
        "rapamycin_RAP15_CONTROL",
        {"dose": 15.0, "cirrhosis": 0.0, "crcl": REFERENCE_GFR},
        yerr="mean_se",
    ),
    series(
        "zimmerman2008_child_pugh_c",
        "Zimmerman 2008",
        "Zimmerman2008_Fig1",
        "rapamycin_RAP15_GRADE_C",
        {"dose": 15.0, "cirrhosis": 3.0, "crcl": CP_C_GFR},
        yerr="mean_se",
    ),
)

IMPAIRMENT_EARLY, IMPAIRMENT_TERMINAL = blood_panels(
    "impairment", IMPAIRMENT_KNOBS, IMPAIRMENT_DATA, IMPAIRMENT_SIMULATION
)

# ---------------------------------------------------------------------------
# page 4: repeated doses
# ---------------------------------------------------------------------------

#: the dosing intervals [hr]
INTERVALS = {"once daily": 24.0, "twice daily": 12.0}
INTERVAL = Knob(
    id="interval",
    label="dosing",
    unit="hr",
    kind="choice",
    choices=tuple(
        Choice(label=label, value=value) for label, value in INTERVALS.items()
    ),
    default=INTERVALS["once daily"],
)

#: the body surface area of the patients of Zimmerman1997 [m2], whose doses
#: are per body surface area
ZIMMERMAN1997_BSA = 1.89
#: the doses of Zimmerman1997 per body surface area [mg/m2]
ZIMMERMAN1997_DOSES = {
    "RAP05": 0.5,
    "RAP1_5": 1.5,
    "RAP2_5": 2.5,
    "RAP3_5": 3.5,
    "RAP6_5": 6.5,
}
#: the daily dose of Kelly1999 [mg]
KELLY1999_DOSE = 3.6

#: the largest dose of every administration of the knob [mg], above the 12.3 mg
#: of the 6.5 mg/m2 of Zimmerman1997
MAINTENANCE_MAX = 13.0

#: the dose of every administration, without a target: the first dose is the
#: loading dose or this dose (`FIRST_DOSE`), every further dose adds it
MAINTENANCE = Knob(
    id="maintenance",
    label="dose",
    unit="mg",
    kind="range",
    min=0.0,
    max=MAINTENANCE_MAX,
    steps=int(MAINTENANCE_MAX) + 1,
    choices=(
        *(Choice(label=mg(value), value=value) for value in (1.0, 2.0, 5.0)),
        Choice(label=f"{mg(KELLY1999_DOSE)}, Kelly 1999", value=KELLY1999_DOSE),
        *(
            Choice(
                label=f"{mg(round(dose * ZIMMERMAN1997_BSA, 3))}, {dose:g}{NBSP}mg/m²",
                value=round(dose * ZIMMERMAN1997_BSA, 3),
            )
            for dose in ZIMMERMAN1997_DOSES.values()
        ),
    ),
    default=KELLY1999_DOSE,
)
#: the loading doses of the label of Rapamune [mg]: 6 mg and then 2 mg daily,
#: or up to 15 mg and then 5 mg daily for a patient at high immunological risk
LOADING_DOSES = (6.0, 15.0)
#: the loading dose, the first dose in mg in place of the dose of the knob
#: `maintenance`, none (0) by default
LOADING = Knob(
    id="loading",
    label="loading dose",
    unit="mg",
    kind="choice",
    choices=(
        Choice(label="none", value=0.0),
        *(Choice(label=mg(dose), value=dose) for dose in LOADING_DOSES),
    ),
    default=0.0,
)
#: the first dose: the loading dose where there is one, else the dose of every
#: administration
FIRST_DOSE = "piecewise(loading, loading > 0, maintenance)"
REGIMEN_COMEDICATION = comedication_knob(
    (NONE, CYCLOSPORINE, CYCLOSPORINE_APART, DILTIAZEM, RIFAMPIN, RITONAVIR)
).model_copy(update={"default": float(CYCLOSPORINE)})
REGIMEN_CYP3A5 = genotype_knob("cyp3a5", "CYP3A5", CYP3A5_GENOTYPES, None).model_copy(
    update={"target": "g_cyp3a5"}
)
REGIMEN_KNOBS = (
    MAINTENANCE,
    INTERVAL,
    LOADING,
    REGIMEN_COMEDICATION,
    FOOD,
    REGIMEN_CYP3A5,
)

#: the doses of the first weeks are given for 13 days and the morning of day
#: 14, the 27 doses of Zimmerman1997 twice daily and 14 once daily
WEEKS_LAST_DOSE = 13 * DAY
#: the end of the first weeks [min], the last sample of Zimmerman1997, day 19
WEEKS_END = 20 * DAY
#: the last dose of the steady state [min]: day 56, the last of the eight weeks
#: of Kelly1999, whose profile starts there
STEADY_DOSE = 55 * DAY
#: the end of the steady state [min], one day after its last once-daily dose
STEADY_END = STEADY_DOSE + DAY


def dose_changes(last: float, end: float) -> tuple[PanelChange, ...]:
    """Get the repeated doses of the two intervals, after the first dose.

    The first dose is the loading dose or the maintenance dose (`FIRST_DOSE`,
    a derived target), every further dose adds the maintenance dose to the
    oral dose of the model at its time, in the state before it, as
    `PanelDosing` does.

    Args:
        last: the time of the last dose [min].
        end: the end of the simulation [min].

    Returns:
        The changes of both intervals, each for its choice of the knob.
    """
    changes = []
    for interval in INTERVALS.values():
        step = interval * HOUR
        k = 1
        while k * step <= last and k * step < end:
            changes.append(
                PanelChange(
                    time=k * step,
                    target="PODOSE_rap",
                    formula="PODOSE_rap + maintenance",
                    at={"interval": interval},
                )
            )
            k += 1
    return tuple(sorted(changes, key=lambda change: change.time))


#: the activities of the comedication and the first dose
REGIMEN_DERIVED = {**DRUG_DERIVED, "PODOSE_rap": FIRST_DOSE}

WEEKS_SIMULATION = PanelSimulation(
    end=WEEKS_END,
    points=960,
    x_unit="day",
    derived=REGIMEN_DERIVED,
    changes=dose_changes(WEEKS_LAST_DOSE, WEEKS_END),
)
#: the output of the steady state, every 6 minutes of its last day
STEADY_TIMES = tuple(STEADY_DOSE + k * 6.0 for k in range(241))
STEADY_SIMULATION = PanelSimulation(
    end=STEADY_END,
    output="times",
    times=STEADY_TIMES,
    time_shift=-STEADY_DOSE,
    x_unit="hr",
    derived=REGIMEN_DERIVED,
    changes=dose_changes(STEADY_END - 1.0, STEADY_END),
)

ZIMMERMAN1997_DATA = tuple(
    series(
        f"zimmerman1997_{key.lower()}",
        "Zimmerman 1997",
        "Zimmerman1997_Fig1",
        label,
        {
            "maintenance": round(ZIMMERMAN1997_DOSES[key] * ZIMMERMAN1997_BSA, 3),
            "interval": INTERVALS["twice daily"],
            "loading": 0.0,
            "comedication": float(CYCLOSPORINE_APART),
            "food": 0.5,
            "cyp3a5": 0.0,
        },
    )
    for key, label in {
        "RAP05": "blood_D0_5",
        "RAP1_5": "blood_D1_5",
        "RAP2_5": "blood_D2_5A",
        "RAP3_5": "blood_D3_5",
        "RAP6_5": "blood_D6_5",
    }.items()
)
KELLY1999_DATA = tuple(
    series(
        f"kelly1999_{key.lower()}",
        label,
        "Kelly1999_Fig1",
        f"rapamycin_RAP_{key}_CSA",
        {
            "maintenance": KELLY1999_DOSE,
            "interval": INTERVALS["once daily"],
            "loading": 0.0,
            "comedication": float(CYCLOSPORINE),
            "food": 0.0,
            "cyp3a5": 0.0,
        },
    )
    for key, label in {
        "L": "Kelly 1999, solution",
        "T2": "Kelly 1999, tablet week 2",
        "T4": "Kelly 1999, tablet week 4",
        "T8": "Kelly 1999, tablet week 8",
    }.items()
)

#: the therapeutic range of the trough of rapamycin in whole blood [ng/ml], about
#: 5 to 15 ng/ml in transplantation, drawn on the panels of repeated doses,
#: whose troughs it is about
THERAPEUTIC_RANGE = PanelBand(low=5.0, high=15.0, label="therapeutic range")

WEEKS_PANEL = Panel(
    id="weeks",
    title="The first weeks",
    subtitle=SUBTITLE,
    y_label=BLOOD_AXIS,
    knobs=REGIMEN_KNOBS,
    curves=(BLOOD,),
    bands=(THERAPEUTIC_RANGE,),
    data=ZIMMERMAN1997_DATA,
    simulation=WEEKS_SIMULATION,
)
STEADY_PANEL = Panel(
    id="steady_state",
    title="A day at steady state",
    subtitle=SUBTITLE,
    y_label=BLOOD_AXIS,
    knobs=REGIMEN_KNOBS,
    curves=(BLOOD,),
    # the axis starts at zero: the curve of a dosing interval at the steady
    # state starts at its trough, and an axis of the curve alone would draw the
    # fluctuation between trough and peak as if the trough were zero
    y_min=0.0,
    x_max=24.0,
    bands=(THERAPEUTIC_RANGE,),
    data=KELLY1999_DATA,
    simulation=STEADY_SIMULATION,
)

# ---------------------------------------------------------------------------
# the body figure
# ---------------------------------------------------------------------------

FIGURE_DIR = Path(__file__).parent / "models" / "output" / "models"
FIGURE_PANELS, FIGURE, FIGURE_DROPPED = body_figure(
    FIGURE_DIR / "rapamycin_body_body.svg",
    FIGURE_DIR / "rapamycin_body_flat.xml",
    simulation=SINGLE_SIMULATION,
    title="Rapamycin PBPK model",
    credit="pkpdsim, the whole-body model of the release",
    substances={"rapamycin metabolites": "metabolites"},
    knobs=(DOSE_KNOB, FOOD),
)

PANELS: dict[str, Panel] = {
    **{
        panel.id: panel
        for panel in (
            DOSE_EARLY,
            DOSE_TERMINAL,
            CYP3A_EARLY,
            CYP3A_TERMINAL,
            IMPAIRMENT_EARLY,
            IMPAIRMENT_TERMINAL,
            WEEKS_PANEL,
            STEADY_PANEL,
        )
    },
    **FIGURE_PANELS,
}


def conditions(panels: tuple[Panel, ...]) -> list[dict[str, float]]:
    """Get the conditions of the series of panels, each once, in their order."""
    seen: list[dict[str, float]] = []
    for panel in panels:
        for data in panel.data:
            at = dict(data.at or {})
            if at not in seen:
                seen.append(at)
    return seen


def choice_label(knob: Knob, value: float) -> str:
    """Get the label of the choice or the stop of a knob at a value."""
    (label,) = (choice.label for choice in knob.choices if choice.value == value)
    return label


def single_dose_label(at: Mapping[str, float]) -> str:
    """Get the label of a condition of a single dose: the dose and what differs.

    The dose comes first, then the food where it is not fasted, the drug
    where there is one, the genotypes where they are not the reference and the
    cirrhosis where there is one.
    """
    parts = [mg(at["dose"])]
    if at.get("food", 0.0) != 0.0:
        parts.append(choice_label(FOOD, at["food"]))
    if at.get("comedication", float(NONE)) != float(NONE):
        parts.append(choice_label(CYP3A_COMEDICATION, at["comedication"]))
    if at.get("cyp3a4", 1.0) != 1.0 or at.get("cyp3a5", 0.0) != 0.0:
        if at["cyp3a4"] == ZHANG2017_CYP3A4:
            parts.append(f"CYP3A5 {choice_label(CYP3A5_KNOB, at['cyp3a5'])}")
        else:
            parts.append(f"CYP3A4 {choice_label(CYP3A4_KNOB, at['cyp3a4'])}")
    if at.get("cirrhosis", 0.0) != 0.0:
        parts.append(choice_label(CIRRHOSIS_KNOB, at["cirrhosis"]))
    return ", ".join(parts)


def regimen_label(at: Mapping[str, float]) -> str:
    """Get the label of a condition of repeated doses, its study and its dose."""
    if at["interval"] == INTERVALS["once daily"]:
        return f"Kelly 1999, {mg(at['maintenance'])} daily"
    per_area = at["maintenance"] / ZIMMERMAN1997_BSA
    return f"Zimmerman 1997, {per_area:.2g}{NBSP}mg/m²"


def scenarios(
    panels: tuple[Panel, ...], label: Callable[[Mapping[str, float]], str]
) -> tuple[Scenario, ...]:
    """Get the scenarios of a page, one per condition of its study data.

    Args:
        panels: the panels of the page.
        label: the function which labels a condition.

    Returns:
        A scenario per condition of a series, which sets the knobs of the
        condition, in the order of the series.
    """
    return tuple(
        Scenario(id=f"condition_{k}", label=label(at), values=at)
        for k, at in enumerate(conditions(panels))
    )


PAGES: tuple[AppPage, ...] = (
    AppPage(
        id="dose",
        title="Dose and food",
        panels=(DOSE_EARLY.id, DOSE_TERMINAL.id),
        scenarios=scenarios((DOSE_EARLY,), single_dose_label),
        scan=(PageScan(knob="food"),),
    ),
    AppPage(
        id="cyp3a",
        title="CYP3A and drugs",
        panels=(CYP3A_EARLY.id, CYP3A_TERMINAL.id),
        scenarios=scenarios((CYP3A_EARLY,), single_dose_label),
        scan=(
            PageScan(knob="comedication"),
            PageScan(knob="cyp3a4"),
            PageScan(knob="cyp3a5"),
        ),
    ),
    AppPage(
        id="impairment",
        title="Liver and kidney",
        panels=(IMPAIRMENT_EARLY.id, IMPAIRMENT_TERMINAL.id),
        scenarios=scenarios((IMPAIRMENT_EARLY,), single_dose_label),
        scan=(PageScan(knob="cirrhosis"), PageScan(knob="crcl")),
    ),
    AppPage(
        id="regimen",
        title="Repeated doses",
        panels=(WEEKS_PANEL.id, STEADY_PANEL.id),
        scenarios=scenarios((WEEKS_PANEL, STEADY_PANEL), regimen_label),
        scan=(PageScan(knob="loading"), PageScan(knob="comedication")),
    ),
    AppPage(
        id="body",
        title="Whole-body model",
        panels=tuple(FIGURE_PANELS),
        figure=True,
        size="small",
    ),
)
