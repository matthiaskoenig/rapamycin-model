"""Sensitivity analysis of the rapamycin model.

The outputs are the pharmacokinetic parameters of rapamycin in whole blood
after a single oral dose of 5 mg (the non-compartmental analysis of
`pkpdutils`) over 14 days, long enough for the terminal phase (a half-life of
about 60 hr). The parameters are a list (`PARAMETER_IDS`): the covariates and
the impairments of the individual, the fitted parameters (`FITTED_IDS`, the
parameters of the fit definitions), the activities of CYP3A4 and ABCB1 in the
gut wall and of CYP3A4 in the liver, the fraction unbound, the erythrocytes,
the fixed values of the absorption, of the gut wall and of the excretion of
the metabolites, and the reference physiology of the library with the shares
of the cardiac output and the reference masses of the liver, the small
intestine and the kidney, with bounds of
+-15 % around their value (a severity, 0 in the healthy individual, from 0 to
15 % of its scale). The CYP3A5 genotype `g_cyp3a5` is 0 in the reference
individual (`*3/*3`), so it is a group of the analyses and not a parameter. A model of the library has
hundreds of parameters, most of them initial assignments of the covariates,
which an analysis of all constant parameters would vary as well. The analyses
are run with run_sensitivity, the local analysis by default:

    run_sensitivity pkdb_models.models.rapamycin
    run_sensitivity pkdb_models.models.rapamycin local sampling

The analyses run on `sbmlsim.sensitivity.runner.SensitivityRunner`, which
writes the table of the parameters into `results/sensitivity` of the model and
the tables and figures of an analysis into `results/sensitivity/<analysis>`. An
analysis does not vary a parameter which one of its groups sets
(`sbmlsim.sensitivity.runner.free_parameters`): `sampling`, over the groups,
leaves out `CP_severity`; the genotype is a group of its own. The environment
variable `PKPDSIM_SENSITIVITY_N` replaces the numbers of samples of the global
analyses for a quick run, see `sbmlsim.sensitivity.runner.sample_size`.
`pkpdsim.sensitivity.sample_size`.

The model without rapamycin is stationary, so the simulation of a group
starts with the dose.
"""

from collections.abc import Mapping

from pkpdsim.sensitivity import library_parameters, pk_observables
from pkpdutils import NCAOptions
from sbmlsim import Q
from sbmlsim.sensitivity.parameters import SensitivityParameter
from sbmlsim.sensitivity.runner import (
    FastAnalysis,
    LocalAnalysis,
    SamplingAnalysis,
    SensitivityGroup,
    SensitivityOutput,
    SensitivityRunner,
    SobolAnalysis,
)
from sbmlsim.simulation import Simulation

from pkdb_models.models.rapamycin import MODEL, MODEL_PATH
from pkdb_models.models.rapamycin.experiments.base_experiment import (
    RapamycinSimulationExperiment,
)
from pkdb_models.models.rapamycin.fitting.parameters import parameters_pk

#: oral dose of rapamycin of the analysis [mg]
DOSE_RAP = 5
#: the hours after the dose
END_HR = 14 * 24
#: fraction of the bounds of a parameter relative to its value
BOUNDS_FRACTION = 0.15

#: outputs of the non-compartmental analysis of rapamycin -> unit of the output
PK_OUTPUTS: dict[str, str] = {
    "auc_inf_obs": "mM*min",
    "cmax": "mM",
    "tmax": "min",
    "thalf": "min",
    "vz_f": "l",
    "cl_f": "ml/min",
}
#: the labels of the pharmacokinetic parameters in the names of the outputs
PK_LABELS: dict[str, str] = {
    "auc_inf_obs": "AUC∞",
    "cmax": "Cmax",
    "tmax": "tmax",
    "thalf": "Half-life",
    "vz_f": "Vz/F",
    "cl_f": "CL/F",
}
#: the outputs whose unit has the amount of the dose: the dose is a mass
#: (`PODOSE_rap` in mg), so they are divided by the molecular weight (its
#: value at the start, a value per simulation like the parameter of the
#: analysis)
PK_PER_DOSE_MASS: frozenset[str] = frozenset({"vz_f", "cl_f"})

#: the outputs with their ids and names
OUTPUTS: list[SensitivityOutput] = [
    SensitivityOutput(f"rap_{key}", f"rapamycin {PK_LABELS[key]}") for key in PK_OUTPUTS
]

#: the observables of a simulation, the outputs with their units: the
#: non-compartmental analysis of rapamycin in the whole blood of the arm vein
#: and its outputs (`pkpdsim.sensitivity.pk_observables`); the limit of
#: quantification is about 1e-4 of the maximal whole blood concentration
#: after 5 mg (about 3e-8 mM), so that the noise of the integrator is not the
#: terminal phase; the id of the analysis (`pk_rap`) is no id of the model
OBSERVABLES = pk_observables(
    "rap",
    "Carm_blood_rap",
    PK_OUTPUTS,
    dose="PODOSE_rap",
    route="oral",
    options=NCAOptions(lloq=3e-12),
    per_dose_mass=PK_PER_DOSE_MASS,
    mr="Mr_rap",
)


def sensitivity_simulation(changes: Mapping[str, float]) -> Simulation:
    """Get the simulation of a group: a single oral dose of rapamycin at time 0."""
    return Simulation(
        end=END_HR * 60,
        time_unit="min",
        preinit_changes={"PODOSE_rap": Q(DOSE_RAP, "mg"), **changes},
    )


_CIRRHOSIS = RapamycinSimulationExperiment.cirrhosis_map
_CIRRHOSIS_COLORS = RapamycinSimulationExperiment.cirrhosis_colors

#: the groups the analyses are run for: the control (the reference genotype
#: CYP3A5 `*3/*3`), the CYP3A5 expressor `*1/*1` (`g_cyp3a5` 1, in which the
#: capacity of CYP3A5 `r_cyp3a5_rap` acts) and the Child-Pugh classes of the
#: simulation experiments (`CP_severity`)
SENSITIVITY_GROUPS: list[SensitivityGroup] = [
    SensitivityGroup("control", "Control", sensitivity_simulation({}), "dimgrey"),
    SensitivityGroup(
        "cyp3a5Expressor",
        "CYP3A5 *1/*1",
        sensitivity_simulation({"g_cyp3a5": 1.0}),
        "tab:green",
    ),
    *(
        SensitivityGroup(
            uid,
            name,
            sensitivity_simulation({"CP_severity": _CIRRHOSIS[name]}),
            _CIRRHOSIS_COLORS[name],
        )
        for uid, name in [
            ("mildCirrhosis", "Mild cirrhosis"),
            ("moderateCirrhosis", "Moderate cirrhosis"),
            ("severeCirrhosis", "Severe cirrhosis"),
        ]
    ),
]

#: the fitted parameters of the model, the parameters of the fit definitions
#: (`fitting/parameters.py`)
FITTED_IDS: tuple[str, ...] = tuple(p.pid for p in parameters_pk)

#: the parameters of the analyses: the covariates and the impairments of the
#: individual, the fitted parameters, the activities of CYP3A4 and ABCB1,
#: the fraction unbound, the erythrocytes, the fixed
#: values of the absorption, of the gut wall and of the excretion of the
#: metabolites and the reference physiology of the library
PARAMETER_IDS: tuple[str, ...] = (
    "BW",
    "HEIGHT",
    "f_renal_function",
    "CP_severity",
    "HF_severity",
    "f_cardiac_function",
    *FITTED_IDS,
    "GU__f_cyp3a4",
    "LI__f_cyp3a4",
    "GU__f_abcb1",
    "fu_ref_rap",
    "Kbc_rap",
    "Kbc_rap_m",
    "LI__kps_rap",
    "ka_rap",
    "fabs_ref_rap",
    "GU__RAP2RXGU_k",
    "GU__RXEFF_k",
    "GU__PS_mu_ref_rap_m",
    "LI__RXBEX_k",
    "f_reabsorbed_rap_m",
    "HCT_ref",
    "CO_ref",
    "GFR_ref",
    # the organs which clear rapamycin and its metabolites: the share of the
    # cardiac output and the reference mass of the liver, the small intestine
    # and the kidney, which the old analysis varied as `FQh`, `FVli`, `FQgu`
    # and `FVki` (the volumes and the flows of the library follow `BW`,
    # `HEIGHT` and `CO_ref` through these)
    "fQli",
    "Mli_ref",
    "fQsi",
    "Msi_ref",
    "fQki",
    "Mki_ref",
)

#: the source of the classes of the renal function (the stages of chronic
#: kidney disease by the GFR), in the form of the sources of the library
STEVENS2024 = (
    "Stevens PE, Ahmed SB, Carrero JJ, et al. (KDIGO CKD Work Group). KDIGO "
    "2024 Clinical Practice Guideline for the Evaluation and Management of "
    "Chronic Kidney Disease. Kidney Int 105(4S), S117-S314, 2024. "
    "doi:10.1016/j.kint.2023.10.018"
)

#: the factors of the organ functions and of the activities of the enzymes
#: and the transporter, 1 in the healthy individual without a perpetrator
SCALING_IDS: tuple[str, ...] = (
    "f_cardiac_function",
    "f_renal_function",
    "GU__f_cyp3a4",
    "LI__f_cyp3a4",
    "GU__f_abcb1",
)


def sensitivity_parameters() -> list[SensitivityParameter]:
    """Get the parameters of the analyses with their bounds and references.

    The parameters of `PARAMETER_IDS`
    (`pkpdsim.sensitivity.library_parameters`): the fitted parameters, the
    scaling factors (`SCALING_IDS`) and the severities with their bounds, the
    references of their notes and the guideline of the classes of the renal
    function, whose notes give no source.
    """
    return library_parameters(
        MODEL_PATH,
        PARAMETER_IDS,
        fit_ids=FITTED_IDS,
        scaling_ids=SCALING_IDS,
        references={"f_renal_function": STEVENS2024},
        relative=BOUNDS_FRACTION,
    )


#: the analyses of the model, with their groups and numbers of samples
SENSITIVITY = SensitivityRunner(
    project=MODEL,
    out=MODEL.results_dir / "sensitivity",
    parameters=sensitivity_parameters,
    outputs=OUTPUTS,
    observables=OBSERVABLES,
    analyses={
        "local": LocalAnalysis(groups=SENSITIVITY_GROUPS[:1], delta=0.01),
        "sampling": SamplingAnalysis(groups=SENSITIVITY_GROUPS, n=1000),
        "fast": FastAnalysis(groups=SENSITIVITY_GROUPS[:1], n=1000),
        "sobol": SobolAnalysis(groups=SENSITIVITY_GROUPS[:1], n=4096),
    },
    default=("local",),
)
