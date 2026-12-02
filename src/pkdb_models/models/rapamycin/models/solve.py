"""The values of the rapamycin model which are solved on the built model.

The gut wall of the hand-written model was a compartment of its own which
systemic rapamycin never entered: the absorbed rapamycin was metabolized by
CYP3A4 and CYP3A5, effluxed back into the lumen by P-glycoprotein or carried
into the blood, with the fixed rates of its three processes, and the
intestinal availability followed from them
(`0.05/(0.05 + 0.1 + 0.02*(1 - 0.5))` = 0.3125). The gut wall of the library
is the mucosa of the segmented intestine, which the blood of the intestine
perfuses: its enterocytes are open to systemic rapamycin, and the barrier
between the mucosal blood and the enterocytes (`mucosa_ps`, the Qgut model)
decides how much of the systemic rapamycin the first pass of the gut wall
clears. Two values of the definition are therefore solved on the built model
(`SOLVED` of `models/definition.py`):

- `GU__PS_mu_ref_rap`, the exchange of the mucosa of the small intestine with
  its blood, so that the gut wall takes 2 % of the systemic blood clearance
  of rapamycin (`SOLVED_TARGETS`): the hand-written model let none of it into
  its enterocytes, and the permeability of the Qgut model is the lower bound
  of the exchange, not a value the absorption data support (see
  `mucosa_permeability` of the definition and the report of Task R1);
- `GU__RAP2RXGU_k`, the metabolism of rapamycin by CYP3A4 in the mucosa, for
  the intestinal availability of the hand-written model (the efflux by ABCB1
  keeps its ratio to the metabolism, `RateOf`).

The fraction of the filtered metabolites which is reabsorbed
(`F_REABSORBED_RAP_M`) is solved for the 2.2 % of an oral dose which
Leung2006 recovers in the urine, and the activities of CYP3A4, CYP3A5 and
ABCB1 in the gut wall under the perpetrators of the studies
(`INTERACTIONS` of the base experiment) for the ratios of the oral AUC which
the studies measured. The module reproduces the solves on the model as it is
built, which the tests of the model check:

    python -m pkdb_models.models.rapamycin.models.solve
"""

from collections.abc import Mapping, Sequence
from types import MappingProxyType

import numpy as np
from sbmlsim import Q
from sbmlsim.result import ScanResult
from sbmlsim.simulation import Simulation
from sbmlsim.simulator import Simulator
from sbmlsim.units import Quantity
from scipy.optimize import brentq

from pkdb_models.models.rapamycin import MODEL_PATH
from pkdb_models.models.rapamycin.models.definition import (
    F_REABSORBED_RAP_M,
    MR_RAP,
    PS_MU_BOUNDS,
    SOLVED,
    SOLVED_TARGETS,
    URINE_FRACTION,
)

#: the dose of the simulations of the solves [mg]
DOSE = 5.0
#: the end of the simulations of the solves [hr], 40 days: more than ten
#: terminal half-lives of rapamycin, so the areas are the areas to infinity
END = 40 * 24
#: the output times of the simulations [hr]: every 3 min in the first day
#: (the absorption and the maximum), every 30 min after it
TIMES: tuple[float, ...] = tuple(
    np.unique(
        np.concatenate(
            [np.linspace(0, 24, 481), np.linspace(24, END, 2 * (END - 24) + 1)]
        )
    ).tolist()
)
#: the bounds of the solve of the metabolism of the gut wall [1/min]
GUT_BOUNDS = (1e-3, 1e3)
#: the bounds of the solve of the fraction of the filtrate which is reabsorbed
REABSORPTION_BOUNDS = (1e-6, 1.0 - 1e-6)
#: the bounds of the solve of the activity of the gut wall under a perpetrator
ACTIVITY_BOUNDS = (1e-4, 1e3)
#: the relative tolerance of the solves
TOLERANCE = 1e-6


class Model:
    """The built model of the solves, which simulates with its changes."""

    def __init__(self) -> None:
        """Load the simulator of the solves."""
        self.simulator = Simulator(n_workers=1)

    def run(self, changes: Mapping[str, Quantity]) -> ScanResult:
        """Simulate the changes before the initialization of the model."""
        return self.simulator.run(
            MODEL_PATH,
            Simulation(
                end=END, times=TIMES, time_unit="hr", preinit_changes=dict(changes)
            ),
        )

    def auc(self, changes: Mapping[str, Quantity], sid: str = "[Cve_rap]") -> float:
        """Get the area under the curve of a selection to the end [mM*hr]."""
        result = self.run(changes)
        time = np.asarray(result["time"]).ravel() / 60
        return float(np.trapezoid(np.asarray(result[sid]).ravel(), time))

    def end_value(self, changes: Mapping[str, Quantity], sid: str) -> float:
        """Get the value of a selection at the end of the simulation."""
        return float(np.asarray(self.run(changes)[sid]).ravel()[-1])


def gut_changes(
    ps: float | None = None, k_gut: float | None = None
) -> dict[str, Quantity]:
    """Get the changes of the gut wall of the model, none for the model as built.

    The one place which builds the state of a measurement: every measurement
    and every solve of this module takes its changes from here, so that the
    solves of one run see the same gut wall (the exchange of the mucosa and
    the metabolism of the gut wall change the amount of the metabolites which
    reaches the body and with it the reabsorbed fraction, and they change the
    first pass and with it the activities of the perpetrators). Without a
    value the measurement runs on the model as it is built and shipped, which
    is what the tests of the model assert on (ruling P38).

    Args:
        ps: the exchange of the mucosa of the small intestine with its blood
            [l/min], the value of the built model if `None`.
        k_gut: the metabolism of rapamycin by CYP3A4 in the mucosa per litre
            of small intestine [1/min], the value of the built model if
            `None`.

    Returns:
        The changes before the initialization.
    """
    changes: dict[str, Quantity] = {}
    if ps is not None:
        changes["GU__PS_mu_ref_rap"] = Q(ps, "l/min")
    if k_gut is not None:
        changes["GU__RAP2RXGU_k"] = Q(k_gut, "1/min")
    return changes


#: the activities of the gut wall without its first pass (CYP3A4, CYP3A5 and
#: ABCB1 switched off), the reference of the intestinal availability; CYP3A5
#: is 0 for the reference genotype of the model anyway and matters for a
#: measurement of an expressor (`g_cyp3a5` above 0)
WITHOUT_GUT: dict[str, Quantity] = {
    "GU__f_cyp3a4": Q(0, "dimensionless"),
    "GU__f_cyp3a5": Q(0, "dimensionless"),
    "GU__f_abcb1": Q(0, "dimensionless"),
}


def built_values(model: Model, pids: Sequence[str]) -> dict[str, float]:
    """Get the values of parameters of the model as it is built and shipped.

    The value at the start of a simulation without changes, i.e. what every
    simulation of an experiment and of a fit runs with. The tests of the
    model measure on these values instead of setting them (ruling P38): a
    test which overrides what it measures passes on a stale value after a
    refit.

    Args:
        model: the built model.
        pids: the ids of the parameters.

    Returns:
        The value of every id.
    """
    result = model.run({})
    return {pid: float(np.asarray(result[pid]).ravel()[0]) for pid in pids}


def check_definition(model: Model) -> None:
    """Check that the model was built from the current definition.

    The solves run on the built model: a model which is not the one of the
    definition solves values which do not belong to it.

    Args:
        model: the built model.

    Raises:
        ValueError: if a solved value of the definition is not the value of
            the built model, naming both.
    """
    expected = {**SOLVED, "f_reabsorbed_rap_m": F_REABSORBED_RAP_M}
    values = built_values(model, list(expected))
    stale = {
        pid: (values[pid], value)
        for pid, value in expected.items()
        if abs(values[pid] - value) > 1e-9 * max(abs(value), 1.0)
    }
    if stale:
        raise ValueError(
            "The built model does not carry the solved values of the "
            f"definition (built, definition): {stale}. Build it again with "
            "`python pkdb_models/models/rapamycin/models/factory.py` before "
            "solving."
        )


def intestinal_availability(
    model: Model, changes: Mapping[str, Quantity] = MappingProxyType({})
) -> float:
    """Get the intestinal availability of rapamycin of the model.

    The bioavailability of an oral dose (the area of the plasma of the venous
    pool over the area of the same intravenous dose) with the first pass of
    the gut wall over the bioavailability without it (the measure of the
    hand-written model, whose enterocytes carried the absorbed rapamycin into
    the blood, metabolized it or effluxed it back into the lumen).

    Args:
        model: the built model.
        changes: the state of the gut wall (`gut_changes`), the model as
            built and shipped without them.

    Returns:
        The intestinal availability.
    """
    with_gut = model.auc({**changes, "PODOSE_rap": Q(DOSE, "mg")}) / model.auc(
        {**changes, "IVDOSE_rap": Q(DOSE, "mg")}
    )
    without = model.auc(
        {**changes, **WITHOUT_GUT, "PODOSE_rap": Q(DOSE, "mg")}
    ) / model.auc({**changes, **WITHOUT_GUT, "IVDOSE_rap": Q(DOSE, "mg")})
    return with_gut / without


def blood_clearance(model: Model, changes: Mapping[str, Quantity]) -> float:
    """Get the blood clearance of rapamycin after an intravenous dose [l/hr].

    The dose over the area of the whole blood of the venous pool, the
    clearance which the studies report.
    """
    result = model.run({**changes, "IVDOSE_rap": Q(DOSE, "mg")})
    time = np.asarray(result["time"]).ravel() / 60
    auc = float(np.trapezoid(np.asarray(result["[Cve_rap]"]).ravel(), time))
    bp = float(np.asarray(result["BP_rap"]).ravel()[0])
    return DOSE / MR_RAP / (auc * bp)


def systemic_gut_share(
    model: Model, changes: Mapping[str, Quantity] = MappingProxyType({})
) -> float:
    """Get the share of the blood clearance of rapamycin which the gut wall takes.

    The difference of the blood clearance of an intravenous dose with and
    without the first pass of the gut wall, over the clearance with it: the
    gut wall of the hand-written model took none of the systemic clearance,
    its enterocytes were closed to systemic rapamycin.

    Args:
        model: the built model.
        changes: the state of the gut wall (`gut_changes`), the model as
            built and shipped without them.

    Returns:
        The share of the systemic blood clearance.
    """
    total = blood_clearance(model, changes)
    without = blood_clearance(model, {**changes, **WITHOUT_GUT})
    return (total - without) / total


def solve_metabolism(model: Model, ps: float) -> float:
    """Solve the metabolism of the gut wall for the intestinal availability [1/min].

    Args:
        model: the built model.
        ps: the exchange of the mucosa [l/min].

    Returns:
        The metabolism of rapamycin by CYP3A4 in the mucosa per litre of
        small intestine.
    """
    target = SOLVED_TARGETS["GU__RAP2RXGU_k"]

    def difference(k_gut: float) -> float:
        return intestinal_availability(model, gut_changes(ps, k_gut)) - target

    return float(brentq(difference, *GUT_BOUNDS, rtol=TOLERANCE))


def solve_mucosa(model: Model) -> tuple[float, float]:
    """Solve the exchange of the mucosa and the metabolism of the gut wall.

    The exchange of the mucosa for the share of the systemic blood clearance
    which the gut wall may take (`SOLVED_TARGETS`), with the metabolism of
    the gut wall solved for the intestinal availability of the hand-written
    model at every value of the exchange.

    Args:
        model: the built model.

    Returns:
        The exchange of the mucosa [l/min] and the metabolism of the gut wall
        [1/min].
    """
    target = SOLVED_TARGETS["GU__PS_mu_ref_rap"]

    def difference(ps: float) -> float:
        changes = gut_changes(ps, solve_metabolism(model, ps))
        return systemic_gut_share(model, changes) - target

    ps = float(brentq(difference, *PS_MU_BOUNDS, rtol=1e-4))
    return ps, solve_metabolism(model, ps)


def solve_reabsorption(
    model: Model, changes: Mapping[str, Quantity] = MappingProxyType({})
) -> float:
    """Solve the fraction of the filtered metabolites which is reabsorbed.

    The urinary recovery of an oral dose of rapamycin, the amount of the
    metabolites in the urine over the dose, is 2.2 % (`URINE_FRACTION`,
    Leung2006). It depends on the gut wall, which decides how much of the
    dose reaches the body as metabolites: the state of the gut wall must be
    the one the reabsorption is solved for (the same run of `main` solves the
    mucosa first and passes its values here).

    Args:
        model: the built model.
        changes: the state of the gut wall (`gut_changes`), the model as
            built and shipped without them.

    Returns:
        The fraction of the filtrate which is reabsorbed.
    """

    def difference(fraction: float) -> float:
        urine = model.end_value(
            {
                **changes,
                "f_reabsorbed_rap_m": Q(fraction, "dimensionless"),
                "PODOSE_rap": Q(DOSE, "mg"),
            },
            "Aurine_rap_m",
        )
        return urine / (DOSE / MR_RAP) - URINE_FRACTION

    return float(brentq(difference, *REABSORPTION_BOUNDS, rtol=TOLERANCE))


def oral_auc_ratio(
    model: Model,
    gut: float,
    liver: float = 1.0,
    abcb1: float | None = None,
    changes: Mapping[str, Quantity] = MappingProxyType({}),
) -> float:
    """Get the ratio of the oral AUC of rapamycin under a perpetrator.

    Args:
        model: the built model.
        gut: the activity of CYP3A4 and CYP3A5 in the gut wall.
        liver: the activity of CYP3A4 and CYP3A5 in the liver.
        abcb1: the activity of ABCB1 in the gut wall, the activity of CYP3A
            if not given (a perpetrator which acts on both).
        changes: the state of the gut wall (`gut_changes`), the model as
            built and shipped without them; the ratio depends on the first
            pass, so a solve of the mucosa passes its values here.

    Returns:
        The area of the whole blood with the perpetrator over the area
        without it, each to `END` (40 days): more than ten terminal
        half-lives of rapamycin, about four under the strong inhibition of
        CYP3A by ritonavir, whose area to infinity is therefore a few percent
        above the area of the simulation.
    """
    dose = {**changes, "PODOSE_rap": Q(DOSE, "mg")}
    with_perpetrator = model.auc(
        {
            **dose,
            "GU__f_cyp3a4": Q(gut, "dimensionless"),
            "GU__f_cyp3a5": Q(gut, "dimensionless"),
            "GU__f_abcb1": Q(gut if abcb1 is None else abcb1, "dimensionless"),
            "LI__f_cyp3a4": Q(liver, "dimensionless"),
            "LI__f_cyp3a5": Q(liver, "dimensionless"),
        }
    )
    return with_perpetrator / model.auc(dose)


def solve_activity(
    model: Model,
    ratio: float,
    liver: float = 1.0,
    abcb1: float | None = None,
    changes: Mapping[str, Quantity] = MappingProxyType({}),
) -> float:
    """Solve the activity of the gut wall for a ratio of the oral AUC.

    Args:
        model: the built model.
        ratio: the ratio of the oral AUC with and without the perpetrator.
        liver: the activity of CYP3A4 and CYP3A5 in the liver, which the
            source of the perpetrator gives.
        abcb1: the activity of ABCB1 in the gut wall, the activity of CYP3A
            if not given.
        changes: the state of the gut wall (`gut_changes`), the model as
            built and shipped without them.

    Returns:
        The activity of CYP3A4 and CYP3A5 in the gut wall, 0 (the complete
        inhibition of the gut wall) for a ratio which no activity reaches:
        the oral AUC of a perpetrator which only inhibits the gut wall is at
        most the one without any first pass of the gut wall, the intestinal
        availability over 1 (as in the derivation of the midazolam model,
        ruling R7). The shortfall is a model limit (TODO.md), not an
        activity.
    """

    def difference(gut: float) -> float:
        return oral_auc_ratio(model, gut, liver, abcb1, changes) - ratio

    # the decision is made at the value which is returned: the complete
    # inhibition of the gut wall is the most a perpetrator of the gut wall
    # can do
    if difference(0.0) < 0:
        return 0.0
    return float(brentq(difference, *ACTIVITY_BOUNDS, rtol=TOLERANCE))


def solve_interactions(
    model: Model, changes: Mapping[str, Quantity] = MappingProxyType({})
) -> dict[str, float]:
    """Solve the activities of the gut wall of the perpetrators of the studies.

    The activity of CYP3A4 and CYP3A5 in the gut wall which gives the ratio
    of the oral AUC of rapamycin that the study of the perpetrator measured
    (`INTERACTIONS` of the base experiment, ruling R7), with its hepatic
    activity and its activity of ABCB1.

    Args:
        model: the built model.
        changes: the state of the gut wall (`gut_changes`), the model as
            built and shipped without them.

    Returns:
        The activity of the gut wall by perpetrator.
    """
    from pkdb_models.models.rapamycin.experiments.base_experiment import INTERACTIONS

    return {
        name: solve_activity(
            model,
            interaction.auc_ratio,
            interaction.liver,
            interaction.abcb1,
            changes,
        )
        for name, interaction in INTERACTIONS.items()
    }


def main() -> None:
    """Solve the values of the model and print them.

    The solves of one run see one gut wall: the exchange of the mucosa and
    the metabolism of the gut wall are solved first and every later solve
    runs with them (`gut_changes`), whatever the built model carries. The
    values are written into the definition (`SOLVED`, `F_REABSORBED_RAP_M`)
    and into `INTERACTIONS` of the base experiment, the model is built again
    and the tests of the model measure them on the built model.
    """
    model = Model()
    check_definition(model)
    ps, k_gut = solve_mucosa(model)
    changes = gut_changes(ps, k_gut)
    print(f"GU__PS_mu_ref_rap {ps!r} l/min (bounds {PS_MU_BOUNDS})", flush=True)
    print(f"GU__RAP2RXGU_k {k_gut!r} 1/min", flush=True)
    print(f"  intestinal availability {intestinal_availability(model, changes):.6g}")
    print(f"  systemic gut share {systemic_gut_share(model, changes):.6g}")
    print(f"  the definition holds {SOLVED}", flush=True)
    print(f"f_reabsorbed_rap_m {solve_reabsorption(model, changes)!r}", flush=True)
    for name, activity in solve_interactions(model, changes).items():
        print(f"gut activity {name} {activity!r}", flush=True)


if __name__ == "__main__":
    main()
