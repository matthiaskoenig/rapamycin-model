"""The tolerances of the integrator for the rapamycin model."""

from sbmlsim.model.tolerances import AbsoluteTolerance


def absolute_tolerance(value: float, drug: float) -> AbsoluteTolerance:
    """Get the absolute tolerance of the integrator for the rapamycin model.

    The data of rapamycin and of its metabolites reach whole blood
    concentrations of about 1e-10 mM (0.1 ng/ml) in the terminal phase after
    several days. The species of the library are the plasma concentrations,
    the whole blood concentration over the blood to plasma ratio of 142, so
    they are two decades below the data (about 1e-12 mM) and their tolerance
    is two decades below the one of the hand-written model, which ran on the
    whole blood concentrations; the doses (the targets of the rate rules) are
    milligrams.

    Args:
        value: tolerance of the targets of the rate rules, i.e. the doses.
        drug: tolerance of the species, of the amount and of the concentration
            [mmole, mM]; the tolerance of a concentration is multiplied by the
            volume of its compartment.

    Returns:
        The absolute tolerance per state.
    """
    return AbsoluteTolerance(amount=drug, concentration=drug, other=value)


#: the absolute tolerance of the simulation experiments
ABSOLUTE_TOLERANCE = absolute_tolerance(1e-10, drug=1e-16)
