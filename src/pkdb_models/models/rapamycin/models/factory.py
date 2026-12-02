"""Rapamycin model factory.

Builds the model of the definition with the PBPK library and writes its files
and the COMBINE archive (`pkpdsim.pbpk.create_archive`): the comp model, the
flattened model which is simulated, the ODEs and the antimony of the flat
model of the build of `SEXES`, the figure of the model and the license texts.
It writes the interactive panels of the model (`panels.py`) into the flat
model, so the model and its panels are rebuilt together and the archive holds
the model with its panels.
"""

from pathlib import Path
from typing import Any

from pkpdsim.pbpk import create_archive

from pkdb_models.models.rapamycin import MODEL_BASE_PATH
from pkdb_models.models.rapamycin.models.definition import DEFINITION, SEXES
from pkdb_models.models.rapamycin.panels import PANELS


def create_rapamycin_models(model_output_dir: Path) -> dict[str, dict[str, Any]]:
    """Build the rapamycin model.

    Args:
        model_output_dir: directory of the models, the COMBINE archive and the
            license texts are written into its parent.

    Returns:
        The files of the model with their entries in the COMBINE archive.
    """
    return create_archive(
        DEFINITION,
        model_output_dir,
        model="rapamycin",
        copyright="2025-2026 Matthias König",
        readme=MODEL_BASE_PATH.parent / "README.md",
        sexes=SEXES,
        panels=list(PANELS.values()),
    )


if __name__ == "__main__":
    create_rapamycin_models(MODEL_BASE_PATH)
