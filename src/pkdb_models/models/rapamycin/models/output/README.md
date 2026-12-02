[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17091694.svg)](https://doi.org/10.5281/zenodo.17091694)
[![GitHub Action](https://github.com/matthiaskoenig/rapamycin-model/actions/workflows/python.yml/badge.svg)](https://github.com/matthiaskoenig/rapamycin-model/actions/workflows/python.yml)
[![GitHub Action](https://github.com/matthiaskoenig/rapamycin-model/actions/workflows/docker.yml/badge.svg)](https://github.com/matthiaskoenig/rapamycin-model/actions/workflows/docker.yml)

# rapamycin model
This repository provides the rapamycin (sirolimus) physiologically based pharmacokinetic (PBPK)
model: the oral and intravenous administration of rapamycin with the effects of food (`FED`,
`f_dis_fed_rap`, `f_fabs_fed_rap`), its metabolism by CYP3A4 and CYP3A5 in the permeability-limited
gut wall with the efflux by ABCB1 and in the liver, its distribution in whole blood (the uptake into
the erythrocytes, `Kbc_rap`) and in the tissues with a slow pool, the excretion of its metabolites
into the bile and the urine, and the effects of the CYP3A4 and CYP3A5 genotypes (`g_cyp3a5`), of
renal impairment (`f_renal_function`), of liver cirrhosis (`CP_severity`) and of the inhibitors and
inducers of CYP3A and ABCB1 (`GU__f_cyp3a4`, `LI__f_cyp3a4`, `GU__f_abcb1`).

The model is built with the PBPK library `pkpdsim.pbpk` of
[pkpdsim](https://matthiaskoenig.github.io/pkpdsim/) from the definition
`models/definition.py` of the model folder. It is distributed in
[SBML](http://sbml.org) format available from [`rapamycin_body_flat.xml`](./models/rapamycin_body_flat.xml) with
corresponding [SBML4humans model report](https://sbml4humans.de/report?url=https%3A%2F%2Fraw.githubusercontent.com%2Fmatthiaskoenig%2Frapamycin-model%2Fmain%2Fmodels%2Frapamycin_body_flat.xml), [model equations](./models/rapamycin_body_flat.md) and [antimony](./models/rapamycin_body_flat.ant).

The COMBINE archive is available from [`rapamycin_model.omex`](./rapamycin_model.omex).

### Models
* **whole-body** comp model [`rapamycin_body.xml`](./models/rapamycin_body.xml): one submodel per organ; the flattened model [`rapamycin_body_flat.xml`](./models/rapamycin_body_flat.xml) is the one which is simulated.

The figure of the model [`rapamycin_body.svg`](./models/rapamycin_body.svg) shows its organs, the routes, the substances and their processes.

![rapamycin model](./models/rapamycin_body.svg)

## How to cite
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17091694.svg)](https://doi.org/10.5281/zenodo.17091694)

> Jesionek, M. & König, M. (2026).
> *Physiologically based pharmacokinetic (PBPK) model of rapamycin.*   
> Zenodo. [https://doi.org/10.5281/zenodo.17091694](https://doi.org/10.5281/zenodo.17091694)

## License

* Source Code: [MIT](https://opensource.org/license/MIT)
* Documentation: [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)
* Models: [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.


## Run simulations
### python
Clone the repository 
```bash
git clone https://github.com/matthiaskoenig/rapamycin-model.git
cd rapamycin-model
```

#### uv
Run the complete analysis with uv (https://docs.astral.sh/uv/getting-started/installation/):
```bash
uv run run_simulation pkdb_models.models.rapamycin -a all -r results
```

#### pip
If you use pip install the package via
```bash
pip install -e .
```
Run the complete analysis in the environment via:
```bash
run_simulation pkdb_models.models.rapamycin -a all -r results
```

### docker
Simulations can also be run within a docker container:

```bash
docker run -v "${PWD}/results:/results" -it matthiaskoenig/rapamycin:latest /bin/bash
```

Run the complete analysis:
```bash
uv run run_simulation pkdb_models.models.rapamycin -a all -r /results
```
The results are written into the mounted `/results` folder on the host.

In case of permission issues with the mounted folder, adjust ownership and access rights with:
```bash
sudo chown $(id -u):$(id -g) -R "${PWD}/results"
sudo chmod 775 "${PWD}/results"
```

## Funding
Matthias König was supported by the Federal Ministry of Research, Technology and Space (BMFTR, Germany) within ATLAS by grant number 031L0304B and by the German Research Foundation (DFG) within the Research Unit Program FOR 5151 QuaLiPerF (Quantifying Liver Perfusion-Function Relationship in Complex Resection - A Systems Medicine Approach) by grant number 436883643 and by grant number 465194077 (Priority Programme SPP 2311, Subproject SimLivA). This work was supported by the BMBF-funded de.NBI Cloud within the German Network for Bioinformatics Infrastructure (de.NBI) (031A537B, 031A533A, 031A538A, 031A533B, 031A535A, 031A537C, 031A534A, 031A532B).

© 2025-2026 Matthias König, [Systems Medicine of the Liver](https://livermetabolism.com)
