# Release notes

## Release notes for rapamycin-model 0.7.1

Made from pkdb_models 432233026f with pkpdsim 0.58.0.

App: <https://matthiaskoenig.github.io/rapamycin-model/rapamycin_app.html>

The changes since 0.7.0.

### Core libraries

pkpdsim 0.57.0 → 0.58.0 (latest 5 of 6):

- **Requires sbmlsim 0.66.0 and sbmlsim-core 0.64.0.**
- **`PKPDReleaseSettings` requires `data_license`**, the field of sbmlsim's `ReleaseSettings` without a default: `License.CC_BY_4_0` or `License.CC_BY_SA_4_0` of `sbmlsim.licenses` for a package whose data have a license of their own, `None` for none.
- **The default app names the licenses of the release** (`PKPDModel.default_app` passes `Project.default_app_licenses()`, the data license among them) instead of the fixed `Models: CC BY-SA 4.0` and `Source code: MIT`; a model without release settings names no license.
- **The anatomical figure draws the builds of the model** (`anatomy_figure(..., sexes=...)`, which `create_archive` passes, and the interactive figure): a model of one build shows its body alone, which carries both columns of labels, the blood sample and the intravenous dose, and the cards of the interactive figure give the reference volumes of the drawn builds only.
- The examples of the cardiovascular system and of the lobes of the liver are exported again with sbmlsim-core 0.64.0: the runtime is the one of 0.64.0, the models and the trajectories are unchanged and the provenance names the new releases.

sbmlsim 0.64.0 → 0.66.1 (latest 5 of 31):

- **sbmlsim-web 0.11.6 is vendored** (from 0.11.4, [#829](https://github.com/matthiaskoenig/sbmlsim/pull/829), [#832](https://github.com/matthiaskoenig/sbmlsim/pull/832)).
- **A bundle exported on windows has LF line ends** ([#832](https://github.com/matthiaskoenig/sbmlsim/pull/832)).
- **Requires sbmlsim-core 0.64.0** (`sbmlsim-core>=0.64.0`, from 0.63.0): 0.63.0 lets the memories of wasm32 grow to 4 GiB, 0.63.1 queues a band of many draws instead of refusing it (up to 256 draws), and 0.64.0 reads `panelbundle/4` and answers `panel/2`.
- **The payload of a panel is `panel/2`** (`sbmlsim.panel.CONTRACT`, from `panel/1`), with the field `bands` next to `curves` and `data`, always written.
- **The exported bundle is `panelbundle/4`** (from `panelbundle/3`): every linear form of a change carries the field `when`, the condition of the knobs under which it applies (`null` when it always applies).

### Libraries

| Package | Previous | New |
| --- | --- | --- |
| `pkpdsim` | 0.57.0 | 0.58.0 |
| `pkpdutils` | 2.0.1 | 2.0.2 |
| `sbmlsim` | 0.64.0 | 0.66.1 |
| `sbmlsim-core` | 0.63.0 | 0.64.0 |

2 other packages changed.

<details>
<summary>All changed packages</summary>

| Package | Previous | New |
| --- | --- | --- |
| `pkpdsim` | 0.57.0 | 0.58.0 |
| `pkpdutils` | 2.0.1 | 2.0.2 |
| `pkpdutils-core` | 0.7.1 | 0.8.0 |
| `pymetadata-core` | 0.4.0 | 0.5.0 |
| `sbmlsim` | 0.64.0 | 0.66.1 |
| `sbmlsim-core` | 0.63.0 | 0.64.0 |

</details>

### Data

No changes.

### Analysis

#### Models

- `rapamycin_body.xml`: changed, with the same species, reactions and parameter values
- `rapamycin_body_flat.xml`: changed, with the same species, reactions and parameter values

#### Experiments

No changes.

#### Fits

No changes.

## Release notes for rapamycin-model 0.7.0

Made from pkdb_models c685248cce with pkpdsim 0.57.0.

App: <https://matthiaskoenig.github.io/rapamycin-model/rapamycin_app.html>

The changes since 0.6.0.

### Core libraries

pkpdsim 0.11.0 → 0.57.0 (latest 5 of 355):

- **Requires sbmlsim 0.64.0 and sbmlsim-core 0.62.0.**
- **`setup_figure(definition, model_sbml, knobs=...)` appends the knobs of a model to the knobs of the drawing**, as `read_setup_figure(path, knobs=...)` does, instead of replacing the knobs of every region.
- **The setup drawing is laid out again** (`setup_drawing`, the drawing of `setup_figure` and of `write_setup`): every text is 14 pixels high at the width of the drawing, 446 pixels (the labels were 13 pixels and the note of the gas 11 pixels, its subscripts 7.7 pixels), so the labels and the values an app prints beside the parts read on a phone.
- The examples of the cardiovascular system and of the lobes of the liver are exported again with sbmlsim-core 0.62.0.
- **Requires sbmlsim 0.63.0 and sbmlsim-core 0.58.0.**

sbmlsim 0.13.0 → 0.64.0 (latest 5 of 563):

- **Requires `sbmlsim-core>=0.62.0`** (from 0.58.0).
- **`livefigure/2`**, `livefigure/1` is refused.
- **`panelbundle/3`**, which an endpoint of `panelbundle/2` refuses:
- **The panel annotation is the namespace `https://sbmlsim.org/ns/panel/2`** (with `<steadyState>`, `timeShift` and `missing="true"`).
- **`fitproblem/1` without `variable_step_size`.**

sbmlutils 0.17.0 → 0.19.1 (latest 5 of 36):

- An `Uncertainty` is no longer hinted to carry an `sboTerm`, like its `UncertParameter` and `UncertSpan` children: SBO has no term for an uncertainty, a confidence interval, a standard error or a distribution, and the `type` of the children says what the uncertainty states.
- An `InitialAssignment`, an `AssignmentRule` and a `RateRule` are not hinted to carry a `name` or an `sboTerm`: they are identified by the symbol they set, which carries both.
- A `Deletion` is not hinted to carry a `name` or an `sboTerm`, like a replaced element: it is identified by the element of the submodel it references.
- Import `OdeSystem` from `sbmlsim_core`.
- The deprecated `sbmlutils.converters.ode` namespace retains its six public aliases and `system`/`formats` imports.

### Libraries

| Package | Previous | New |
| --- | --- | --- |
| `numpy` | 2.5.3 | 2.5.5 |
| `pandas` | 3.0.6 | 3.1.1 |
| `petab` | 0.9.0 | 0.10.0 |
| `pillow` | 12.3.0 | 13.0.0 |
| `pint` | 0.26.1 | 0.26.2 |
| `pkpdsim` | 0.11.0 | 0.57.0 |
| `pkpdutils` | 1.3.0 | 2.0.1 |
| `pymetadata` | 0.8.1 | 0.9.2 |
| `sbmlsim` | 0.13.0 | 0.64.0 |
| `sbmlsim-core` | - | 0.63.0 |
| `sbmlutils` | 0.17.0 | 0.19.1 |
| `typst` | 0.15.0 | 0.15.2 |

57 other packages changed.

<details>
<summary>All changed packages</summary>

| Package | Previous | New |
| --- | --- | --- |
| `antimony` | 3.1.3 | 3.3.0 |
| `anyio` | - | 4.16.0 |
| `backoff` | 2.2.1 | - |
| `certifi` | 2026.10.19 | 2026.11.20 |
| `chardet` | 7.6.0 | - |
| `charset-normalizer` | 3.5.2 | 3.5.3 |
| `click` | 8.5.0 | 8.5.1 |
| `cloudpickle` | 3.1.2 | 3.1.3 |
| `colorbrewer` | 0.3 | - |
| `colour` | 0.1.5 | - |
| `cycler` | 0.12.1 | - |
| `decorator` | 5.3.1 | - |
| `deepmerge` | 3.0.1 | - |
| `dill` | 0.4.1 | - |
| `fastexcel` | - | 0.21.0 |
| `fonttools` | 4.66.1 | - |
| `h11` | - | 0.16.0 |
| `h5netcdf` | 1.8.1 | 1.8.3 |
| `hdf5plugin` | - | 7.1.0 |
| `httpcore2` | - | 2.16.2 |
| `httpx2` | - | 2.16.2 |
| `httpx2-jsfetch` | - | 1.0 |
| `igraph` | 1.0.0 | - |
| `kiwisolver` | 1.5.1 | - |
| `libroadrunner` | 2.11.0 | - |
| `markdown` | 3.11 | 3.11.3 |
| `markdown-it-py` | 4.2.0 | 4.3.0 |
| `matplotlib` | 3.11.2 | - |
| `multiprocess` | 0.70.19 | - |
| `narwhals` | 2.26.0 | 2.29.0 |
| `networkx` | 3.7 | - |
| `numpy` | 2.5.3 | 2.5.5 |
| `packaging` | 26.3 | 26.4 |
| `pandas` | 3.0.6 | 3.1.1 |
| `petab` | 0.9.0 | 0.10.0 |
| `pillow` | 12.3.0 | 13.0.0 |
| `pint` | 0.26.1 | 0.26.2 |
| `pkdb` | - | 0.12.20 |
| `pkpdsim` | 0.11.0 | 0.57.0 |
| `pkpdutils` | 1.3.0 | 2.0.1 |
| `pkpdutils-core` | - | 0.7.1 |
| `platformdirs` | 4.12.4 | 4.14.8 |
| `polars` | - | 1.44.2 |
| `polars-runtime-32` | - | 1.44.2 |
| `py4cytoscape` | 1.13.0 | - |
| `pydantic` | 2.14.1 | 2.14.4 |
| `pydantic-core` | 2.50.1 | 2.50.5 |
| `pymdown-extensions` | 12.1 | 13.1.2 |
| `pymetadata` | 0.8.1 | 0.9.2 |
| `pymetadata-core` | - | 0.4.0 |
| `pyparsing` | 3.3.3 | - |
| `python-dateutil` | 2.9.0.post0 | 4.0.0 |
| `pyyaml` | 6.0.3 | 6.0.4 |
| `salib` | 1.6.0 | - |
| `sbmlode` | 0.3.0 | - |
| `sbmlsim` | 0.13.0 | 0.64.0 |
| `sbmlsim-core` | - | 0.63.0 |
| `sbmlutils` | 0.17.0 | 0.19.1 |
| `seaborn` | 0.13.2 | - |
| `simrun` | - | 0.7.0 |
| `six` | 1.17.0 | - |
| `texttable` | 1.7.0 | - |
| `threadpoolctl` | 3.7.0 | 3.8.0 |
| `truststore` | - | 0.10.5 |
| `typing-inspection` | 0.4.4 | 0.4.5 |
| `typst` | 0.15.0 | 0.15.2 |
| `tzdata` | 2026.5 | 2026.6 |
| `zensical` | 0.0.70 | 0.1.3 |
| `zensical-ui` | - | 0.0.43 |

</details>

### Data

- Changed: `rapamycin/BasaDenes2019`, `rapamycin/Bottiger2001`, `rapamycin/Brattstrom2000`, `rapamycin/Kelly1999`, `rapamycin/KorthBradley2012`, `rapamycin/Leelahavanichkul2005`, `rapamycin/Leung2006`, `rapamycin/Renders2007`, `rapamycin/Rogers2008`, `rapamycin/Tortorici2013`, `rapamycin/Tortorici2014`, `rapamycin/Wang2014`, `rapamycin/Zha2022`, `rapamycin/Zhang2017`, `rapamycin/Zimmerman1997`, `rapamycin/Zimmerman1999`, `rapamycin/Zimmerman2003`, `rapamycin/Zimmerman2005`, `rapamycin/Zimmerman2008`

### Analysis

#### Models

- `rapamycin_body.xml`: added 8 species, 1 reaction, 273 parameters; removed 27 species, 32 reactions, 30 parameters; changed values `BW` 75 → 73, `BW_ref` 75 → 73, `HEIGHT` 170 → 176, `Kp_rap` 0.648136 → 92.0352, `ftissue_rap` 3.7157 → 4274.7
- `rapamycin_body_flat.xml`: added 116 species, 257 reactions, 445 parameters; removed 38 species, 49 reactions, 49 parameters; changed values `BW` 75 → 73, `BW_ref` 75 → 73, `GU__RXEFF_k` 1 → 100, `GU__f_cyp3a5` 0 → 1, `HEIGHT` 170 → 176, `Kp_rap` 0.648136 → 92.0352, `LI__RAP2RX_k` 0.0261505 → 30.7489, `LI__RXBEX_k` 0.15 → 0.099367, `LI__f_cyp3a5` 0 → 1, `ftissue_rap` 3.7157 → 4274.7
- `rapamycin_intestine.xml`: removed
- `rapamycin_kidney.xml`: removed
- `rapamycin_liver.xml`: removed

#### Experiments

No changes.

#### Fits

- `PK`: `PK_20261017_094949__24b18` is no longer adopted

## Release notes for rapamycin-model 0.6.0

Made from pkdb_models 3a0b49144b with pkpdsim 0.11.0.

The changes since 0.5.0.

### Core libraries

pkpdsim 0.11.0: not used by the previous release.

sbmlsim 0.4.0 → 0.13.0 (latest 5 of 428):

- **The experiments of a run run in a pool of worker processes** ([#387](https://github.com/matthiaskoenig/sbmlsim/pull/387)).
- **A figure of the serializer is saved without a second drawing** ([#388](https://github.com/matthiaskoenig/sbmlsim/pull/388)).
- **Formulas are parsed without importing the package petab** ([#389](https://github.com/matthiaskoenig/sbmlsim/pull/389)).
- **The points of a PK observable are analysed in padded groups** ([#390](https://github.com/matthiaskoenig/sbmlsim/pull/390)).
- **The derived units of a model are matched without `areIdentical` of libsbml** ([#383](https://github.com/matthiaskoenig/sbmlsim/pull/383)).

sbmlutils 0.9.6 → 0.17.0 (latest 5 of 260):

- `certifi>=2026.10.19` is a dependency: sbmlutils reaches the network through requests, which verifies with the CA bundle of certifi, and certifi 2026.10.19 removes the distrusted emSign root (GHSA-6q48-6c7w-9gw2) (#510)
- continuous integration, the documentation and the release are built with uv 0.13.4, whose bundled CA store removes the emSign root (GHSA-hq85-5cpj-mr62) (#510)
- model creation returns immutable, grouped construction diagnostics separately from the final validation; the opt-in `strict=True` rejects reported input losses, failed checked libSBML operations and undeclared targets of rules and initial assignments before writing, preserving an existing output file; the default continues to create missing target parameters; `ConstructionError` exposes the findings, annotation resources retained verbatim are informational (#509)
- the SBML parser reports grouped known round-trip losses through `Model.preservation_diagnostics`; factory results carry them independently from the construction and validation findings, also after merging models; the opt-in `strict_preservation=True` of parsing or model creation raises `PreservationError`, and a strict write rejects known source losses before touching its destination; default parsing and writing remain permissive (#509)
- `FactoryResult.validation` exposes the validation result of the final file, after annotations; `create_model(raise_on_error=True)` raises on validation errors while leaving the file available for diagnosis (#509)

### Libraries

| Package | Previous | New |
| --- | --- | --- |
| `libroadrunner` | 2.9.2 | 2.11.0 |
| `matplotlib` | 3.10.8 | 3.11.2 |
| `numpy` | 2.4.1 | 2.5.3 |
| `pandas` | 2.3.3 | 3.0.6 |
| `petab` | 0.8.2 | 0.9.0 |
| `pillow` | 12.1.0 | 12.3.0 |
| `pint` | 0.25.2 | 0.26.1 |
| `pkpdsim` | - | 0.11.0 |
| `pkpdutils` | - | 1.3.0 |
| `pymetadata` | 0.5.10 | 0.8.1 |
| `python-libsbml` | 5.21.0 | 5.21.2 |
| `rich` | 14.2.0 | 15.0.0 |
| `sbmlode` | - | 0.3.0 |
| `sbmlsim` | 0.4.0 | 0.13.0 |
| `sbmlutils` | 0.9.6 | 0.17.0 |
| `scikit-learn` | 1.8.0 | 1.9.1 |
| `scipy` | 1.17.0 | 1.18.1 |
| `typst` | 0.14.5 | 0.15.0 |
| `xarray` | 2025.12.0 | 2026.9.0 |

99 other packages changed.

<details>
<summary>All changed packages</summary>

| Package | Previous | New |
| --- | --- | --- |
| `altair` | 6.0.0 | - |
| `annotated-doc` | 0.0.4 | - |
| `annotated-types` | 0.7.0 | 0.8.0 |
| `antimony` | 3.1.1 | 3.1.3 |
| `anyio` | 4.12.1 | - |
| `asttokens` | 3.0.1 | - |
| `attrs` | 25.4.0 | 26.1.0 |
| `bottleneck` | 1.6.0 | - |
| `certifi` | 2026.1.4 | 2026.10.19 |
| `chardet` | 5.2.0 | 7.6.0 |
| `charset-normalizer` | 3.4.4 | 3.5.2 |
| `click` | 8.3.1 | 8.5.0 |
| `cloudpickle` | - | 3.1.2 |
| `coloredlogs` | 15.0.1 | - |
| `contourpy` | 1.3.3 | 1.4.0 |
| `decorator` | 5.2.1 | 5.3.1 |
| `deepmerge` | - | 3.0.1 |
| `depinfo` | 2.2.0 | - |
| `dill` | 0.4.0 | 0.4.1 |
| `elementpath` | 5.1.0 | - |
| `executing` | 2.2.1 | - |
| `fastapi` | 0.128.0 | - |
| `fastobo` | 0.14.1 | - |
| `fonttools` | 4.61.1 | 4.66.1 |
| `google-auth` | 2.47.0 | - |
| `google-auth-oauthlib` | 1.2.2 | - |
| `gspread` | 5.12.4 | - |
| `gspread-pandas` | 3.3.0 | - |
| `h11` | 0.16.0 | - |
| `h5netcdf` | - | 1.8.1 |
| `h5py` | - | 3.16.0 |
| `humanfriendly` | 10.0 | - |
| `idna` | 3.11 | 3.20 |
| `ipython` | 9.9.0 | - |
| `ipython-pygments-lexers` | 1.1.1 | - |
| `jedi` | 0.19.2 | - |
| `joblib` | 1.5.3 | 1.6.0 |
| `kiwisolver` | 1.4.9 | 1.5.1 |
| `latex2mathml` | - | 3.81.1 |
| `libroadrunner` | 2.9.2 | 2.11.0 |
| `lxml` | 6.0.2 | 6.1.3 |
| `markdown` | - | 3.11 |
| `markdown-it-py` | 4.0.0 | 4.2.0 |
| `markupsafe` | 3.0.3 | 3.0.4 |
| `matplotlib` | 3.10.8 | 3.11.2 |
| `matplotlib-inline` | 0.2.1 | - |
| `multiprocess` | 0.70.18 | 0.70.19 |
| `narwhals` | 2.15.0 | 2.26.0 |
| `networkx` | 3.6.1 | 3.7 |
| `numpy` | 2.4.1 | 2.5.3 |
| `oauthlib` | 3.3.1 | - |
| `packaging` | 25.0 | 26.3 |
| `pandas` | 2.3.3 | 3.0.6 |
| `parso` | 0.8.5 | - |
| `pathspec` | - | 1.1.1 |
| `patsy` | 1.0.2 | - |
| `petab` | 0.8.2 | 0.9.0 |
| `pexpect` | 4.9.0 | - |
| `pillow` | 12.1.0 | 12.3.0 |
| `pint` | 0.25.2 | 0.26.1 |
| `pkdb-analysis` | 0.3.1 | - |
| `pkpdsim` | - | 0.11.0 |
| `pkpdutils` | - | 1.3.0 |
| `platformdirs` | 4.5.1 | 4.12.4 |
| `plotly` | 6.5.1 | - |
| `prompt-toolkit` | 3.0.52 | - |
| `pronto` | 2.7.2 | - |
| `psutil` | 7.2.1 | - |
| `ptyprocess` | 0.7.0 | - |
| `pure-eval` | 0.2.3 | - |
| `py4cytoscape` | 1.12.0 | 1.13.0 |
| `pyasn1` | 0.6.1 | - |
| `pyasn1-modules` | 0.4.2 | - |
| `pydantic` | 2.12.5 | 2.14.1 |
| `pydantic-core` | 2.41.5 | 2.50.1 |
| `pydoe` | 0.3.8 | - |
| `pygments` | 2.19.2 | 2.21.0 |
| `pymdown-extensions` | - | 12.1 |
| `pymetadata` | 0.5.10 | 0.8.1 |
| `pyparsing` | 3.3.1 | 3.3.3 |
| `pyreadline3` | 3.5.4 | - |
| `python-libnuml` | 1.1.7 | - |
| `python-libsbml` | 5.21.0 | 5.21.2 |
| `python-libsedml` | 2.0.33 | - |
| `python-multipart` | 0.0.21 | - |
| `pytz` | 2025.2 | - |
| `requests` | 2.32.5 | 2.34.2 |
| `requests-oauthlib` | 2.0.0 | - |
| `rich` | 14.2.0 | 15.0.0 |
| `rpds-py` | 0.30.0 | 2026.9.1 |
| `rsa` | 4.9.1 | - |
| `salib` | 1.5.2 | 1.6.0 |
| `sbmlmath` | - | 0.4.1 |
| `sbmlode` | - | 0.3.0 |
| `sbmlsim` | 0.4.0 | 0.13.0 |
| `sbmlutils` | 0.9.6 | 0.17.0 |
| `scikit-learn` | 1.8.0 | 1.9.1 |
| `scipy` | 1.17.0 | 1.18.1 |
| `setproctitle` | 1.3.7 | - |
| `setuptools` | 80.9.0 | - |
| `stack-data` | 0.6.3 | - |
| `starlette` | 0.50.0 | - |
| `statsmodels` | 0.14.6 | - |
| `threadpoolctl` | 3.6.0 | 3.7.0 |
| `tomli` | - | 2.5.0 |
| `traitlets` | 5.14.3 | - |
| `typing-extensions` | 4.15.0 | 4.16.0 |
| `typing-inspection` | 0.4.2 | 0.4.4 |
| `typst` | 0.14.5 | 0.15.0 |
| `tzdata` | 2025.3 | 2026.5 |
| `urllib3` | 2.6.3 | 2.8.0 |
| `uvicorn` | 0.40.0 | - |
| `wcwidth` | 0.2.14 | - |
| `xarray` | 2025.12.0 | 2026.9.0 |
| `xlsxwriter` | 3.2.9 | - |
| `xmlschema` | 4.3.0 | - |
| `xmltodict` | 1.0.2 | 1.0.4 |
| `zensical` | - | 0.0.70 |

</details>

### Data

- Changed: `rapamycin/BasaDenes2019`, `rapamycin/Bottiger2001`, `rapamycin/Brattstrom2000`, `rapamycin/Kelly1999`, `rapamycin/Leelahavanichkul2005`, `rapamycin/Leung2006`, `rapamycin/Renders2007`, `rapamycin/Rogers2008`, `rapamycin/Tortorici2013`, `rapamycin/Tortorici2014`, `rapamycin/Wang2014`, `rapamycin/Zha2022`, `rapamycin/Zhang2017`, `rapamycin/Zimmerman1997`, `rapamycin/Zimmerman1999`, `rapamycin/Zimmerman2003`, `rapamycin/Zimmerman2005`, `rapamycin/Zimmerman2008`

### Analysis

#### Models

- `rapamycin_body.xml`: added 15 species, 1 reaction, 4 parameters; removed 11 species, 4 parameters; changed values `Kp_rap` 10.0355 → 0.648136, `ftissue_rap` 2.9197 → 3.7157
- `rapamycin_body_flat.xml`: added 16 species, 6 reactions, 18 parameters; removed 12 species, 3 reactions, 11 parameters; changed values `GU__Ka_dis_rap` 2 → 3.64646, `GU__RXEXC_k` 0.0942323 → 0.0033, `GU__f_cyp3a5` 1 → 0, `KI__RXEX_k` 0.106881 → 0.12, `Kp_rap` 10.0355 → 0.648136, `LI__RXBEX_k` 3.27036e-06 → 0.15, `LI__f_cyp3a5` 1 → 0, `ftissue_rap` 2.9197 → 3.7157
- `rapamycin_intestine.xml`: added 2 species, 5 reactions, 14 parameters; removed 2 reactions, 5 parameters; changed values `Ka_dis_rap` 2 → 3.64646, `RXEXC_k` 0.0942323 → 0.0033, `f_cyp3a5` 1 → 0
- `rapamycin_kidney.xml`: changed values `RXEX_k` 0.106881 → 0.12
- `rapamycin_liver.xml`: added 2 parameters; removed 1 species, 1 reaction, 2 parameters; changed values `RXBEX_k` 3.27036e-06 → 0.15, `f_cyp3a5` 1 → 0

#### Experiments

- Added: `BasaDenes2019`, `Bottiger2001`, `Brattstrom2000`, `DoseDependencyExperiment`, `Kelly1999`, `KorthBradley2012`, `Leelahavanichkul2005`, `Leung2006`, `RapamycinParameterScan`, `Renders2007`, `Rogers2008`, `Tortorici2013`, `Tortorici2014`, `Wang2014`, `Zha2022`, `Zhang2017`, `Zimmerman1997`, `Zimmerman1999`, `Zimmerman2003`, `Zimmerman2005`, `Zimmerman2008`
- Removed: `all`

#### Fits

- `PK`: `PK_20261017_094949__24b18`, no fit record in the previous release

## Release notes for rapamycin-model v0.5.0

We are pleased to release a new version of the rapamycin-model including the 
following changes:

- model changes for preprint
- fixes in data

Your rapamycin-model team

## Release notes for rapamycin-model v0.3.0

We are pleased to release a new version of the rapamycin-model including the 
following changes:

- code added
- CI/CD workflow for python and docker

Your rapamycin-model team

## Release notes for rapamycin-model v0.2.0

We are pleased to release a new version of the rapamycin-model including the 
following changes:

- initial model release
- dois fixed

Your rapamycin-model team

## Release notes for rapamycin-model v0.1.0

We are pleased to release a new version of the rapamycin-model including the 
following changes:

- initial model release

Your rapamycin-model team
[rapamycin_model.omex](../rapamycin_model.omex)

