# ElastNetMT

[![MolSysSuite: Scientific Component](https://img.shields.io/badge/MolSysSuite-scientific%20component-0b7285?labelColor=24292f)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/repository_badges.md#scientific-component)
[![MolSysSuite policy](https://github.com/uibcdf/elastnetmt/actions/workflows/molsyssuite-policy.yml/badge.svg?branch=main)](https://github.com/uibcdf/elastnetmt/actions/workflows/molsyssuite-policy.yml)
[![Python 3.11 | 3.12 | 3.13](https://img.shields.io/badge/Python-3.11%20%7C%203.12%20%7C%203.13-3776AB?logo=python&logoColor=white)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/python_policy.md)
[![License](https://img.shields.io/github/license/uibcdf/elastnetmt)](https://github.com/uibcdf/elastnetmt/blob/main/LICENSE)
[![Tests](https://github.com/uibcdf/elastnetmt/actions/workflows/CI.yaml/badge.svg?branch=main)](https://github.com/uibcdf/elastnetmt/actions/workflows/CI.yaml)
[![Codecov](https://codecov.io/gh/uibcdf/elastnetmt/branch/main/graph/badge.svg)](https://app.codecov.io/gh/uibcdf/elastnetmt)
[![GitHub release](https://img.shields.io/github/v/release/uibcdf/elastnetmt)](https://github.com/uibcdf/elastnetmt/releases/latest)

Coverage: ElastNetMT Python tests, uploaded from Linux/Python 3.13 on eligible full CI runs; weekly and conditional nightly recovery retain the existing cadence. Other matrix lanes may fail independently. The badge reflects the last uploaded report, which may lag later direct or skip-CI commits; it does not certify a full matrix or scientific correctness.

Elastic Network Models Multi Toolkit (ElastNetMT) is an open source library to work with Elastic Network Models.

Choose a model, spring law or observable and find its scientific references
in the [model catalogue](docs/contents/user/models/catalogue.md).

Distribution status: current source targets Python 3.11–3.14, while public delivery
and admission remain [uibcdf/elastnetmt#18](https://github.com/uibcdf/elastnetmt/issues/18)
and [uibcdf/elastnetmt#19](https://github.com/uibcdf/elastnetmt/issues/19).
Matrix assembly and response analysis use Rust. The default dense solve uses
NumPy LAPACK, with a native Faer solver available through `engine="rust"`.
Native ABI3 wheels and installed gates are being qualified; the historical
noarch Conda route is suspended. The release badge does not certify a current
installed public package. See [installation status](docs/contents/about/installation.md).

## Analyse a structure

```python
from elastnetmt import AnisotropicNetworkModel

model = AnisotropicNetworkModel("structure.pdb", pbc=False)
response = model.perturbation_response(sources=[0, 4])
response.plot()
```

The [analysis guide](docs/contents/user/models/analysis_workflows.md) covers
weighted models, relaxed subsystems, directed forces, pocket perturbations,
conformational sampling and visualization of saved results.

Try a [Cookbook notebook](docs/contents/user/cookbook/index.md) to
count pocket openings, compare reinforcement at two sites or test a
local rotation. The [examples catalogue](devguide/examples.md) also
links each research comparison to its data, scripts and checks.

For development, start with the [current checkpoint](devguide/CHECKPOINT.md)
and the [developer guide](devguide/README.md).

## License

This project is under an MIT License. [A copy of the license text is included in this repository](LICENSE).

### Copyright

Copyright (c) 2022 [The Mexico Children's Hospital Federico Gómez](http://himfg.com.mx/), [its Unit of Research on Computational
Biology and Drug Design](http://uibcdf.org), and [authors](https://github.com/uibcdf/elastnetmt/graphs/contributors).

## Acknowledgements

Project based on the [Computational Molecular Science Python Cookiecutter](https://github.com/molssi/cookiecutter-cms) version 1.5.

## Contributors

A complete list of contributors can be found checking [the insights section of this
repository](https://github.com/uibcdf/elastnetmt/graphs/contributors).

The main project authors and major contributors are:

- Liliana M. Moreno Vargas
- Diego Prada Gracia
