# PyFlowline

<p align="center">
  <img src="https://raw.githubusercontent.com/changliao1025/pyflowline/main/figures/pyflowline_logo.svg" alt="PyFlowline Logo" width="240">
</p>

[![DOI](https://joss.theoj.org/papers/10.21105/joss.05446/status.svg)](https://doi.org/10.21105/joss.05446)
[![DOI](https://zenodo.org/badge/368338554.svg)](https://zenodo.org/badge/latestdoi/368338554)
[![License](https://img.shields.io/badge/license-BSD%203--Clause-blue.svg)](https://github.com/changliao1025/pyflowline/blob/main/LICENSE)
[![PyPI Downloads](https://static.pepy.tech/badge/pyflowline)](https://pepy.tech/project/pyflowline)
[![Documentation](https://readthedocs.org/projects/pyflowline/badge/?version=latest)](https://pyflowline.readthedocs.io)

> A mesh-independent river network generator for hydrologic models.

## Overview

`PyFlowline` generates mesh-cell-based conceptual river networks for both structured and unstructured mesh systems:

**Supported Structured Meshes:**
1. Traditional rectangle projected mesh
2. Latitude-longitude mesh
3. Hexagon mesh
4. DGGS ([dggrid](https://github.com/sahrk/DGGRID))

**Supported Unstructured Meshes:**
1. Model for Prediction Across Scales ([MPAS](https://github.com/MPAS-Dev)) mesh
2. Triangulated Irregular Network (TIN) mesh

The workflow proceeds in three main steps:
1. **Flowline simplification:** Checks vector datasets and corrects undesired flowlines (such as braided rivers).
2. **Mesh generation:** Generates structured meshes or imports user-provided unstructured meshes into the `PyFlowline`-compatible GeoJSON format.
3. **Topological relationship reconstruction:** Reconstructs topological relationships from mesh and flowline intersections.

## Installation

Please refer to the [official documentation](https://pyflowline.readthedocs.io/) for detailed installation instructions.

### Dependencies

**Required:**
- `numpy`
- `gdal`
- `pyearth`
- `pyearthmesh`
- `pyearthriver`

**Optional:**
- `pyearthviz` - for visualization

## Quick Start

Please refer to the [quickstart documentation](https://pyflowline.readthedocs.io/en/latest/quickstart.html) for details on getting started with `PyFlowline`.

Examples are provided in the [`examples/`](https://github.com/changliao1025/pyflowline/tree/main/examples) folder, and we recommend starting with [`notebooks/mpas_example.ipynb`](https://github.com/changliao1025/pyflowline/blob/main/notebooks/mpas_example.ipynb) after installation.

## Documentation

Full documentation, API reference, and tutorials are available at [https://pyflowline.readthedocs.io](https://pyflowline.readthedocs.io).

## Citation

Several publications describe the algorithms used in `PyFlowline` in detail. If you make use of `PyFlowline` in your work, please cite:

- Liao et al., (2023). pyflowline: a mesh-independent river network generator for hydrologic models. *Journal of Open Source Software*, 8(91), 5446. https://doi.org/10.21105/joss.05446
- Liao, C., & Cooper, M. (2022). Pyflowline: a mesh-independent river network generator for hydrologic models. Zenodo. https://doi.org/10.5281/zenodo.6407298
- Liao, C., Zhou, T., Xu, D., Cooper, M. G., Engwirda, D., Li, H.-Y., & Leung, L. R. (2023). Topological relationship-based flow direction modeling: Mesh-independent river networks representation. *Journal of Advances in Modeling Earth Systems*, 15, e2022MS003089. https://doi.org/10.1029/2022MS003089

## Acknowledgments

This work was supported by the Earth System Model Development program areas of the U.S. Department of Energy, Office of Science, Office of Biological and Environmental Research as part of the multi-program, collaborative Integrated Coastal Modeling (ICoM) project and the Interdisciplinary Research for Arctic Coastal Environments (InteRFACE) project.

This research was supported as part of the Next Generation Ecosystem Experiments-Tropics, funded by the U.S. Department of Energy, Office of Science, Office of Biological and Environmental Research at Pacific Northwest National Laboratory. The study was also partly supported by U.S. Department of Energy Office of Science Biological and Environmental Research through the Earth and Environmental System Modeling program as part of the Energy Exascale Earth System Model (E3SM) project.

A portion of this research was performed using `Earth System Numerical Simulation Facility` Research Computing at Institute of Atmospheric Physics, Chinese Academy of Sciences.

## License & Disclaimer

Copyright © 2022, Battelle Memorial Institute.
Copyright © 2026, Institute of Atmospheric Physics, Chinese Academy of Sciences (IAP).
Licensed under the **BSD 3-Clause License** — see [LICENSE](https://github.com/changliao1025/pyflowline/blob/main/LICENSE) for the full terms and conditions. For the 2022 DOE/PNNL-sponsored work, see also [disclaimer.md](https://github.com/changliao1025/pyflowline/blob/main/disclaimer.md).

**Disclaimer:**
THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
