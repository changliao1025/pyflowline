#####################
Quickstart
#####################

Installing and running PyFlowline requires some basic knowledge of the Python ecosystem.

Besides, configuring a PyFlowline simulation requires some knowledge of Geographic Information System (GIS) and computational hydrology.

Users can run a PyFlowline simulation in the following steps:

1. Create a new Python environment using Conda, and activate the new environment.
2. Install the package using `conda install -c conda-forge pyflowline`. Conda will automatically install all the required dependencies.
3. Clone the latest PyFlowline repository from https://github.com/changliao1025/pyflowline.
4. Download the additional large MPAS mesh file `lnd_cull_mesh.nc` from https://github.com/changliao1025/pyflowline/releases/tag/0.2.0 and move it under the `data/susquehanna/input` folder.
5. Open the `data/susquehanna/input/pyflowline_susquehanna_mpas.yaml` file and verify or update the paths under `paths:`:
   - `workspace_output`: path to the directory where you want to save the output (e.g. `../output`).
   - `mesh_netcdf`: path to `lnd_cull_mesh.nc`.
   - `mesh_boundary`: path to `boundary_wgs.geojson`.
   - `basins`: path to `pyflowline_susquehanna_basins.yaml`.
6. Open the `data/susquehanna/input/pyflowline_susquehanna_basins.yaml` file and verify `flowline_filter` points to `flowline.geojson`.
7. Open the preferred Python IDE (Visual Studio Code recommended) and run the  `examples/susquehanna/run_simulation_mpas.py` Python script. Optionally, you can also run the `notebooks/mpas_example.ipynb` notebook. The visualization of the model outputs is only experimental, and you can use other tools to visualize the model outputs.
8. You should produce a list of model outputs in the `data/susquehanna/output` folder or the user-specified output folder.

If you encounter any issues, refer to the FAQ or submit a GitHub issue (https://github.com/changliao1025/pyflowline/issues).
