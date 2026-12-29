import datetime
import importlib.util
import json
import os
import platform
from json import JSONEncoder
from pathlib import Path

import numpy as np
from osgeo import gdal, ogr, osr
from pyearth.toolbox.conversion.convert_vector_format import convert_vector_format
from pyearthmesh.classes.meshcase import MeshCase
from pyearthmesh.utility.conversion.convert_boundary_to_vector import convert_boundary_to_vector
from pyearthriver.classes.edge import pyedge
from pyearthriver.classes.flowline import pyflowline
from pyearthriver.classes.vertex import pyvertex
from rtree.index import Index as RTreeindex

from pyflowline.algorithms.intersect.intersect_flowline_with_mesh import get_mesh_cache
from pyflowline.classes._hpc import _pyflowline_create_hpc_job
from pyflowline.classes.basin import pybasin
from pyflowline.classes.timer import pytimer

iFlag_kml = importlib.util.find_spec("simplekml")

gdal.UseExceptions()
pDate = datetime.datetime.today()
sDate_default = f"{pDate.year:04d}" + f"{pDate.month:02d}" + f"{pDate.day:02d}"


class CaseClassEncoder(JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.float32):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, list):
            pass
        if isinstance(obj, pyvertex):
            return json.loads(obj.tojson())
        if isinstance(obj, pyedge):
            return obj.lEdgeID
        if isinstance(obj, pyflowline):
            return obj.lFlowlineID
        if hasattr(obj, "lCellID"):
            return obj.lCellID
        if isinstance(obj, pybasin):
            return obj.lBasinID
        if isinstance(obj, Path):
            return str(obj)

        return JSONEncoder.default(self, obj)


iFlag_visual = importlib.util.find_spec("cartopy")
if iFlag_visual is not None:
    from pyflowline.classes._visual import (
        _compare_with_raster_dem_method,
        _plot_mesh,
        _plot_mesh_with_flowline,
        _plot_study_area,
        plot,
    )


class flowlinecase:
    """
    The flowline case class

    Args:
        object (obj): None

    Returns:
        flowlinecase: A flowlinecase object
    """

    iFlag_visual = iFlag_visual
    if iFlag_visual is not None:
        _compare_with_raster_dem_method = _compare_with_raster_dem_method
        _plot_mesh = _plot_mesh
        _plot_mesh_with_flowline = _plot_mesh_with_flowline
        _plot_study_area = _plot_study_area
        plot = plot

    _pyflowline_create_hpc_job = _pyflowline_create_hpc_job
    _effective_config: dict | None = None

    def __init__(
        self,
        aConfig_in,
        iFlag_standalone_in=None,
        iFlag_create_directory_in=1,
        sModel_in=None,
        sDate_in=None,
        sWorkspace_output_in=None,
    ):
        """
        Initialize a flowlinecase object

        Args:
            aConfig_in (dict): A dictionary of parameters
            iFlag_standalone_in (int, optional): Flag for whether run the case standalone. Defaults to None.
            sModel_in (str, optional): The model name. Defaults to None.
            sDate_in (str, optional): The case date. Defaults to None.
            sWorkspace_output_in (str, optional): The output workspace. Defaults to None.
        """
        # Encapsulated PyEarthMesh case controller (single owner of mesh-only state)
        mesh_cfg_in = (
            aConfig_in.get("mesh_config")
            if isinstance(aConfig_in.get("mesh_config"), dict)
            else aConfig_in
        )
        self.pMesh_case = MeshCase(mesh_cfg_in)

        # Initialize all instance attributes with default values
        self.iCase_index = 0
        self.iFlag_standalone = 1
        self.iFlag_flowline = 1
        self.iFlag_multiple_outlet = 0
        # self.iFlag_use_shapefile_extent = 1
        self.iFlag_force_watershed_boundary = 0
        self.iFlag_endorheic_lake = 0
        self.sFilename_lake_boundary_vector = ""
        self.sFilename_watershed_boundary_vector = ""
        self.iFlag_simplification = 1  # user can turn on/off
        self.iFlag_create_mesh = 1
        self.iFlag_intersect = 1
        self.iFlag_break_by_distance = 0  # if the distance between two vertice are far,
        self.iFlag_analysis = 0
        self.iFlag_evaluation = 0  # run evaluation or not
        self.nOutlet = 1  # by default , there should ne only one ouelet
        self.dThreshold_small_river = 0.0
        self.dThreshold_break_by_distance = 5000.0
        self.dElevation_mean = -9999.0
        self.sFilename_model_configuration = ""
        self.sFilename_watershed_boundary = ""
        self.sFilename_watershed_boundary_geojson = ""
        self.sWorkspace_input = ""
        self.sWorkspace_output = ""
        # self.sWorkspace_output_case = ''
        self.sRegion = ""
        self.sModel = ""
        self.sMesh_type = "hexagon"
        self.sCase = ""
        self.sDate = ""
        self.sFilename_mesh = ""
        self.sFilename_mesh_info = ""
        self.sFilename_mesh_kml = ""
        self.sFilename_mesh_parquet = ""
        self.sFilename_basins = ""
        self.aBasin = list()
        self.aFlowline_simplified = list()
        self.aFlowline_conceptual = list()
        self.aCellID_outlet = list()
        self.aCell = list()
        self.pRTree_mesh = None  # only when rtree is used

        # flags
        if iFlag_standalone_in is not None:
            self.iFlag_standalone = iFlag_standalone_in
        else:
            if "iFlag_standalone" in aConfig_in:
                self.iFlag_standalone = int(aConfig_in["iFlag_standalone"])
            else:
                self.iFlag_standalone = 1

        if "iFlag_flowline" in aConfig_in:
            self.iFlag_flowline = int(aConfig_in["iFlag_flowline"])
        else:
            # without iFlag_flowline the model is a mesh generator
            self.iFlag_flowline = 1

        if "iFlag_analysis" in aConfig_in:
            self.iFlag_analysis = int(aConfig_in["iFlag_analysis"])

        if "iFlag_evaluation" in aConfig_in:
            self.iFlag_evaluation = int(aConfig_in["iFlag_evaluation"])

        if "iFlag_simulation" in aConfig_in:
            self.iFlag_simulation = int(aConfig_in["iFlag_simulation"])
        else:
            self.iFlag_simulation = 0

        if "iFlag_visualization" in aConfig_in:
            self.iFlag_visualization = int(aConfig_in["iFlag_visualization"])
        else:
            self.iFlag_visualization = 0

        if "iFlag_multiple_outlet" in aConfig_in:
            self.iFlag_multiple_outlet = int(aConfig_in["iFlag_multiple_outlet"])

        if "iFlag_force_watershed_boundary" in aConfig_in:
            self.iFlag_force_watershed_boundary = int(aConfig_in["iFlag_force_watershed_boundary"])
        else:
            self.iFlag_force_watershed_boundary = 0

        if "iFlag_endorheic_lake" in aConfig_in:
            self.iFlag_endorheic_lake = int(aConfig_in["iFlag_endorheic_lake"])
        else:
            self.iFlag_endorheic_lake = 0

        if "iFlag_simplification" in aConfig_in:
            self.iFlag_simplification = int(aConfig_in["iFlag_simplification"])
        else:
            self.iFlag_simplification = 1
        if self.iFlag_simplification == 1:
            self.iFlag_flowline = 1
        else:
            self.iFlag_flowline = 0

        if "iFlag_create_mesh" in aConfig_in:
            self.iFlag_create_mesh = int(aConfig_in["iFlag_create_mesh"])
        else:
            self.iFlag_create_mesh = 1

        if "iFlag_intersect" in aConfig_in:
            self.iFlag_intersect = int(aConfig_in["iFlag_intersect"])
        else:
            self.iFlag_intersect = 1

        if self.iFlag_flowline == 1:
            pass
        else:
            self.iFlag_intersect = 0

        if "iFlag_break_by_distance" in aConfig_in:
            self.iFlag_break_by_distance = int(aConfig_in["iFlag_break_by_distance"])
        else:
            self.iFlag_break_by_distance = 0

        if "nOutlet" in aConfig_in:
            self.nOutlet = int(aConfig_in["nOutlet"])

        if self.nOutlet > 1:
            self.iFlag_multiple_outlet = 1

        if "iCase_index" in aConfig_in:
            iCase_index = int(aConfig_in["iCase_index"])
        else:
            iCase_index = 1

        sCase_index = f"{iCase_index:03d}"
        self.iCase_index = iCase_index

        if "dThreshold_break_by_distance" in aConfig_in:
            self.dThreshold_break_by_distance = float(aConfig_in["dThreshold_break_by_distance"])

        if "sFilename_model_configuration" in aConfig_in:
            self.sFilename_model_configuration = aConfig_in["sFilename_model_configuration"]

        if (
            "sFilename_lake_boundary_vector" in aConfig_in
            and aConfig_in["sFilename_lake_boundary_vector"]
        ):
            self.sFilename_lake_boundary_vector = aConfig_in["sFilename_lake_boundary_vector"]

        if (
            "sFilename_watershed_boundary_vector" in aConfig_in
            and aConfig_in["sFilename_watershed_boundary_vector"]
        ):
            self.sFilename_watershed_boundary_vector = aConfig_in[
                "sFilename_watershed_boundary_vector"
            ]

        if "sWorkspace_bin" in aConfig_in:
            self.sWorkspace_bin = aConfig_in["sWorkspace_bin"]

        if "sWorkspace_input" in aConfig_in:
            self.sWorkspace_input = aConfig_in["sWorkspace_input"]

        if sWorkspace_output_in is not None:
            self.sWorkspace_output = sWorkspace_output_in
        else:
            if "sWorkspace_output" in aConfig_in:
                self.sWorkspace_output = aConfig_in["sWorkspace_output"]

        if "sJob" in aConfig_in:
            self.sJob = aConfig_in["sJob"]
        if "sRegion" in aConfig_in:
            self.sRegion = aConfig_in["sRegion"]

        if sModel_in is not None:
            self.sModel = sModel_in
        else:
            if "sModel" in aConfig_in:
                self.sModel = aConfig_in["sModel"]

        sDate = aConfig_in["sDate"]
        if sDate is not None:
            self.sDate = sDate
        else:
            self.sDate = sDate_default

        sCase = self.sModel + self.sDate + sCase_index
        self.sCase = sCase

        if "sMesh_type" in aConfig_in:
            self.sMesh_type = aConfig_in["sMesh_type"]
        else:
            self.sMesh_type = "hexagon"

        from pyearthmesh.meshes.generate_mesh import resolve_mesh_type

        self.iMesh_type, self.sMesh_type = resolve_mesh_type(self.sMesh_type)
        sMesh_type = self.sMesh_type

        # the model can be run as part of hexwatershed or standalone
        if self.iFlag_standalone == 1:
            # in standalone case, will add case information and update output path
            sPath = str(Path(self.sWorkspace_output) / sCase)
            self.sWorkspace_output = sPath
        else:
            # use specified output path, also do not add output or input tag
            sPath = self.sWorkspace_output

        if iFlag_create_directory_in == 1:
            Path(sPath).mkdir(parents=True, exist_ok=True)

        self.aBasin = list()
        if self.iFlag_flowline == 1:
            if (
                "aBasin" in aConfig_in
                and isinstance(aConfig_in["aBasin"], list)
                and len(aConfig_in["aBasin"]) > 0
            ):
                from pyflowline.config.config_manager import _normalize_basin_dict

                for i, item in enumerate(aConfig_in["aBasin"]):
                    if isinstance(item, pybasin):
                        self.aBasin.append(item)
                    elif isinstance(item, dict):
                        dummy_basin = _normalize_basin_dict(item)
                        if not dummy_basin.get("sWorkspace_output_basin"):
                            sBasin = f"{i + 1:08d}"
                            dummy_basin["sWorkspace_output_basin"] = str(
                                Path(self.sWorkspace_output) / sBasin
                            )
                        pBasin = pybasin(dummy_basin)
                        self.aBasin.append(pBasin)
            elif "sFilename_basins" in aConfig_in:
                self.sFilename_basins = aConfig_in["sFilename_basins"]
                from pyflowline.config.config_manager import (
                    BasinConfigManager,
                    _resolve_config_path,
                )

                basin_candidate = self.sFilename_basins
                if (
                    not Path(basin_candidate).is_file()
                    and hasattr(self, "sFilename_model_configuration")
                    and self.sFilename_model_configuration
                ):
                    rel_candidate = (
                        Path(self.sFilename_model_configuration).parent / basin_candidate
                    )
                    if (
                        rel_candidate.is_file()
                        or rel_candidate.with_suffix(".yaml").is_file()
                        or rel_candidate.with_suffix(".yml").is_file()
                    ):
                        basin_candidate = str(rel_candidate)
                try:
                    resolved_basin_file = _resolve_config_path(
                        basin_candidate,
                        candidates=("basins.yaml", "basins.yml"),
                    )
                except Exception:
                    resolved_basin_file = Path(basin_candidate)

                if resolved_basin_file.is_file():
                    dummy_data = BasinConfigManager.load_config(resolved_basin_file)
                    if isinstance(dummy_data, dict):
                        dummy_data = [dummy_data]
                    if len(dummy_data) > 0:
                        if self.nOutlet <= 1 and len(dummy_data) > 1:
                            self.nOutlet = len(dummy_data)
                            self.iFlag_multiple_outlet = 1
                        n_basins = (
                            min(len(dummy_data), self.nOutlet)
                            if self.nOutlet > 0
                            else len(dummy_data)
                        )
                    else:
                        n_basins = 0
                    basin_base_dir = resolved_basin_file.parent
                    basin_path_keys = [
                        "sFilename_dam",
                        "sFilename_flowline_filter",
                        "sFilename_flowline_raw",
                        "sFilename_flowline_topo",
                        "sFilename_watershed_boundary",
                    ]
                    for i in range(n_basins):
                        sBasin = f"{i + 1:08d}"
                        dummy_basin = dummy_data[i]
                        for bk in basin_path_keys:
                            b_val = dummy_basin.get(bk)
                            if b_val and isinstance(b_val, str) and not os.path.isabs(b_val):
                                dummy_basin[bk] = str((basin_base_dir / b_val).resolve())
                        if not dummy_basin.get("sWorkspace_output_basin"):
                            dummy_basin["sWorkspace_output_basin"] = str(
                                Path(self.sWorkspace_output) / sBasin
                            )
                        pBasin = pybasin(dummy_basin)
                        self.aBasin.append(pBasin)
                else:
                    print(
                        "This basin configuration file does not exist: ",
                        self.sFilename_basins,
                    )
                    print("Please update this parameter before setting up the model!")
            else:
                pass

        # Override shared runtime settings in pMesh_case when driven by pyflowline
        self.pMesh_case.config["iFlag_standalone"] = self.iFlag_standalone
        if getattr(self, "sJob", ""):
            self.pMesh_case.config["sJob"] = self.sJob
        if self.sRegion:
            self.pMesh_case.config["sRegion"] = self.sRegion
        self.pMesh_case.config["sWorkspace_output"] = self.sWorkspace_output
        self.pMesh_case.config["iMesh_type"] = self.iMesh_type
        self.pMesh_case.config["sMesh_type"] = self.sMesh_type
        self.pMesh_case._ensure_derived_paths(overwrite=True)

        # converted geojson files
        self.sFilename_watershed_boundary_geojson = os.path.join(
            str(Path(self.sWorkspace_output)), "watershed_boundary.geojson"
        )
        # model generated files
        self.sFilename_mesh = os.path.join(
            str(Path(self.sWorkspace_output)), sMesh_type + ".geojson"
        )
        self.sFilename_mesh_info = os.path.join(
            str(Path(self.sWorkspace_output)), sMesh_type + "_mesh_info.json"
        )
        self.sFilename_mesh_kml = os.path.join(
            # for google service
            str(Path(self.sWorkspace_output)),
            sMesh_type + ".kml",
        )
        self.sFilename_mesh_parquet = os.path.join(
            str(Path(self.sWorkspace_output)), sMesh_type + ".parquet"
        )
        self._effective_config = dict(aConfig_in)
        if getattr(self, "pMesh_case", None) is not None and isinstance(
            getattr(self.pMesh_case, "config", None), dict
        ):
            self._effective_config["mesh_config"] = dict(self.pMesh_case.config)
        return

    def pyflowline_setup(self):
        """
        Set up the flowlinecase
        """
        self.pyflowline_check_parameters()
        if self.sWorkspace_output:
            Path(self.sWorkspace_output).mkdir(parents=True, exist_ok=True)
            effective_cfg = getattr(self, "_effective_config", None)
            if isinstance(effective_cfg, dict):
                from pyflowline.config.config_manager import dump_workflow_config

                dump_workflow_config(
                    effective_cfg, Path(self.sWorkspace_output) / "effective_config.yaml"
                )
        system = platform.system()

        if self.iFlag_flowline == 1:
            self.pyflowline_convert_flowline_to_vector()
            pass
        else:
            # at least we will creat a folder
            pass

        if self.iFlag_force_watershed_boundary == 1:
            self.pyflowline_convert_watershed_boundary_to_vector()
            pass

        return

    def pyflowline_check_parameters(self):
        # Delegate parameter checking (including projection/DEM/coastline) to MeshCase
        self.pMesh_case.check_parameters(strict=False)
        return

    def pyflowline_change_model_parameter(self, sVariable_in, dValue, iFlag_basin_in=None):
        if iFlag_basin_in is None:
            if hasattr(self, sVariable_in):
                # get default data type
                sType_default = type(getattr(self, sVariable_in))
                # get the data type of the input value
                sType_input = type(dValue)
                if sType_default == sType_input:
                    setattr(self, sVariable_in, dValue)
                    pass
                else:
                    print("Incorrect data type for the input value: " + sVariable_in)
                return True
            else:
                print(
                    "This model parameter is unknown, please check the full parameter list in the documentation: "
                    + sVariable_in
                )
                return False

        else:
            # this mean the variable is in the basin object
            for pBasin in self.aBasin:
                if hasattr(pBasin, sVariable_in):
                    # get default data type
                    sType_default = type(getattr(pBasin, sVariable_in))
                    sType_input = type(dValue)
                    if sType_default == sType_input:
                        setattr(pBasin, sVariable_in, dValue)
                    else:
                        print("Incorrect data type for the input value: " + sVariable_in)
                        return False
                else:
                    print(
                        "This model parameter is unknown, please check the full parameter list in the documentation: "
                        + sVariable_in
                    )
                    return False

    def pyflowline_convert_flowline_to_vector(self):
        if self.iFlag_flowline == 1:
            for pBasin in self.aBasin:
                pBasin.basin_convert_flowline_to_vector()
                pass
        return

    def pyflowline_convert_watershed_boundary_to_vector(self):
        # Convert per-basin watershed boundary files when configured;
        # otherwise fall back to case-level or PyEarthMesh watershed boundary vector.
        if self.iFlag_force_watershed_boundary != 1:
            return

        has_basin_boundary = False
        for pBasin in self.aBasin:
            if getattr(pBasin, "sFilename_watershed_boundary", ""):
                has_basin_boundary = True
                pBasin.basin_convert_watershed_boundary_to_vector()

        if not has_basin_boundary:
            sFilename_raw = (
                self.sFilename_watershed_boundary_vector
                or self.sFilename_watershed_boundary
                or self.pMesh_case.watershed_boundary_vector
            )
            if sFilename_raw and os.path.isfile(sFilename_raw):
                convert_boundary_to_vector(
                    sFilename_raw,
                    self.sFilename_watershed_boundary_geojson,
                    iFlag_largest_polygon_in=1,
                )

        return

    def pyflowline_flowline_simplification(self):
        aFlowline_out = list()  # store all the flowline
        # export the outlet into a single file
        aOutlet = list()
        if self.iFlag_simplification == 1:
            for i in range(self.nOutlet):
                pBasin = self.aBasin[i]
                aFlowline_basin = pBasin.basin_flowline_simplification()
                aFlowline_out = aFlowline_out + aFlowline_basin
                aOutlet.append(pBasin.pVertex_outlet)

            self.aFlowline_simplified = aFlowline_out

            if getattr(self, "aBasin", None):
                self.pMesh_case.update_river_network(self.aBasin[0].sFilename_flowline_simplified)

        return aFlowline_out

    def _collect_river_vectors(self):
        """Collect existing simplified (or filtered/raw) basin river vector paths for pyearthmesh."""
        river_vectors = []
        for basin in getattr(self, "aBasin", None) or []:
            for attr in (
                "sFilename_flowline_simplified",
                "sFilename_flowline_filter",
                "sFilename_flowline_raw",
            ):
                val = getattr(basin, attr, None)
                if val and os.path.exists(val) and val not in river_vectors:
                    river_vectors.append(val)
                    break
        return river_vectors

    def preprocess_mesh(self):
        """Delegate mesh feature preprocessing to ``MeshCase`` with simplified river vectors."""
        return self.pMesh_case.preprocess(
            output_workspace=self.sWorkspace_output,
            river_network_vector=self._collect_river_vectors() or None,
        )

    def pyflowline_mesh_generation(self, iFlag_antarctic_in=None, iFlag_arctic_in=None):
        """
        The mesh generation operation

        Returns:
            list [pycell]: A list of cell object
        """
        print("Start mesh generation.")

        if self.iFlag_create_mesh == 1:
            self.pMesh_case.config.update(
                {
                    "iMesh_type": self.iMesh_type,
                    "sMesh_type": self.sMesh_type,
                    "sWorkspace_output": self.sWorkspace_output,
                    "sFilename_mesh": self.sFilename_mesh,
                }
            )
            self.pMesh_case.setup(river_network_vector=self._collect_river_vectors() or None)
            self.aCell = self.pMesh_case.run(
                iFlag_antarctic_in=iFlag_antarctic_in,
                iFlag_arctic_in=iFlag_arctic_in,
            )

            # no matter what type of mesh, we will convert it to geoparquet for easy visualization
            if self.sFilename_mesh_parquet and os.path.isfile(self.sFilename_mesh):
                convert_vector_format(self.sFilename_mesh, self.sFilename_mesh_parquet)
        else:
            # this means the mesh is already generated, we need a function that can read an existing pyflowline compatible mesh
            pass

        # build rtree
        self.pRTree_mesh = RTreeindex()
        for lCellIndex in range(len(self.aCell)):
            pBound = self.aCell[lCellIndex].pBound
            self.pRTree_mesh.insert(lCellIndex, pBound)  #

        print("Finish mesh generation.")
        return self.aCell

    def pyflowline_reconstruct_topological_relationship(self, aCell_raw=None):
        """
        The topological relationship reconstruction operation

        Args:
            aCell_raw (list [pycell], optional): A list of intersected cell objects

        Returns:
            tuple [list [pycell], list [pyflowline], list [long]]: A list of cells, flowlines, and outlet cell IDs.
        """
        print("Start topology reconstruction.")
        if aCell_raw is not None and not getattr(self, "aCell", None):
            self.aCell = aCell_raw
        iFlag_intersect = self.iFlag_intersect
        if iFlag_intersect == 1:
            iMesh_type = self.iMesh_type
            sFilename_mesh = self.sFilename_mesh
            aFlowline_conceptual = list()  # store all the flowline
            aCellID_outlet = list()
            aBasin = list()
            aCell_intersect = list()
            # Prepare lists of flowline and output files for all basins
            mesh_cache = get_mesh_cache()
            for pBasin in self.aBasin:
                sFilename_flowline_cond = self.pMesh_case.get_conditioned_river_network(
                    pBasin.sFilename_flowline_simplified
                )
                aCell_intersect_basin = pBasin.basin_reconstruct_topological_relationship(
                    iMesh_type,
                    sFilename_mesh,
                    mesh_cache=mesh_cache,
                    sFilename_flowline_in=sFilename_flowline_cond,
                )

                aFlowline_conceptual = aFlowline_conceptual + pBasin.aFlowline_basin_conceptual
                aBasin.append(pBasin)
                aCellID_outlet.append(pBasin.lCellID_outlet)
                aCell_intersect = aCell_intersect + aCell_intersect_basin

                # use rtree to update topology and length
                for pFlowline in pBasin.aFlowline_basin_conceptual:
                    iStream_segment = pFlowline.iStream_segment
                    iStream_order = pFlowline.iStream_order
                    for pEdge in pFlowline.aEdge:
                        pVertex_start = pEdge.pVertex_start
                        pVertex_end = pEdge.pVertex_end
                        pBound = pEdge.pBound
                        aIntersect = list(self.pRTree_mesh.intersection(pBound))
                        for k in aIntersect:
                            pCell = self.aCell[k]
                            if pVertex_start.calculate_distance(pCell.pVertex_center) < 1.0e-6:
                                self.aCell[k].iStream_segment_burned = iStream_segment
                                self.aCell[k].iStream_order_burned = iStream_order
                                lCellIndex_upstream = k
                            if pVertex_end.calculate_distance(pCell.pVertex_center) < 1.0e-6:
                                self.aCell[k].iStream_segment_burned = iStream_segment
                                self.aCell[k].iStream_order_burned = iStream_order
                                lCellIndex_downstream = k
                        self.aCell[lCellIndex_upstream].lCellID_downstream_burned = self.aCell[
                            lCellIndex_downstream
                        ].lCellID
                for pCell2 in aCell_intersect_basin:
                    pBound = pCell2.pBound
                    aIntersect = list(self.pRTree_mesh.intersection(pBound))
                    for k in aIntersect:
                        pCell = self.aCell[k]
                        if pCell2.lCellID == pCell.lCellID:
                            pCell.dLength_flowline = pCell2.dLength_flowline
                    pass

            self.aFlowline_conceptual = aFlowline_conceptual
            self.aCellID_outlet = aCellID_outlet
            print("Finish topology reconstruction.")
            return self.aCell, aFlowline_conceptual, aCellID_outlet
        else:

            return None

    def pyflowline_merge_cell_info(self, aCell_raw):
        """
        Merge cell information after reconstruction

        Args:
            aCell_raw (list [pycell]): The original cell information that contains neighbor definition
            This information is defined in the mesh generation function, so mesh generation must be run.

        Returns:
            list [pycell]: The updated list of cell objects.
        """
        for pCell in self.aCell:
            for pCell2 in aCell_raw:
                if pCell.lCellID == pCell2.lCellID:
                    pCell.aNeighbor = pCell2.aNeighbor
                    pCell.nNeighbor = pCell2.nNeighbor
                    pCell.aNeighbor_land = pCell2.aNeighbor_land
                    pCell.nNeighbor_land = pCell2.nNeighbor_land
                    pCell.aNeighbor_distance = pCell2.aNeighbor_distance
                    break

        return self.aCell

    def pyflowline_run(self):
        """
        Run the flowlinecase simulation

        Returns:
            list: A list of cell objects
        """
        aCell_out = None
        if self.iFlag_flowline == 1:
            self.pyflowline_flowline_simplification()
        else:
            pass

        if self.iFlag_create_mesh:
            self.aCell = self.pyflowline_mesh_generation(
                iFlag_antarctic_in=int(bool(self.pMesh_case.config.get("iFlag_antarctic", 0))),
                iFlag_arctic_in=int(bool(self.pMesh_case.config.get("iFlag_arctic", 0))),
            )
            aCell_out = self.aCell
            pass
        else:
            # read mesh, this must support checkpoint feature
            iMesh_type = self.iMesh_type
            # there must be some auxiliary file associated with the mesh file
            # self.aCell = read_mesh_json_w_topology(iMesh_type, self.sFilename_mesh)
            # aCell_out = self.aCell
            pass

        if self.iFlag_intersect == 1:
            self.aCell, a, b = self.pyflowline_reconstruct_topological_relationship()
            self.pyflowline_burn_watershed_boundary()
            aCell_out = self.aCell
            pass
        else:
            pass

        if self.aCell:
            self.pyflowline_burn_lake_boundary()

        return aCell_out

    def pyflowline_burn_watershed_boundary(self):
        """
        Burn the watershed boundary into the mesh
        """
        print("PyFlowline started burn watershed boundary")
        ptimer = pytimer()
        ptimer.start()
        if self.iFlag_force_watershed_boundary == 1:
            # Collect watershed boundary vector files: per-basin first, then case/mesh fallback
            aBoundary_files = [
                pBasin.sFilename_watershed_boundary_geojson
                for pBasin in self.aBasin
                if getattr(pBasin, "sFilename_watershed_boundary_geojson", "")
                and os.path.isfile(pBasin.sFilename_watershed_boundary_geojson)
            ]
            if not aBoundary_files:
                sFilename_fallback = (
                    self.sFilename_watershed_boundary_geojson
                    if self.sFilename_watershed_boundary_geojson
                    and os.path.isfile(self.sFilename_watershed_boundary_geojson)
                    else (
                        self.sFilename_watershed_boundary_vector
                        or self.sFilename_watershed_boundary
                        or self.pMesh_case.watershed_boundary_vector
                    )
                )
                if sFilename_fallback and os.path.isfile(sFilename_fallback):
                    aBoundary_files.append(sFilename_fallback)

            if not aBoundary_files:
                print("Watershed boundary vector file does not exist!")
                ptimer.stop()
                return

            # read the watershed boundary
            aBoundary_geometry = []
            for sBoundary_file in aBoundary_files:
                pDataSource = ogr.Open(sBoundary_file)
                if pDataSource is None:
                    print(f"Failed to open watershed boundary vector file: {sBoundary_file}")
                    continue
                pLayer = pDataSource.GetLayer(0)
                # Process each boundary feature
                for pFeature in pLayer:
                    pGeometry = pFeature.GetGeometryRef()
                    if pGeometry is not None:
                        aBoundary_geometry.append(pGeometry.Clone())

            print(f"Found {len(aBoundary_geometry)} boundary features")
            if self.pRTree_mesh is not None:
                for pBoundary in aBoundary_geometry:
                    pBoundary_line = pBoundary.GetBoundary()
                    # Convert boundary to a bounding box
                    left, right, bottom, top = pBoundary.GetEnvelope()
                    pBound = (left, bottom, right, top)
                    # Search for intersecting cells
                    aIntersect = list(self.pRTree_mesh.intersection(pBound))
                    for k in aIntersect:
                        pCell = self.aCell[k]
                        pRing = ogr.Geometry(ogr.wkbLinearRing)
                        for pVertex in pCell.aVertex:
                            pRing.AddPoint(pVertex.dLongitude_degree, pVertex.dLatitude_degree)
                        pRing.CloseRings()  # Close the ring
                        pCell_geometry = ogr.Geometry(ogr.wkbPolygon)
                        pCell_geometry.AddGeometry(pRing)
                        # Check if the cell geometry straddles or touches the boundary ring
                        if pCell_geometry.Overlaps(pBoundary) or (
                            pBoundary_line is not None and pCell_geometry.Intersects(pBoundary_line)
                        ):
                            # Burn the boundary into the cell
                            self.aCell[k].iFlag_watershed_boundary_burned = 1

                # Guarantee a watertight topological barrier: if any cell inside pBoundary
                # is adjacent to a cell outside pBoundary without an intervening burned cell,
                # mark the outside-adjacent cell as burned.
                cell_by_id = {c.lCellID: c for c in self.aCell}
                inside_map = {}
                for pBoundary in aBoundary_geometry:
                    left, right, bottom, top = pBoundary.GetEnvelope()
                    aCand = (
                        list(self.pRTree_mesh.intersection((left, bottom, right, top)))
                        if self.pRTree_mesh is not None
                        else list(range(len(self.aCell)))
                    )
                    for k in aCand:
                        c = self.aCell[k]
                        pt = ogr.Geometry(ogr.wkbPoint)
                        pt.AddPoint(c.dLongitude_center_degree, c.dLatitude_center_degree)
                        if pBoundary.Contains(pt):
                            inside_map[c.lCellID] = True

                for c in self.aCell:
                    if not inside_map.get(c.lCellID, False):
                        continue
                    if c.iFlag_watershed_boundary_burned == 1:
                        continue
                    for nid in (
                        getattr(c, "aNeighbor_land", []) or getattr(c, "aNeighbor", []) or []
                    ):
                        nb = cell_by_id.get(nid)
                        if (
                            nb is not None
                            and not inside_map.get(nid, False)
                            and nb.iFlag_watershed_boundary_burned == 0
                        ):
                            nb.iFlag_watershed_boundary_burned = 1

        ptimer.stop()
        return

    def pyflowline_burn_lake_boundary(self):
        """Burn endorheic lake interior and shoreline boundary flags into mesh cells."""
        if self.iFlag_endorheic_lake != 1:
            return

        print("PyFlowline started burn lake boundary")
        ptimer = pytimer()
        ptimer.start()

        for pCell in self.aCell:
            pCell.iFlag_lake = 0
            pCell.iFlag_lake_boundary = 0
            pCell.lLakeID = -1

        sFilename_lake = self.sFilename_lake_boundary_vector or self.pMesh_case.lake_boundary_vector

        if not sFilename_lake or not os.path.isfile(sFilename_lake):
            print(f"Lake boundary vector file does not exist: {sFilename_lake}")
            ptimer.stop()
            return

        pDataSource = ogr.Open(sFilename_lake)
        if pDataSource is None:
            print(f"Failed to open lake boundary vector file: {sFilename_lake}")
            ptimer.stop()
            return

        pLayer = pDataSource.GetLayer(0)
        aLake_geometry = []
        for pFeature in pLayer:
            pGeometry = pFeature.GetGeometryRef()
            if pGeometry is not None:
                aLake_geometry.append(pGeometry.Clone())

        print(f"Found {len(aLake_geometry)} lake boundary features")
        for iLake_idx, pLake in enumerate(aLake_geometry, start=1):
            left, right, bottom, top = pLake.GetEnvelope()
            if self.pRTree_mesh is not None:
                aCandidate = list(self.pRTree_mesh.intersection((left, bottom, right, top)))
            else:
                aCandidate = list(range(len(self.aCell)))

            for k in aCandidate:
                pCell = self.aCell[k]
                pRing = ogr.Geometry(ogr.wkbLinearRing)
                for pVertex in pCell.aVertex:
                    pRing.AddPoint(pVertex.dLongitude_degree, pVertex.dLatitude_degree)
                pRing.CloseRings()
                pCell_geometry = ogr.Geometry(ogr.wkbPolygon)
                pCell_geometry.AddGeometry(pRing)

                pCenter = ogr.Geometry(ogr.wkbPoint)
                pCenter.AddPoint(pCell.dLongitude_center_degree, pCell.dLatitude_center_degree)

                is_overlap = pCell_geometry.Overlaps(pLake)
                is_inside = pLake.Contains(pCenter) or pCell_geometry.Within(pLake)
                if is_inside or is_overlap:
                    pCell.iFlag_lake = 1
                    pCell.lLakeID = iLake_idx
                if is_overlap:
                    pCell.iFlag_lake_boundary = 1

        # Ensure every lake cell adjacent to a non-lake cell is marked as shoreline
        cell_by_id = {pCell.lCellID: pCell for pCell in self.aCell}
        for pCell in self.aCell:
            if pCell.iFlag_lake != 1:
                continue
            for lNeighbor_id in getattr(pCell, "aNeighbor", []) or []:
                pNeighbor = cell_by_id.get(lNeighbor_id)
                if pNeighbor is not None and pNeighbor.iFlag_lake == 0:
                    pCell.iFlag_lake_boundary = 1
                    break

        ptimer.stop()
        return

    def pyflowline_analyze(self):
        """
        Analyze the domain results for every watershed
        """
        print("PyFlowline started analyze results")
        ptimer = pytimer()
        ptimer.start()
        if self.iFlag_flowline == 1:
            if self.iFlag_analysis == 1:
                for pBasin in self.aBasin:
                    pBasin.basin_analyze()
                    pass
        ptimer.stop()
        return

    def pyflowline_evaluate(self):
        """
        Evaluate the model performance
        """
        print("PyFlowline started evaluate results")
        ptimer = pytimer()
        ptimer.start()
        if self.iFlag_evaluation == 1:
            for pBasin in self.aBasin:
                pBasin.basin_evaluate(self.iMesh_type, self.sMesh_type)
        ptimer.stop()
        return

    def pyflowline_export(self):
        """
        Export the model outputs
        """
        print("PyFlowline started export results")
        ptimer = pytimer()
        ptimer.start()
        self.pyflowline_export_mesh_info_to_json()
        self.pyflowline_export_mesh_flags_to_geojson()
        # convert the mesh into the kml format so it can be visualized in google earth and google map
        # should move this to the export function
        if iFlag_kml is not None:
            # convert_geojson_to_kml(self.sFilename_mesh, self.sFilename_mesh_kml)
            pass

        if self.iFlag_flowline == 1:
            for pBasin in self.aBasin:
                pBasin.basin_export()

        self.tojson()
        ptimer.stop()
        return

    def pyflowline_export_mesh_flags_to_geojson(self):
        """Export mesh cell polygons with watershed_boundary, lake, and stream flags to GeoJSON."""
        if not getattr(self, "aCell", None):
            return

        sFilename_geojson = os.path.join(self.sWorkspace_output, "mesh_flags.geojson")
        if os.path.exists(sFilename_geojson):
            os.remove(sFilename_geojson)

        pDriver = ogr.GetDriverByName("GeoJSON")
        pDataSource = pDriver.CreateDataSource(sFilename_geojson)
        pSrs = osr.SpatialReference()
        pSrs.ImportFromEPSG(4326)
        pLayer = pDataSource.CreateLayer("mesh_flags", srs=pSrs, geom_type=ogr.wkbPolygon)

        for field_name in (
            "cellid",
            "watershed_boundary",
            "stream_burned",
            "lake",
            "lake_boundary",
            "lake_id",
        ):
            pLayer.CreateField(ogr.FieldDefn(field_name, ogr.OFTInteger64))

        pLayerDefn = pLayer.GetLayerDefn()
        for pCell in self.aCell:
            pRing = ogr.Geometry(ogr.wkbLinearRing)
            for pVertex in pCell.aVertex:
                pRing.AddPoint(pVertex.dLongitude_degree, pVertex.dLatitude_degree)
            pRing.CloseRings()
            pPoly = ogr.Geometry(ogr.wkbPolygon)
            pPoly.AddGeometry(pRing)

            pFeature = ogr.Feature(pLayerDefn)
            pFeature.SetGeometry(pPoly)
            pFeature.SetField("cellid", int(pCell.lCellID))
            pFeature.SetField(
                "watershed_boundary", int(getattr(pCell, "iFlag_watershed_boundary_burned", 0))
            )
            pFeature.SetField(
                "stream_burned",
                1 if int(getattr(pCell, "iStream_segment_burned", -1)) > 0 else 0,
            )
            pFeature.SetField("lake", int(getattr(pCell, "iFlag_lake", 0)))
            pFeature.SetField("lake_boundary", int(getattr(pCell, "iFlag_lake_boundary", 0)))
            pFeature.SetField("lake_id", int(getattr(pCell, "lLakeID", -1)))
            pLayer.CreateFeature(pFeature)

        pDataSource = None
        print(f"Exported mesh flags GeoJSON: {sFilename_geojson}")
        return

    def pyflowline_cleanup(self):
        self.pyflowline_clear_mesh_cache()
        return

    def pyflowline_export_mesh_info_to_json(self):
        """
        Export the mesh information to a json file
        """
        sFilename_json = self.sFilename_mesh_info
        # with open(sFilename_json, 'w', encoding='utf-8') as f:
        #    sJson = json.dumps([json.loads(ob.tojson()) for ob in self.aCell], indent = 4)
        #    f.write(sJson)
        #    f.close()

        # a more efficient way to handle large datasets
        with open(sFilename_json, "w", encoding="utf-8") as f:
            f.write("[\n")
            for i, ob in enumerate(self.aCell):
                sJson = json.dumps(json.loads(ob.tojson()), indent=4)
                if i < len(self.aCell) - 1:
                    f.write(sJson + ",\n")
                else:
                    f.write(sJson + "\n")
            f.write("]\n")

        return

    def tojson(self):
        """
        Convert the flowline case object to a json string

        Returns:
            json str: A json string
        """
        aSkip = [
            "aBasin",
            "aFlowline_simplified",
            "aFlowline_conceptual",
            "aCellID_outlet",
            "aCell",
            "pRTree_mesh",
            "pMesh_case",
            "_effective_config",
        ]

        obj = self.__dict__.copy()
        for sKey in aSkip:
            obj.pop(sKey, None)
            pass

        sJson = json.dumps(obj, sort_keys=True, indent=4, ensure_ascii=True, cls=CaseClassEncoder)
        return sJson

    def pyflowline_print(self):
        """
        Print the flowline case object
        """
        print(self.tojson())
        return

    def pyflowline_export_config(self, sFilename_output_in=None, iFlag_export_basin_in=1):
        """Export the configuration to a YAML file.

        Args:
            sFilename_output_in (str or Path, optional): Output destination.
            iFlag_export_basin_in (int, optional): Whether to also export member basins.
        """
        from pyflowline.config.config_manager import _dump_config_file

        if sFilename_output_in is not None:
            sFilename_output = str(sFilename_output_in)
            sPath_current = Path(sFilename_output).parent
        else:
            sFilename_output = os.path.join(self.sWorkspace_output, "configuration.yaml")
            sPath_current = Path(self.sWorkspace_output)

        out_path = Path(sFilename_output)

        if iFlag_export_basin_in == 1:
            sFilename_configuration = str(sPath_current / "configuration_basin.yaml")
            basin_dicts = [json.loads(ob.tojson()) for ob in self.aBasin]
            _dump_config_file(basin_dicts, Path(sFilename_configuration))
            self.sFilename_basins = sFilename_configuration

        if self.iFlag_standalone != 1 and sFilename_output_in is None:
            self.sWorkspace_output = str(sPath_current.parent.absolute())

        aSkip = [
            "aBasin",
            "aFlowline_simplified",
            "aFlowline_conceptual",
            "aCellID_outlet",
            "aCell",
            "pRTree_mesh",
            "pMesh_case",
            "config_file",
            "_effective_config",
        ]
        obj = self.__dict__.copy()
        for sKey in aSkip:
            obj.pop(sKey, None)

        clean_json_str = json.dumps(obj, cls=CaseClassEncoder)
        clean_dict = json.loads(clean_json_str)
        _dump_config_file(clean_dict, out_path)
        return

    def pyflowline_export_basin_config(self, sFilename_output_in=None):
        """Export the member basin configurations to a YAML file.

        Args:
            sFilename_output_in (str or Path, optional): Output destination path.
        """
        from pyflowline.config.config_manager import _dump_config_file

        if sFilename_output_in is not None:
            sFilename_output = str(sFilename_output_in)
        else:
            if self.iFlag_standalone == 1:
                sFilename_output = os.path.join(self.sWorkspace_output, "configuration_basin.yaml")
            else:
                sFilename_output = os.path.join(
                    str(Path(self.sWorkspace_output).parent.absolute()),
                    "configuration_basin.yaml",
                )

        out_path = Path(sFilename_output)

        basin_dicts = [json.loads(ob.tojson()) for ob in self.aBasin]
        _dump_config_file(basin_dicts, out_path)
        self.sFilename_basins = str(out_path)
        return

    def pyflowline_clear_mesh_cache(self):
        """
        Clear the mesh R-tree cache to free memory

        This method should be called when switching to different mesh files
        or when memory management is needed.
        """
        from pyflowline.algorithms.intersect.intersect_flowline_with_mesh import clear_mesh_cache

        clear_mesh_cache()
        print("Mesh R-tree cache cleared")
        return

    # Method aliases for intuitive OOP workflow
    setup = pyflowline_setup
    flowline_simplification = pyflowline_flowline_simplification
    mesh_generation = pyflowline_mesh_generation
    reconstruct_topological_relationship = pyflowline_reconstruct_topological_relationship
    export = pyflowline_export
    export_config = pyflowline_export_config
    export_basin_config = pyflowline_export_basin_config
    run = pyflowline_run
    change_model_parameter = pyflowline_change_model_parameter
    convert_flowline_to_vector = pyflowline_convert_flowline_to_vector
    convert_watershed_boundary_to_vector = pyflowline_convert_watershed_boundary_to_vector
