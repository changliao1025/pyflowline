import datetime
import importlib.util
import json
import os
import platform
import shutil
import stat
import sys
from json import JSONEncoder
from pathlib import Path
from shutil import copy2

import numpy as np
from osgeo import gdal, ogr, osr
from pyearth.gis.gdal.gdal_check_file_type import gdal_check_file_type
from pyearth.gis.gdal.read.raster.gdal_get_raster_spatial_reference import (
    gdal_get_raster_spatial_reference_wkt,
)
from pyearth.gis.gdal.read.raster.gdal_read_raster_file import gdal_read_raster_file
from pyearth.gis.gdal.read.vector.gdal_get_vector_boundary import gdal_get_vector_boundary
from pyearth.gis.gdal.read.vector.gdal_get_vector_spatial_reference import (
    gdal_get_vector_spatial_reference_wkt,
)
from pyearth.gis.spatialref.convert_between_degree_and_meter import meter_to_degree
from pyearth.gis.spatialref.reproject_coordinates import reproject_coordinates
from pyearth.toolbox.conversion.convert_vector_format import convert_vector_format
from pyearthmesh.classes.dggrid import pydggrid
from pyearthmesh.classes.hexagon import pyhexagon
from pyearthmesh.classes.latlon import pylatlon
from pyearthmesh.classes.mpas import pympas
from pyearthmesh.classes.square import pysquare
from pyearthmesh.classes.tin import pytin
from pyearthmesh.meshes.structured.dggs.dggrid.create_dggrid_mesh import (
    dggrid_find_resolution_by_index,
)
from pyearthriver.classes.edge import pyedge
from pyearthriver.classes.flowline import pyflowline
from pyearthriver.classes.vertex import pyvertex
from rtree.index import Index as RTreeindex

from pyflowline.algorithms.intersect.intersect_flowline_with_mesh import get_mesh_cache
from pyflowline.classes._hpc import _pyflowline_create_hpc_job
from pyflowline.classes.basin import pybasin
from pyflowline.classes.timer import pytimer
from pyflowline.formats.convert_boundary_to_vector import convert_boundary_to_vector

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
        if isinstance(obj, pyhexagon):
            return obj.lCellID
        if isinstance(obj, pysquare):
            return obj.lCellID
        if isinstance(obj, pylatlon):
            return obj.lCellID
        if isinstance(obj, pympas):
            return obj.lCellID
        if isinstance(obj, pydggrid):
            return obj.lCellID
        if isinstance(obj, pytin):
            return obj.lCellID
        if isinstance(obj, pybasin):
            return obj.lBasinID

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
        # Initialize all instance attributes with default values
        self.iCase_index = 0
        self.sMesh_type = 1
        self.iFlag_standalone = 1
        self.iFlag_flowline = 1
        self.iFlag_global = 0
        self.iFlag_antarctic = 0
        self.iFlag_arctic = 0
        self.iFlag_multiple_outlet = 0
        self.iFlag_mesh_boundary = 0
        self.iFlag_land_ocean_mask = 0
        self.iFlag_run_jigsaw = 0
        self.iFlag_user_provided_binary = 0
        # self.iFlag_use_shapefile_extent = 1
        self.iFlag_force_watershed_boundary = 0
        self.iFlag_endorheic_lake = 0
        self.sFilename_lake_boundary_vector = ""
        self.iFlag_use_mesh_dem = 0
        self.iFlag_save_mesh = 0
        self.iFlag_simplification = 1  # user can turn on/off
        self.iFlag_create_mesh = 1
        self.iFlag_intersect = 1
        self.iFlag_rotation = 0
        self.iFlag_break_by_distance = 0  # if the distance between two vertice are far,
        self.iFlag_analysis = 0
        self.iFlag_evaluation = 0  # run evaluation or not
        self.iFlag_fill_hole = 0  # fill holes in the mesh
        self.iResolution_index = 10
        self.iFlag_run_dggrid = 0
        self.nOutlet = 1  # by default , there should ne only one ouelet
        self.dResolution_degree = 0.0
        self.dResolution_meter = 0.0
        self.dThreshold_small_river = 0.0
        self.dThreshold_break_by_distance = 5000.0
        self.dLongitude_left = -180
        self.dLongitude_right = 180
        self.dLatitude_bot = -90
        self.dLatitude_top = 90
        self.dLongitude_mean = 0.0  # the average location of the domain
        self.dLatitude_mean = 0.0
        self.dX_lowerleft = 0.0  # these coordinate only used for projection based meshes, and should be set during the parameter check function
        self.dY_lowerleft = 0.0
        self.dX_upperleft = 0.0
        self.dY_upperleft = 0.0
        self.dX_lowerright = 0.0
        self.dY_lowerright = 0.0
        self.dElevation_mean = -9999.0
        self.sFilename_model_configuration = ""
        self.sFilename_watershed_boundary = ""
        self.sFilename_watershed_boundary_geojson = ""
        self.sFilename_mesh_boundary = ""
        self.sFilename_mesh_boundary_geojson = ""
        self.sFilename_coastline_boundary = ""
        self.sFilename_coastline_boundary_geojson = ""
        self.sWorkspace_input = ""
        self.sWorkspace_output = ""
        self.sWorkspace_jigsaw = ""
        self.sWorkspace_dggrid = ""
        # self.sWorkspace_output_case = ''
        self.sRegion = ""
        self.sModel = ""
        self.sMesh_type = "hexagon"
        self.sDggrid_type = "ISEA3H"
        self.sCase = ""
        self.sDate = ""
        self.sFilename_dggrid = ""
        self.sFilename_spatial_reference = ""
        self.sFilename_dem = ""
        # target mesh desired projection, can be any projection for local simulation
        self.pProjection_reference = ""
        # pyflowline internal projection, always wgs84, all data will be re-projected to this projection
        self.pProjection_model = ""
        self.sFilename_mesh = ""
        self.sFilename_mesh_info = ""
        self.sFilename_mpas_mesh_netcdf = ""
        self.sFilename_jigsaw_mesh_netcdf = ""
        self.sFilename_mesh_kml = ""
        self.sFilename_mesh_parquet = ""
        self.sFilename_basins = ""
        self.sFilename_jigsaw_configuration = ""
        self.sFilename_dggrid_configuration = ""
        self.aConfig_jigsaw = None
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

        if "iFlag_global" in aConfig_in:
            self.iFlag_global = int(aConfig_in["iFlag_global"])

        if "iFlag_analysis" in aConfig_in:
            self.iFlag_analysis = int(aConfig_in["iFlag_analysis"])

        if "iFlag_evaluation" in aConfig_in:
            self.iFlag_evaluation = int(aConfig_in["iFlag_evaluation"])

        if "iFlag_antarctic" in aConfig_in:
            self.iFlag_antarctic = int(aConfig_in["iFlag_antarctic"])

        if "iFlag_arctic" in aConfig_in:
            self.iFlag_arctic = int(aConfig_in["iFlag_arctic"])

        if "iFlag_mesh_boundary" in aConfig_in:
            self.iFlag_mesh_boundary = int(aConfig_in["iFlag_mesh_boundary"])
        else:
            self.iFlag_mesh_boundary = 0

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
            # if simplification is desired, then we must activate flowline flag
            # it can be turn off only when a previous simplification was done and you dont want to redo it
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

        if "iFlag_save_mesh" in aConfig_in:
            self.iFlag_save_mesh = int(aConfig_in["iFlag_save_mesh"])

        if "iFlag_run_jigsaw" in aConfig_in:
            self.iFlag_run_jigsaw = int(aConfig_in["iFlag_run_jigsaw"])

        self.iFlag_process_coastline = int(bool(aConfig_in.get("iFlag_process_coastline", 1)))
        self.aConfig_preprocessing = dict(aConfig_in.get("aConfig_preprocessing") or {})

        if "iFlag_use_mesh_dem" in aConfig_in:
            self.iFlag_use_mesh_dem = int(aConfig_in["iFlag_use_mesh_dem"])

        # if 'iFlag_use_shapefile_extent' in aConfig_in:
        #    self.iFlag_use_shapefile_extent = int(aConfig_in['iFlag_use_shapefile_extent'])

        if "iFlag_user_provided_binary" in aConfig_in:
            self.iFlag_user_provided_binary = int(aConfig_in["iFlag_user_provided_binary"])
        else:
            self.iFlag_user_provided_binary = 0

        if "iFlag_rotation" in aConfig_in:
            self.iFlag_rotation = int(aConfig_in["iFlag_rotation"])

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

        if "iFlag_enforce_min_edge_length" in aConfig_in:
            self.iFlag_enforce_min_edge_length = int(aConfig_in["iFlag_enforce_min_edge_length"])
        else:
            self.iFlag_enforce_min_edge_length = 0

        if "iFlag_run_dggrid" in aConfig_in:
            self.iFlag_run_dggrid = int(aConfig_in["iFlag_run_dggrid"])
        else:
            self.iFlag_run_dggrid = 0

        if "iFlag_fill_hole" in aConfig_in:
            self.iFlag_fill_hole = int(aConfig_in["iFlag_fill_hole"])
        else:
            self.iFlag_fill_hole = 0

        if "iResolution_index" in aConfig_in:
            self.iResolution_index = int(aConfig_in["iResolution_index"])
        else:
            self.iResolution_index = 10

        if "sDggrid_type" in aConfig_in:
            self.sDggrid_type = aConfig_in["sDggrid_type"]
        else:
            self.sDggrid_type = "ISEA3H"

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

        if "dResolution_degree" in aConfig_in:
            self.dResolution_degree = float(aConfig_in["dResolution_degree"])

        if "dResolution_meter" in aConfig_in:
            self.dResolution_meter = float(aConfig_in["dResolution_meter"])

        if "dThreshold_break_by_distance" in aConfig_in:
            self.dThreshold_break_by_distance = float(aConfig_in["dThreshold_break_by_distance"])

        if "dThreshold_min_edge_length" in aConfig_in:
            self.dThreshold_min_edge_length = float(aConfig_in["dThreshold_min_edge_length"])

        if "dLongitude_left" in aConfig_in:
            self.dLongitude_left = float(aConfig_in["dLongitude_left"])

        if "dLongitude_right" in aConfig_in:
            self.dLongitude_right = float(aConfig_in["dLongitude_right"])

        if "dLatitude_bot" in aConfig_in:
            self.dLatitude_bot = float(aConfig_in["dLatitude_bot"])

        if "dLatitude_top" in aConfig_in:
            self.dLatitude_top = float(aConfig_in["dLatitude_top"])

        if "sFilename_model_configuration" in aConfig_in:
            self.sFilename_model_configuration = aConfig_in["sFilename_model_configuration"]

        if "sFilename_mesh_boundary" in aConfig_in:
            self.sFilename_mesh_boundary = aConfig_in["sFilename_mesh_boundary"]

        if (
            "sFilename_lake_boundary_vector" in aConfig_in
            and aConfig_in["sFilename_lake_boundary_vector"]
        ):
            self.sFilename_lake_boundary_vector = aConfig_in["sFilename_lake_boundary_vector"]

        if "sFilename_coastline_boundary" in aConfig_in:
            self.sFilename_coastline_boundary = aConfig_in["sFilename_coastline_boundary"]

        if (
            "iFlag_land_ocean_mask" in aConfig_in
            and aConfig_in["iFlag_land_ocean_mask"] is not None
        ):
            self.iFlag_land_ocean_mask = int(bool(aConfig_in["iFlag_land_ocean_mask"]))
        elif self.sFilename_coastline_boundary and os.path.isfile(
            self.sFilename_coastline_boundary
        ):
            self.iFlag_land_ocean_mask = 1
        else:
            self.iFlag_land_ocean_mask = 0

        if "sFilename_spatial_reference" in aConfig_in:
            self.sFilename_spatial_reference = aConfig_in["sFilename_spatial_reference"]

        if "sFilename_dem" in aConfig_in:
            self.sFilename_dem = aConfig_in["sFilename_dem"]

        if "sFilename_mpas_mesh_netcdf" in aConfig_in and aConfig_in["sFilename_mpas_mesh_netcdf"]:
            self.sFilename_mpas_mesh_netcdf = aConfig_in["sFilename_mpas_mesh_netcdf"]
        elif "sFilename_mesh_netcdf" in aConfig_in and aConfig_in["sFilename_mesh_netcdf"]:
            self.sFilename_mpas_mesh_netcdf = aConfig_in["sFilename_mesh_netcdf"]

        if "sFilename_jigsaw_mesh_netcdf" in aConfig_in:
            self.sFilename_jigsaw_mesh_netcdf = aConfig_in["sFilename_jigsaw_mesh_netcdf"]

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

        sMesh_type = self.sMesh_type
        if sMesh_type == "hexagon":  # hexagon
            self.iMesh_type = 1
        else:
            if sMesh_type == "square":  # square
                self.iMesh_type = 2
            else:
                if sMesh_type == "latlon":  # latlon
                    self.iMesh_type = 3
                else:
                    if sMesh_type == "mpas":  # mpas
                        self.iMesh_type = 4
                    else:
                        if sMesh_type == "dggrid":
                            self.iMesh_type = 5
                            self.iFlag_run_dggrid = 1
                        else:
                            if sMesh_type == "tin":
                                self.iMesh_type = 6
                            else:
                                print("Unsupported mesh type?")

        if self.sMesh_type == "dggrid":
            self.dResolution_meter = dggrid_find_resolution_by_index(
                self.sDggrid_type, self.iResolution_index
            )

        if self.iFlag_run_dggrid == 1:
            if "sFilename_dggrid" in aConfig_in:
                self.sFilename_dggrid = aConfig_in["sFilename_dggrid"]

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
                        dummy_basin.setdefault(
                            "iFlag_enforce_min_edge_length",
                            self.iFlag_enforce_min_edge_length,
                        )
                        dummy_basin.setdefault(
                            "dThreshold_min_edge_length",
                            self.dThreshold_min_edge_length,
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
                        dummy_basin.setdefault(
                            "iFlag_enforce_min_edge_length",
                            self.iFlag_enforce_min_edge_length,
                        )
                        dummy_basin.setdefault(
                            "dThreshold_min_edge_length",
                            self.dThreshold_min_edge_length,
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

        if self.iFlag_run_jigsaw == 1:
            if aConfig_in.get("sFilename_jigsaw_configuration"):
                self.sFilename_jigsaw_configuration = aConfig_in["sFilename_jigsaw_configuration"]
                from pyflowline.config.config_manager import (
                    JigsawConfigManager,
                    _resolve_config_path,
                )

                jigsaw_candidate = self.sFilename_jigsaw_configuration
                if (
                    not Path(jigsaw_candidate).is_file()
                    and hasattr(self, "sFilename_model_configuration")
                    and self.sFilename_model_configuration
                ):
                    rel_candidate = (
                        Path(self.sFilename_model_configuration).parent / jigsaw_candidate
                    )
                    if (
                        rel_candidate.is_file()
                        or rel_candidate.with_suffix(".yaml").is_file()
                        or rel_candidate.with_suffix(".yml").is_file()
                    ):
                        jigsaw_candidate = str(rel_candidate)
                try:
                    resolved_jigsaw = _resolve_config_path(
                        jigsaw_candidate,
                        candidates=("jigsaw.yaml", "jigsaw.yml"),
                    )
                    if resolved_jigsaw.is_file():
                        self.aConfig_jigsaw = JigsawConfigManager.load_config(resolved_jigsaw)
                except Exception:
                    if os.path.isfile(self.sFilename_jigsaw_configuration):
                        self.aConfig_jigsaw = JigsawConfigManager.load_config(
                            self.sFilename_jigsaw_configuration
                        )
            if self.aConfig_jigsaw is None:
                if "aConfig_jigsaw" in aConfig_in and isinstance(
                    aConfig_in["aConfig_jigsaw"], dict
                ):
                    self.aConfig_jigsaw = aConfig_in["aConfig_jigsaw"]
                elif "jigsaw" in aConfig_in and isinstance(aConfig_in["jigsaw"], dict):
                    self.aConfig_jigsaw = aConfig_in["jigsaw"]
                else:
                    try:
                        from pyflowline.config.config_manager import JigsawConfigManager

                        self.aConfig_jigsaw = JigsawConfigManager.get_default_config()
                    except Exception:
                        self.aConfig_jigsaw = {}

            if isinstance(self.aConfig_jigsaw, dict):
                _jigsaw_path_keys = (
                    "sFilename_river_network_vector",
                    "sFilename_river_network_raster",
                    "sFilename_watershed_boundary_vector",
                    "sFilename_watershed_boundary_raster",
                    "sFilename_coastline_vector",
                    "sFilename_coastline_raster",
                    "sFilename_lake_boundary_vector",
                    "sFilename_lake_boundary_raster",
                    "sFilename_dam_vector",
                    "sFilename_dam_raster",
                    "sFilename_city_vector",
                    "sFilename_city_raster",
                )
                for _k in _jigsaw_path_keys:
                    if not self.aConfig_jigsaw.get(_k) and aConfig_in.get(_k):
                        self.aConfig_jigsaw[_k] = aConfig_in[_k]

        # converted geojson files
        self.sFilename_watershed_boundary_geojson = os.path.join(
            str(Path(self.sWorkspace_output)), "watershed_boundary.geojson"
        )
        self.sFilename_mesh_boundary_geojson = os.path.join(
            str(Path(self.sWorkspace_output)), "mesh_boundary.geojson"
        )
        self.sFilename_coastline_boundary_geojson = os.path.join(
            str(Path(self.sWorkspace_output)), "coastline_boundary.geojson"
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
        return

    def pyflowline_set_boundary_based_on_dem(self, sFilename_dem):
        if os.path.isfile(sFilename_dem):
            dummy = gdal_read_raster_file(sFilename_dem, metadata_only=True)
            dPixelWidth = dummy["pixelWidth"]
            pPixelHeight = dummy["pixelHeight"]
            dOriginX = dummy["originX"]
            dOriginY = dummy["originY"]
            nrow = dummy["nrow"]
            ncolumn = dummy["ncolumn"]
            pProjection_dem = dummy["projection"]
            dX_lowerleft = dOriginX
            dY_lowerleft = dOriginY + nrow * pPixelHeight
            dLongitude_left0, dLatitude_bot0 = reproject_coordinates(
                dX_lowerleft, dY_lowerleft, pProjection_dem, self.pProjection_model
            )
            dX_upperright = dOriginX + ncolumn * dPixelWidth
            dY_upperright = dOriginY
            dLongitude_right0, dLatitude_top0 = reproject_coordinates(
                dX_upperright, dY_upperright, pProjection_dem, self.pProjection_model
            )
            dX_lowerright = dOriginX + ncolumn * dPixelWidth
            dY_lowerright = dOriginY + nrow * pPixelHeight
            dLongitude_right1, dLatitude_bot1 = reproject_coordinates(
                dX_lowerright, dY_lowerright, pProjection_dem, self.pProjection_model
            )
            dX_upperleft = dOriginX
            dY_upperleft = dOriginY
            dLongitude_left1, dLatitude_top1 = reproject_coordinates(
                dX_upperleft, dY_upperleft, pProjection_dem, self.pProjection_model
            )
            self.dLatitude_top = np.max([dLatitude_top0, dLatitude_top1])
            self.dLatitude_bot = np.min([dLatitude_bot0, dLatitude_bot1])
            self.dLongitude_left = np.min([dLongitude_left0, dLongitude_left1])
            self.dLongitude_right = np.max([dLongitude_right0, dLongitude_right1])
            self.dLongitude_mean = 0.5 * (self.dLongitude_left + self.dLongitude_right)
            self.dLatitude_mean = 0.5 * (self.dLatitude_bot + self.dLatitude_top)
            self.dX_lowerleft = dX_lowerleft
            self.dY_lowerleft = dY_lowerleft
            self.dX_upperleft = dX_upperleft
            self.dY_upperleft = dY_upperleft
            self.dX_lowerright = dX_lowerright
            self.dY_lowerright = dY_lowerright
            if self.dResolution_meter is not None:  # convert user provide meter to degree
                self.dResolution_degree = meter_to_degree(
                    self.dResolution_meter, self.dLatitude_mean
                )
        else:
            print("The DEM file does not exist!")

        return

    def pyflowline_setup(self):
        """
        Set up the flowlinecase
        """
        self.pyflowline_check_parameters()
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

        if self.iFlag_process_coastline == 1 and getattr(self, "iFlag_land_ocean_mask", 0) == 1:
            self.preprocess_mesh()

        if self.iFlag_mesh_boundary == 1:
            self.pyflowline_convert_mesh_boundary_to_vector()
            pass
        else:
            if self.iFlag_land_ocean_mask == 1:
                sFilename_raw = self.sFilename_coastline_boundary
                sFilename_out = self.sFilename_coastline_boundary_geojson
                if sFilename_raw and os.path.abspath(sFilename_raw) != os.path.abspath(
                    sFilename_out
                ):
                    if os.path.isfile(sFilename_raw):
                        convert_boundary_to_vector(sFilename_raw, sFilename_out)
                    else:
                        print("The land ocean mask coastal boundary file does not exist!")

        if self.iFlag_run_jigsaw == 1:
            # create dggrid output folder
            if self.iFlag_standalone == 1:
                sWorkspace_output = os.path.join(self.sWorkspace_output, "jigsaw")
            else:
                sWorkspace_output = os.path.join(self.sWorkspace_output, "..", "jigsaw")
                sWorkspace_output = os.path.abspath(sWorkspace_output)

            # check if the folder exists
            # if os.path.exists(sWorkspace_output):
            #    #delete the folder
            #    shutil.rmtree(sWorkspace_output)

            Path(sWorkspace_output).mkdir(parents=True, exist_ok=True)
            self.sWorkspace_jigsaw = sWorkspace_output
            # then copy the binary file to the folder
            # copy execulate
            if (
                self.iFlag_user_provided_binary == 1
                and hasattr(self, "sFilename_jigsaw_bin")
                and self.sFilename_jigsaw_bin
                and os.path.isfile(self.sFilename_jigsaw_bin)
            ):
                sFilename_new = os.path.join(sWorkspace_output, "jigsaw")
                copy2(self.sFilename_jigsaw_bin, sFilename_new)
                os.chmod(sFilename_new, stat.S_IREAD | stat.S_IWRITE | stat.S_IXUSR)
                os.environ["PATH"] = sWorkspace_output + os.pathsep + os.environ["PATH"]
            else:
                if system == "Windows":
                    print("Windows system is not supported for jigsaw mesh generation!")
                    exit()
                else:
                    sFilename_executable = "jigsaw"
                # search for system wide binary in the system path
                iFlag_found_binary = 0
                search_paths = list(os.environ["PATH"].split(os.pathsep))
                sys_bin = os.path.join(sys.prefix, "bin")
                if sys_bin not in search_paths:
                    search_paths.append(sys_bin)
                for folder in search_paths:
                    sFilename_jigsaw_bin = os.path.join(folder, sFilename_executable)
                    if os.path.isfile(sFilename_jigsaw_bin):
                        print("Found binary at:", sFilename_jigsaw_bin)
                        iFlag_found_binary = 1
                        break
                else:
                    print("Binary not found in system path.")
                if iFlag_found_binary == 1:
                    sFilename_new = os.path.join(sWorkspace_output, "jigsaw")
                    copy2(sFilename_jigsaw_bin, sFilename_new)
                    os.chmod(sFilename_new, stat.S_IREAD | stat.S_IWRITE | stat.S_IXUSR)
                    os.environ["PATH"] = sWorkspace_output + os.pathsep + os.environ.get("PATH", "")
                else:
                    print("Binary not found.")
                    return
            pass
        if self.iFlag_run_dggrid == 1:
            # create dggrid output folder
            if self.iFlag_standalone == 1:
                sWorkspace_output = os.path.join(self.sWorkspace_output, "dggrid")
            else:
                sWorkspace_output = os.path.join(self.sWorkspace_output, "..", "dggrid")
                sWorkspace_output = os.path.abspath(sWorkspace_output)

            if os.path.exists(sWorkspace_output):
                # delete the folder
                shutil.rmtree(sWorkspace_output)

            Path(sWorkspace_output).mkdir(parents=True, exist_ok=True)
            self.sWorkspace_dggrid = sWorkspace_output
            # then copy the binary file to the folder
            # copy execulate
            if self.iFlag_user_provided_binary == 1:
                sFilename_new = os.path.join(sWorkspace_output, "dggrid")
                copy2(self.sFilename_dggrid, sFilename_new)
                os.chmod(sFilename_new, stat.S_IREAD | stat.S_IWRITE | stat.S_IXUSR)
                pass
            else:
                if system == "Windows":
                    sFilename_executable = "dggrid.exe"
                else:
                    sFilename_executable = "dggrid"
                # search for system wide binary in the system path
                iFlag_found_binary = 0
                for folder in os.environ["PATH"].split(os.pathsep):
                    sFilename_dggrid_bin = os.path.join(folder, sFilename_executable)
                    if os.path.isfile(sFilename_dggrid_bin):
                        print("Found binary at:", sFilename_dggrid_bin)
                        iFlag_found_binary = 1
                        break
                else:
                    print("Binary not found in system path.")
                if iFlag_found_binary == 1:
                    sFilename_new = os.path.join(sWorkspace_output, "dggrid")
                    copy2(sFilename_dggrid_bin, sFilename_new)
                    os.chmod(sFilename_new, stat.S_IREAD | stat.S_IWRITE | stat.S_IXUSR)
                else:
                    print("Binary not found in system path.")
                    return

        return

    def pyflowline_check_parameters(self):
        # this function check the user input
        pSpatial_reference_model = osr.SpatialReference()
        pSpatial_reference_model.ImportFromEPSG(4326)
        self.pProjection_model = pSpatial_reference_model.ExportToWkt()
        sMesh_type = self.sMesh_type
        if self.iFlag_global == 1:  # a global mesh does not require boundary
            # other requirements maybe needed
            pass
        else:
            if self.iFlag_antarctic == 1 and self.iFlag_arctic == 1:
                print("Both antarctic and arctic flags are on, please check the parameters!")

            if self.iFlag_mesh_boundary == 1:
                if not os.path.isfile(self.sFilename_mesh_boundary):
                    print(
                        "The mesh boundary file does not exist, you should update this parameter before running the model!"
                    )
                else:
                    if self.iFlag_land_ocean_mask == 1:
                        if not os.path.isfile(self.sFilename_coastline_boundary):
                            print("The land ocean mask coastal boundary file does not exist!")
                            # self.sFilename_coastline_boundary = self.sFilename_mesh_boundary

            if sMesh_type == "hexagon":  # hexagon #need spatial reference
                # check boundary
                if self.iFlag_mesh_boundary == 1:
                    # still need spatial reference, no
                    if os.path.isfile(self.sFilename_spatial_reference):
                        # check vector or raster
                        if gdal_check_file_type(self.sFilename_spatial_reference) == "raster":
                            self.pProjection_reference = gdal_get_raster_spatial_reference_wkt(
                                self.sFilename_spatial_reference
                            )
                        else:
                            if gdal_check_file_type(self.sFilename_spatial_reference) == "vector":
                                self.pProjection_reference = gdal_get_vector_spatial_reference_wkt(
                                    self.sFilename_spatial_reference
                                )
                    else:
                        if os.path.isfile(self.sFilename_dem):
                            self.pProjection_reference = gdal_get_raster_spatial_reference_wkt(
                                self.sFilename_dem
                            )
                        else:
                            # use utm in this case, will depeends on longitude
                            pass
                else:
                    # check DEM or spatial reference file
                    if os.path.isfile(self.sFilename_dem):
                        # get extent
                        self.pyflowline_set_boundary_based_on_dem(self.sFilename_dem)

                    else:
                        # use user provided extent
                        # get the spatial reference file
                        if os.path.isfile(self.sFilename_spatial_reference):
                            # check vector or raster
                            if gdal_check_file_type(self.sFilename_spatial_reference) == "raster":
                                self.pProjection_reference = gdal_get_raster_spatial_reference_wkt(
                                    self.sFilename_spatial_reference
                                )
                            else:
                                if (
                                    gdal_check_file_type(self.sFilename_spatial_reference)
                                    == "vector"
                                ):
                                    self.pProjection_reference = (
                                        gdal_get_vector_spatial_reference_wkt(
                                            self.sFilename_spatial_reference
                                        )
                                    )
                        else:
                            print(
                                "No spatial reference information can be defined because there is no DEM or spatial reference file!"
                            )

            else:
                if sMesh_type == "square":  # square #need spatial reference
                    if self.iFlag_mesh_boundary == 1:
                        # still need spatial reference, no
                        if os.path.isfile(self.sFilename_spatial_reference):
                            # check vector or raster
                            if gdal_check_file_type(self.sFilename_spatial_reference) == "raster":
                                self.pProjection_reference = gdal_get_raster_spatial_reference_wkt(
                                    self.sFilename_spatial_reference
                                )
                            else:
                                if (
                                    gdal_check_file_type(self.sFilename_spatial_reference)
                                    == "vector"
                                ):
                                    self.pProjection_reference = (
                                        gdal_get_vector_spatial_reference_wkt(
                                            self.sFilename_spatial_reference
                                        )
                                    )
                        else:
                            if os.path.isfile(self.sFilename_dem):
                                self.pProjection_reference = gdal_get_raster_spatial_reference_wkt(
                                    self.sFilename_dem
                                )
                            else:
                                # use utm in this case, will depeends on longitude
                                pass
                    else:
                        # check DEM or spatial reference file
                        if os.path.isfile(self.sFilename_dem):
                            # get extent
                            self.pyflowline_set_boundary_based_on_dem(self.sFilename_dem)

                        else:
                            # use user provided extent
                            # get the spatial reference file
                            if os.path.isfile(self.sFilename_spatial_reference):
                                # check vector or raster
                                if (
                                    gdal_check_file_type(self.sFilename_spatial_reference)
                                    == "raster"
                                ):
                                    self.pProjection_reference = (
                                        gdal_get_raster_spatial_reference_wkt(
                                            self.sFilename_spatial_reference
                                        )
                                    )
                                else:
                                    if (
                                        gdal_check_file_type(self.sFilename_spatial_reference)
                                        == "vector"
                                    ):
                                        self.pProjection_reference = (
                                            gdal_get_vector_spatial_reference_wkt(
                                                self.sFilename_spatial_reference
                                            )
                                        )
                            else:
                                print(
                                    "No spatial reference information can be defined because there is no DEM or spatial reference file!"
                                )

                else:
                    if sMesh_type == "latlon":  # latlon #do not need spatial reference
                        if self.iFlag_mesh_boundary == 1:
                            pass
                        else:
                            if os.path.isfile(self.sFilename_dem):
                                self.pyflowline_set_boundary_based_on_dem(self.sFilename_dem)
                            else:
                                # use user provided extent
                                pass
                    else:
                        if sMesh_type == "mpas":  # mpas #do not need spatial reference
                            if self.iFlag_run_jigsaw == 1:
                                # if the mesh is generated by jigsaw, then we do not need to check the mesh file
                                # but do we need the boundary file? yes
                                pass
                            else:
                                if not os.path.isfile(self.sFilename_mpas_mesh_netcdf):
                                    print("The MPAS mesh file does not exist!")

                            if self.iFlag_mesh_boundary == 1:
                                pass
                            else:
                                if os.path.isfile(self.sFilename_dem):
                                    self.pyflowline_set_boundary_based_on_dem(self.sFilename_dem)

                        else:
                            if sMesh_type == "dggrid":  # do not need spatial reference
                                self.dResolution_meter = dggrid_find_resolution_by_index(
                                    self.sDggrid_type, self.iResolution_index
                                )
                                if self.iFlag_user_provided_binary == 1:
                                    if not os.path.isfile(self.sFilename_dggrid):
                                        print(
                                            "The dggrid binary file does not exist, you need to update this parameter before running the model!"
                                        )
                                    pass
                                if self.iFlag_mesh_boundary == 1:
                                    pass
                                else:
                                    if os.path.isfile(self.sFilename_dem):
                                        self.pyflowline_set_boundary_based_on_dem(
                                            self.sFilename_dem
                                        )
                            else:
                                if sMesh_type == "tin":  # need spatial reference
                                    if self.iFlag_mesh_boundary == 1:
                                        pass
                                    else:
                                        if os.path.isfile(self.sFilename_dem):
                                            self.pyflowline_set_boundary_based_on_dem(
                                                self.sFilename_dem
                                            )
                                        pass
                                else:
                                    print("Unsupported mesh type?")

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
        # convert watershed boundary to vector
        # this boundary is currently only used for mesh generation purpose
        # in the future, there may be a list of boundary file for mesh generation
        # we can either provide a merged boundary file or a list of boundary files

        iFlag_future = 1
        if iFlag_future == 1:
            if self.iFlag_force_watershed_boundary == 1:
                for pBasin in self.aBasin:
                    pBasin.basin_convert_watershed_boundary_to_vector()
                    pass
            pass
        else:
            # single watershed boundary
            sFilename_raw = self.sFilename_watershed_boundary
            sFilename_out = self.sFilename_watershed_boundary_geojson
            convert_boundary_to_vector(sFilename_raw, sFilename_out)
            pass

        return

    def pyflowline_convert_mesh_boundary_to_vector(self):
        sFilename_raw = self.sFilename_mesh_boundary
        sFilename_out = self.sFilename_mesh_boundary_geojson
        # check whether the file exists
        if os.path.isfile(sFilename_raw):
            convert_boundary_to_vector(sFilename_raw, sFilename_out, iFlag_largest_polygon_in=1)
        else:
            print("The mesh boundary file does not exist!")
            return

        # get mean location
        pBoundary_wkt, aExtent = gdal_get_vector_boundary(self.sFilename_mesh_boundary_geojson)
        self.dLongitude_mean = 0.5 * (aExtent[0] + aExtent[2])
        self.dLatitude_mean = 0.5 * (aExtent[1] + aExtent[3])

        # now do the coastal boundary
        if self.iFlag_land_ocean_mask == 1:
            sFilename_raw = self.sFilename_coastline_boundary
            sFilename_out = self.sFilename_coastline_boundary_geojson
            if sFilename_raw and os.path.abspath(sFilename_raw) == os.path.abspath(sFilename_out):
                return
            if os.path.isfile(sFilename_raw):
                convert_boundary_to_vector(sFilename_raw, sFilename_out)
            else:
                print("The coastal boundary file does not exist!")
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

            if (
                self.iFlag_run_jigsaw == 1
                and isinstance(getattr(self, "aConfig_jigsaw", None), dict)
                and self.aConfig_jigsaw.get("iFlag_geom_river_network")
                and getattr(self, "aBasin", None)
            ):
                sFilename_simplified = self.aBasin[0].sFilename_flowline_simplified
                if sFilename_simplified and os.path.isfile(sFilename_simplified):
                    print(
                        "Updating JIGSAW river network to simplified flowline:",
                        sFilename_simplified,
                    )
                    self.aConfig_jigsaw["sFilename_river_network_vector"] = sFilename_simplified

        return aFlowline_out

    def preprocess_mesh(self):
        """Preprocess coastline/land-ocean mask and reconcile with basin river flowlines."""
        from pyearthmesh.utility.coastline.preprocess import (
            preprocess_coastline_and_land_ocean_mask,
        )

        prep = dict(getattr(self, "aConfig_preprocessing", None) or {})
        river_vectors = []
        for candidate in (prep.get("river_network_vector"),):
            if isinstance(candidate, (list, tuple)):
                river_vectors.extend(str(p) for p in candidate if p)
            elif candidate:
                river_vectors.append(str(candidate))

        for basin in getattr(self, "aBasin", None) or []:
            for attr in ("sFilename_flowline_filter", "sFilename_flowline_raw"):
                val = getattr(basin, attr, None)
                if val and os.path.exists(val) and val not in river_vectors:
                    river_vectors.append(val)
                    break

        jigsaw_cfg = getattr(self, "aConfig_jigsaw", None)
        ocean_km = prep.get("ocean_km")
        if ocean_km is None and isinstance(jigsaw_cfg, dict):
            ocean_km = jigsaw_cfg.get("dResolution_ocean", 100.0)
        land_km = prep.get("land_km")
        if land_km is None and isinstance(jigsaw_cfg, dict):
            land_km = jigsaw_cfg.get("dResolution_land", 50.0)
        coastline_km = prep.get("coastline_km")
        if coastline_km is None and isinstance(jigsaw_cfg, dict):
            coastline_km = jigsaw_cfg.get("dResolution_coastline")

        result = preprocess_coastline_and_land_ocean_mask(
            output_workspace=self.sWorkspace_output,
            ocean_km=float(ocean_km if ocean_km is not None else 100.0),
            land_km=float(land_km if land_km is not None else 50.0),
            coastline_km=float(coastline_km) if coastline_km is not None else None,
            island_area_multiplier=float(prep.get("island_area_multiplier", 10.0)),
            naturalearth_resolution=str(prep.get("naturalearth_resolution", "110m")),
            land_vector_in=(prep.get("naturalearth_land") or prep.get("land_vector") or None),
            river_network_vector=river_vectors or None,
            region_geometry=prep.get("region_geometry") or None,
            remove_internal_rings=bool(prep.get("remove_internal_rings", True)),
            antarctic=bool(prep.get("antarctic", False)),
            simplify_coastline=bool(prep.get("simplify_coastline", False)),
            coastline_tolerance=float(prep.get("coastline_tolerance", 0.001)),
            reconcile_rivers=bool(prep.get("reconcile_rivers", True)),
            rasterize=bool(prep.get("rasterize", False)),
            force=bool(prep.get("force", True)),
        )

        self.sFilename_coastline_boundary = result["coastline_vector"]
        self.sFilename_coastline_boundary_geojson = result["coastline_vector"]
        if isinstance(jigsaw_cfg, dict):
            jigsaw_cfg["sFilename_coastline_vector"] = result["coastline_vector"]
            jigsaw_cfg["iFlag_geom_coastline"] = True
            jigsaw_cfg["nrow_space"] = result["nrow_space"]
            jigsaw_cfg["ncolumn_space"] = result["ncolumn_space"]
            if result.get("coastline_raster"):
                jigsaw_cfg["sFilename_coastline_raster"] = result["coastline_raster"]
                jigsaw_cfg["iFlag_spac_coastline"] = True

        return result

    def pyflowline_mesh_generation(self, iFlag_antarctic_in=None, iFlag_arctic_in=None):
        """
        The mesh generation operation

        Returns:
            list [pycell]: A list of cell object
        """
        print("Start mesh generation.")

        if iFlag_antarctic_in is None:
            iFlag_antarctic = self.iFlag_antarctic
        else:
            iFlag_antarctic = iFlag_antarctic_in

        if iFlag_arctic_in is None:
            iFlag_arctic = self.iFlag_arctic
        else:
            iFlag_arctic = iFlag_arctic_in

        if self.iFlag_create_mesh == 1:
            from pyearthmesh.meshes.generate_mesh import generate_mesh

            self.aCell = generate_mesh(
                self,
                iFlag_antarctic_in=iFlag_antarctic,
                iFlag_arctic_in=iFlag_arctic,
            )

            if self.iFlag_run_jigsaw == 1 and self.sMesh_type == "mpas":
                sWorkspace_jigsaw = getattr(self, "sWorkspace_jigsaw", None)
                if sWorkspace_jigsaw:
                    sFilename_invert_mesh = os.path.join(sWorkspace_jigsaw, "out", "invert_mesh.nc")
                    if os.path.isfile(sFilename_invert_mesh):
                        self.sFilename_mpas_mesh_netcdf = sFilename_invert_mesh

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
                aCell_intersect_basin = pBasin.basin_reconstruct_topological_relationship(
                    iMesh_type, sFilename_mesh, mesh_cache=mesh_cache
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
                iFlag_antarctic_in=self.iFlag_antarctic,
                iFlag_arctic_in=self.iFlag_arctic,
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
            # read the watershed boundary
            aBoundary_geometry = []
            for pBasin in self.aBasin:
                if not os.path.isfile(pBasin.sFilename_watershed_boundary_geojson):
                    print("Watershed boundary geojson file does not exist!")
                    return

                # Read boundary geometries
                pDataSource = ogr.Open(pBasin.sFilename_watershed_boundary_geojson)
                pLayer = pDataSource.GetLayer(0)
                # Get spatial reference
                pSpatialRef = pLayer.GetSpatialRef()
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

        sFilename_lake = self.sFilename_lake_boundary_vector
        if not sFilename_lake and isinstance(getattr(self, "aConfig_jigsaw", None), dict):
            sFilename_lake = self.aConfig_jigsaw.get("sFilename_lake_boundary_vector") or ""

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
            "config_file",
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
    convert_mesh_boundary_to_vector = pyflowline_convert_mesh_boundary_to_vector
