import importlib.util
import json
import os
import sys
from json import JSONEncoder
from pathlib import Path

import numpy as np
from pyearthmesh.utility.conversion.convert_boundary_to_vector import convert_boundary_to_vector

# spatial query dispatcher from pyearthriver (Cython-accelerated with fallback)
from pyearthriver.algorithms.spatial import find_vertex_in_list
from pyearthriver.algorithms.topology.connectivity import find_nearest_outlet
from pyearthriver.classes.confluence import pyconfluence
from pyearthriver.classes.edge import pyedge
from pyearthriver.classes.flowline import pyflowline
from pyearthriver.classes.rivergraph import pyrivergraph
from pyearthriver.classes.vertex import pyvertex
from rtree.index import Index as RTreeindex

from pyflowline.algorithms.auxiliary.calculate_area_of_difference import (
    calculate_area_of_difference_simplified,
)
from pyflowline.algorithms.intersect.intersect_flowline_with_flowline import (
    intersect_flowline_with_flowline,
)
from pyflowline.algorithms.intersect.intersect_flowline_with_mesh import (
    intersect_flowline_with_mesh,
)
from pyflowline.algorithms.process_flowline import process_flowline
from pyflowline.algorithms.simplification.remove_returning_flowline import remove_returning_flowline
from pyflowline.classes.timer import pytimer
from pyflowline.formats.convert_flowline_to_vector import convert_flowline_to_vector
from pyflowline.formats.export_flowline import export_flowline_to_vector
from pyflowline.formats.export_vertex import export_vertex_to_vector
from pyflowline.formats.read_flowline import read_flowline_vector

# kml support for google earth visualization
iFlag_kml = importlib.util.find_spec("simplekml")
if iFlag_kml is not None:
    # from pyearth.gis.kml.convert_geojson_to_kml import convert_geojson_to_kml
    pass

# change the default recursive call limit
sys.setrecursionlimit(100000)


class BasinClassEncoder(JSONEncoder):
    """Basin class encoder

    Args:
        JSONEncoder (_type_): _description_
    """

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
        if isinstance(obj, pyconfluence):
            return obj.dAngle_upstream

        return JSONEncoder.default(self, obj)


iFlag_visual = importlib.util.find_spec("cartopy")
if iFlag_visual is not None:
    from pyflowline.classes._visual_basin import (
        _plot_polygon_variable,
        _plot_polyline_variable,
        basin_plot,
    )


class pybasin:
    """Basin class

    Args:
        (object): None

    Returns:
        None: A basin object
    """

    iFlag_visual = iFlag_visual
    if iFlag_visual is not None:
        _plot_polygon_variable = _plot_polygon_variable
        _plot_polyline_variable = _plot_polyline_variable
        basin_plot = basin_plot

    def __init__(self, aConfig_in, iFlag_create_directory_in=1):
        """
        Initialize the basin class object

        Args:
            aConfig_in (dict): Dictionary for parameters
        """

        # Initialize all instance attributes with default values
        self.lBasinID = 1
        self.sBasinID = ""
        self.lCellID_outlet = -1
        self.iFlag_debug = 0
        self.iFlag_simplification_done = 0
        self.iFlag_disconnected = 0
        self.iFlag_remove_small_river = 0
        self.iFlag_remove_low_order_river = 0

        self.iFlag_dam = 0

        self.iFlag_break_by_distance = 0
        self.iFlag_enforce_min_edge_length = 0
        self.iFlag_endorheic = 0
        self.dLongitude_outlet_degree = -9999.0
        self.dLatitude_outlet_degree = -9999.0
        self.dThreshold_small_river = 10000
        self.dAccumulation_threshold = 100000.0
        self.dBreach_threshold = 5.0
        self.dLength_flowline_filtered = 0.0
        self.dLength_flowline_simplified = 0.0
        self.dLength_flowline_conceptual = 0.0

        self.dArea_of_difference = 0.0
        self.dDistance_displace = 0.0
        self.dThreshold_break_by_distance = 5000.0
        self.dThreshold_min_edge_length = 3000.0
        self.sWorkspace_output_basin = ""
        self.sFilename_flowline_raw = ""
        self.sFilename_flowline_filter = ""
        self.sFilename_flowline_filter_geojson = ""
        self.sFilename_watershed_boundary = ""
        self.sFilename_watershed_boundary_geojson = ""
        self.sFilename_dam = ""
        self.sFilename_flowline_topo = ""
        # before intersect
        self.sFilename_flowline_simplified = ""
        self.sFilename_flowline_segment_index_before_intersect = ""
        self.sFilename_flowline_conceptual = ""
        self.sFilename_flowline_edge = ""
        self.sFilename_basin_info = ""
        self.sFilename_flowline_simplified_info = ""
        self.sFilename_flowline_conceptual_info = ""
        self.sFilename_confluence_simplified_info = ""
        self.sFilename_confluence_conceptual_info = ""

        self.aFlowline_basin_filtered = None
        self.aFlowline_basin_simplified = None
        self.aFlowline_basin_conceptual = None
        self.aFlowline_basin_edge = None
        self.pVertex_outlet = None
        self.aConfluence_basin_simplified = None
        self.aConfluence_basin_conceptual = None

        # mesh related
        self.sFilename_mesh = ""
        self.iMesh_type = 0
        self.sMesh_type = ""
        # json
        self.sFilename_watershed_json = ""
        self.sFilename_stream_edge_json = ""

        # geojson for hexwatershed compatibility
        # parquet for integer
        self.sFilename_subbasin_parquet = ""
        self.sFilename_hillslope_parquet = ""

        # real data type
        self.sFilename_elevation = ""
        self.sFilename_slope = ""
        self.sFilename_drainage_area = ""
        self.sFilename_flow_direction = ""
        self.sFilename_distance_to_outlet = ""
        self.sFilename_stream_segment = ""
        self.sFilename_stream_edge = ""

        self.sFilename_variable_polygon = ""
        self.sFilename_variable_polyline = ""

        # txt for characteristics
        self.sFilename_watershed_characteristics_txt = ""
        self.sFilename_segment_characteristics_txt = ""
        self.sFilename_subbasin_characteristics_txt = ""
        self.sFilename_hillslope_characteristics_txt = ""

        self.pRTree_flowline = None
        self.pRTree_edge = None

        # Process configuration parameters (override defaults with config values)
        if "lBasinID" in aConfig_in:
            self.lBasinID = int(aConfig_in["lBasinID"])
        else:
            self.lBasinID = 1

        if "lCellID_outlet" in aConfig_in:
            self.lCellID_outlet = int(aConfig_in["lCellID_outlet"])
        else:
            self.lCellID_outlet = -1

        if "iFlag_disconnected" in aConfig_in:
            self.iFlag_disconnected = int(aConfig_in["iFlag_disconnected"])
        else:
            self.iFlag_disconnected = 0

        if "iFlag_remove_small_river" in aConfig_in:
            self.iFlag_remove_small_river = int(aConfig_in["iFlag_remove_small_river"])
        else:
            self.iFlag_remove_small_river = 0

        if "iFlag_remove_low_order_river" in aConfig_in:
            self.iFlag_remove_low_order_river = int(aConfig_in["iFlag_remove_low_order_river"])
        else:
            self.iFlag_remove_low_order_river = 0

        if "iFlag_dam" in aConfig_in:
            self.iFlag_dam = int(aConfig_in["iFlag_dam"])
        else:
            self.iFlag_dam = 0

        if "iFlag_debug" in aConfig_in:
            self.iFlag_debug = int(aConfig_in["iFlag_debug"])
        else:
            self.iFlag_debug = 0

        if "iFlag_enforce_min_edge_length" in aConfig_in:
            self.iFlag_enforce_min_edge_length = int(aConfig_in["iFlag_enforce_min_edge_length"])
        else:
            self.iFlag_enforce_min_edge_length = 0

        if "dThreshold_min_edge_length" in aConfig_in:
            self.dThreshold_min_edge_length = float(aConfig_in["dThreshold_min_edge_length"])

        if "dLongitude_outlet_degree" in aConfig_in:
            self.dLongitude_outlet_degree = float(aConfig_in["dLongitude_outlet_degree"])
        else:
            self.dLongitude_outlet_degree = -9999.0

        if "dLatitude_outlet_degree" in aConfig_in:
            self.dLatitude_outlet_degree = float(aConfig_in["dLatitude_outlet_degree"])
        else:
            self.dLatitude_outlet_degree = -9999.0

        if "dThreshold_small_river" in aConfig_in:
            self.dThreshold_small_river = float(aConfig_in["dThreshold_small_river"])
        else:
            self.dThreshold_small_river = 10000.0

        if "dAccumulation_threshold" in aConfig_in:
            self.dAccumulation_threshold = float(aConfig_in["dAccumulation_threshold"])

        if "dBreach_threshold" in aConfig_in:
            self.dBreach_threshold = float(aConfig_in["dBreach_threshold"])

        if "iFlag_endorheic" in aConfig_in:
            self.iFlag_endorheic = int(aConfig_in["iFlag_endorheic"])

        if "sFilename_flowline_raw" in aConfig_in:
            self.sFilename_flowline_raw = aConfig_in["sFilename_flowline_raw"]
        else:
            self.sFilename_flowline_raw = ""

        if "sFilename_flowline_filter" in aConfig_in:
            self.sFilename_flowline_filter = aConfig_in["sFilename_flowline_filter"]
        else:
            self.sFilename_flowline_filter = ""

        if "sFilename_watershed_boundary" in aConfig_in:
            self.sFilename_watershed_boundary = aConfig_in["sFilename_watershed_boundary"]
        else:
            self.sFilename_watershed_boundary = ""

        if "sWorkspace_output_basin" in aConfig_in:
            self.sWorkspace_output_basin = aConfig_in["sWorkspace_output_basin"]
        else:
            self.sWorkspace_output_basin = "."

        if iFlag_create_directory_in == 1:
            Path(self.sWorkspace_output_basin).mkdir(parents=True, exist_ok=True)

        self.sFilename_flowline_filter_geojson = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_filter.geojson"
        )
        self.sFilename_watershed_boundary_geojson = os.path.join(
            str(self.sWorkspace_output_basin), "watershed_boundary.geojson"
        )

        if "sFilename_dam" in aConfig_in:
            self.sFilename_dam = aConfig_in["sFilename_dam"]
        else:
            self.sFilename_dam = ""

        if "sFilename_flowline_topo" in aConfig_in:
            self.sFilename_flowline_topo = aConfig_in["sFilename_flowline_topo"]
        else:
            self.sFilename_flowline_topo = ""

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
                        else:
                            if sMesh_type == "tin":
                                self.iMesh_type = 6
                            else:
                                print("Unsupported mesh type?")

        self.sBasinID = f"{self.lBasinID:08d}"

        if not os.path.isfile(self.sFilename_flowline_filter):
            print("The filtered flowline file does not exist!")
            pass
        if self.iFlag_dam == 1:
            if not os.path.isfile(self.sFilename_flowline_raw):
                print("The raw flowline file does not exist!")
                exit
            if not os.path.isfile(self.sFilename_flowline_topo):
                print("The flowline topology file does not exist!")
                exit
            pass

        # json
        self.sFilename_watershed_json = os.path.join(
            str(self.sWorkspace_output_basin), "watershed.json"
        )
        self.sFilename_stream_edge_json = os.path.join(
            str(self.sWorkspace_output_basin), "stream_edge.json"
        )
        self.sFilename_basin_info = os.path.join(
            str(self.sWorkspace_output_basin), "basin_info.json"
        )
        self.sFilename_flowline_conceptual_info = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_conceptual_info.json"
        )
        self.sFilename_flowline_simplified_info = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_simplified_info.json"
        )
        self.sFilename_confluence_conceptual_info = os.path.join(
            str(self.sWorkspace_output_basin), "confluence_conceptual_info.json"
        )
        self.sFilename_confluence_simplified_info = os.path.join(
            str(self.sWorkspace_output_basin), "confluence_simplified_info.json"
        )

        # geojson, full path of the file
        # full paths are required for the following files
        self.sFilename_flowline_segment_index_before_intersect = os.path.join(
            str(self.sWorkspace_output_basin),
            "flowline_segment_index_before_intersect.geojson",
        )
        self.sFilename_flowline_simplified = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_simplified.geojson"
        )
        self.sFilename_flowline_split = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_split.geojson"
        )
        self.sFilename_flowline_intersect = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_intersect_mesh.geojson"
        )
        self.sFilename_flowline_conceptual = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_conceptual.geojson"
        )
        self.sFilename_flowline_edge = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_edge.geojson"
        )
        self.sFilename_area_of_difference = os.path.join(
            str(self.sWorkspace_output_basin), "area_of_difference.geojson"
        )

        # for hexwatershed compatibility, the geojson files will be generated by the pyhexwatershed front end
        # parquet is often converted from geojson instead of directly generated
        self.sFilename_subbasin_parquet = os.path.join(
            str(self.sWorkspace_output_basin), "subbasin.parquet"
        )
        self.sFilename_hillslope_parquet = os.path.join(
            str(self.sWorkspace_output_basin), "hillslope.parquet"
        )

        # geojson, some of these can also to convert to parquet for speed up
        self.sFilename_elevation = os.path.join(
            str(self.sWorkspace_output_basin), "elevation.geojson"
        )
        self.sFilename_slope = os.path.join(str(self.sWorkspace_output_basin), "slope.geojson")
        self.sFilename_drainage_area = os.path.join(
            str(self.sWorkspace_output_basin), "drainage_area.geojson"
        )
        self.sFilename_flow_direction = os.path.join(
            str(self.sWorkspace_output_basin), "flow_direction.geojson"
        )
        self.sFilename_distance_to_outlet = os.path.join(
            str(self.sWorkspace_output_basin), "distance_to_outlet.geojson"
        )
        self.sFilename_stream_edge = os.path.join(
            str(self.sWorkspace_output_basin), "stream_edge.geojson"
        )
        self.sFilename_stream_segment = os.path.join(
            str(self.sWorkspace_output_basin), "stream_segment.geojson"
        )
        self.sFilename_variable_polygon = os.path.join(
            str(self.sWorkspace_output_basin), "variable_polygon.geojson"
        )
        self.sFilename_variable_polyline = os.path.join(
            str(self.sWorkspace_output_basin), "variable_polyline.geojson"
        )

        # txt
        self.sFilename_watershed_characteristics_txt = os.path.join(
            str(self.sWorkspace_output_basin), "watershed.txt"
        )
        self.sFilename_segment_characteristics_txt = os.path.join(
            str(self.sWorkspace_output_basin), "segment.txt"
        )
        self.sFilename_subbasin_characteristics_txt = os.path.join(
            str(self.sWorkspace_output_basin), "subbasin.txt"
        )
        self.sFilename_hillslope_characteristics_txt = os.path.join(
            str(self.sWorkspace_output_basin), "hillslope.txt"
        )

        # kml
        self.sFilename_flowline_conceptual_kml = os.path.join(
            str(self.sWorkspace_output_basin), "flowline_conceptual.kml"
        )
        return

    def basin_flowline_simplification(self):
        """
        Run the basin flowline simplification

        Returns:
            list [pyflowline]: A list of simplified flowline
        """
        print("Start flowline simplification:", self.sBasinID)
        sWorkspace_output_basin = self.sWorkspace_output_basin

        # sFilename_flowline_filter = self.sFilename_flowline_filter
        sFilename_flowline_filter = self.sFilename_flowline_filter_geojson
        aFlowline_basin_filtered, pProjection_geojson = read_flowline_vector(
            sFilename_flowline_filter
        )

        sys.stdout.flush()

        if self.iFlag_debug == 1:
            sFilename_out = "flowline_before_intersect.geojson"
            sFilename_out = os.path.join(sWorkspace_output_basin, sFilename_out)
            self.basin_export_flowline(aFlowline_basin_filtered, sFilename_out)

        # calculate length
        self.aFlowline_basin_filtered = aFlowline_basin_filtered
        self.dLength_flowline_filtered = self.basin_calculate_flowline_length(
            aFlowline_basin_filtered
        )

        print("Basin ", self.sBasinID, "simplification started")
        try:
            print("Basin ", self.sBasinID, "find outlet")
            point = dict()
            point["dLongitude_degree"] = self.dLongitude_outlet_degree
            point["dLatitude_degree"] = self.dLatitude_outlet_degree
            pVertex_outlet_initial = pyvertex(point)
            pVertex_outlet = find_nearest_outlet(aFlowline_basin_filtered, pVertex_outlet_initial)
            print(pVertex_outlet.dLongitude_degree, pVertex_outlet.dLatitude_degree)
            self.pVertex_outlet = pVertex_outlet
        except:
            print("Error in find outlet")

        sys.stdout.flush()

        # call graph algorithm to process flowline
        (
            aFlowline_basin_simplified,
            aConfluence_basin_simplified,
            aStream_segment,
            aStream_order,
        ) = process_flowline(
            aFlowline_basin_filtered,
            pVertex_outlet,
            sWorkspace_output_basin,
            iFlag_remove_small_river=self.iFlag_remove_small_river,
            iFlag_break_by_distance=self.iFlag_break_by_distance,
            iFlag_enforce_min_edge_length=self.iFlag_enforce_min_edge_length,
            iFlag_debug=self.iFlag_debug,
            dThreshold_min_edge_length=self.dThreshold_min_edge_length,
        )

        sFilename_out = self.sFilename_flowline_simplified
        export_flowline_to_vector(
            aFlowline_basin_simplified,
            sFilename_out,
            aAttribute_data=[aStream_segment, aStream_order],
            aAttribute_field=["stream_segment", "stream_order"],
            aAttribute_dtype=["int", "int"],
        )

        self.aConfluence_basin_simplified = aConfluence_basin_simplified
        self.aFlowline_basin_simplified = aFlowline_basin_simplified
        print("Finish flowline simplification:", self.sBasinID)
        sys.stdout.flush()

        self.iFlag_simplification_done = 1
        return aFlowline_basin_simplified

    def basin_reconstruct_topological_relationship(
        self, iMesh_type, sFilename_mesh, mesh_cache=None
    ):
        """
        Run the basin topologic relationship reconstruction

        Args:
            iMesh_type (int): Mesh type
            sFilename_mesh (str): Filename of the geojson mesh
            mesh_cache (MeshRTreeCache, optional): Mesh R-tree cache for reuse across basins

        Returns:
            list [pyflowline]: A list of intersected cells
        """
        print("Basin ", self.sBasinID, "Start topology reconstruction")
        ptimer = pytimer()
        sWorkspace_output_basin = self.sWorkspace_output_basin
        sFilename_flowline_in = self.sFilename_flowline_simplified
        sFilename_flowline_intersect_out = self.sFilename_flowline_intersect

        sys.stdout.flush()
        try:
            print("Basin ", self.sBasinID, "Start flowline and mesh intersection")
            ptimer.start()
            # Use cached version for better performance with multiple basins
            aCell_intersect_basin, aFlowline_intersect_all, pVertex_outlet_checked = (
                intersect_flowline_with_mesh(
                    iMesh_type,
                    sFilename_mesh,
                    sFilename_flowline_in,
                    sFilename_flowline_intersect_out,
                )
            )
            ptimer.stop()
            if self.iFlag_debug == 1:
                sFilename_out = "flowline_intersect_flowline_with_mesh.geojson"
                sFilename_out = os.path.join(sWorkspace_output_basin, sFilename_out)
                export_flowline_to_vector(aFlowline_intersect_all, sFilename_out)
        except:
            print("Error in flowline and mesh intersection.")

        sys.stdout.flush()
        # not an ideal setup, but it could be improved
        try:
            pVertex_outlet_initial = pVertex_outlet_checked  # self.pVertex_outlet
            print(
                "Outlet initial location",
                pVertex_outlet_initial.dLongitude_degree,
                pVertex_outlet_initial.dLatitude_degree,
            )

        except:
            print("Error in setting initial outlet location.")

        sys.stdout.flush()
        # from this point, aFlowline_basin is conceptual
        # segment based
        try:
            print("Basin ", self.sBasinID, "Start return flowline removal")

            ptimer.start()
            aFlowline_basin_conceptual, lCellID_outlet, pVertex_outlet = remove_returning_flowline(
                iMesh_type, aCell_intersect_basin, pVertex_outlet_initial
            )
            print("Outlet ID", lCellID_outlet)
            # this outlet is the one intersect outlet cell, not cell center
            print(
                "Outlet location",
                pVertex_outlet.dLongitude_degree,
                pVertex_outlet.dLatitude_degree,
            )
            ptimer.stop()
            if self.iFlag_debug == 1:
                sFilename_out = "flowline_simplified_after_intersect.geojson"
                sFilename_out = os.path.join(sWorkspace_output_basin, sFilename_out)
                export_flowline_to_vector(aFlowline_basin_conceptual, sFilename_out)
        except:
            print("Error in remove_returning_flowline.")

        sys.stdout.flush()
        # edge based needed?
        try:
            print("Basin ", self.sBasinID, "Start split flowline to edge")
            ptimer.start()
            pRivergraph = pyrivergraph(aFlowline_basin_conceptual, pVertex_outlet)
            aFlowline_basin_conceptual, aEdge = pRivergraph.split_flowline_to_edge()
            ptimer.stop()
            if self.iFlag_debug == 1:
                sFilename_out = "flowline_edge_split_flowline_to_edge.geojson"
                sFilename_out = os.path.join(sWorkspace_output_basin, sFilename_out)
                export_flowline_to_vector(aFlowline_basin_conceptual, sFilename_out)
        except:
            print("Error in split_flowline_to_edge.")

        sys.stdout.flush()

        # call graph algorithm to process
        (
            aFlowline_basin_conceptual,
            aConfluence_basin_conceptual,
            aStream_segment,
            aStream_order,
        ) = process_flowline(
            aFlowline_basin_conceptual,
            pVertex_outlet,
            sWorkspace_output_basin,
            iFlag_remove_cycle=1,
            iFlag_debug=self.iFlag_debug,
        )

        # convert back to edge based
        try:
            pRivergraph = pyrivergraph(aFlowline_basin_conceptual, pVertex_outlet)
            aFlowline_basin_edge, aEdge = pRivergraph.split_flowline_to_edge()
            sFilename_out = self.sFilename_flowline_edge
            export_flowline_to_vector(aFlowline_basin_edge, sFilename_out)
            sFilename_out = self.sFilename_flowline_conceptual
            export_flowline_to_vector(
                aFlowline_basin_conceptual,
                sFilename_out,
                aAttribute_data=[aStream_segment, aStream_order],
                aAttribute_field=["stream_segment", "stream_order"],
                aAttribute_dtype=["int", "int"],
            )
        except:
            print("Error in exporting flowline to geojson.")

        self.aConfluence_basin_conceptual = aConfluence_basin_conceptual
        self.aFlowline_basin_conceptual = aFlowline_basin_conceptual
        self.aFlowline_basin_edge = aFlowline_basin_edge

        # check whether they are changed or not
        self.pVertex_outlet = pVertex_outlet
        self.lCellID_outlet = lCellID_outlet
        self.dLongitude_outlet_degree = pVertex_outlet.dLongitude_degree
        self.dLatitude_outlet_degree = pVertex_outlet.dLatitude_degree
        print("Outlet ID", lCellID_outlet)
        print(
            "Outlet location",
            pVertex_outlet.dLongitude_degree,
            pVertex_outlet.dLatitude_degree,
        )

        print("Finish topology reconstruction:", self.sBasinID)
        sys.stdout.flush()

        interleaved = True
        self.pRTree_flowline = RTreeindex()
        for lFlowlineIndex in range(len(self.aFlowline_basin_conceptual)):
            pBound = self.aFlowline_basin_conceptual[lFlowlineIndex].pBound
            self.pRTree_flowline.insert(lFlowlineIndex, pBound)
        self.pRTree_edge = RTreeindex()
        for lEdgeIndex in range(len(self.aFlowline_basin_edge)):
            pBound = self.aFlowline_basin_edge[lEdgeIndex].pBound
            self.pRTree_edge.insert(lEdgeIndex, pBound)
        pass
        return aCell_intersect_basin

    def basin_analyze(self):
        """
        Analyze the basin results including length, sinuosity, and breaching angle
        """

        if self.aFlowline_basin_filtered is None:
            sFilename_flowline_filter = self.sFilename_flowline_filter
            sFilename_flowline_filter_geojson = self.sFilename_flowline_filter_geojson
            self.aFlowline_basin_filtered, pProjection_geojson = read_flowline_vector(
                sFilename_flowline_filter_geojson
            )
            self.dLength_flowline_filtered = self.basin_calculate_flowline_length(
                self.aFlowline_basin_filtered
            )

        # maybe we should use the existing result
        point = dict()
        point["dLongitude_degree"] = self.dLongitude_outlet_degree
        point["dLatitude_degree"] = self.dLatitude_outlet_degree
        pVertex_outlet_initial = pyvertex(point)

        if self.aFlowline_basin_simplified is None:
            sFilename_flowline_in = self.sFilename_flowline_simplified
            aFlowline_simplified, pProjection_geojson = read_flowline_vector(sFilename_flowline_in)

            self.aFlowline_basin_simplified = aFlowline_simplified
            # Use   confluence finding
            pRivergraph = pyrivergraph(self.aFlowline_basin_simplified, pVertex_outlet_initial)
            (
                aVertex,
                lIndex_outlet,
                aIndex_headwater,
                aIndex_middle,
                aIndex_confluence,
                aConnectivity,
                pVertex_outlet,
            ) = pRivergraph.find_confluence()
            aVertex = np.array(aVertex)
            aIndex_confluence = np.array(aIndex_confluence)
            if aIndex_confluence.size > 0:
                aVertex_confluence = aVertex[aIndex_confluence]
                # Use   confluence building method
                pRivergraph_simplified = pyrivergraph(
                    self.aFlowline_basin_simplified, pVertex_outlet_initial
                )
                self.aConfluence_basin_simplified = pRivergraph_simplified.build_confluence(
                    aVertex_confluence
                )

        self.dLength_flowline_simplified = self.basin_calculate_flowline_length(
            self.aFlowline_basin_simplified
        )

        if self.aFlowline_basin_conceptual is None:
            sFilename_flowline_in = self.sFilename_flowline_conceptual
            aFlowline_conceptual, pProjection_geojson = read_flowline_vector(sFilename_flowline_in)
            self.aFlowline_basin_conceptual = aFlowline_conceptual

            # Use   confluence finding
            pRivergraph = pyrivergraph(self.aFlowline_basin_conceptual, pVertex_outlet_initial)
            (
                aVertex,
                lIndex_outlet,
                aIndex_headwater,
                aIndex_middle,
                aIndex_confluence,
                aConnectivity,
                pVertex_outlet,
            ) = pRivergraph.find_confluence()
            aVertex = np.array(aVertex)
            aIndex_confluence = np.array(aIndex_confluence)
            if aIndex_confluence.size > 0:
                aVertex_confluence = aVertex[aIndex_confluence]
                # Use   confluence building method
                pRivergraph_conceptual = pyrivergraph(
                    self.aFlowline_basin_conceptual, pVertex_outlet_initial
                )
                self.aConfluence_basin_conceptual = pRivergraph_conceptual.build_confluence(
                    aVertex_confluence
                )

        self.dLength_flowline_conceptual = self.basin_calculate_flowline_length(
            self.aFlowline_basin_conceptual
        )
        self.basin_calculate_river_sinuosity()
        self.basin_calculate_confluence_branching_angle()
        return

    def basin_export(self):
        """
        Export the basin outputs in json format
        """
        self.basin_export_basin_info_to_json()
        self.basin_export_flowline_info_to_json()
        self.basin_export_confluence_info_to_json()

        if iFlag_kml is not None:
            # only convert final conceptual flowline to kml
            sFilename_conceptual = self.sFilename_flowline_conceptual
            sFilename_conceptual_kml = self.sFilename_flowline_conceptual_kml

            # convert_geojson_to_kml(sFilename_conceptual, sFilename_conceptual_kml)

        return

    def basin_export_flowline(
        self,
        aFlowline_in,
        sFilename_json_in,
        iFlag_projected_in=None,
        pSpatial_reference_in=None,
    ):
        """
        Export the basin flowline to geojson

        Args:
            aFlowline_in (list [pyflowline]): A list of flowlines
            sFilename_json_in (str): The output json filename
            iFlag_projected_in (int, optional): Flag if re-projection is needed. Defaults to None.
            pSpatial_reference_in (object, optional): The spatial reference if re-projection is needed. Defaults to None.
        """
        export_flowline_to_vector(
            aFlowline_in,
            sFilename_json_in,
            iFlag_projected_in=iFlag_projected_in,
            pSpatial_reference_in=pSpatial_reference_in,
        )

        return

    def basin_export_basin_info_to_json(self):
        """
        Export the basin basin object to json
        """
        sFilename_json = self.sFilename_basin_info

        aSkip = [
            "aFlowline_basin_filtered",
            "aFlowline_basin_simplified",
            "aFlowline_basin_conceptual",
            "aConfluence_basin_simplified",
            "aConfluence_basin_conceptual",
            "pRTree_flowline",
            "pRTree_edge",
        ]
        obj = self.__dict__.copy()
        for sKey in aSkip:
            obj.pop(sKey, None)
            pass

        with open(sFilename_json, "w", encoding="utf-8") as f:
            sJson = json.dumps(
                obj,
                default=lambda o: o.__dict__,
                sort_keys=True,
                indent=4,
                ensure_ascii=True,
                cls=BasinClassEncoder,
            )
            f.write(sJson)
            f.close()
        return

    def basin_export_flowline_info_to_json(self):
        """
        Export the flowline object to json
        """
        iFlag_export_simplified = 0
        if iFlag_export_simplified == 1:
            sFilename_json = self.sFilename_flowline_simplified_info
            with open(sFilename_json, "w", encoding="utf-8") as f:
                sJson = json.dumps(
                    [json.loads(ob.tojson()) for ob in self.aFlowline_basin_simplified],
                    indent=4,
                )
                f.write(sJson)
                f.close()

        sFilename_json = self.sFilename_flowline_conceptual_info

        with open(sFilename_json, "w", encoding="utf-8") as f:
            sJson = json.dumps(
                [json.loads(ob.tojson()) for ob in self.aFlowline_basin_conceptual],
                indent=4,
            )
            f.write(sJson)
            f.close()
        return

    def basin_export_confluence_info_to_json(self):
        """
        Export the confluence object to json
        """
        # iFlag_export_confluence =0
        if self.aConfluence_basin_simplified is not None:
            sFilename_json = self.sFilename_confluence_simplified_info

            with open(sFilename_json, "w", encoding="utf-8") as f:
                sJson = json.dumps(
                    [json.loads(ob.tojson()) for ob in self.aConfluence_basin_simplified],
                    indent=4,
                )
                f.write(sJson)
                f.close()

        if self.aConfluence_basin_conceptual is not None:
            sFilename_json = self.sFilename_confluence_conceptual_info

            with open(sFilename_json, "w", encoding="utf-8") as f:
                sJson = json.dumps(
                    [json.loads(ob.tojson()) for ob in self.aConfluence_basin_conceptual],
                    indent=4,
                )
                f.write(sJson)
                f.close()

        return

    def tojson(self):
        """
        Export the basin object to json

        Returns:
            json str: A json string
        """
        aSkip = [
            "aFlowline_basin_filtered",
            "aFlowline_basin_simplified",
            "aFlowline_basin_conceptual",
            "aConfluence_basin_simplified",
            "aConfluence_basin_conceptual",
            "pRTree_flowline",
            "pRTree_edge",
            "aFlowline_basin_edge",
        ]

        obj = self.__dict__.copy()
        for sKey in aSkip:
            obj.pop(sKey, None)
            pass

        sJson = json.dumps(obj, sort_keys=True, indent=4, ensure_ascii=True, cls=BasinClassEncoder)
        return sJson

    def basin_export_config(self, sFilename_output_in=None):
        """Export the basin configuration to a YAML file.

        Args:
            sFilename_output_in (str or Path, optional): Output destination path.
        """
        from pyflowline.config.config_manager import _dump_config_file

        if sFilename_output_in is not None:
            sFilename_output = str(sFilename_output_in)
        else:
            sFilename_output = os.path.join(
                self.sWorkspace_output_basin, "configuration_basin.yaml"
            )

        out_path = Path(sFilename_output)

        aSkip = [
            "aFlowline_basin_filtered",
            "aFlowline_basin_simplified",
            "aFlowline_basin_conceptual",
            "aConfluence_basin_simplified",
            "aConfluence_basin_conceptual",
            "aFlowline_basin_edge",
            "pRTree_flowline",
            "pRTree_edge",
        ]
        obj = self.__dict__.copy()
        for sKey in aSkip:
            obj.pop(sKey, None)

        clean_json_str = json.dumps(obj, cls=BasinClassEncoder)
        clean_dict = json.loads(clean_json_str)
        _dump_config_file(clean_dict, out_path)
        return

    def basin_convert_flowline_to_vector(self):
        """
        Convert the flowline to vector
        """
        sFilename_raw = self.sFilename_flowline_filter
        sFilename_out = self.sFilename_flowline_filter_geojson
        print("Basin " + self.sBasinID + ": initial flowline:", sFilename_raw)
        convert_flowline_to_vector(sFilename_raw, sFilename_out)
        return

    def basin_convert_watershed_boundary_to_vector(self):
        """
        Convert the boundary to vector
        """
        sFilename_raw = self.sFilename_watershed_boundary
        sFilename_out = self.sFilename_watershed_boundary_geojson
        print("Basin " + self.sBasinID + ": initial watershed boundary:", sFilename_raw)
        convert_boundary_to_vector(sFilename_raw, sFilename_out, iFlag_largest_polygon_in=1)
        return

    def basin_calculate_flowline_length(self, aFlowline_in):
        """
        Calculate the length of flowlines

        Args:
            aFlowline_in (list [pyflowline]): A list of flowlines

        Returns:
            float: The total length of all flowlines
        """
        # dLength = 0.0
        # nflowline = len(aFlowline_in)
        # for i in range(nflowline):
        #    pFlowline= aFlowline_in[i]
        #    pFlowline.calculate_length()
        #    dLength = dLength + pFlowline.dLength
        # return dLength
        return sum(pFlowline.dLength for pFlowline in aFlowline_in)

    def basin_calculate_river_sinuosity(self):
        """
        Calculate the the river sinuosity
        """
        for pFlowline in self.aFlowline_basin_simplified:
            pFlowline.calculate_flowline_sinuosity()

        for pFlowline in self.aFlowline_basin_conceptual:
            pFlowline.calculate_flowline_sinuosity()

        return

    def basin_calculate_confluence_branching_angle(self):
        """
        Calculate the the river confluence branching angle
        """
        for pConfluence in self.aConfluence_basin_simplified:
            pConfluence.calculate_branching_angle()
        for pConfluence in self.aConfluence_basin_conceptual:
            pConfluence.calculate_branching_angle()
        return

    def basin_evaluate(self, iMesh_type, sMesh_type):
        """
        Evaluate the model performance

        Args:
            iMesh_type (int): The mesh type
            sMesh_type (str): The mesh type
        """

        self.basin_evaluate_area_of_difference(iMesh_type, sMesh_type)
        return

    def basin_evaluate_area_of_difference(self, iMesh_type, sMesh_type):
        """
        Evaluate the model performance using area of difference

        Args:
            iMesh_type (int): The mesh type
            sMesh_type (str): The mesh type
        """

        sFilename_simplified = self.sFilename_flowline_simplified
        sFilename_flowline_edge = self.sFilename_flowline_edge
        # intersect first
        sFilename_output = os.path.join(
            self.sWorkspace_output_basin, "flowline_intersect_flowline.json"
        )
        aVertex_intersect = intersect_flowline_with_flowline(
            sFilename_simplified, sFilename_flowline_edge, sFilename_output
        )

        # get confluence simple
        point = dict()
        point["dLongitude_degree"] = self.dLongitude_outlet_degree
        point["dLatitude_degree"] = self.dLatitude_outlet_degree
        pVertex_outlet = pyvertex(point)

        aFlowline_simplified, pProjection_geojson = read_flowline_vector(sFilename_simplified)
        # Use   confluence finding for simplified flowlines
        pRivergraph_simplified = pyrivergraph(aFlowline_simplified, pVertex_outlet)
        (
            aVertex_simplified,
            lIndex_outlet_simplified,
            aIndex_headwater_simplified,
            aIndex_middle,
            aIndex_confluence_simplified,
            aConnectivity,
            pVertex_outlet,
        ) = pRivergraph_simplified.find_confluence()

        aFlowline_conceptual, pProjection_geojson = read_flowline_vector(sFilename_flowline_edge)
        # Use   confluence finding for conceptual flowlines
        pRivergraph_conceptual = pyrivergraph(aFlowline_conceptual, pVertex_outlet)
        (
            aVertex_conceptual,
            lIndex_outlet_conceptual,
            aIndex_headwater_conceptual,
            aIndex_middle_conceptual,
            aIndex_confluence_conceptual,
            aConnectivity,
            pVertex_outlet,
        ) = pRivergraph_conceptual.find_confluence()

        # merge intersect with confluence
        a = np.array(aIndex_confluence_simplified)
        b = np.array(aIndex_confluence_conceptual)
        c = np.array(aIndex_middle_conceptual)
        d = list(np.array(aVertex_simplified)[a])
        e = list(np.array(aVertex_conceptual)[b])
        f = list(np.array(aVertex_conceptual)[c])

        g = aVertex_intersect + d + e + f

        aVertex_all = list()
        for i in g:
            iFlag_exist, lIndex = find_vertex_in_list(aVertex_all, i)
            if iFlag_exist == 1:
                pass
            else:
                aVertex_all.append(i)

        h = aVertex_intersect + d
        aVertex_all_simplified = list()
        for i in h:
            iFlag_exist, lIndex = find_vertex_in_list(aVertex_all_simplified, i)
            if iFlag_exist == 1:
                pass
            else:
                aVertex_all_simplified.append(i)

        j = aVertex_intersect + e + f
        aVertex_all_conceptual = list()
        for i in j:
            iFlag_exist, lIndex = find_vertex_in_list(aVertex_all_conceptual, i)
            if iFlag_exist == 1:
                pass
            else:
                aVertex_all_conceptual.append(i)

        # export
        self.iFlag_debug = 1
        if self.iFlag_debug == 1:
            sFilename_output = os.path.join(
                self.sWorkspace_output_basin, "vertex_split_all.geojson"
            )
            export_vertex_to_vector(aVertex_all, sFilename_output)
            sFilename_output = os.path.join(
                self.sWorkspace_output_basin, "vertex_split_simpified.geojson"
            )
            export_vertex_to_vector(aVertex_all_simplified, sFilename_output)
            sFilename_output = os.path.join(
                self.sWorkspace_output_basin, "vertex_split_conceptual.geojson"
            )
            export_vertex_to_vector(aVertex_all_conceptual, sFilename_output)

        # split
        pRivergraph = pyrivergraph(aFlowline_simplified)
        aFlowline_simplified_split = pRivergraph.split_flowline(
            aVertex_in=aVertex_all_simplified, iFlag_intersect=1
        )
        self.iFlag_debug = 1
        if self.iFlag_debug == 1:
            sFilename_out = "flowline_split_simplified.json"
            sFilename_out = os.path.join(self.sWorkspace_output_basin, sFilename_out)
            export_flowline_to_vector(aFlowline_simplified_split, sFilename_out)

        pRivergraph = pyrivergraph(aFlowline_conceptual)
        aFlowline_conceptual_split = pRivergraph.split_flowline(
            aVertex_in=aVertex_all_conceptual, iFlag_intersect=1, iFlag_use_id=1
        )
        self.iFlag_debug = 1
        if self.iFlag_debug == 1:
            sFilename_out = "flowline_split_conceptual.json"
            sFilename_out = os.path.join(self.sWorkspace_output_basin, sFilename_out)
            export_flowline_to_vector(aFlowline_conceptual_split, sFilename_out)

        aFlowline_all = aFlowline_simplified_split + aFlowline_conceptual_split

        sFilename_output = self.sFilename_area_of_difference
        # remove headwater not needed here

        aPolygon_out, dArea = calculate_area_of_difference_simplified(
            aFlowline_all, aVertex_all, sFilename_output
        )
        print("Area of difference: ", dArea)
        self.dArea_of_difference = dArea
        if self.dLength_flowline_simplified > 0:
            self.dArea_of_difference_ratio = dArea / self.dLength_flowline_simplified

        return
