from __future__ import annotations

import datetime
import importlib.resources as importlib_resources
import json
import os
import platform
from pathlib import Path
from typing import Any

from pyearthmesh.config.config_manager import DEFAULT_MESH_CONFIG

try:
    import yaml

    HAVE_YAML = True
except ImportError:
    HAVE_YAML = False

# ==============================================================================
# Project & Package Path Resolution
# ==============================================================================


def package_root(package_name: str = "pyflowline") -> Path:
    """Get the installation root directory of the package."""
    try:
        return Path(str(importlib_resources.files(package_name))).resolve()
    except Exception:
        return Path(__file__).resolve().parents[1]


def project_root() -> Path:
    """Find repository root by searching upward for setup.py or pyproject.toml."""
    this_path = Path(__file__).resolve()
    for parent in this_path.parents:
        if (parent / "setup.py").exists() or (parent / "pyproject.toml").exists():
            return parent
    return package_root().parent


def join_project_path(*args: str) -> Path:
    """Join components of a path relative to the project root."""
    return project_root().joinpath(*args)


# ==============================================================================
# PyFlowline Workflow Configuration Manager
#
# User-facing specification format is YAML (.yaml / .yml) to allow inline and
# block comments (#), making workflow specifications transparent, readable, and
# user-friendly for case, basin, and JIGSAW configurations.
# ==============================================================================

DEFAULT_BASIN_CONFIG: dict[str, Any] = {
    "lBasinID": 1,
    "dLatitude_outlet_degree": -180.0,
    "dLongitude_outlet_degree": 180.0,
    "dAccumulation_threshold": -90.0,
    "dThreshold_small_river": 90.0,
    "iFlag_dam": 0,
    "iFlag_debug": 0,
    "iFlag_disconnected": 0,
    "sFilename_dam": "ICoM_dams.csv",
    "sFilename_flowline_filter": "streamord7above.shp",
    "sFilename_flowline_raw": "allflowline.shp",
    "sFilename_flowline_topo": "flowline.csv",
    "sWorkspace_output_basin": "",
}

DEFAULT_FLOWLINE_CONFIG: dict[str, Any] = {
    **DEFAULT_MESH_CONFIG,
    "iFlag_simplification": 1,
    "iFlag_intersect": 1,
    "iFlag_resample_method": 1,
    "iFlag_multiple_outlet": 0,
    "iFlag_elevation_profile": 1,
    "iFlag_stream_burning_topology": 1,
    "iFlag_save_elevation": 1,
    "iFlag_standalone": 1,
    "iFlag_flowline": 1,
    "iFlag_break_by_distance": 0,
    "iFlag_enforce_min_edge_length": 0,
    "iFlag_endorheic_lake": 0,
    "nOutlet": 1,
    "dLongitude_outlet_degree": -180.0,
    "dLatitude_outlet_degree": 90.0,
    "dAccumulation_threshold": 100000.0,
    "dThreshold_small_river": 10000.0,
    "dThreshold_break_by_distance": 5000.0,
    "dThreshold_min_edge_length": 3000.0,
    "sRegion": "susquehanna",
    "sModel": "pyflowline",
    "iCase_index": 1,
    "sJob": "pyflowline",
    "sDate": "20220202",
    "flowline_info": "flowline_info.json",
    "sFilename_elevation": "elevation.json",
    "sWorkspace_input": "",
    "sWorkspace_output": "./output",
    "sWorkspace_data": "",
    "sWorkspace_project": "",
    "sWorkspace_bin": "",
    "sFilename_model_configuration": "",
    "sFilename_mesh_configuration": "",
    "sFilename_lake_boundary_vector": "",
    "sFilename_basins": "",
}


def _select_platform_path(value: Any) -> str:
    """Resolve platform-specific dictionary or string path."""
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, str):
        return value
    if not isinstance(value, dict):
        raise ValueError("Path values must be strings or platform-specific mappings")

    current_platform = platform.system()
    selected = value.get(current_platform, value.get("default", ""))
    if not isinstance(selected, str):
        raise ValueError(f"Path for {current_platform} must be a string")
    return selected


def _resolve_config_path(
    filename: str | Path,
    candidates: tuple[str, ...] = (
        "pyflowline_config.yaml",
        "pyflowline_config.yml",
        "workflow_config.yaml",
        "workflow_config.yml",
        "configuration.yaml",
        "configuration.yml",
    ),
) -> Path:
    """Resolve YAML configuration file path handling directories and missing extensions."""
    path = Path(filename).expanduser().resolve()
    if path.is_dir():
        for candidate_name in candidates:
            candidate = path / candidate_name
            if candidate.is_file():
                return candidate
        raise FileNotFoundError(
            f"No configuration file found in directory: {path}. Candidates checked: {candidates}"
        )
    if not path.is_file():
        for ext in (".yaml", ".yml"):
            candidate = path.with_suffix(ext)
            if candidate.is_file():
                return candidate
    return path


def _parse_config_file(path: Path) -> Any:
    """Parse a YAML configuration file, seamlessly allowing comments."""
    if not path.is_file():
        raise FileNotFoundError(f"Configuration file not found: {path}")

    ext = path.suffix.lower()
    if ext not in (".yaml", ".yml"):
        raise ValueError(
            f"Unsupported configuration file format {ext!r} for {path}. "
            "Only YAML (.yaml, .yml) files are supported."
        )

    if not HAVE_YAML:
        raise ImportError(
            "PyYAML is required to parse YAML configuration files. "
            "Please install pyyaml with `pip install pyyaml` or `conda install pyyaml`."
        )

    with path.open(encoding="utf-8") as f:
        raw = yaml.safe_load(f)

    if raw is None:
        raw = {}
    return raw


def _clean_for_export(obj: Any) -> Any:
    """Recursively convert Path/numpy objects to strings/scalars and exclude internal objects."""
    try:
        import numpy as np
    except ImportError:
        np = None

    if isinstance(obj, Path):
        return str(obj)
    if np is not None:
        if isinstance(obj, (np.integer,)):
            return int(obj)
        if isinstance(obj, (np.floating,)):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
    if isinstance(obj, dict):
        return {
            k: _clean_for_export(v)
            for k, v in obj.items()
            if k
            not in (
                "config_file",
                "aBasin",
                "aFlowline_simplified",
                "aFlowline_conceptual",
                "aCellID_outlet",
                "aCell",
                "pRTree_mesh",
                "pRTree_flowline",
                "pRTree_edge",
            )
        }
    if isinstance(obj, list):
        return [_clean_for_export(v) for v in obj]
    return obj


def _resolve_path_value(value: Any, base_dir: Path) -> str:
    """Expand env vars / ~ and resolve relative paths against base_dir."""
    selected = _select_platform_path(value)
    if not selected:
        return ""
    p = Path(os.path.expandvars(selected)).expanduser()
    if not p.is_absolute():
        p = base_dir / p
    return str(p.resolve())


def _dump_config_file(data: Any, path: Path) -> None:
    """Dump user-facing configuration data to a YAML file."""
    path = Path(path).expanduser().resolve()
    ext = path.suffix.lower()
    if ext not in (".yaml", ".yml"):
        raise ValueError(
            f"Unsupported configuration file format {ext!r} for {path}. "
            "Only YAML (.yaml, .yml) files are supported."
        )
    path.parent.mkdir(parents=True, exist_ok=True)

    if not HAVE_YAML:
        raise ImportError(
            "PyYAML is required to write YAML configuration files. "
            "Please install pyyaml with `pip install pyyaml`."
        )

    cleaned = _clean_for_export(data)
    with path.open("w", encoding="utf-8") as f:
        yaml.safe_dump(cleaned, f, sort_keys=False, default_flow_style=False)


def _normalize_basin_dict(basin: dict[str, Any]) -> dict[str, Any]:
    """Normalize a basin dictionary from either sectioned YAML or flat keys."""
    res = DEFAULT_BASIN_CONFIG.copy()

    # Direct flat keys if provided
    for key, val in basin.items():
        if key in res:
            res[key] = val

    # Sectioned / friendly aliases
    if "id" in basin:
        res["lBasinID"] = int(basin["id"])
    if "basin_id" in basin:
        res["lBasinID"] = int(basin["basin_id"])

    outlet = basin.get("outlet", {})
    if isinstance(outlet, dict):
        if "longitude" in outlet:
            res["dLongitude_outlet_degree"] = float(outlet["longitude"])
        if "latitude" in outlet:
            res["dLatitude_outlet_degree"] = float(outlet["latitude"])

    if "accumulation_threshold" in basin:
        res["dAccumulation_threshold"] = float(basin["accumulation_threshold"])
    if "small_river_threshold" in basin:
        res["dThreshold_small_river"] = float(basin["small_river_threshold"])
    if "small_river" in basin:
        res["dThreshold_small_river"] = float(basin["small_river"])

    flags = basin.get("flags", {})
    if isinstance(flags, dict):
        if "dam" in flags:
            res["iFlag_dam"] = int(flags["dam"])
        if "debug" in flags:
            res["iFlag_debug"] = int(flags["debug"])
        if "disconnected" in flags:
            res["iFlag_disconnected"] = int(flags["disconnected"])

    paths = basin.get("paths", {})
    if isinstance(paths, dict):
        if "dam" in paths:
            res["sFilename_dam"] = _select_platform_path(paths["dam"])
        if "flowline_filter" in paths:
            res["sFilename_flowline_filter"] = _select_platform_path(paths["flowline_filter"])
        if "flowline_raw" in paths:
            res["sFilename_flowline_raw"] = _select_platform_path(paths["flowline_raw"])
        if "flowline_topo" in paths:
            res["sFilename_flowline_topo"] = _select_platform_path(paths["flowline_topo"])
        if "watershed_boundary" in paths:
            res["sFilename_watershed_boundary"] = _select_platform_path(paths["watershed_boundary"])
        if "output_basin" in paths:
            res["sWorkspace_output_basin"] = _select_platform_path(paths["output_basin"])

    return res


class WorkflowSpec:
    """Mesh-agnostic front-end specification for a pyflowline run.

    Tier 1 of the Two-Tier Compiler Pattern: captures user intent in a clean,
    human-readable structure without requiring backend-internal parameter names.
    """

    def __init__(
        self,
        mesh_type: str = "hexagon",
        case_index: int = 1,
        date: str | None = None,
        model: str = "pyflowline",
        job: str | None = None,
        region: dict[str, Any] | None = None,
        resolutions: dict[str, Any] | None = None,
        paths: dict[str, Any] | None = None,
        flags: dict[str, Any] | None = None,
        basins: list[dict[str, Any]] | None = None,
        jigsaw: dict[str, Any] | None = None,
    ):
        self.mesh_type = str(mesh_type).lower()
        self.case_index = int(case_index)
        self.date = date
        self.model = model
        self.job = job or self.mesh_type
        self.region = dict(region or {})
        self.resolutions = dict(resolutions or {})
        self.paths = dict(paths or {})
        self.flags = dict(flags or {})
        self.basins = list(basins or [])
        self.jigsaw = dict(jigsaw or {})

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> WorkflowSpec:
        workflow = data.get("workflow", {}) or {}
        return cls(
            mesh_type=workflow.get("mesh_type", data.get("sMesh_type", "hexagon")),
            case_index=workflow.get("case_index", data.get("iCase_index", 1)),
            date=workflow.get("date", data.get("sDate")),
            model=workflow.get("model", data.get("sModel", "pyflowline")),
            job=workflow.get("job", data.get("sJob")),
            region=data.get("region", {}),
            resolutions=data.get("resolutions", {}),
            paths=data.get("paths", {}),
            flags=data.get("flags", {}),
            basins=data.get("basins", []),
            jigsaw=data.get("jigsaw", {}),
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "workflow": {
                "mesh_type": self.mesh_type,
                "case_index": self.case_index,
                "date": self.date,
                "model": self.model,
                "job": self.job,
            },
            "resolutions": self.resolutions,
            "region": self.region,
            "paths": self.paths,
            "flags": self.flags,
            "basins": self.basins,
            "jigsaw": self.jigsaw,
        }


def _compile_mesh_section(mesh_raw: dict[str, Any]) -> dict[str, Any]:
    """Compile a standalone PyEarthMesh YAML dict into a flat native mesh config dict."""
    mesh_type = str(
        mesh_raw.get("workflow", {}).get("mesh_type")
        if isinstance(mesh_raw.get("workflow"), dict)
        else mesh_raw.get("mesh_type") or ""
    ).lower()
    if mesh_type:
        from pyearthmesh.config.config_manager import compile_workflow as compile_mesh_workflow
        from pyearthmesh.config.config_manager import get_available_workflow_types

        if mesh_type in get_available_workflow_types():
            compiled = compile_mesh_workflow(mesh_raw)
            if isinstance(compiled, dict):
                if "aConfig_jigsaw" not in compiled and isinstance(mesh_raw.get("jigsaw"), dict):
                    jigsaw_cfg = dict(mesh_raw["jigsaw"])
                    for k, v in compiled.items():
                        if k.startswith("dResolution_") and k not in jigsaw_cfg and v is not None:
                            jigsaw_cfg[k] = v
                    compiled["aConfig_jigsaw"] = jigsaw_cfg
                return compiled
    # Fallback for mesh types not yet registered in pyearthmesh._WORKFLOWS
    return compile_workflow(mesh_raw)


def compile_workflow(spec_or_config: dict[str, Any] | WorkflowSpec) -> dict[str, Any]:
    """Compile Tier 1 workflow specification into backend-native pyflowline configuration.

    Supports both sectioned Tier 1 configurations (with 'workflow', 'resolutions',
    'region', 'paths', 'flags', 'basins', 'jigsaw' sections) and flat native dictionaries.
    """
    if isinstance(spec_or_config, WorkflowSpec):
        raw = spec_or_config.to_dict()
    elif isinstance(spec_or_config, dict):
        raw = spec_or_config
    else:
        raise TypeError("spec_or_config must be a dictionary or WorkflowSpec")

    # Start with default configuration
    native = DEFAULT_FLOWLINE_CONFIG.copy()

    # Pass through any existing top-level native keys (for backward compatibility)
    for k, v in raw.items():
        if k in native:
            native[k] = v

    # Section 1: workflow
    workflow = raw.get("workflow", {})
    if isinstance(workflow, dict) and workflow:
        if "mesh_type" in workflow:
            native["sMesh_type"] = str(workflow["mesh_type"]).lower()
        if "case_index" in workflow:
            native["iCase_index"] = int(workflow["case_index"])
        if "date" in workflow and workflow["date"]:
            native["sDate"] = str(workflow["date"])
        if "model" in workflow:
            native["sModel"] = str(workflow["model"])
        if "job" in workflow:
            native["sJob"] = str(workflow["job"])
        elif "sJob" not in native or not native["sJob"]:
            native["sJob"] = native["sMesh_type"]
        if "region" in workflow:
            native["sRegion"] = str(workflow["region"])
        if "standalone" in workflow:
            native["iFlag_standalone"] = 1 if workflow["standalone"] else 0
        if "dggrid_type" in workflow:
            native["sDggrid_type"] = str(workflow["dggrid_type"])
        if "outlets" in workflow:
            native["nOutlet"] = int(workflow["outlets"])
        elif "nOutlet" in workflow:
            native["nOutlet"] = int(workflow["nOutlet"])

    # Section 2: resolutions
    resolutions = raw.get("resolutions", {})
    if isinstance(resolutions, dict) and resolutions:
        if "degree" in resolutions and resolutions["degree"] is not None:
            native["dResolution_degree"] = float(resolutions["degree"])
        if "meter" in resolutions and resolutions["meter"] is not None:
            native["dResolution_meter"] = float(resolutions["meter"])
        if "resolution_index" in resolutions and resolutions["resolution_index"] is not None:
            native["iResolution_index"] = int(resolutions["resolution_index"])
        if (
            "accumulation_threshold" in resolutions
            and resolutions["accumulation_threshold"] is not None
        ):
            native["dAccumulation_threshold"] = float(resolutions["accumulation_threshold"])
        if (
            "small_river_threshold" in resolutions
            and resolutions["small_river_threshold"] is not None
        ):
            native["dThreshold_small_river"] = float(resolutions["small_river_threshold"])
        elif "small_river" in resolutions and resolutions["small_river"] is not None:
            native["dThreshold_small_river"] = float(resolutions["small_river"])
        if "break_by_distance" in resolutions and resolutions["break_by_distance"] is not None:
            native["dThreshold_break_by_distance"] = float(resolutions["break_by_distance"])
        if "min_edge_length" in resolutions and resolutions["min_edge_length"] is not None:
            native["dThreshold_min_edge_length"] = float(resolutions["min_edge_length"])
        elif "river_network_km" in resolutions and resolutions["river_network_km"] is not None:
            native["dThreshold_min_edge_length"] = float(resolutions["river_network_km"]) * 1000.0

    # Section 3: region
    region = raw.get("region", {})
    if isinstance(region, dict) and region:
        bbox = region.get("bbox", {})
        if isinstance(bbox, dict):
            if "left" in bbox:
                native["dLongitude_left"] = float(bbox["left"])
            if "right" in bbox:
                native["dLongitude_right"] = float(bbox["right"])
            if "bottom" in bbox:
                native["dLatitude_bot"] = float(bbox["bottom"])
            if "top" in bbox:
                native["dLatitude_top"] = float(bbox["top"])

        # Also support direct coordinates in region
        for k_src, k_dst in (
            ("longitude_left", "dLongitude_left"),
            ("longitude_right", "dLongitude_right"),
            ("latitude_bot", "dLatitude_bot"),
            ("latitude_bottom", "dLatitude_bot"),
            ("latitude_top", "dLatitude_top"),
        ):
            if k_src in region and region[k_src] is not None:
                native[k_dst] = float(region[k_src])

        outlet = region.get("outlet", {})
        if isinstance(outlet, dict):
            if "longitude" in outlet:
                native["dLongitude_outlet_degree"] = float(outlet["longitude"])
            if "latitude" in outlet:
                native["dLatitude_outlet_degree"] = float(outlet["latitude"])
        elif "dLongitude_outlet_degree" in region:
            native["dLongitude_outlet_degree"] = float(region["dLongitude_outlet_degree"])
            native["dLatitude_outlet_degree"] = float(region["dLatitude_outlet_degree"])

        if "cellid_outlet" in region:
            native["lCellID_outlet"] = int(region["cellid_outlet"])

    # Section 4: flags
    flags = raw.get("flags", {})
    if isinstance(flags, dict) and flags:
        flag_map = {
            "create_mesh": "iFlag_create_mesh",
            "save_mesh": "iFlag_save_mesh",
            "simplification": "iFlag_simplification",
            "intersect": "iFlag_intersect",
            "flowline": "iFlag_flowline",
            "rotation": "iFlag_rotation",
            "stream_burning_topology": "iFlag_stream_burning_topology",
            "resample_method": "iFlag_resample_method",
            "global": "iFlag_global",
            "multiple_outlet": "iFlag_multiple_outlet",
            "run_jigsaw": "iFlag_run_jigsaw",
            "run_dggrid": "iFlag_run_dggrid",
            "fill_hole": "iFlag_fill_hole",
            "break_by_distance": "iFlag_break_by_distance",
            "enforce_min_edge_length": "iFlag_enforce_min_edge_length",
            "user_provided_binary": "iFlag_user_provided_binary",
            "elevation_profile": "iFlag_elevation_profile",
            "save_elevation": "iFlag_save_elevation",
            "disconnected": "iFlag_disconnected",
            "land_ocean_mask": "iFlag_land_ocean_mask",
            "preprocess_coastline": "iFlag_preprocess_coastline",
            "standalone": "iFlag_standalone",
            "mesh_boundary": "iFlag_mesh_boundary",
            "endorheic_lake": "iFlag_endorheic_lake",
            "simulation": "iFlag_simulation",
            "visualization": "iFlag_visualization",
        }
        for flag_k, native_k in flag_map.items():
            if flag_k in flags and flags[flag_k] is not None:
                native[native_k] = int(flags[flag_k])

    # Section 5: paths
    paths = raw.get("paths", {})
    if isinstance(paths, dict) and paths:
        path_map = {
            "workspace_input": "sWorkspace_input",
            "workspace_output": "sWorkspace_output",
            "workspace_data": "sWorkspace_data",
            "workspace_project": "sWorkspace_project",
            "workspace_bin": "sWorkspace_bin",
            "mesh_boundary": "sFilename_mesh_boundary",
            "river_network_vector": "sFilename_river_network_vector",
            "river_network_raster": "sFilename_river_network_raster",
            "watershed_boundary_vector": "sFilename_watershed_boundary_vector",
            "watershed_boundary_raster": "sFilename_watershed_boundary_raster",
            "coastline_vector": "sFilename_coastline_vector",
            "coastline_raster": "sFilename_coastline_raster",
            "lake_boundary_vector": "sFilename_lake_boundary_vector",
            "lake_boundary_raster": "sFilename_lake_boundary_raster",
            "dam_vector": "sFilename_dam_vector",
            "dam_raster": "sFilename_dam_raster",
            "city_vector": "sFilename_city_vector",
            "city_raster": "sFilename_city_raster",
            "mesh_netcdf": "sFilename_mpas_mesh_netcdf",
            "mpas_mesh_netcdf": "sFilename_mpas_mesh_netcdf",
            "jigsaw_mesh_netcdf": "sFilename_jigsaw_mesh_netcdf",
            "coastline_boundary": "sFilename_coastline_boundary",
            "spatial_reference": "sFilename_spatial_reference",
            "dem": "sFilename_raster",
            "basins": "sFilename_basins",
            "mesh": "sFilename_mesh_configuration",
            "mesh_configuration": "sFilename_mesh_configuration",
            "jigsaw_configuration": "sFilename_jigsaw_configuration",
            "dggrid": "sFilename_dggrid",
            "flowline_info": "flowline_info",
            "mesh_info": "sFilename_mesh_info",
            "elevation": "sFilename_elevation",
            "model_configuration": "sFilename_model_configuration",
        }
        for path_k, native_k in path_map.items():
            if path_k in paths and paths[path_k] is not None:
                native[native_k] = _select_platform_path(paths[path_k])

        # Also support direct sFilename_ / sWorkspace_ in paths
        for k, v in paths.items():
            if k.startswith("sFilename_") or k.startswith("sWorkspace_"):
                native[k] = _select_platform_path(v)

    # Section 6: basins (inline list or single dict of basin specifications)
    basins = raw.get("basins") or raw.get("aBasin")
    if basins:
        if isinstance(basins, dict):
            basins = [basins]
        if isinstance(basins, list):
            compiled_basins = [_normalize_basin_dict(b) for b in basins if isinstance(b, dict)]
            native["aBasin"] = compiled_basins
            native["nOutlet"] = len(compiled_basins)
            if len(compiled_basins) > 1:
                native["iFlag_multiple_outlet"] = 1

    # Section 7: jigsaw
    jigsaw = raw.get("jigsaw")
    if isinstance(jigsaw, dict) and jigsaw:
        native["jigsaw"] = jigsaw

    # Section 8: preprocessing (optional coastline / land-ocean mask & river reconciliation)
    preprocessing = raw.get("preprocessing")
    wf_section = workflow if isinstance(workflow, dict) else {}
    prep_dict = dict(preprocessing) if isinstance(preprocessing, dict) else {}
    if "preprocess_coastline" in prep_dict and prep_dict["preprocess_coastline"] is not None:
        native["iFlag_preprocess_coastline"] = int(bool(prep_dict["preprocess_coastline"]))
    elif "preprocess_coastline" in wf_section and wf_section["preprocess_coastline"] is not None:
        native["iFlag_preprocess_coastline"] = int(bool(wf_section["preprocess_coastline"]))

    if prep_dict or native.get("iFlag_preprocess_coastline", 1) == 1:
        res_section = resolutions if isinstance(resolutions, dict) else {}
        paths_section = paths if isinstance(paths, dict) else {}
        for res_key in ("ocean_km", "land_km", "coastline_km"):
            if res_key in res_section and res_key not in prep_dict:
                prep_dict[res_key] = res_section[res_key]
        for path_key in ("naturalearth_land", "region_geometry"):
            if path_key in paths_section and path_key not in prep_dict:
                prep_dict[path_key] = _select_platform_path(paths_section[path_key])
        native["aConfig_preprocessing"] = prep_dict

    # Optional inline mesh specification (standalone PyEarthMesh YAML dict)
    inline_mesh = raw.get("mesh")
    if isinstance(inline_mesh, dict) and inline_mesh:
        native["mesh_config"] = _compile_mesh_section(inline_mesh)
        if "sMesh_type" in native["mesh_config"] and "mesh_type" not in wf_section:
            native["sMesh_type"] = str(native["mesh_config"]["sMesh_type"]).lower()
    elif isinstance(raw.get("mesh_config"), dict):
        native["mesh_config"] = dict(raw["mesh_config"])

    # Date normalization
    if not native.get("sDate"):
        pDate = datetime.datetime.today()
        native["sDate"] = f"{pDate.year:04d}" + f"{pDate.month:02d}" + f"{pDate.day:02d}"

    # Carry forward config_file reference if present
    if "config_file" in raw:
        native["config_file"] = raw["config_file"]
        native["sFilename_model_configuration"] = str(raw["config_file"])

    return native


def load_workflow_config(filename: str | Path) -> dict[str, Any]:
    """Load a workflow YAML file, apply defaults, and resolve paths.

    Features:
        - Format: YAML (.yaml, .yml) with inline/block comments (#)
        - Directory discovery (checks for default YAML configuration names)
        - Extensionless stem resolution (.yaml -> .yml)
        - Relative path resolution against config file location
        - Platform-specific path mapping resolution (Linux, Darwin, Windows, default)
    """
    resolved_path = _resolve_config_path(filename)
    raw_dict = _parse_config_file(resolved_path)

    if not isinstance(raw_dict, dict):
        raise ValueError(f"Configuration in {resolved_path} must be a dictionary / mapping object")

    allowed_top_level = {
        "workflow",
        "resolutions",
        "region",
        "flags",
        "paths",
        "basins",
        "mesh",
        "mesh_config",
        "jigsaw",
        "preprocessing",
        "aBasin",
        "config_file",
    } | set(DEFAULT_FLOWLINE_CONFIG)
    unknown_sections = set(raw_dict) - allowed_top_level
    if unknown_sections:
        raise ValueError(
            f"Unknown top-level configuration section(s): " f"{', '.join(sorted(unknown_sections))}"
        )

    raw_dict["config_file"] = resolved_path

    # Compile into native dictionary
    config = compile_workflow(raw_dict)

    # Resolve relative paths relative to the configuration file directory
    base_dir = resolved_path.parent
    path_keys = [
        "sWorkspace_input",
        "sWorkspace_output",
        "sWorkspace_data",
        "sWorkspace_project",
        "sWorkspace_bin",
        "sFilename_spatial_reference",
        "sFilename_raster",
        "sFilename_mpas_mesh_netcdf",
        "sFilename_mpas_mesh_netcdf",
        "sFilename_jigsaw_mesh_netcdf",
        "sFilename_mesh_boundary",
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
        "sFilename_coastline_boundary",
        "sFilename_basins",
        "sFilename_mesh_configuration",
        "sFilename_jigsaw_configuration",
        "sFilename_dggrid",
    ]

    for key in path_keys:
        val = config.get(key)
        if val and isinstance(val, str):
            config[key] = _resolve_path_value(val, base_dir)

    # If inline basins are present, resolve relative paths inside each basin
    if "aBasin" in config and isinstance(config["aBasin"], list):
        basin_path_keys = [
            "sFilename_dam",
            "sFilename_flowline_filter",
            "sFilename_flowline_raw",
            "sFilename_flowline_topo",
            "sWorkspace_output_basin",
        ]
        for b in config["aBasin"]:
            if isinstance(b, dict):
                for bk in basin_path_keys:
                    b_val = b.get(bk)
                    if b_val and isinstance(b_val, str):
                        b[bk] = _resolve_path_value(b_val, base_dir)

    # If external basins file is referenced and nOutlet wasn't explicitly configured, inspect basin count
    workflow_raw = (
        raw_dict.get("workflow", {}) if isinstance(raw_dict.get("workflow"), dict) else {}
    )
    if (
        config.get("sFilename_basins")
        and not workflow_raw.get("outlets")
        and not workflow_raw.get("nOutlet")
    ):
        basin_file = Path(config["sFilename_basins"])
        if basin_file.suffix.lower() not in (".yaml", ".yml"):
            raise ValueError(
                f"Unsupported basin configuration file format {basin_file.suffix!r} for {basin_file}. "
                "Only YAML (.yaml, .yml) files are supported."
            )
        if basin_file.is_file():
            basin_records = BasinConfigManager.load_config(basin_file)
            if isinstance(basin_records, list) and len(basin_records) > 0:
                config["nOutlet"] = len(basin_records)
                if len(basin_records) > 1:
                    config["iFlag_multiple_outlet"] = 1

    # If external standalone mesh YAML is referenced, load & compile it via pyearthmesh
    if config.get("sFilename_mesh_configuration"):
        mesh_file = Path(config["sFilename_mesh_configuration"])
        if mesh_file.suffix.lower() not in (".yaml", ".yml"):
            raise ValueError(
                f"Unsupported mesh configuration file format {mesh_file.suffix!r} for {mesh_file}. "
                "Only YAML (.yaml, .yml) files are supported."
            )
        if mesh_file.is_file():
            from pyearthmesh.config.config_manager import (
                load_workflow_config as load_mesh_workflow_config,
            )

            mesh_raw = load_mesh_workflow_config(mesh_file)
            mesh_compiled = _compile_mesh_section(mesh_raw)
            config["mesh_config"] = mesh_compiled
            if "sMesh_type" in mesh_compiled and "mesh_type" not in workflow_raw:
                config["sMesh_type"] = str(mesh_compiled["sMesh_type"]).lower()
            res_raw = raw_dict.get("resolutions", {})
            if (
                "dResolution_meter" in mesh_compiled
                and not (isinstance(res_raw, dict) and "meter" in res_raw)
                and "dResolution_meter" not in raw_dict
            ):
                config["dResolution_meter"] = float(mesh_compiled["dResolution_meter"])
        else:
            raise FileNotFoundError(f"Mesh configuration file does not exist: {mesh_file}")

    return config


def dump_workflow_config(
    config: dict[str, Any],
    filename: str | Path,
) -> None:
    """Dump a configuration dictionary to a YAML file."""
    _dump_config_file(config, Path(filename))


# ==============================================================================
# Model Loading & Workflow Factory
# ==============================================================================


def load_configuration(
    sFilename_configuration_in: str | Path,
    iFlag_standalone_in: int | None = 1,
    iFlag_create_directory_in: int | None = None,
    iCase_index_in: int | None = None,
    iResolution_index_in: int | None = None,
    dResolution_degree_in: float | None = None,
    dResolution_meter_in: float | None = None,
    sMesh_type_in: str | None = None,
    sModel_in: str | None = "pyflowline",
    sDate_in: str | None = None,
    sDggrid_type_in: str | None = None,
    sWorkspace_output_in: str | Path | None = None,
    **kwargs: Any,
):
    """Read a PyFlowline model configuration from YAML.

    Supports:
        - YAML (.yaml / .yml) with comments (#)
        - Extensionless file paths and directory paths
        - Two-tier sectioned specification or legacy flat dictionary
        - Runtime parameter overrides

    Args:
        sFilename_configuration_in (str or Path): Path to configuration file or directory
        iFlag_standalone_in (int, optional): Standalone mode flag. Defaults to 1.
        iFlag_create_directory_in (int, optional): Directory creation flag.
        iCase_index_in (int, optional): Case index override.
        iResolution_index_in (int, optional): Resolution index override.
        dResolution_degree_in (float, optional): Resolution in degrees override.
        dResolution_meter_in (float, optional): Resolution in meters override.
        sMesh_type_in (str, optional): Mesh type override.
        sModel_in (str, optional): Model name override.
        sDate_in (str, optional): Simulation date override.
        sDggrid_type_in (str, optional): DGGRID type override.
        sWorkspace_output_in (str or Path, optional): Output workspace override.

    Returns:
        flowlinecase | None: Configured flowlinecase object ready for simulation.
    """
    resolved_path = _resolve_config_path(sFilename_configuration_in)

    if not resolved_path.is_file():
        print(f"{sFilename_configuration_in} does not exist")
        return None

    # Load configuration (handles YAML comments, relative paths, platform paths)
    aConfig: dict[str, Any] = load_workflow_config(resolved_path)

    from pyflowline.classes.pycase import flowlinecase

    # Apply runtime argument overrides
    if iCase_index_in is not None:
        aConfig["iCase_index"] = int(iCase_index_in)

    if iResolution_index_in is not None:
        aConfig["iResolution_index"] = int(iResolution_index_in)

    if iFlag_standalone_in is not None:
        aConfig["iFlag_standalone"] = int(iFlag_standalone_in)

    if sMesh_type_in is not None:
        aConfig["sMesh_type"] = str(sMesh_type_in).lower()

    if sDggrid_type_in is not None:
        aConfig["sDggrid_type"] = str(sDggrid_type_in)

    if sModel_in is not None:
        aConfig["sModel"] = str(sModel_in)

    if sDate_in is not None:
        aConfig["sDate"] = str(sDate_in)

    if dResolution_degree_in is not None:
        aConfig["dResolution_degree"] = float(dResolution_degree_in)

    if dResolution_meter_in is not None:
        aConfig["dResolution_meter"] = float(dResolution_meter_in)

    if sWorkspace_output_in is not None:
        aConfig["sWorkspace_output"] = str(sWorkspace_output_in)

    for k, v in kwargs.items():
        if v is not None:
            if k not in DEFAULT_FLOWLINE_CONFIG and k not in aConfig:
                raise ValueError(f"Unknown override parameter: {k!r}")
            aConfig[k] = v

    sWorkspace_output = aConfig.get("sWorkspace_output", "./output")
    try:
        Path(sWorkspace_output).mkdir(parents=True, exist_ok=True)
    except Exception as exc:
        print(f"Warning: Could not create output workspace {sWorkspace_output}: {exc}")

    aConfig["sFilename_model_configuration"] = str(resolved_path)

    oPyflowline = flowlinecase(aConfig, iFlag_create_directory_in=iFlag_create_directory_in)
    return oPyflowline


def create_workflow(config_or_path: str | Path | dict[str, Any] | WorkflowSpec, **kwargs):
    """Factory function: load configuration and return an instantiated flowlinecase."""
    from pyflowline.classes.pycase import flowlinecase

    if isinstance(config_or_path, (str, Path)):
        return load_configuration(config_or_path, **kwargs)
    elif isinstance(config_or_path, dict):
        if "workflow" in config_or_path or "resolutions" in config_or_path:
            config = compile_workflow(config_or_path)
        else:
            config = config_or_path.copy()
    elif isinstance(config_or_path, WorkflowSpec):
        config = compile_workflow(config_or_path)
    else:
        raise TypeError("config_or_path must be a path string, Path, or dictionary")

    # Apply any kwargs overrides
    for k, v in kwargs.items():
        config[k] = v

    iFlag_create_directory = kwargs.get("iFlag_create_directory_in", None)
    return flowlinecase(config, iFlag_create_directory_in=iFlag_create_directory)


class BasinConfigManager:
    """Configuration manager for basin objects using YAML."""

    @staticmethod
    def get_default_config():
        """Returns a dictionary with all default basin configuration values."""
        return DEFAULT_BASIN_CONFIG.copy()

    @staticmethod
    def create_template_config(basin_id=1, custom_values=None):
        """Create a configuration dictionary for a basin with default values."""
        config = BasinConfigManager.get_default_config()
        config["lBasinID"] = basin_id

        sWorkspace_input = Path.cwd()
        config["sFilename_dam"] = str(sWorkspace_input / config["sFilename_dam"])
        config["sFilename_flowline_filter"] = str(
            sWorkspace_input / config["sFilename_flowline_filter"]
        )
        config["sFilename_flowline_raw"] = str(sWorkspace_input / config["sFilename_flowline_raw"])
        config["sFilename_flowline_topo"] = str(
            sWorkspace_input / config["sFilename_flowline_topo"]
        )

        sWorkspace_output = Path.cwd()
        basin_folder = f"{basin_id:09d}"
        config["sWorkspace_output_basin"] = str(sWorkspace_output / basin_folder)

        if custom_values:
            for key, value in custom_values.items():
                if isinstance(value, Path):
                    value = str(value)
                config[key] = value

        return config

    @staticmethod
    def create_multiple_basins(sFilename_basins, nBasin, custom_values=None):
        """Generate configuration for multiple basins and save to a YAML file."""
        from pyflowline.classes.basin import pybasin

        sFilename_basins_path = Path(sFilename_basins).expanduser().resolve()
        sFilename_basins_path.parent.mkdir(parents=True, exist_ok=True)

        aBasin_out = []
        basin_dicts = []
        for i in range(nBasin):
            aConfig_basin = BasinConfigManager.create_template_config(
                basin_id=i + 1, custom_values=custom_values
            )
            pBasin = pybasin(aConfig_basin, iFlag_create_directory_in=0)
            aBasin_out.append(pBasin)
            basin_dicts.append(json.loads(pBasin.tojson()))

        _dump_config_file(basin_dicts, sFilename_basins_path)

        return aBasin_out

    @staticmethod
    def load_config(filename: str | Path) -> list[dict[str, Any]] | dict[str, Any]:
        """Load basin configuration from a YAML file."""
        resolved = _resolve_config_path(
            filename,
            candidates=("basins.yaml", "basins.yml"),
        )
        data = _parse_config_file(resolved)
        if isinstance(data, list):
            return [_normalize_basin_dict(b) for b in data]
        if isinstance(data, dict):
            return _normalize_basin_dict(data)
        return data

    @staticmethod
    def dump_config(config: Any, filename: str | Path) -> None:
        """Dump basin configuration to a YAML file."""
        _dump_config_file(config, Path(filename))


class FlowlineConfigManager:
    """Configuration manager for PyFlowline using YAML."""

    @staticmethod
    def get_default_config():
        """Returns a dictionary with all default configuration values."""
        return DEFAULT_FLOWLINE_CONFIG.copy()

    @staticmethod
    def create_template_config(output_filename, custom_values=None):
        """Create a YAML configuration file with default values, optionally customized."""
        config = FlowlineConfigManager.get_default_config()
        config["sWorkspace_input"] = str(Path.cwd())
        config["sWorkspace_output"] = str(Path.cwd())
        config["sFilename_model_configuration"] = str(output_filename)

        if custom_values:
            for key, value in custom_values.items():
                if isinstance(value, Path):
                    value = str(value)
                config[key] = value

        dest = Path(output_filename).expanduser().resolve()
        dest.parent.mkdir(parents=True, exist_ok=True)

        _dump_config_file(config, dest)

        return config

    @staticmethod
    def load_config(filename: str | Path) -> dict[str, Any]:
        """Load PyFlowline configuration from a YAML file."""
        return load_workflow_config(filename)

    @staticmethod
    def dump_config(config: dict[str, Any], filename: str | Path) -> None:
        """Dump PyFlowline configuration to a YAML file."""
        dump_workflow_config(config, filename)


class JigsawConfigManager:
    """Configuration manager for JIGSAW using YAML serialization."""

    @staticmethod
    def get_default_config():
        """Returns a dictionary with all default JIGSAW configuration values."""
        return {
            "ncolumn_space": 360,
            "nrow_space": 180,
            "dSpac_value": 100.0,
            "iFlag_geom": False,
            "iFlag_spac": False,
            "iFlag_init": False,
            "iFlag_opts": False,
            "iFlag_spac_ocean": False,
            "iFlag_spac_land": True,
            "iFlag_geom_dam": False,
            "iFlag_spac_dam": False,
            "iFlag_geom_city": False,
            "iFlag_spac_city": False,
            "iFlag_geom_river_network": False,
            "iFlag_spac_river_network": False,
            "iFlag_geom_coastline": False,
            "iFlag_spac_coastline": False,
            "iFlag_geom_watershed_boundary": False,
            "iFlag_spac_watershed_boundary": False,
            "iFlag_geom_lake_boundary": False,
            "iFlag_spac_lake_boundary": False,
            "dResolution_land": 45.0,
            "dResolution_dam": 4.0,
            "dResolution_city": 4.0,
            "dResolution_river_network": 4.0,
            "dResolution_coastline": 4.0,
            "dResolution_watershed_boundary": 4.0,
            "dResolution_lake_boundary": 4.0,
            "geom_mshID": "ellipsoid-mesh",
            "spac_mshID": "ellipsoid-grid",
            "FULL_SPHERE_RADIUS": 6371.0,
            "dhdx_lim": 0.25,
            "sFilename_dam_vector": None,
            "sFilename_dam_raster": None,
            "sFilename_city_vector": None,
            "sFilename_city_raster": None,
            "sFilename_river_network_vector": None,
            "sFilename_river_network_raster": None,
            "sFilename_coastline_vector": None,
            "sFilename_coastline_raster": None,
            "sFilename_watershed_boundary_vector": None,
            "sFilename_watershed_boundary_raster": None,
            "sFilename_lake_boundary_vector": None,
            "sFilename_lake_boundary_raster": None,
            "hfun_hmax": float("inf"),
            "hfun_hmin": 0.0,
            "hfun_scal": "absolute",
            "mesh_dims": 2,
            "bisection": -1,
            "optm_qlim": 0.95,
            "optm_iter": 32,
            "optm_qtol": 1.0e-05,
            "mesh_rad2": 1.5,
            "mesh_rad3": 2.0,
            "mesh_eps1": 0.333,
            "mesh_eps2": 0.333,
            "mesh_top": 1,
            "mesh_iter": 3,
            "verbosity": 0,
            "geom_file": None,
            "hfun_file": None,
            "mesh_file": None,
            "mesh_kern": "delfront",
            "optm_kern": "odt+dqdx",
            "geom_feat": True,
            "mesh_type": "euclidean-mesh",
            "output_formats": ["vtk", "gmsh"],
        }

    @staticmethod
    def create_template_config(output_filename, custom_values=None):
        """Create a JIGSAW configuration file in YAML."""
        config = JigsawConfigManager.get_default_config()
        if custom_values:
            for key, value in custom_values.items():
                if isinstance(value, Path):
                    value = str(value)
                config[key] = value

        dest = Path(output_filename).expanduser().resolve()
        dest.parent.mkdir(parents=True, exist_ok=True)

        _dump_config_file(config, dest)
        return config

    @staticmethod
    def load_config(filename: str | Path) -> dict[str, Any]:
        """Load a JIGSAW configuration from a YAML file."""
        resolved = _resolve_config_path(
            filename,
            candidates=("jigsaw.yaml", "jigsaw.yml"),
        )
        return _parse_config_file(resolved)

    @staticmethod
    def dump_config(config: dict[str, Any], filename: str | Path) -> None:
        """Dump a JIGSAW configuration to a YAML file."""
        _dump_config_file(config, Path(filename))


def create_basin_configuration(
    filename: str | Path,
    n_basins: int = 1,
    custom_values: dict[str, Any] | None = None,
):
    """Generate a basin YAML configuration file."""
    return BasinConfigManager.create_multiple_basins(
        filename, n_basins, custom_values=custom_values
    )


def create_jigsaw_configuration(filename: str | Path, **kwargs: Any) -> dict[str, Any]:
    """Generate a JIGSAW YAML configuration file."""
    return JigsawConfigManager.create_template_config(filename, custom_values=kwargs)


def create_configuration(
    filename: str | Path,
    mesh_type: str = "hexagon",
    case_index: int = 1,
    date: str | None = None,
    resolution_meter: float = 5000.0,
    resolution_degree: float = 0.5,
    region_name: str = "susquehanna",
    workspace_input: str | Path | None = None,
    workspace_output: str | Path | None = None,
    n_outlets: int = 1,
    sectioned: bool = True,
    **kwargs: Any,
) -> dict[str, Any]:
    """Generate a PyFlowline YAML configuration file.

    Supports:
        - YAML (.yaml / .yml): human-friendly, sectioned (default) or flat format
        - Automatic creation of accompanying basin YAML configuration file
    """
    dest_path = Path(filename).expanduser().resolve()
    ext = dest_path.suffix.lower()
    if ext not in (".yaml", ".yml"):
        raise ValueError(
            f"Unsupported configuration file format {ext!r} for {dest_path}. "
            "Only YAML (.yaml, .yml) files are supported."
        )
    dest_path.parent.mkdir(parents=True, exist_ok=True)

    unknown_kwargs = set(kwargs) - set(DEFAULT_FLOWLINE_CONFIG)
    if unknown_kwargs:
        raise ValueError(f"Unknown configuration parameter(s): {', '.join(sorted(unknown_kwargs))}")

    sFilename_basins = str(dest_path.parent / f"{dest_path.stem}_basins.yaml")
    create_basin_configuration(sFilename_basins, n_outlets)

    date_str = date or datetime.datetime.today().strftime("%Y%m%d")
    ws_in = str(workspace_input) if workspace_input else str(dest_path.parent / "input")
    ws_out = str(workspace_output) if workspace_output else str(dest_path.parent / "output")

    if sectioned:
        config_data: dict[str, Any] = {
            "workflow": {
                "model": "pyflowline",
                "mesh_type": mesh_type.lower(),
                "case_index": int(case_index),
                "date": date_str,
                "job": kwargs.get("sJob", "pyflowline"),
            },
            "resolutions": {
                "degree": float(resolution_degree),
                "meter": float(resolution_meter),
                "accumulation_threshold": float(kwargs.get("dAccumulation_threshold", 100000.0)),
                "small_river": float(kwargs.get("dThreshold_small_river", 10000.0)),
            },
            "region": {
                "name": region_name,
                "bbox": {
                    "left": float(kwargs.get("dLongitude_left", -180.0)),
                    "right": float(kwargs.get("dLongitude_right", 180.0)),
                    "bottom": float(kwargs.get("dLatitude_bot", -90.0)),
                    "top": float(kwargs.get("dLatitude_top", 90.0)),
                },
            },
            "flags": {
                "create_mesh": bool(kwargs.get("iFlag_create_mesh", 1)),
                "save_mesh": bool(kwargs.get("iFlag_save_mesh", 1)),
                "simplification": bool(kwargs.get("iFlag_simplification", 1)),
                "intersect": bool(kwargs.get("iFlag_intersect", 1)),
                "flowline": bool(kwargs.get("iFlag_flowline", 1)),
                "resample_method": int(kwargs.get("iFlag_resample_method", 1)),
                "global": bool(kwargs.get("iFlag_global", 0)),
                "multiple_outlet": bool(kwargs.get("iFlag_multiple_outlet", 0)),
                "elevation_profile": bool(kwargs.get("iFlag_elevation_profile", 1)),
                "stream_burning_topology": bool(kwargs.get("iFlag_stream_burning_topology", 1)),
                "save_elevation": bool(kwargs.get("iFlag_save_elevation", 1)),
            },
            "paths": {
                "workspace_input": ws_in,
                "workspace_output": ws_out,
                "dem": str(kwargs.get("sFilename_raster", ws_in + "/dem_ext.tif")),
                "spatial_reference": str(
                    kwargs.get("sFilename_spatial_reference", ws_in + "/boundary_proj.shp")
                ),
                "mesh_netcdf": str(
                    kwargs.get("sFilename_mpas_mesh_netcdf", ws_in + "/lnd_cull_mesh.nc")
                ),
                "basins": sFilename_basins,
            },
        }
    else:
        config_data = FlowlineConfigManager.get_default_config()
        config_data["sWorkspace_input"] = ws_in
        config_data["sWorkspace_output"] = ws_out
        config_data["sFilename_model_configuration"] = str(dest_path)
        config_data["sFilename_basins"] = sFilename_basins
        config_data["sMesh_type"] = mesh_type
        config_data["iCase_index"] = case_index
        config_data["sDate"] = date_str
        config_data["dResolution_meter"] = resolution_meter
        config_data["dResolution_degree"] = resolution_degree
        config_data["sRegion"] = region_name
        config_data["nOutlet"] = n_outlets
        for k, v in kwargs.items():
            config_data[k] = v

    _dump_config_file(config_data, dest_path)
    return config_data


__all__ = [
    "DEFAULT_BASIN_CONFIG",
    "DEFAULT_FLOWLINE_CONFIG",
    "BasinConfigManager",
    "FlowlineConfigManager",
    "JigsawConfigManager",
    "WorkflowSpec",
    "compile_workflow",
    "create_basin_configuration",
    "create_configuration",
    "create_jigsaw_configuration",
    "create_workflow",
    "dump_workflow_config",
    "join_project_path",
    "load_configuration",
    "load_workflow_config",
    "package_root",
    "project_root",
]
