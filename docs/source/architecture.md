# PyFlowline Architecture Reference

`pyflowline` is a mesh-independent conceptual river-network generator and topology reconstruction package developed by Dr. Chang Liao (Pacific Northwest National Laboratory / E3SM project).

It is a member of the **PyEarthSuite** ecosystem: it consumes river primitives from `pyearthriver`, delegates mesh generation, boundary/coastline preprocessing, and mesh validation to `pyearthmesh` (via `MeshCase`), and reconstructs mesh-aware river topology for Earth system models such as HexWatershed / E3SM / MOSART.

---

## 1. Architectural Philosophy & Design Principles

PyFlowline is built around four core design principles:

1. **Clear Package Boundaries (Hydrology vs. Mesh Domain)**:
   - **`pyflowline`** owns basin/watershed setup, river flowline preprocessing & simplification, flowline–mesh intersection, conceptual topology reconstruction, and case-level workflow orchestration.
   - **`pyearthmesh`** owns mesh configuration defaults (`DEFAULT_MESH_CONFIG`), mesh-type normalization, boundary/coastline preprocessing, DEM/CRS lookup, external binary setup (`jigsaw`/`dggrid`), and mesh generation.
   - **`pyearthriver`** owns core river network primitives (`pyvertex`, `pyedge`, `pyflowline`, `pyrivergraph`).

2. **OOP Mesh Delegation via `MeshCase`**:
   - `flowlinecase` holds a single `self.pMesh_case = MeshCase(aConfig_in)` adapter rather than juggling mesh-only attributes (`dLongitude_left/right`, `dX_*/dY_*`, `pProjection_model`, `pProjection_reference`, `sFilename_coastline_boundary`, `aConfig_jigsaw`, `sWorkspace_jigsaw`, `sWorkspace_dggrid`, `dResolution_meter`, etc.).
   - All mesh validation, coastline/boundary preparation, binary setup, and mesh generation go through `self.pMesh_case` (`check_parameters()`, `setup()`, `update_river_network()`, `run()`).

3. **Zero-Alias Compositional YAML-Only Configuration**:
   - User-facing configuration uses `.yaml` / `.yml` exclusively via `pyflowline.config` (canonical 9-function API).
   - Supports 3-layer compositional YAML: `pyflowline` YAMLs reference `paths.basins` (per-basin definitions) and `paths.mesh` / `paths.mesh_configuration` (standalone `pyearthmesh` YAML), and can themselves be referenced via `paths.flowline` from `pyhexwatershed`.
   - `DEFAULT_FLOWLINE_CONFIG` merges `DEFAULT_MESH_CONFIG` from `pyearthmesh`, and `pyflowline` is the single source of truth for `DEFAULT_BASIN_CONFIG` and `pybasin` (including optional watershed fields `dAccumulation_threshold`, `dBreach_threshold`, `iFlag_endorheic`, and `lCellID_outlet` reused by `pyhexwatershed`).
   - Runtime overrides are passed in memory to `load_configuration(path, **kwargs)` rather than mutating config files on disk.

4. **Multi-Basin & Multi-Mesh Topology**:
   - Supports single- and multi-outlet domains across structured grids (`hexagon`, `square`, `latlon`, `triangular`, `cubicsphere`), spherical DGGS (`dggrid`, `healpix`, `rhealpix`, `isea`), and unstructured meshes (`mpas`, `tin`).

---

## 2. High-Level System Architecture

```mermaid
flowchart TD
    subgraph Frontend ["Configuration & Orchestration"]
        YAML["case.yaml + basins.yaml +\npaths.mesh (pyearthmesh.yaml)"]
        Caller["pyhexwatershed / User Script"]
    end

    subgraph Config ["pyflowline.config"]
        CM["config_manager.py\n(YAML-only, compile_workflow,\nload_configuration, create_workflow)"]
    end

    subgraph Core ["pyflowline.classes"]
        Case["flowlinecase (pycase.py)"]
        Basin["pybasin (basin.py)"]
        Helpers["_hpc.py, _visual.py,\n_visual_basin.py, timer.py"]
    end

    subgraph Algo ["pyflowline.algorithms"]
        Proc["process_flowline.py"]
        Simp["simplification/"]
        Inter["intersect/"]
        Aux["auxiliary/ & potentiometric/"]
    end

    subgraph Formats ["pyflowline.formats"]
        IO["read_flowline, read_mesh,\nexport_flowline, export_mesh,\nconvert_flowline_to_vector,\nconvert_coordinates, convert_attributes"]
    end

    subgraph MeshDomain ["pyearthmesh"]
        MC["MeshCase (classes/mesh_case.py)"]
        MeshDefaults["DEFAULT_MESH_CONFIG\n(config/config_manager.py)"]
    end

    subgraph RiverDomain ["pyearthriver"]
        River["pyvertex, pyedge,\npyflowline, pyrivergraph"]
    end

    YAML --> CM
    Caller --> CM
    MeshDefaults --> CM
    CM --> Case
    Case --> Basin
    Case --> Helpers
    Case --> MC
    Basin --> Algo
    Case --> Inter
    Core --> Formats
    Algo --> River
    Formats --> River
```

---

## 3. Subsystem Breakdown

### 3.1 `pyflowline.config`
YAML-only configuration management, compilation, and case factory.

| Module | Key Functions & Constants | Description |
| :--- | :--- | :--- |
| [`config_manager.py`](../../pyflowline/config/config_manager.py) | `DEFAULT_BASIN_CONFIG`, `DEFAULT_FLOWLINE_CONFIG`, `BasinConfigManager`, `FlowlineConfigManager`, `JigsawConfigManager`, `create_configuration()`, `load_configuration()`, `create_workflow()`, `load_workflow_config()`, `dump_workflow_config()`, `compile_workflow()`, `package_root()`, `project_root()`, `join_project_path()` | Canonical 9-function configuration API. Composes `paths.basins` and `paths.mesh` / `paths.mesh_configuration` (via `pyearthmesh.config.config_manager.load_workflow_config`), merges `DEFAULT_MESH_CONFIG`, owns `DEFAULT_BASIN_CONFIG` (shared with `pyhexwatershed`), and passes compiled dicts into `flowlinecase`. |

---

### 3.2 `pyflowline.classes`
Case orchestration, basin management, visualization, and HPC job generation.

| Module / Class | Key Responsibilities | Description |
| :--- | :--- | :--- |
| [`pycase.py`](../../pyflowline/classes/pycase.py) (`flowlinecase`) | `pyflowline_check_parameters()`, `pyflowline_setup()`, `pyflowline_flowline_simplification()`, `preprocess_mesh()`, `pyflowline_mesh_generation()`, `pyflowline_reconstruct_topological_relationship()`, `pyflowline_export()`, `pyflowline_run()` | Top-level case controller. Delegates all mesh state and lifecycle steps to `self.pMesh_case` (`MeshCase`). |
| [`basin.py`](../../pyflowline/classes/basin.py) (`pybasin`) | Basin flowline conversion, watershed boundary conversion, simplification, and mesh–flowline topology reconstruction | Per-basin processing unit; imports `convert_boundary_to_vector` from `pyearthmesh.utility.conversion`. |
| [`_hpc.py`](../../pyflowline/classes/_hpc.py) | Slurm script & `run_pyflowline.py` generation | Reads `dResolution_meter` and `iFlag_run_dggrid` from `self.pMesh_case.config`. |
| [`_visual.py`](../../pyflowline/classes/_visual.py), [`_visual_basin.py`](../../pyflowline/classes/_visual_basin.py) | Case- and basin-level plotting | Reads `dResolution_meter` from `self.pMesh_case.config` for plot labels. |
| [`timer.py`](../../pyflowline/classes/timer.py) (`pytimer`) | Execution timing helper | Lightweight step timing utility. |

---

### 3.3 `pyflowline.algorithms`
Core river-network algorithms organized by stage:

| Subpackage / Module | Description |
| :--- | :--- |
| `process_flowline.py` | Flowline preprocessing and normalization routines. |
| `simplification/` | River-network simplification (including `remove_returning_flowline.py`). |
| `intersect/` | Flowline–mesh intersection (`intersect_flowline_with_mesh.py`) and mesh caching (`get_mesh_cache`). |
| `auxiliary/` | Supporting river-network geometry and topology helpers. |
| `potentiometric/` | Potentiometric helper routines. |

---

### 3.4 `pyflowline.formats`
Vector/JSON/KML I/O for flowlines, vertices, and intersected meshes:

| Module | Description |
| :--- | :--- |
| `convert_flowline_to_vector.py` | Converts raw/filtered flowline files to standardized vector formats. |
| `read_flowline.py`, `read_nhdplus_flowline_shapefile.py` | Reads flowline vector datasets and NHDPlus shapefiles. |
| `export_flowline.py`, `export_vertex.py` | Exports flowlines and vertices to vector formats and JSON (`flowline_info.json`). |
| `read_mesh.py`, `export_mesh.py` | Reads mesh JSON and exports meshes to KML / `mesh_info.json`. |
| `convert_coordinates.py`, `convert_attributes.py` | Converts coordinates and attributes into cell objects (uses `pyearthriver.classes.vertex`/`edge`). |

*(Shared `convert_boundary_to_vector` now lives in `pyearthmesh.utility.conversion.convert_boundary_to_vector`.)*

---

## 4. Execution Lifecycle

```text
1. Load & Compile YAML       load_configuration("case.yaml", **overrides)
           │                 └── compile_workflow() merges DEFAULT_MESH_CONFIG + case defaults
           ▼
2. Instantiate Case          flowlinecase(aConfig_in)
           │                 ├── Creates self.pMesh_case = MeshCase(aConfig_in)
           │                 └── Builds self.aBasin = [pybasin(...), ...]
           ▼
3. Check Parameters          pyflowline_check_parameters()
           │                 └── Delegates to self.pMesh_case.check_parameters()
           ▼
4. Setup                     pyflowline_setup()
           │                 ├── Converts flowlines & watershed boundaries to vector
           │                 └── Calls self.pMesh_case.setup(river_network_vector=...)
           │                     (coastline preprocessing + boundary GeoJSONs + binaries)
           ▼
5. Simplify Flowlines        pyflowline_flowline_simplification()
           │                 └── Calls self.pMesh_case.update_river_network(simplified_path)
           ▼
6. Generate Mesh             pyflowline_mesh_generation()
           │                 ├── Calls self.aCell = self.pMesh_case.run(...)
           │                 ├── Exports GeoParquet (if configured)
           │                 └── Builds pRTree_mesh spatial index
           ▼
7. Reconstruct Topology      pyflowline_reconstruct_topological_relationship()
           │                 └── Intersects basin flowlines with mesh cells & builds connectivity
           ▼
8. Export                    pyflowline_export()
                             └── Exports mesh/flowline/basin GeoJSON, JSON, and KML outputs
```

---

## 5. Related Documentation
- [PyHexWatershed Architecture Reference](../../../pyhexwatershed/docs/source/architecture.md) — Top-level watershed orchestration and C++ solver boundary.
- [Unified Compositional YAML Configuration Architecture](../../../pyhexwatershed/docs/source/yaml_configuration_architecture.md) — End-to-end 3-layer YAML schema (`pyhexwatershed` → `pyflowline` → `pyearthmesh`).
- [PyEarthMesh Architecture Reference](../../../pyearthmesh/docs/source/architecture.md) — Mesh-domain architecture and `MeshCase` details.
- [PyEarthMesh ConfigManager Architecture](../../../pyearthmesh/docs/source/config_manager_architecture.md) — Mesh workflow config and `BaseMeshConfig` registry.
- [pyflowline_pyearthmesh_split_design.md](../../plans/pyflowline_pyearthmesh_split_design.md) — Split design doc and migration checklist.
- [two_tier_compiler_design.md](../../plans/two_tier_compiler_design.md) — Two-tier YAML compiler design.
