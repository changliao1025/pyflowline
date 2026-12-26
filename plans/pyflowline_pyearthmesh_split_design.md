# Design Doc: Further Splitting `pyflowline` and `pyearthmesh`

This document tracks the current boundary between `pyflowline` and `pyearthmesh` and outlines a phased plan to move remaining mesh-only logic out of `pyflowline`.

> Coastline interface details are tracked in [coastline_interface_matrix.md](file:///Users/changliao/workspace/python/pyearthmesh/plans/coastline_interface_matrix.md) in `pyearthmesh`.

---

## 1. Ownership Principles

| Package | Single Responsibility |
| :--- | :--- |
| **`pyflowline`** | Basin/watershed setup, river flowline preprocessing & simplification, flowline–mesh intersection, conceptual topology reconstruction, and case-level workflow orchestration. |
| **`pyearthmesh`** | Mesh configuration & validation (`aConfig_mesh`, JIGSAW/DGGRID settings), mesh binary discovery, mesh/coastline boundary conversion, DEM/CRS lookup, coastline/land–ocean preprocessing, and mesh generation (`generate_mesh`). |

**Rule of thumb:** `pyflowline` may depend on `pyearthmesh`, never the reverse. `pyflowline` passes plain paths/parameters (e.g., `aConfig_mesh`, `sWorkspace_output`, `river_network_vector` list) into `pyearthmesh` using **explicit inputs and return values (Option B)** rather than mutating `flowlinecase` in place.

---

## 2. Current State

### Already in `pyearthmesh`
- `convert_boundary_to_vector(...)` in [convert_boundary_to_vector.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/utility/conversion/convert_boundary_to_vector.py) (old `pyflowline/formats/convert_boundary_to_vector.py` and re-export removed)
- `preprocess_mesh_boundaries(...)` in [preprocess_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/preprocess_mesh.py) (called at [pycase.py:513](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L513); `pyflowline_convert_mesh_boundary_to_vector` and its alias removed)
- `set_boundary_based_on_dem(...)` in [preprocess_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/preprocess_mesh.py) (`pyflowline_set_boundary_based_on_dem` removed from `pycase.py`)
- `resolve_reference_projection(...)` in [preprocess_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/preprocess_mesh.py) (`hexagon`/`square` CRS lookup blocks removed from `pycase.py`)
- `setup_mesh_binaries(self.aConfig_mesh)` in [generate_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/generate_mesh.py) (called with `self.aConfig_mesh` dict at [pycase.py:527](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L527))
- `check_mesh_parameters(self.aConfig_mesh, strict=False)` in [generate_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/generate_mesh.py#L280) (includes non-global `hexagon`/`square` CRS lookup, `dggrid` user binary check, and DEM boundary fallback; `pyflowline_check_parameters` at [pycase.py:531](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L531) is now a thin 6-line wrapper)
- `generate_mesh(self.aConfig_mesh, ...)` in [generate_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/generate_mesh.py) (called with `self.aConfig_mesh` dict at [pycase.py:750](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L750))
- `preprocess_coastline_and_land_ocean_mask(...)` imported in `preprocess_mesh` ([pycase.py:641](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L641))
- Mesh-only attributes moved exclusively into `self.aConfig_mesh` (removed from `flowlinecase.__dict__`):
  - Bbox & projected corners: `dLongitude_left/right`, `dLatitude_bot/top`, `dX_*/dY_*`, `dLongitude_mean`, `dLatitude_mean`, `dResolution_degree`
  - Mesh flags & paths: `iFlag_global`, `iFlag_mesh_boundary`, `iFlag_run_jigsaw`, `sFilename_spatial_reference`, `sFilename_dggrid`, `sFilename_dggrid_configuration`, `sFilename_jigsaw_configuration`, `sFilename_dem`, `sFilename_mesh_boundary_geojson`, `sFilename_coastline_boundary_geojson`, `sWorkspace_jigsaw`, `sWorkspace_dggrid`, `pProjection_reference`, `aConfig_jigsaw`, `aConfig_preprocessing`

### Still Living in `pyflowline`
| Item | Location | Why it belongs in `pyearthmesh` |
| :--- | :--- | :--- |
| `preprocess_mesh` orchestration & JIGSAW dict mutation | [pycase.py:641](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L641) | Reads `aConfig_preprocessing` / `aConfig_jigsaw` resolution defaults and mutates `jigsaw_cfg` keys (`sFilename_coastline_vector`, `iFlag_geom_coastline`, `nrow_space`, `ncolumn_space`, `sFilename_coastline_raster`, `iFlag_spac_coastline`). |
| JIGSAW simplified-river handoff | [pycase.py:624-635](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L624-L635) | Mutates `aConfig_mesh["aConfig_jigsaw"]["sFilename_river_network_vector"]` inside `pyflowline_flowline_simplification`. |
| JIGSAW MPAS `invert_mesh.nc` path update | [pycase.py:756-761](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L756-L761) | Updates `aConfig_mesh["sFilename_mpas_mesh_netcdf"]` after `generate_mesh`. |
| `aConfig_jigsaw` lake boundary fallback | [pycase.py:1018](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L1018) | Reads `aConfig_mesh["aConfig_jigsaw"]["sFilename_lake_boundary_vector"]` directly from `pycase.py`. |
| Mesh-only config defaults & `_hpc.py` check | [config_manager.py:84-85](file:///Users/changliao/workspace/python/pyflowline/pyflowline/config/config_manager.py#L84-L85), [L530-L531](file:///Users/changliao/workspace/python/pyflowline/pyflowline/config/config_manager.py#L530-L531), [_hpc.py:114](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/_hpc.py#L114) | `iFlag_run_jigsaw`, `iFlag_run_dggrid` are mesh-backend details. |
| Mesh class imports in `pycase.py` & `formats/` | [pycase.py:27-32](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L27-L32), [convert_coordinates.py:2-7](file:///Users/changliao/workspace/python/pyflowline/pyflowline/formats/convert_coordinates.py#L2-L7), [convert_attributes.py:2-6](file:///Users/changliao/workspace/python/pyflowline/pyflowline/formats/convert_attributes.py#L2-L6) | Direct coupling to `pydggrid`, `pyhexagon`, `pylatlon`, `pympas`, `pysquare`, `pytin`. |

---

## 3. Target Architecture

```mermaid
flowchart LR
    subgraph PF["pyflowline (Hydrology & Topology)"]
        YAML["Case YAML"] --> CM["config_manager.py"]
        CM --> Case["flowlinecase"]
        Case --> Basin["pybasin / flowline simplification"]
        Case --> Intersect["Flowline–mesh intersection"]
    end

    subgraph PEM["pyearthmesh (Mesh Domain)"]
        MeshPrep["Boundary & CRS prep\n(convert_boundary_to_vector,\npreprocess_mesh_boundaries,\nset_boundary_based_on_dem,\nresolve_reference_projection)"]
        MeshBin["setup_mesh_binaries &\ncheck_mesh_parameters"]
        MeshGen["generate_mesh\n(JIGSAW / DGGRID / MPAS / Hex / ...)"]
    end

    Case -- "aConfig_mesh + river_network_vector paths" --> MeshPrep
    Case -- "aConfig_mesh" --> MeshBin
    Case -- "aConfig_mesh" --> MeshGen
    MeshPrep -- "dict (paths, bbox/corners, CRS)" --> Case
    MeshGen -- "aCell + sFilename_mesh" --> Intersect
```

---

## 4. Phased Migration Plan

### Phase 1: Boundary, DEM, CRS & `aConfig_mesh` Cleanup *(Done)*
- Moved `convert_boundary_to_vector` to `pyearthmesh/utility/conversion/convert_boundary_to_vector.py`.
- Added `preprocess_mesh_boundaries`, `set_boundary_based_on_dem`, and `resolve_reference_projection` in `pyearthmesh/meshes/preprocess_mesh.py`.
- Moved non-global `hexagon`/`square` CRS lookup, `dggrid` user-binary check, and DEM-boundary resolution into `check_mesh_parameters(self.aConfig_mesh, strict=False)`.
- Switched `setup_mesh_binaries` and `generate_mesh` calls in `pycase.py` to pass `self.aConfig_mesh`.
- Removed mesh-only attributes (bbox, projected corners, backend paths/dicts, `pProjection_reference`, `sFilename_dem`, etc.) from `flowlinecase.__dict__`.

### Phase 2: Move `preprocess_mesh` Orchestration into `pyearthmesh` *(Done)*
- Added `preprocess_mesh_coastline(mesh_config, output_workspace, river_network_vector=None, preprocessing_config=None)` in [preprocess_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/preprocess_mesh.py) (exported from `pyearthmesh.meshes`).
- `pycase.py`'s `preprocess_mesh()` now only collects basin river vector paths and delegates to `preprocess_mesh_coastline(...)`.
- Updated `tests/test_preprocess_mesh.py` to use `case.aConfig_mesh`.

### Phase 3: Clean Up Remaining `aConfig_jigsaw` / Backend Leaks in `pycase.py` *(Done)*
- Added `update_jigsaw_river_network(mesh_config, sFilename_river_network)` and `get_lake_boundary_vector(mesh_config)` in [preprocess_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/preprocess_mesh.py) so `pycase.py` no longer reaches into `aConfig_jigsaw` keys directly.
- Moved the JIGSAW MPAS `invert_mesh.nc` update into `generate_mesh(...)` ([generate_mesh.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/generate_mesh.py)).
- Updated `_hpc.py:114` to check `self.sMesh_type == "dggrid" or int(self.aConfig_mesh.get("iFlag_run_dggrid", 0)) == 1`.
- Moved flat mesh-only defaults into `DEFAULT_MESH_CONFIG` in [pyearthmesh/config/config_manager.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/config/config_manager.py) and merged them into `DEFAULT_FLOWLINE_CONFIG`.

### Phase 4: Narrow Direct Mesh Class Imports *(Partially Done)*
- Removed all 6 direct `pyearthmesh.classes.*` imports (`pydggrid`, `pyhexagon`, `pylatlon`, `pympas`, `pysquare`, `pytin`) from `pycase.py`'s JSON encoder (replaced with `if hasattr(obj, "lCellID"): return obj.lCellID`).
- Deferred `pyflowline/formats/convert_coordinates.py` and `pyflowline/formats/convert_attributes.py`: the files in `pyearthmesh/utility/conversion/` have different return/class APIs (`pypolygon` / `pyearthmesh.classes.vertex` vs. `pyearthriver.classes.vertex` / `edge`). Reconciling those APIs is a separate follow-up.

### Phase 5: OOP Orchestration via `MeshCase(BaseCase)` *(Done)*
Similar to how `pyhexwatershed` drives `flowlinecase`, introduce a single concrete `MeshCase(BaseCase)` in [meshcase.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/classes/meshcase.py) covering all mesh types (`hexagon`, `square`, `latlon`, `mpas`, `dggrid`, `tin`, `cubicsphere`, `healpix`, `rhealpix`):

- **Owns `self.config`:** all mesh-only config, flags, bbox, projected corners, CRS (`pProjection_model`, `pProjection_reference`), backend paths (`sWorkspace_jigsaw`, `sWorkspace_dggrid`), and nested `aConfig_jigsaw`.
- **Lifecycle methods on `MeshCase`:**
  - `check_parameters(strict=False)` — delegates to `check_mesh_parameters(self.config, strict=strict)`
  - `preprocess(output_workspace=None, river_network_vector=None)` — delegates to `preprocess_mesh_coastline(...)`
  - `setup()` — runs `check_parameters()`, `preprocess_mesh_boundaries(...)`, and `setup_mesh_binaries(self.config)`
  - `update_river_network(path)` — delegates to `update_jigsaw_river_network(...)`
  - `lake_boundary_vector` property — delegates to `get_lake_boundary_vector(self.config)`
  - `run(iFlag_antarctic_in=None, iFlag_arctic_in=None)` — delegates to `generate_mesh(self.config, ...)` and returns `aCell`
- **`flowlinecase` integration:** replace `self.aConfig_mesh` + direct `pyearthmesh.meshes.*` function imports with a single `self.pMesh_case = MeshCase(aConfig_in)`.

### Phase 6: Standalone `mesh.yaml` Configuration (`paths.mesh` / inline `mesh:`) *(Done)*
Mirror the existing `paths.basins` / inline `basins:` pattern so `pyflowline` cases can point to a standalone `pyearthmesh` YAML file:

- **Two supported forms in `case.yaml`:**
  1. `paths.mesh: ./mesh.yaml` (recommended for real runs — reusable standalone with `pyearthmesh` or shared across multiple `pyflowline` cases).
  2. Inline `mesh:` dict (convenient for small tests/examples).
- **Resolution & compilation:**
  - `load_workflow_config()` resolves `sFilename_mesh_configuration` relative to `case.yaml`, checks it is `.yaml`/`.yml`, and loads it via `pyearthmesh.config.config_manager.load_workflow_config(...)` so relative paths inside `mesh.yaml` resolve relative to `mesh.yaml`'s directory.
  - Compiles using `pyearthmesh.config.config_manager.compile_workflow(...)` for mesh types registered in `pyearthmesh` (`mpas`, `latlon`, `healpix`, `rhealpix`, `isea`), or falls back to `pyflowline`'s `compile_workflow(...)` for other mesh types (`hexagon`, `square`, `dggrid`, `tin`) and flat dicts.
  - Stores the compiled dict under `config["mesh_config"]` and mirrors `sMesh_type` / `dResolution_meter` onto top-level `config` for `pyflowline` display/HPC helpers.
- **Shared runtime overrides:** `flowlinecase.__init__` passes `aConfig_in.get("mesh_config") or aConfig_in` to `MeshCase(...)` and always overrides `sWorkspace_output`, `iFlag_standalone`, `iMesh_type`, and `sMesh_type` so mesh outputs stay inside the case directory.
- **Minimal example:**
  ```yaml
  # case.yaml
  workflow:
    model: pyflowline
    case_index: 1
    date: "20220110"
    region: susquehanna
    standalone: true
  flags:
    simplification: true
    intersect: true
  paths:
    workspace_output: ../output
    basins: ./basins.yaml
    mesh: ./mesh.yaml
  ```

### Phase 7: Mesh-Resolution Geometric Conditioning in Step 2 (`min_edge_length_*`) *(In Progress)*
When `pyflowline` drives `pyearthmesh` across two steps—Step 1 (`pyflowline` hydrological river simplification) and Step 2 (`pyearthmesh` mesh generation, e.g. JIGSAW)—`pyflowline` only passes feature vector paths (no resolution or minimum-edge-length parameters). Because per-feature resolutions already live in `pyearthmesh`'s `mesh.yaml` (`aConfig_jigsaw` / `aConfig_preprocessing`), **`pyearthmesh` owns the per-feature `min_edge_length_*` settings** and conditions each active feature vector one by one inside the mesh workspace (never mutating Step 1's files):

| Feature | Active Flag(s) | YAML Resolution Key | YAML Min Edge Length Key (m) | Conditioning Algorithm | Output Alignment |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **River network** (polylines) | `iFlag_geom_river_network` / `iFlag_spac_river_network` | `dResolution_river_network` (km) | `min_edge_length_river_network` | `pyearthriver.enforce_min_edge_length` | Conditioned vector → `geom.msh` + re-rasterized river spacing raster |
| **Coastline** (polygons) | `iFlag_geom_coastline` / `iFlag_spac_coastline` | `dResolution_coastline` (km) | `min_edge_length_coastline` | `pyearthmesh.utility.geometry.enforce_min_edge_length_polygon` | Conditioned vector → `geom.msh` + `convert_vector_to_global_raster` + `create_coastline_raster_buffer` |
| **Watershed boundary** (polygons) | `iFlag_geom_watershed_boundary` / `iFlag_spac_watershed_boundary` | `dResolution_watershed_boundary` (km) | `min_edge_length_watershed_boundary` | `enforce_min_edge_length_polygon` | Conditioned vector → `geom.msh` + watershed spacing raster |
| **Lake boundary** (polygons) | `iFlag_geom_lake_boundary` / `iFlag_spac_lake_boundary` | `dResolution_lake_boundary` (km) | `min_edge_length_lake_boundary` | `enforce_min_edge_length_polygon` | Conditioned vector → `geom.msh` + lake spacing raster |

- **Defaulting rule:** Each `min_edge_length_<feature>` lives in `mesh.yaml` (`aConfig_preprocessing`). When omitted (`None`), `pyearthmesh` can either skip conditioning or derive it from the corresponding `dResolution_<feature>` (km) already defined in `mesh.yaml`; `pyflowline` never needs to pass or know about these thresholds.

```mermaid
flowchart LR
    S1["Step 1: pyflowline\nPass all raw/simplified feature vectors\n(read-only, resolution-independent)"] --> Dispatch{"Step 2: pyearthmesh\nFor each active iFlag_spac_* / iFlag_geom_*"}
    Dispatch --> RCond["River network\nenforce_min_edge_length(dResolution_river_network)"]
    Dispatch --> CCond["Coastline\nextend_land_mask_to_rivers -> merge_features\n-> enforce_min_edge_length_polygon(dResolution_coastline)"]
    Dispatch --> WCond["Watershed & Lake boundaries\nenforce_min_edge_length_polygon(dResolution_*)"]
    RCond --> Rast["Rasterize each conditioned vector\ninto its JIGSAW spacing raster"]
    CCond --> Rast
    WCond --> Rast
    RCond --> J["JIGSAW: geom.msh + spac.msh"]
    CCond --> J
    WCond --> J
    Rast --> J
```

- **Implementation checklist:**
  1. **Coastline conditioning in Step 2 (`pyearthmesh`) *(Done)*:** Wired optional `min_edge_length_meter` into [preprocess_coastline_and_land_ocean_mask()](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/utility/coastline/preprocess_coastline.py) (running [enforce_min_edge_length_polygon.py](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/utility/geometry/enforce_min_edge_length_polygon.py) after `merge_features()` and before rasterization/buffering, tracked in `preprocess_cache_manifest.json`) and forwarded it in [preprocess_mesh_coastline()](file:///Users/changliao/workspace/python/pyearthmesh/pyearthmesh/meshes/preprocess_mesh.py).
  2. **Per-feature conditioning loop in `pyearthmesh` *(Planned)*:** Condition river network (`pyearthriver.enforce_min_edge_length`), watershed boundary, and lake boundary (`enforce_min_edge_length_polygon`) in the mesh workspace based on each feature's `iFlag_spac_*` / `iFlag_geom_*` and `dResolution_*`, and rasterize each conditioned vector when its `iFlag_spac_*` is enabled.
  3. **JIGSAW alignment *(Planned)*:** Wire all conditioned vectors and rasters into `aConfig_jigsaw` via `MeshCase.preprocess()`.
  4. **Spacing floor rule of thumb:** Keep JIGSAW's `hfun_hmin` $\le$ finest target `dResolution_*` (e.g. `2 km` floor for `5 km` coastline/river density) so local geometric refinement has room to conform without producing micro-slivers.

---

## 5. Resolved Decisions

1. **Where should `convert_boundary_to_vector` live?** *Resolved:* `pyearthmesh/utility/conversion/convert_boundary_to_vector.py`; `pyflowline` (`basin.py`) imports it directly from `pyearthmesh`.
2. **Return values vs. mutating `self`:** *Resolved:* **Option B (explicit inputs and return values)**—new `pyearthmesh` helpers take plain config/paths and return explicit `dict` / `tuple` results rather than mutating `flowlinecase` in place.
3. **`sFilename_coastline_boundary` ownership:** *Resolved:* stays in `pyearthmesh` (`aConfig_mesh` only—no `flowlinecase.sFilename_coastline_boundary` attribute).
4. **Missing `sFilename_coastline_boundary` fallback:** Handled by `check_mesh_parameters` in `pyearthmesh` (no silent fallback to `sFilename_mesh_boundary`).
5. **Where does mesh minimum-edge-length conditioning happen?** *Resolved:* in Step 2 (`pyearthmesh` mesh preprocessing) on workspace copies of Step 1's river network and the merged coastline, followed by single-pass rasterization of both conditioned vectors so `geom.msh` and `spac.msh` remain aligned.
