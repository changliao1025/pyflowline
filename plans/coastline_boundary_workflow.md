# Coastline & Mesh Boundary Workflow (`pycase.py`)

This document maps the control flow, state transitions, and warning messages for `sFilename_mesh_boundary`, `sFilename_coastline_boundary`, `iFlag_land_ocean_mask`, and `coastline_vector` across [config_manager.py](file:///Users/changliao/workspace/python/pyflowline/pyflowline/config/config_manager.py) and [pycase.py](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py).

---

## 1. Activity Flowchart (Current Behavior)

```mermaid
flowchart TD
    Start(["Load YAML via config_manager.py"]) --> MapYAML["Map paths.mesh_boundary -> sFilename_mesh_boundary\nMap paths.coastline_boundary -> sFilename_coastline_boundary\nMap paths.naturalearth_land / land_vector -> aConfig_preprocessing\nMap flags.run_jigsaw -> iFlag_run_jigsaw (default 0; NOT forced by jigsaw section)\nMap flags.land_ocean_mask -> iFlag_land_ocean_mask"]

    MapYAML --> InitCase["pyflowline.__init__()"]
    InitCase --> SetJigsaw["Set iFlag_run_jigsaw from aConfig_in (default 0)\nSet iFlag_process_coastline (default 1)"]
    SetJigsaw --> HasMaskFlag{"iFlag_land_ocean_mask\nexplicitly in aConfig_in?"}
    HasMaskFlag -- Yes --> UseMaskFlag["iFlag_land_ocean_mask = int(bool(aConfig_in['iFlag_land_ocean_mask']))"]
    HasMaskFlag -- No --> CheckCoastIn{"sFilename_coastline_boundary\nset AND isfile()?"}
    CheckCoastIn -- Yes --> MaskOn["iFlag_land_ocean_mask = 1"]
    CheckCoastIn -- No --> MaskOff["iFlag_land_ocean_mask = 0"]

    UseMaskFlag --> SetPaths["Set sFilename_mesh_boundary_geojson = output/mesh_boundary.geojson\nSet sFilename_coastline_boundary_geojson = output/coastline_boundary.geojson"]
    MaskOn --> SetPaths
    MaskOff --> SetPaths

    SetPaths --> Preprocess["pyflowline_preprocess()"]
    Preprocess --> CheckParams["pyflowline_check_parameters()"]

    CheckParams --> IsGlobal{"iFlag_global == 1?"}
    IsGlobal -- Yes --> AfterCheck["Proceed to coastline / mesh boundary steps"]
    IsGlobal -- No --> HasMeshBndFlag{"iFlag_mesh_boundary == 1?"}
    HasMeshBndFlag -- No --> AfterCheck
    HasMeshBndFlag -- Yes --> MeshFileExists{"isfile(sFilename_mesh_boundary)?"}
    MeshFileExists -- No --> WarnNoMesh["PRINT: 'The mesh boundary file does not exist...'"]
    WarnNoMesh --> AfterCheck
    MeshFileExists -- Yes --> CheckCoastMask{"iFlag_land_ocean_mask == 1\nAND NOT isfile(sFilename_coastline_boundary)?"}
    CheckCoastMask -- Yes --> WarnCoast["PRINT: 'The land ocean mask coastal boundary file does not exist!'\n(fallback to sFilename_mesh_boundary is commented out)"]
    CheckCoastMask -- No --> AfterCheck
    WarnCoast --> AfterCheck

    AfterCheck --> ShouldPreprocessCoast{"iFlag_process_coastline == 1\nAND iFlag_land_ocean_mask == 1?"}
    ShouldPreprocessCoast -- Yes --> RunPreprocessMesh["preprocess_mesh() [any mesh]\nCalls pyearthmesh.preprocess_coastline_and_land_ocean_mask(\n  land_vector_in = naturalearth_land or land_vector or None,\n  naturalearth_resolution = '110m' default\n)\nUpdates:\n- sFilename_coastline_boundary = result['coastline_vector']\n- sFilename_coastline_boundary_geojson = result['coastline_vector']\n- If aConfig_jigsaw is a dict: sets sFilename_coastline_vector & iFlag_geom_coastline = True"]
    ShouldPreprocessCoast -- No --> MeshBndCheck

    RunPreprocessMesh --> MeshBndCheck{"iFlag_mesh_boundary == 1?"}
    MeshBndCheck -- Yes --> ConvertMeshBnd["pyflowline_convert_mesh_boundary_to_vector()\n1. Convert sFilename_mesh_boundary -> mesh_boundary.geojson (largest polygon)\n2. If iFlag_land_ocean_mask == 1 AND raw != out:\n   If isfile(raw): convert_boundary_to_vector(raw, out)\n   Else: PRINT: 'The coastal boundary file does not exist!'"]
    MeshBndCheck -- No --> LandMaskOnly{"iFlag_land_ocean_mask == 1?"}
    LandMaskOnly -- Yes --> ConvertCoastOnly["If raw != out:\n  If isfile(raw): convert_boundary_to_vector(raw, out)\n  Else: PRINT: 'The land ocean mask coastal boundary file does not exist!'"]
    LandMaskOnly -- No --> GenMesh
    ConvertMeshBnd --> GenMesh
    ConvertCoastOnly --> GenMesh

    GenMesh(["pyflowline_mesh_generation() -> pyearthmesh.generate_mesh(self)"])
```

---

## 2. Sequence Diagram (Component Interactions)

```mermaid
sequenceDiagram
    participant YAML as YAML Config
    participant CM as config_manager.py
    participant Case as pyflowline (pycase.py)
    participant PEM as pyearthmesh
    participant Jigsaw as aConfig_jigsaw

    YAML->>CM: Load paths & flags
    Note over CM: iFlag_run_jigsaw is 1 only when<br/>flags.run_jigsaw is true (default 0).
    CM->>Case: aConfig_in (sFilename_coastline_boundary, iFlag_land_ocean_mask, aConfig_preprocessing, ...)
    Note over Case: Uses aConfig_in["iFlag_land_ocean_mask"] if provided;<br/>otherwise infers 1 iff sFilename_coastline_boundary exists.

    Case->>Case: pyflowline_check_parameters()
    alt iFlag_mesh_boundary == 1 and iFlag_land_ocean_mask == 1 and coastline missing
        Note over Case: Prints "The land ocean mask coastal boundary file does not exist!"<br/>(no fallback to sFilename_mesh_boundary)
    end

    alt iFlag_process_coastline == 1 and iFlag_land_ocean_mask == 1
        Case->>PEM: preprocess_coastline_and_land_ocean_mask(land_vector_in=naturalearth_land|land_vector|None)
        PEM-->>Case: result["coastline_vector"]
        Case->>Case: Update sFilename_coastline_boundary & sFilename_coastline_boundary_geojson
        opt aConfig_jigsaw is dict (e.g. JIGSAW enabled)
            Case->>Jigsaw: Set sFilename_coastline_vector = result["coastline_vector"], iFlag_geom_coastline = True
        end
    end

    alt iFlag_mesh_boundary == 1
        Case->>Case: pyflowline_convert_mesh_boundary_to_vector() (skips coastline if raw == out)
    else iFlag_land_ocean_mask == 1 and raw != out
        Case->>Case: convert_boundary_to_vector(sFilename_coastline_boundary, sFilename_coastline_boundary_geojson)
    end

    Case->>PEM: generate_mesh(self)
```

---

## 3. Summary of Current Behavior & Key Notes

1. **`flags.run_jigsaw` is respected ([config_manager.py:608-611](file:///Users/changliao/workspace/python/pyflowline/pyflowline/config/config_manager.py#L608-L611)):**
   - Having a non-empty `jigsaw:` section no longer forces `iFlag_run_jigsaw = 1`; JIGSAW only runs when `flags.run_jigsaw` (or `iFlag_run_jigsaw`) is enabled.
2. **`flags.land_ocean_mask` is respected ([pycase.py:415-425](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L415-L425)):**
   - `pycase.py` uses `aConfig_in["iFlag_land_ocean_mask"]` when explicitly provided, and otherwise infers `1` only if `sFilename_coastline_boundary` exists on disk.
3. **Fallback to `sFilename_mesh_boundary` is disabled ([pycase.py:936-941](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L936-L941)):**
   - When `iFlag_mesh_boundary == 1`, `iFlag_land_ocean_mask == 1`, and `sFilename_coastline_boundary` does not exist on disk, `pyflowline_check_parameters()` prints `"The land ocean mask coastal boundary file does not exist!"` (the old `self.sFilename_coastline_boundary = self.sFilename_mesh_boundary` fallback is commented out).
   - Note: because this check runs *before* `preprocess_mesh()`, it can still print even when `iFlag_process_coastline == 1` is about to generate `coastline_vector`.
4. **Coastline preprocessing is mesh-agnostic ([pycase.py:797-798](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L797-L798)):**
   - `preprocess_mesh()` runs whenever `iFlag_process_coastline == 1` and `iFlag_land_ocean_mask == 1` (without checking `iFlag_run_jigsaw`).
   - Inside `preprocess_mesh()`, `land_vector_in` checks `naturalearth_land` / `land_vector` (from `aConfig_preprocessing`); if neither is set, `pyearthmesh` falls back to Natural Earth (`naturalearth_resolution`, default `"110m"`).
5. **No redundant self-conversion ([pycase.py:807-813](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L807-L813), [L1205-L1211](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L1205-L1211)):**
   - Skips `convert_boundary_to_vector` when `os.path.abspath(sFilename_raw) == os.path.abspath(sFilename_out)`.
   - Warning messages still differ slightly between [L813](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L813) / [L939](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L939) (`"The land ocean mask coastal boundary file does not exist!"`) and [L1211](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L1211) (`"The coastal boundary file does not exist!"`).
6. **JIGSAW river network update after simplification ([pycase.py:1226-1238](file:///Users/changliao/workspace/python/pyflowline/pyflowline/classes/pycase.py#L1226-L1238)):**
   - In `pyflowline_flowline_simplification()`, when `iFlag_run_jigsaw == 1`, `aConfig_jigsaw["iFlag_geom_river_network"]` is truthy, and `aBasin[0].sFilename_flowline_simplified` exists on disk, `aConfig_jigsaw["sFilename_river_network_vector"]` is updated to that simplified flowline path.
