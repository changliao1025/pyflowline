"""Unit tests for the unified YAML-only configuration API in pyflowline.

Tests verify:
- Parsing YAML workflow, basin, and JIGSAW configs with comments
- Auto-discovery of extensions (.yaml, .yml) and directories
- Rejection of legacy .json configuration files with ValueError
- Loading all repository example/input YAML configurations
- Inline basin specifications inside YAML case files
- Runtime parameter overrides via load_configuration
- Template generation (create_configuration, create_basin_configuration, create_jigsaw_configuration)
- Removal of all backward-compatibility aliases and module shims
"""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

import pyflowline
from pyflowline.config import (
    BasinConfigManager,
    FlowlineConfigManager,
    JigsawConfigManager,
    create_basin_configuration,
    create_configuration,
    create_jigsaw_configuration,
    create_workflow,
    dump_workflow_config,
    join_project_path,
    load_configuration,
    load_workflow_config,
    package_root,
    project_root,
)
from pyflowline.config.config_manager import _dump_config_file, _parse_config_file


class TestYAMLConfiguration(unittest.TestCase):
    """Test suite for unified YAML-only configuration loading, compiling, and exporting."""

    def test_yaml_case_loading_with_comments(self):
        """Test loading a case YAML file containing inline and block comments."""
        yaml_content = """# Top-level case comment
workflow:
  date: "20230101" # Simulation date
  mesh_type: hexagon # Target mesh family
  case_index: 3
  model: pyflowline
  standalone: true
  debug: false

# Grid resolutions
resolutions:
  degree: 0.25 # Resolution in degrees
  meter: 25000.0 # Resolution in meters
  accumulation_threshold: 50000.0
  small_river_threshold: 5000.0

# Geographic bounds
region:
  bbox:
    left: -78.0 # West
    right: -75.0 # East
    bottom: 40.0 # South
    top: 42.0 # North
  outlet:
    longitude: -76.5
    latitude: 40.5

# Execution flags
flags:
  create_mesh: true
  save_mesh: true
  simplification: true
  intersect: true
  use_mesh_dem: false

paths:
  workspace_output: ./test_output
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            yaml_path = Path(tmpdir) / "case_config.yaml"
            yaml_path.write_text(yaml_content, encoding="utf-8")

            config = load_workflow_config(yaml_path)
            self.assertEqual(config["sMesh_type"], "hexagon")
            self.assertEqual(config["iCase_index"], 3)
            self.assertEqual(config["sDate"], "20230101")
            self.assertEqual(config["dResolution_degree"], 0.25)
            self.assertEqual(config["dResolution_meter"], 25000.0)
            self.assertEqual(config["dLongitude_left"], -78.0)
            self.assertEqual(config["dLongitude_right"], -75.0)
            self.assertEqual(config["dLatitude_bot"], 40.0)
            self.assertEqual(config["dLatitude_top"], 42.0)
            self.assertEqual(config["dLongitude_outlet_degree"], -76.5)
            self.assertEqual(config["dLatitude_outlet_degree"], 40.5)
            self.assertEqual(config["iFlag_create_mesh"], 1)
            self.assertEqual(config["iFlag_standalone"], 1)

    def test_yaml_basin_loading_with_comments(self):
        """Test loading a basin YAML file containing comments and friendly structure."""
        yaml_content = """# Basin specification
- id: 1 # Main basin
  outlet:
    longitude: -76.0093
    latitude: 39.4620
  accumulation_threshold: 100000.0
  small_river_threshold: 10000.0
  flags:
    dam: 0
    debug: 1
    disconnected: 0
  paths:
    dam: ./dams.csv
    flowline_filter: ./flowline.geojson
    flowline_raw: ./allflowline.shp
    flowline_topo: ./flowline.csv
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            basin_path = Path(tmpdir) / "basins.yaml"
            basin_path.write_text(yaml_content, encoding="utf-8")

            basins = BasinConfigManager.load_config(basin_path)
            self.assertEqual(len(basins), 1)
            b = basins[0]
            self.assertEqual(b["lBasinID"], 1)
            self.assertAlmostEqual(b["dLongitude_outlet_degree"], -76.0093)
            self.assertAlmostEqual(b["dLatitude_outlet_degree"], 39.4620)
            self.assertEqual(b["dAccumulation_threshold"], 100000.0)
            self.assertEqual(b["dThreshold_small_river"], 10000.0)
            self.assertEqual(b["iFlag_dam"], 0)
            self.assertEqual(b["iFlag_debug"], 1)
            self.assertEqual(b["sFilename_flowline_filter"], "./flowline.geojson")

    def test_json_configuration_rejected(self):
        """Test that loading, dumping, or generating .json configuration files raises ValueError."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            json_path = tmp_path / "legacy_config.json"
            json_path.write_text('{"sMesh_type": "hexagon"}', encoding="utf-8")

            with self.assertRaises(ValueError):
                _parse_config_file(json_path)

            with self.assertRaises(ValueError):
                load_workflow_config(json_path)

            with self.assertRaises(ValueError):
                load_configuration(json_path)

            with self.assertRaises(ValueError):
                _dump_config_file({"sMesh_type": "hexagon"}, tmp_path / "out.json")

            with self.assertRaises(ValueError):
                dump_workflow_config({"sMesh_type": "hexagon"}, tmp_path / "out2.json")

            with self.assertRaises(ValueError):
                create_configuration(tmp_path / "template.json")

            # Extensionless lookup should not resolve to .json
            with self.assertRaises(FileNotFoundError):
                load_workflow_config(tmp_path / "legacy_config")

    def test_inline_basins_in_case_yaml(self):
        """Test defining basins directly inline within the case YAML file."""
        yaml_content = """workflow:
  mesh_type: square
  case_index: 2
  date: "20240101"

resolutions:
  degree: 0.1
  meter: 10000.0

region:
  bbox:
    left: -77.0
    right: -76.0
    bottom: 40.0
    top: 41.0

paths:
  workspace_output: ./out

basins:
  - id: 1
    outlet:
      longitude: -76.5
      latitude: 40.5
    accumulation_threshold: 80000.0
    paths:
      flowline_filter: ./stream.geojson
  - id: 2
    outlet:
      longitude: -76.8
      latitude: 40.8
    accumulation_threshold: 90000.0
    paths:
      flowline_filter: ./stream2.geojson
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            yaml_path = Path(tmpdir) / "case_with_inline_basins.yaml"
            yaml_path.write_text(yaml_content, encoding="utf-8")

            case = load_configuration(yaml_path)
            self.assertIsNotNone(case)
            self.assertEqual(case.sMesh_type, "square")
            self.assertEqual(case.nOutlet, 2)
            self.assertEqual(len(case.aBasin), 2)
            self.assertEqual(case.aBasin[0].lBasinID, 1)
            self.assertEqual(case.aBasin[1].lBasinID, 2)
            self.assertAlmostEqual(case.aBasin[0].dLongitude_outlet_degree, -76.5)
            self.assertAlmostEqual(case.aBasin[1].dLongitude_outlet_degree, -76.8)

    def test_extensionless_and_directory_discovery(self):
        """Test auto-discovery of .yaml / .yml and directory configurations."""
        with tempfile.TemporaryDirectory() as tmpdir:
            case_dir = Path(tmpdir) / "my_case"
            case_dir.mkdir()
            config_file = case_dir / "workflow_config.yaml"
            config_file.write_text(
                "workflow:\n  mesh_type: latlon\nresolutions:\n  degree: 0.5\n",
                encoding="utf-8",
            )

            cfg1 = load_workflow_config(case_dir)
            self.assertEqual(cfg1["sMesh_type"], "latlon")

            stem_path = case_dir / "workflow_config"
            cfg2 = load_workflow_config(stem_path)
            self.assertEqual(cfg2["sMesh_type"], "latlon")

    def test_load_repository_yaml_configs(self):
        """Test that all repository Susquehanna and Huanghe YAML configs load cleanly."""
        repo_root = Path(__file__).resolve().parent.parent
        susq_dir = repo_root / "data" / "susquehanna" / "input"
        for mesh in ("latlon", "hexagon", "square", "mpas"):
            yaml_path = susq_dir / f"pyflowline_susquehanna_{mesh}.yaml"
            self.assertTrue(yaml_path.is_file(), f"Missing {yaml_path}")
            cfg = load_workflow_config(yaml_path)
            self.assertEqual(cfg["sMesh_type"], mesh)
            self.assertIn("sWorkspace_output", cfg)

            self.assertFalse((susq_dir / f"pyflowline_susquehanna_{mesh}.json").exists())

        self.assertFalse((susq_dir / "pyflowline_susquehanna_basins.json").exists())
        self.assertFalse((susq_dir / "jigsaw.json").exists())

        jigsaw_cfg = JigsawConfigManager.load_config(susq_dir / "jigsaw.yaml")
        self.assertEqual(jigsaw_cfg["geom_mshID"], "ellipsoid-mesh")

        huanghe_yaml = repo_root / "examples" / "huanghe" / "pyflowline_huanghe_mpas.yaml"
        if huanghe_yaml.is_file():
            cfg_hh = load_workflow_config(huanghe_yaml)
            self.assertEqual(cfg_hh["sMesh_type"], "mpas")

    def test_runtime_parameter_overrides(self):
        """Test overriding configuration parameters at runtime without modifying disk file."""
        yaml_content = """workflow:
  mesh_type: hexagon
  case_index: 1

resolutions:
  degree: 0.5
  meter: 50000.0

paths:
  workspace_output: ./old_output
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            cfg_path = Path(tmpdir) / "test_override.yaml"
            cfg_path.write_text(yaml_content, encoding="utf-8")

            case = load_configuration(
                cfg_path,
                case_index=5,
                workspace_output="./new_output",
                resolution_meter=25000.0,
                iFlag_create_directory_in=0,
            )
            self.assertIsNotNone(case)
            self.assertEqual(case.iCase_index, 5)
            self.assertEqual(case.dResolution_meter, 25000.0)
            self.assertIn("new_output", case.sWorkspace_output)

    def test_two_file_workflow_with_multiple_basins(self):
        """Test two-file workflow: case YAML referencing a separate basin YAML with multiple basins."""
        basin_yaml_content = """# Two basins in separate basin YAML
- id: 1
  outlet:
    longitude: 119.1729
    latitude: 37.7687
  accumulation_threshold: 100000.0
- id: 2
  outlet:
    longitude: 118.5000
    latitude: 36.8000
  accumulation_threshold: 50000.0
"""
        case_yaml_content = """workflow:
  mesh_type: mpas
  case_index: 1
  date: "20261101"

resolutions:
  meter: 3000.0

region:
  bbox:
    left: 95.0
    right: 120.0
    bottom: 32.0
    top: 42.0

paths:
  workspace_output: ./test_output
  basins: ./external_basins.yaml
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            basin_path = tmp_path / "external_basins.yaml"
            basin_path.write_text(basin_yaml_content, encoding="utf-8")

            case_path = tmp_path / "case_workflow.yaml"
            case_path.write_text(case_yaml_content, encoding="utf-8")

            cfg = load_workflow_config(case_path)
            self.assertEqual(cfg["nOutlet"], 2)
            self.assertEqual(cfg["iFlag_multiple_outlet"], 1)

            case = load_configuration(case_path, iFlag_create_directory_in=0)
            self.assertEqual(case.nOutlet, 2)
            self.assertEqual(len(case.aBasin), 2)
            self.assertEqual(case.aBasin[0].lBasinID, 1)
            self.assertEqual(case.aBasin[1].lBasinID, 2)
            self.assertAlmostEqual(case.aBasin[0].dLongitude_outlet_degree, 119.1729)
            self.assertAlmostEqual(case.aBasin[1].dLongitude_outlet_degree, 118.5000)

    def test_template_creation_and_yaml_export(self):
        """Test creating YAML configurations and exporting from flowlinecase."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            out_case_yaml = tmp_path / "exported_case.yaml"
            out_basin_yaml = tmp_path / "exported_basin.yaml"

            case_cfg = FlowlineConfigManager.create_template_config(
                out_case_yaml,
                custom_values={"sMesh_type": "hexagon", "iCase_index": 2},
            )
            self.assertIsNotNone(case_cfg)
            self.assertTrue(out_case_yaml.is_file())

            basins = BasinConfigManager.create_multiple_basins(out_basin_yaml, 2)
            self.assertEqual(len(basins), 2)
            self.assertTrue(out_basin_yaml.is_file())

            reloaded_case = load_workflow_config(out_case_yaml)
            self.assertEqual(reloaded_case["sMesh_type"], "hexagon")
            self.assertEqual(reloaded_case["iCase_index"], 2)

            tmpl_yaml = tmp_path / "template_hexagon.yaml"
            tmpl_data = create_configuration(
                tmpl_yaml,
                mesh_type="square",
                case_index=4,
                resolution_meter=12000.0,
                date="20260101",
                workspace_input=tmp_path / "in",
                workspace_output=tmp_path / "out",
                use_mesh_dem=True,
            )
            self.assertTrue(tmpl_yaml.is_file())
            self.assertTrue((tmp_path / "template_hexagon_basins.yaml").is_file())
            self.assertEqual(tmpl_data["workflow"]["mesh_type"], "square")
            self.assertEqual(tmpl_data["workflow"]["case_index"], 4)
            self.assertTrue(tmpl_data["flags"]["use_mesh_dem"])

            extra_basins_yaml = tmp_path / "standalone_basins.yaml"
            created_basins = create_basin_configuration(extra_basins_yaml, n_basins=3)
            self.assertEqual(len(created_basins), 3)
            self.assertTrue(extra_basins_yaml.is_file())

            jigsaw_yaml = tmp_path / "standalone_jigsaw.yaml"
            jigsaw_data = create_jigsaw_configuration(jigsaw_yaml, optm_iter=64)
            self.assertTrue(jigsaw_yaml.is_file())
            self.assertEqual(jigsaw_data["optm_iter"], 64)

            from pyflowline.classes.pycase import flowlinecase

            oCase = flowlinecase(reloaded_case, iFlag_create_directory_in=0)
            oCase.aBasin = basins

            case_export_file = tmp_path / "case_method_export.yaml"
            basin_export_file = tmp_path / "basin_method_export.yaml"

            oCase.export_config(case_export_file)
            self.assertTrue(case_export_file.is_file())

            oCase.export_basin_config(basin_export_file)
            self.assertTrue(basin_export_file.is_file())

            with self.assertRaises(ValueError):
                oCase.export_config(tmp_path / "bad_export.json")

    def test_strict_validation_and_env_var_expansion(self):
        """Test unknown section/kwarg rejection, non-YAML extension rejection, and $VAR expansion."""
        import os

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)

            # Unknown top-level section raises ValueError
            bad_section = tmp_path / "bad_section.yaml"
            bad_section.write_text("path:\n  workspace_output: ./out\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                load_workflow_config(bad_section)

            # Non-YAML extensions rejected
            toml_path = tmp_path / "config.toml"
            toml_path.write_text("", encoding="utf-8")
            with self.assertRaises(ValueError):
                load_workflow_config(toml_path)
            with self.assertRaises(ValueError):
                create_configuration(tmp_path / "bad.txt")
            with self.assertRaises(ValueError):
                dump_workflow_config({"sMesh_type": "hexagon"}, tmp_path / "bad.toml")

            # Unknown kwargs rejected in create_configuration and load_configuration
            with self.assertRaises(ValueError):
                create_configuration(tmp_path / "good.yaml", bogus_param=123)

            valid_yaml = tmp_path / "valid.yaml"
            valid_yaml.write_text(
                "workflow:\n  mesh_type: hexagon\npaths:\n  workspace_output: $TEST_PF_OUT/sub\n",
                encoding="utf-8",
            )
            os.environ["TEST_PF_OUT"] = str(tmp_path / "expanded")
            try:
                cfg = load_workflow_config(valid_yaml)
                self.assertEqual(
                    cfg["sWorkspace_output"],
                    str((tmp_path / "expanded" / "sub").resolve()),
                )
            finally:
                os.environ.pop("TEST_PF_OUT", None)

            with self.assertRaises(ValueError):
                load_configuration(valid_yaml, bogus_override=999)

            # Child .json basins file raises ValueError
            bad_child = tmp_path / "bad_child.yaml"
            bad_child.write_text(
                "workflow:\n  mesh_type: hexagon\npaths:\n  basins: ./basins.json\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                load_workflow_config(bad_child)

    def test_canonical_config_api_and_no_legacy_aliases(self):
        """Verify canonical pyflowline.config API and absence of backward-compatibility aliases."""
        root = project_root()
        self.assertTrue(root.is_dir())
        self.assertTrue((root / "setup.py").exists() or (root / "pyproject.toml").exists())
        self.assertTrue(package_root().is_dir())
        self.assertTrue(join_project_path("pyflowline", "config").is_dir())

        self.assertIs(pyflowline.config.load_configuration, load_configuration)
        self.assertIs(pyflowline.config.create_configuration, create_configuration)
        self.assertIs(pyflowline.config.create_workflow, create_workflow)
        self.assertIs(pyflowline.config.load_workflow_config, load_workflow_config)

        # Ensure legacy module shims and duplicate aliases were removed
        self.assertNotIn("pyflowline.configuration", sys.modules)
        for removed in (
            "create_model_configuration",
            "load_pyflowline_config",
            "dump_pyflowline_config",
            "pyflowline_read_configuration_file",
            "pyflowline_project_root",
            "pyflowline_package_root",
            "path_manager",
            "change_config_key_value",
            "change_config_keys_values",
        ):
            self.assertFalse(
                hasattr(pyflowline.config, removed), f"Legacy alias remains: {removed}"
            )


if __name__ == "__main__":
    unittest.main()
