import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from pyflowline.config.config_manager import compile_workflow


class TestPreprocessMeshConfigAndCase(unittest.TestCase):
    def test_compile_workflow_extracts_preprocessing(self):
        spec = {
            "workflow": {
                "model": "pyflowline",
                "mesh_type": "mpas",
                "preprocess_coastline": True,
            },
            "resolutions": {
                "ocean_km": 80.0,
                "land_km": 20.0,
                "coastline_km": 10.0,
            },
            "paths": {
                "workspace_output": "./out",
                "region_geometry": "./region.geojson",
            },
            "preprocessing": {
                "island_area_multiplier": 5.0,
                "reconcile_rivers": True,
                "rasterize": False,
            },
        }
        compiled = compile_workflow(spec)
        self.assertEqual(compiled["iFlag_preprocess_coastline"], 1)
        prep = compiled["aConfig_preprocessing"]
        self.assertEqual(prep["ocean_km"], 80.0)
        self.assertEqual(prep["land_km"], 20.0)
        self.assertEqual(prep["coastline_km"], 10.0)
        self.assertEqual(prep["island_area_multiplier"], 5.0)
        self.assertEqual(prep["region_geometry"], "./region.geojson")

    def test_compile_workflow_defaults_process_coastline_to_1_and_allows_false(self):
        default_compiled = compile_workflow(
            {"workflow": {"model": "pyflowline", "mesh_type": "mpas"}}
        )
        self.assertEqual(default_compiled["iFlag_preprocess_coastline"], 1)

        disabled_compiled = compile_workflow(
            {
                "workflow": {"model": "pyflowline", "mesh_type": "mpas"},
                "preprocessing": {"preprocess_coastline": False},
            }
        )
        self.assertEqual(disabled_compiled["iFlag_preprocess_coastline"], 0)

    def test_compile_workflow_only_runs_jigsaw_when_flag_true(self):
        with_section_only = compile_workflow(
            {
                "workflow": {"model": "pyflowline", "mesh_type": "mpas"},
                "jigsaw": {"dResolution_land": 45.0},
            }
        )
        self.assertEqual(with_section_only["iFlag_run_jigsaw"], 0)

        with_flag_false = compile_workflow(
            {
                "workflow": {"model": "pyflowline", "mesh_type": "mpas"},
                "flags": {"run_jigsaw": False},
                "jigsaw": {"dResolution_land": 45.0},
            }
        )
        self.assertEqual(with_flag_false["iFlag_run_jigsaw"], 0)

        with_flag_true = compile_workflow(
            {
                "workflow": {"model": "pyflowline", "mesh_type": "mpas"},
                "flags": {"run_jigsaw": True},
                "jigsaw": {"dResolution_land": 45.0},
            }
        )
        self.assertEqual(with_flag_true["iFlag_run_jigsaw"], 1)

    def test_preprocess_mesh_updates_coastline_and_jigsaw(self):
        from pyflowline.classes.pycase import flowlinecase

        with tempfile.TemporaryDirectory() as tmpdir:
            river_file = Path(tmpdir) / "rivers_simplified.geojson"
            river_file.write_text("{}", encoding="utf-8")

            basin_mock = MagicMock()
            basin_mock.sFilename_flowline_simplified = str(river_file)

            from pyearthmesh.classes.meshcase import MeshCase

            case = flowlinecase.__new__(flowlinecase)
            case.sWorkspace_output = tmpdir
            case.aBasin = [basin_mock]
            case.pMesh_case = MeshCase(
                {
                    "sWorkspace_output": tmpdir,
                    "iFlag_land_ocean_mask": 1,
                    "iFlag_preprocess_coastline": 1,
                    "aConfig_jigsaw": {"dResolution_ocean": 100.0, "dResolution_land": 50.0},
                    "aConfig_preprocessing": {"coastline_km": 10.0},
                }
            )

            expected = {
                "coastline_vector": str(Path(tmpdir) / "coast.geojson"),
                "coastline_raster": "",
                "nrow_space": 2160,
                "ncolumn_space": 4320,
            }

            with patch(
                "pyearthmesh.utility.coastline.preprocess_coastline.preprocess_coastline_and_land_ocean_mask",
                return_value=expected,
            ) as mock_prep:
                result = case.preprocess_mesh()

            mock_prep.assert_called_once()
            _, kwargs = mock_prep.call_args
            self.assertEqual(kwargs["river_network_vector"], [str(river_file)])
            self.assertFalse(kwargs["rasterize"])
            self.assertEqual(result, expected)
            self.assertEqual(
                case.pMesh_case.config["sFilename_coastline_boundary"],
                expected["coastline_vector"],
            )
            jigsaw_cfg = case.pMesh_case.config["aConfig_jigsaw"]
            self.assertEqual(jigsaw_cfg["sFilename_coastline_vector"], expected["coastline_vector"])
            self.assertTrue(jigsaw_cfg["iFlag_geom_coastline"])
            self.assertNotIn("sFilename_coastline_raster", jigsaw_cfg)


if __name__ == "__main__":
    unittest.main()
