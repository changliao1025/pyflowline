import tempfile
import unittest
from pathlib import Path

from pyflowline.config import compile_workflow, load_workflow_config


class TestWatershedBoundaryConfig(unittest.TestCase):
    def test_compile_force_watershed_boundary_flag(self):
        compiled = compile_workflow(
            {
                "workflow": {"mesh_type": "hexagon"},
                "flags": {"force_watershed_boundary": True},
                "paths": {"watershed_boundary_vector": "./watershed.geojson"},
            }
        )
        self.assertEqual(compiled["iFlag_force_watershed_boundary"], 1)
        self.assertEqual(compiled["sFilename_watershed_boundary_vector"], "./watershed.geojson")

    def test_load_yaml_and_meshcase_fallback(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            wb_path = tmp / "watershed.geojson"
            wb_path.write_text(
                '{"type": "FeatureCollection", "features": [{"type": "Feature", '
                '"properties": {}, "geometry": {"type": "Polygon", "coordinates": '
                "[[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]]}}]}",
                encoding="utf-8",
            )
            cfg_path = tmp / "pyflowline_config.yaml"
            cfg_path.write_text(
                "workflow:\n"
                "  mesh_type: hexagon\n"
                "flags:\n"
                "  force_watershed_boundary: true\n"
                "  flowline: false\n"
                "paths:\n"
                "  watershed_boundary_vector: ./watershed.geojson\n",
                encoding="utf-8",
            )

            compiled = load_workflow_config(cfg_path)
            self.assertEqual(compiled["iFlag_force_watershed_boundary"], 1)
            self.assertEqual(
                compiled["sFilename_watershed_boundary_vector"], str(wb_path.resolve())
            )

            from pyearthmesh.classes.meshcase import MeshCase

            mc_top = MeshCase({"sFilename_watershed_boundary_vector": str(wb_path)})
            self.assertEqual(mc_top.watershed_boundary_vector, str(wb_path))

            mc_jigsaw = MeshCase(
                {"aConfig_jigsaw": {"sFilename_watershed_boundary_vector": str(wb_path)}}
            )
            self.assertEqual(mc_jigsaw.watershed_boundary_vector, str(wb_path))

            from pyflowline.classes.pycase import flowlinecase

            case = flowlinecase(
                {
                    "sDate": "20261229",
                    "sWorkspace_output": str(tmp / "out"),
                    "iFlag_flowline": 0,
                    "iFlag_force_watershed_boundary": 1,
                    "mesh_config": {
                        "aConfig_jigsaw": {"sFilename_watershed_boundary_vector": str(wb_path)}
                    },
                },
                iFlag_create_directory_in=1,
            )
            self.assertEqual(case.iFlag_force_watershed_boundary, 1)
            self.assertEqual(case.pMesh_case.watershed_boundary_vector, str(wb_path))


if __name__ == "__main__":
    unittest.main()
