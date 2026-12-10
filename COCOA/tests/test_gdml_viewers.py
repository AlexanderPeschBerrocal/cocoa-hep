"""Dependency-free checks for GDML transforms and generated HTML."""

import json
from pathlib import Path
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "util"))
import gdml_viewer as viewer
import gdml_viewer_lazy as lazy


class ViewerTests(unittest.TestCase):
    def test_frame_rotation(self):
        placement = ET.fromstring('<physvol><position x="10" unit="cm"/>'
                                 '<rotation z="90" unit="deg"/></physvol>')
        point = viewer.transform_point(viewer.placement_matrix(placement), (2, 0, 0))
        for actual, expected in zip(point, (100, -2, 0)):
            self.assertAlmostEqual(actual, expected)

    def test_named_transforms_in_both_viewers(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "fixture.gdml"
            path.write_text('''<gdml><define>
              <position name="p" x="10" unit="cm"/>
              <rotation name="r" z="90" unit="deg"/></define>
              <solids><box name="worldBox" x="1000" y="1000" z="1000"/>
              <box name="box" x="4" y="2" z="6"/></solids>
              <structure><volume name="world"><materialref ref="Galactic"/>
              <solidref ref="worldBox"/><physvol name="placed"><volumeref ref="boxLV"/>
              <positionref ref="p"/><rotationref ref="r"/></physvol></volume>
              <volume name="boxLV"><materialref ref="G4_Si"/><solidref ref="box"/>
              </volume></structure><setup><world ref="world"/></setup></gdml>''')
            scene = viewer.GDMLSceneBuilder(path, "fast", False, False, 100, 10000).build()
            expected = (99, -2, -3, 101, 2, 3)
            for actual, target in zip(scene["meta"]["bbox"], expected):
                self.assertAlmostEqual(actual, target)
            builder = lazy.LazyGDMLSceneBuilder(path, "fast", False, False, 100, 10000, chunk_vertices=10000)
            builder.build_chunks()
            for actual, target in zip(builder.global_bbox_min + builder.global_bbox_max, expected):
                self.assertAlmostEqual(actual, target)

    def test_missing_reference_is_an_error(self):
        placement = ET.fromstring('<physvol><positionref ref="missing"/></physvol>')
        with self.assertRaisesRegex(ValueError, "Missing GDML position reference"):
            viewer.placement_matrix(placement, {})

    def test_html_script_boundary(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "viewer.html"
            scene = {"meta": {"source": "fixture.gdml", "warnings": ['</script><script>alert("test")</script>']}}
            viewer.write_html(scene, output)
            content = output.read_text()
            self.assertNotIn('</script><script>alert', content)
            embedded = content.split("const SCENE = ", 1)[1].split(";\n", 1)[0]
            self.assertEqual(json.loads(embedded), scene)


if __name__ == "__main__":
    unittest.main()
