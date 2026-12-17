"""Dependency-free checks for GDML transforms and generated HTML."""

import json
import math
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

    def test_expressions_and_angle_units_in_both_viewers(self):
        # Issue #175: x = 2*pitch was read as 0, 100 mrad as 100 deg and a
        # rotation without unit in degrees (Geant4: rad).
        with tempfile.TemporaryDirectory() as folder:
            for rotation, angle in (('z="100" unit="mrad"', 0.1), ('z="1.5707963267948966"', math.pi / 2),
                                    ('z="pi/2"', math.pi / 2)):
                path = Path(folder) / "fixture.gdml"
                path.write_text(f'''<gdml><define><constant name="pitch" value="12"/>
                  <position name="p" x="2*pitch" y="0" z="0" unit="mm"/>
                  <rotation name="r" {rotation}/></define>
                  <solids><box name="worldBox" x="1000" y="1000" z="1000"/>
                  <box name="box" x="4" y="2" z="6"/></solids>
                  <structure><volume name="world"><materialref ref="Galactic"/>
                  <solidref ref="worldBox"/><physvol name="placed"><volumeref ref="boxLV"/>
                  <positionref ref="p"/><rotationref ref="r"/></physvol></volume>
                  <volume name="boxLV"><materialref ref="G4_Si"/><solidref ref="box"/>
                  </volume></structure><setup><world ref="world"/></setup></gdml>''')
                builder = viewer.GDMLSceneBuilder(path, "fast", False, False, 100, 10000)
                scene = builder.build()
                # The object rotation (inverse of the GDML frame rotation) maps
                # the local x axis to (cos a, -sin a, 0), as in Geant4.
                matrix = viewer.placement_matrix(ET.fromstring(
                    '<physvol><positionref ref="p"/><rotationref ref="r"/></physvol>'), builder.definitions)
                axis = [a - b for a, b in zip(viewer.transform_point(matrix, (1, 0, 0)),
                                              viewer.transform_point(matrix, (0, 0, 0)))]
                for actual, expected in zip(axis, (math.cos(angle), -math.sin(angle), 0)):
                    self.assertAlmostEqual(actual, expected)
                hx = 2 * abs(math.cos(angle)) + 1 * abs(math.sin(angle))
                hy = 2 * abs(math.sin(angle)) + 1 * abs(math.cos(angle))
                expected = (24 - hx, -hy, -3, 24 + hx, hy, 3)
                lazy_builder = lazy.LazyGDMLSceneBuilder(path, "fast", False, False, 100, 10000, chunk_vertices=10000)
                lazy_builder.build_chunks()
                for bbox in (scene["meta"]["bbox"], lazy_builder.global_bbox_min + lazy_builder.global_bbox_max):
                    for actual, target in zip(bbox, expected):
                        self.assertAlmostEqual(actual, target, places=6)

    def test_unsupported_values_are_errors(self):
        for text, message in (('<position x="2*unknown"/>', "unknown name 'unknown'"),
                              ('<position x="1" unit="furlong"/>', "unsupported GDML length unit 'furlong'"),
                              ('<rotation z="1" unit="grad"/>', "unsupported GDML angle unit 'grad'")):
            placement = ET.fromstring(f"<physvol>{text}</physvol>")
            with self.assertRaisesRegex(ValueError, message):
                viewer.placement_matrix(placement)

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
