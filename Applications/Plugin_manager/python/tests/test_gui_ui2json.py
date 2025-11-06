import os
import sys
import pytest
import tempfile
import xml.etree.ElementTree as ET
from unittest.mock import patch, MagicMock

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_ui2json import UiToJsonConverter


@pytest.fixture
def sample_ui_xml():
    """Sample UI XML content for testing."""
    return """<?xml version="1.0" encoding="UTF-8"?>
<ui version="4.0">
 <class>Form</class>
 <widget class="QWidget" name="Form">
  <property name="geometry">
   <rect>
    <x>0</x>
    <y>0</y>
    <width>800</width>
    <height>600</height>
   </rect>
  </property>
  <property name="windowTitle">
   <string>Form</string>
  </property>
  <widget class="QLabel" name="inputPanel">
   <property name="geometry">
    <rect>
     <x>10</x>
     <y>10</y>
     <width>380</width>
     <height>200</height>
    </rect>
   </property>
   <property name="text">
    <string>Input Panel</string>
   </property>
  </widget>
  <widget class="QTextEdit" name="outputText1">
   <property name="geometry">
    <rect>
     <x>400</x>
     <y>10</y>
     <width>390</width>
     <height>200</height>
    </rect>
   </property>
  </widget>
  <widget class="QLabel" name="outputFigure1">
   <property name="geometry">
    <rect>
     <x>10</x>
     <y>220</y>
     <width>380</width>
     <height>300</height>
    </rect>
   </property>
  </widget>
  <widget class="QTableWidget" name="outputTable1">
   <property name="geometry">
    <rect>
     <x>400</x>
     <y>220</y>
     <width>390</width>
     <height>300</height>
    </rect>
   </property>
  </widget>
 </widget>
</ui>"""


@pytest.fixture
def minimal_ui_xml():
    """Minimal UI XML content for testing edge cases."""
    return """<?xml version="1.0" encoding="UTF-8"?>
<ui version="4.0">
 <class>Form</class>
 <widget class="QWidget" name="Form">
  <property name="windowTitle">
   <string>Minimal Form</string>
  </property>
 </widget>
</ui>"""


@pytest.fixture
def ui_xml_no_geometry():
    """UI XML without geometry information."""
    return """<?xml version="1.0" encoding="UTF-8"?>
<ui version="4.0">
 <class>Form</class>
 <widget class="QWidget" name="Form">
  <property name="windowTitle">
   <string>No Geometry Form</string>
  </property>
  <widget class="QLabel" name="someWidget">
   <property name="text">
    <string>Widget without geometry</string>
   </property>
  </widget>
 </widget>
</ui>"""


@pytest.fixture
def complex_ui_xml():
    """Complex UI XML with various widget types."""
    return """<?xml version="1.0" encoding="UTF-8"?>
<ui version="4.0">
 <class>Form</class>
 <widget class="QWidget" name="Form">
  <property name="geometry">
   <rect>
    <x>0</x>
    <y>0</y>
    <width>1200</width>
    <height>800</height>
   </rect>
  </property>
  <widget class="QFrame" name="updatePanel">
   <property name="geometry">
    <rect>
     <x>10</x>
     <y>10</y>
     <width>300</width>
     <height>100</height>
    </rect>
   </property>
  </widget>
  <widget class="QTextEdit" name="outputText2">
   <property name="geometry">
    <rect>
     <x>320</x>
     <y>10</y>
     <width>300</width>
     <height>100</height>
    </rect>
   </property>
  </widget>
  <widget class="QLabel" name="outputPDF1">
   <property name="geometry">
    <rect>
     <x>10</x>
     <y>120</y>
     <width>300</width>
     <height>200</height>
    </rect>
   </property>
  </widget>
  <widget class="QWebView" name="outputHtml1">
   <property name="geometry">
    <rect>
     <x>320</x>
     <y>120</y>
     <width>300</width>
     <height>200</height>
    </rect>
   </property>
  </widget>
  <widget class="QWebView" name="outputHtmlTabs">
   <property name="geometry">
    <rect>
     <x>630</x>
     <y>120</y>
     <width>300</width>
     <height>200</height>
    </rect>
   </property>
  </widget>
  <widget class="QWebView" name="outputHTML2">
   <property name="geometry">
    <rect>
     <x>10</x>
     <y>330</y>
     <width>300</width>
     <height>200</height>
    </rect>
   </property>
  </widget>
  <widget class="QLabel" name="unknownWidget">
   <property name="geometry">
    <rect>
     <x>320</x>
     <y>330</y>
     <width>300</width>
     <height>200</height>
    </rect>
   </property>
  </widget>
 </widget>
</ui>"""


class TestUiToJsonConverter:
    """Test suite for UiToJsonConverter class."""

    def test_init_success(self, sample_ui_xml):
        """Test successful initialization with valid UI file."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(sample_ui_xml)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                assert converter.ui_path == f.name
                assert converter.tree is not None
                assert converter.root is not None
                assert converter.root.tag == "ui"
            finally:
                os.unlink(f.name)

    def test_init_file_not_found(self):
        """Test initialization with non-existent file."""
        with pytest.raises(FileNotFoundError):
            UiToJsonConverter("nonexistent.ui")

    def test_init_invalid_xml(self):
        """Test initialization with invalid XML."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write("Invalid XML content")
            f.flush()
            
            try:
                with pytest.raises(ET.ParseError):
                    UiToJsonConverter(f.name)
            finally:
                os.unlink(f.name)

    def test_extract_window_geometry_success(self, sample_ui_xml):
        """Test successful extraction of window geometry."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(sample_ui_xml)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                geometry = converter.extract_window_geometry()
                
                assert geometry["title"] == "SBL GUI Template"
                assert geometry["width"] == 800
                assert geometry["height"] == 600
            finally:
                os.unlink(f.name)

    def test_extract_window_geometry_fallback(self, minimal_ui_xml):
        """Test fallback to default geometry when not found."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(minimal_ui_xml)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                geometry = converter.extract_window_geometry()
                
                assert geometry["title"] == "SBL GUI Template"
                assert geometry["width"] == 800
                assert geometry["height"] == 600
            finally:
                os.unlink(f.name)

    def test_extract_geometry_from_success(self):
        """Test successful geometry extraction from widget element."""
        xml_string = """
        <widget name="testWidget">
            <property name="geometry">
                <rect>
                    <x>100</x>
                    <y>200</y>
                    <width>300</width>
                    <height>400</height>
                </rect>
            </property>
        </widget>
        """
        widget = ET.fromstring(xml_string)
        geometry = UiToJsonConverter.extract_geometry_from(widget)
        
        assert geometry is not None
        assert geometry["x"] == 100
        assert geometry["y"] == 200
        assert geometry["width"] == 300
        assert geometry["height"] == 400

    def test_extract_geometry_from_missing(self):
        """Test geometry extraction when geometry property is missing."""
        xml_string = """
        <widget name="testWidget">
            <property name="text">
                <string>No geometry here</string>
            </property>
        </widget>
        """
        widget = ET.fromstring(xml_string)
        geometry = UiToJsonConverter.extract_geometry_from(widget)
        
        assert geometry is None

    def test_extract_geometry_from_partial(self):
        """Test geometry extraction with missing values (uses defaults)."""
        xml_string = """
        <widget name="testWidget">
            <property name="geometry">
                <rect>
                    <x>50</x>
                    <y>75</y>
                </rect>
            </property>
        </widget>
        """
        widget = ET.fromstring(xml_string)
        geometry = UiToJsonConverter.extract_geometry_from(widget)
        
        assert geometry is not None
        assert geometry["x"] == 50
        assert geometry["y"] == 75
        assert geometry["width"] == 100  # default
        assert geometry["height"] == 30   # default

    def test_determine_type_and_meta_input_panel(self):
        """Test widget type determination for input panel."""
        widget_type, meta = UiToJsonConverter.determine_type_and_meta("inputPanel")
        assert widget_type == "Frame"
        assert meta == {"label": "Input Panel"}

    def test_determine_type_and_meta_update_panel(self):
        """Test widget type determination for update panel."""
        widget_type, meta = UiToJsonConverter.determine_type_and_meta("updatePanel")
        assert widget_type == "Frame"
        assert meta == {"label": "Update Panel"}

    def test_determine_type_and_meta_output_text(self):
        """Test widget type determination for text outputs."""
        test_cases = [
            ("outputText1", "TextArea", {"file_path": "outputText1.txt"}),
            ("outputText", "TextArea", {"file_path": "outputText.txt"}),
            ("outputText42", "TextArea", {"file_path": "outputText42.txt"}),
        ]
        
        for name, expected_type, expected_meta in test_cases:
            widget_type, meta = UiToJsonConverter.determine_type_and_meta(name)
            assert widget_type == expected_type
            assert meta == expected_meta

    def test_determine_type_and_meta_output_figure(self):
        """Test widget type determination for figure outputs."""
        test_cases = [
            ("outputFigure1", "ImageView", {"file_path": "outputFigure1.png"}),
            ("outputFigure", "ImageView", {"file_path": "outputFigure.png"}),
            ("outputFigure99", "ImageView", {"file_path": "outputFigure99.png"}),
        ]
        
        for name, expected_type, expected_meta in test_cases:
            widget_type, meta = UiToJsonConverter.determine_type_and_meta(name)
            assert widget_type == expected_type
            assert meta == expected_meta

    def test_determine_type_and_meta_output_pdf(self):
        """Test widget type determination for PDF outputs."""
        test_cases = [
            ("outputPDF1", "ImageView", {"file_path": "outputPDF1.pdf"}),
            ("outputPDF", "ImageView", {"file_path": "outputPDF.pdf"}),
            ("outputPDF5", "ImageView", {"file_path": "outputPDF5.pdf"}),
        ]
        
        for name, expected_type, expected_meta in test_cases:
            widget_type, meta = UiToJsonConverter.determine_type_and_meta(name)
            assert widget_type == expected_type
            assert meta == expected_meta

    def test_determine_type_and_meta_output_table(self):
        """Test widget type determination for table outputs."""
        test_cases = [
            ("outputTable1", "TableView", {"file_path": "outputTable1.csv"}),
            ("outputTable", "TableView", {"file_path": "outputTable.csv"}),
            ("outputTable3", "TableView", {"file_path": "outputTable3.csv"}),
        ]
        
        for name, expected_type, expected_meta in test_cases:
            widget_type, meta = UiToJsonConverter.determine_type_and_meta(name)
            assert widget_type == expected_type
            assert meta == expected_meta

    def test_determine_type_and_meta_output_html(self):
        """Test widget type determination for HTML outputs."""
        test_cases = [
            ("outputHtml1", "HtmlView", {"file_path": "outputHtml1.html"}),
            ("outputHTML2", "HtmlView", {"file_path": "outputHtml2.html"}),
            ("outputHtml", "HtmlView", {"file_path": "outputHtml.html"}),
            ("outputHTML", "HtmlView", {"file_path": "outputHtml.html"}),
        ]
        
        for name, expected_type, expected_meta in test_cases:
            widget_type, meta = UiToJsonConverter.determine_type_and_meta(name)
            assert widget_type == expected_type
            assert meta == expected_meta

    def test_determine_type_and_meta_output_html_tabs(self):
        """Test widget type determination for HTML tabs."""
        test_cases = [
            ("outputHtmlTabs", "HtmlView", {"files_glob": "outputHtml*.html"}),
            ("outputHTMLTabs", "HtmlView", {"files_glob": "outputHtml*.html"}),
        ]
        
        for name, expected_type, expected_meta in test_cases:
            widget_type, meta = UiToJsonConverter.determine_type_and_meta(name)
            assert widget_type == expected_type
            assert meta == expected_meta

    def test_determine_type_and_meta_unknown(self):
        """Test widget type determination for unknown widgets."""
        test_cases = [
            "unknownWidget",
            "randomName",
            "someButton",
            "outputSomethingElse",
            "inputSomething",
        ]
        
        for name in test_cases:
            widget_type, meta = UiToJsonConverter.determine_type_and_meta(name)
            assert widget_type is None
            assert meta is None

    def test_parse_widgets_success(self, sample_ui_xml):
        """Test successful widget parsing."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(sample_ui_xml)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                widgets = converter.parse_widgets()
                
                assert len(widgets) == 4  # inputPanel, outputText1, outputFigure1, outputTable1
                
                # Check input panel
                input_panel = next(w for w in widgets if w.get("label") == "Input Panel")
                assert input_panel["type"] == "Frame"
                assert input_panel["x"] == 10
                assert input_panel["y"] == 10
                assert input_panel["width"] == 380
                assert input_panel["height"] == 200
                
                # Check text output
                text_output = next(w for w in widgets if w.get("file_path") == "outputText1.txt")
                assert text_output["type"] == "TextArea"
                assert text_output["x"] == 400
                assert text_output["y"] == 10
                
                # Check figure output
                figure_output = next(w for w in widgets if w.get("file_path") == "outputFigure1.png")
                assert figure_output["type"] == "ImageView"
                assert figure_output["x"] == 10
                assert figure_output["y"] == 220
                
                # Check table output
                table_output = next(w for w in widgets if w.get("file_path") == "outputTable1.csv")
                assert table_output["type"] == "TableView"
                assert table_output["x"] == 400
                assert table_output["y"] == 220
                
            finally:
                os.unlink(f.name)

    def test_parse_widgets_complex(self, complex_ui_xml):
        """Test widget parsing with complex UI containing various widget types."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(complex_ui_xml)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                widgets = converter.parse_widgets()
                
                # Should find 6 known widgets (unknownWidget should be filtered out)
                assert len(widgets) == 6
                
                # Verify each expected widget type
                widget_types = [w["type"] for w in widgets]
                assert "Frame" in widget_types  # updatePanel
                assert "TextArea" in widget_types  # outputText2
                assert "ImageView" in widget_types  # outputPDF1
                assert "HtmlView" in widget_types  # outputHtml1, outputHtmlTabs, outputHTML2
                
                # Check HTML tabs specifically
                html_tabs = next(w for w in widgets if w.get("files_glob") == "outputHtml*.html")
                assert html_tabs["type"] == "HtmlView"
                
                # Check HTML file
                html_file = next((w for w in widgets if w.get("file_path") == "outputHtml1.html"), None)
                assert html_file is not None
                assert html_file["type"] == "HtmlView"
                
                # Check HTML2 file (should normalize to outputHtml2.html)
                html2_file = next((w for w in widgets if w.get("file_path") == "outputHtml2.html"), None)
                assert html2_file is not None
                assert html2_file["type"] == "HtmlView"
                
            finally:
                os.unlink(f.name)

    @patch('SBL.gui_ui2json._GridAssigner.assign_columns_and_rows')
    def test_convert_success(self, mock_grid_assigner, sample_ui_xml):
        """Test successful conversion with grid assignment."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(sample_ui_xml)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                result = converter.convert()
                
                # Check structure
                assert "window" in result
                window = result["window"]
                assert window["title"] == "SBL GUI Template"
                assert window["width"] == 800
                assert window["height"] == 600
                assert "children" in window
                assert len(window["children"]) == 4
                
                # Verify grid assigner was called
                mock_grid_assigner.assert_called_once_with(window["children"])
                
            finally:
                os.unlink(f.name)

    @patch('SBL.gui_ui2json._GridAssigner.assign_columns_and_rows')
    def test_convert_empty_widgets(self, mock_grid_assigner, minimal_ui_xml):
        """Test conversion with no widgets."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(minimal_ui_xml)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                result = converter.convert()
                
                # Check structure
                assert "window" in result
                window = result["window"]
                assert window["title"] == "SBL GUI Template"
                assert window["width"] == 800  # fallback
                assert window["height"] == 600  # fallback
                assert window["children"] == []
                
                # Verify grid assigner was called even with empty list
                mock_grid_assigner.assert_called_once_with([])
                
            finally:
                os.unlink(f.name)

    def test_integration_end_to_end(self, sample_ui_xml):
        """Integration test with real grid assignment."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(sample_ui_xml)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                result = converter.convert()
                
                # Check basic structure
                assert "window" in result
                window = result["window"]
                assert len(window["children"]) == 4
                
                # Check that grid coordinates were assigned
                for widget in window["children"]:
                    assert "col_start" in widget
                    assert "col_end" in widget
                    assert "row_start" in widget
                    assert "row_end" in widget
                    assert widget["col_start"] >= 1
                    assert widget["row_start"] >= 1
                    assert widget["col_end"] >= widget["col_start"]
                    assert widget["row_end"] >= widget["row_start"]
                
            finally:
                os.unlink(f.name)

    def test_widget_name_edge_cases(self):
        """Test edge cases in widget name pattern matching."""
        test_cases = [
            # Edge cases that should NOT match
            ("outputText", "TextArea", {"file_path": "outputText.txt"}),  # No number
            ("outputFigure", "ImageView", {"file_path": "outputFigure.png"}),  # No number
            ("output_Text1", None, None),  # Wrong format
            ("myOutputText1", None, None),  # Prefix
            
            # Edge cases that SHOULD match
            ("outputText0", "TextArea", {"file_path": "outputText0.txt"}),  # Zero
            ("outputText123", "TextArea", {"file_path": "outputText123.txt"}),  # Large number
        ]
        
        for name, expected_type, expected_meta in test_cases:
            widget_type, meta = UiToJsonConverter.determine_type_and_meta(name)
            assert widget_type == expected_type, f"Failed for name: {name}"
            assert meta == expected_meta, f"Failed for name: {name}"

    def test_form_widget_variations(self):
        """Test handling of different Form widget names and structures."""
        # Test with different Form widget name
        xml_with_different_form = """<?xml version="1.0" encoding="UTF-8"?>
<ui version="4.0">
 <class>MainWindow</class>
 <widget class="QMainWindow" name="MainWindow">
  <property name="geometry">
   <rect>
    <x>0</x>
    <y>0</y>
    <width>600</width>
    <height>400</height>
   </rect>
  </property>
  <widget class="QWidget" name="centralwidget">
   <widget class="QLabel" name="inputPanel">
    <property name="geometry">
     <rect>
      <x>10</x>
      <y>10</y>
      <width>100</width>
      <height>50</height>
     </rect>
    </property>
   </widget>
  </widget>
 </widget>
</ui>"""
        
        with tempfile.NamedTemporaryFile(mode='w', suffix='.ui', delete=False) as f:
            f.write(xml_with_different_form)
            f.flush()
            
            try:
                converter = UiToJsonConverter(f.name)
                geometry = converter.extract_window_geometry()
                
                # Should fallback to default since no widget named "Form"
                assert geometry["width"] == 800
                assert geometry["height"] == 600
                
                # But should still parse widgets
                widgets = converter.parse_widgets()
                assert len(widgets) == 1
                assert widgets[0]["type"] == "Frame"
                assert widgets[0]["label"] == "Input Panel"
                
            finally:
                os.unlink(f.name)
