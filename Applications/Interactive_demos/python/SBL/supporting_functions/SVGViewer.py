import panel as pn

pn.config.js_files["svg-pan-zoom-container"]="https://cdn.jsdelivr.net/npm/svg-pan-zoom-container@0.5.0"

class SVGViewer(pn.pane.HTML):
    def __init__(self, svg_file_path, **params):
        super().__init__(**params)

        svg_file =  open(svg_file_path, 'r')
        svg_content = svg_file.read()

        self.object = "<div data-zoom-on-wheel data-pan-on-drag max-scale=200 style='min-height: 300px'>" + svg_content + "</div>"
