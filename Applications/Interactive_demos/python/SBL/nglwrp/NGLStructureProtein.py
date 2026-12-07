from .NGLStructure import NGLStructure

class NGLStructureProtein(NGLStructure):
    def __init__(self, **params):
        super().__init__(**params)

    def js_code():
        return self.loader_js  + ";"

    def js_code_with_representations(self):
        js_code = self.loader_js
        if not self.representations:
            js_code += ";"
            return js_code

        js_code += ".then((o)=>{"

        for sr in self.representations.values():
            js_code += sr.js_code()

        js_code += "});"

        return js_code
