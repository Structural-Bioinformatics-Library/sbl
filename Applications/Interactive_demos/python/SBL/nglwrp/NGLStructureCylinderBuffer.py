from .NGLStructure import NGLStructure

class NGLStructureCylinderBuffer(NGLStructure):
    def __init__(self, **params):
        super().__init__(**params)

    def js_code(self):
        return self.loader_js

    def js_code_with_representations(self):
        js_code = self.loader_js + ";"

        for sr in self.representations.values():
            js_code += sr.js_code()

        return js_code
