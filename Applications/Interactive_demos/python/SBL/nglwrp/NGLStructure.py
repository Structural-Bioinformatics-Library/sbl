class NGLStructure():
    def __init__(self, name, loader_js):
        self.name = name
        self.loader_js = loader_js
        self.representations = {}

    def add_representation(self, representation):
        self.representations[representation.name] = representation

    def js_code(self):
        print("To implement.")

    def js_code_with_representations(self):
        print("To implement.")
