class NGLStructureRepresentation():
    def __init__(self, name, representation, visible, properties):
        self.name = name
        self.representation = representation
        self.properties = properties
        self.visible = visible

    def js_code(self):
        if not self.visible :
            return ""

        js_code = "o.addRepresentation('" + self.representation + "'"
        if self.properties :
            js_code += ", {"
            for (i_p, (k_p, p)) in enumerate(self.properties.items()):
                js_code += "'" + k_p + "': '" + str(p) + "'"
                if i_p < len(self.properties) - 1 :
                    js_code += ",";
            js_code += "}"

        js_code += ");"

        return js_code
