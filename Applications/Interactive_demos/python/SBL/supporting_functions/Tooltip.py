import panel as pn
import param

class Tooltip(pn.reactive.ReactiveHTML):
    _title = param.String(None)
    _widget = param.Parameter()

    def __init__(self, object, title=None):
        super().__init__()
        self._update_object_and_title(object, title)

    @staticmethod
    def _to_widget_and_title(object, _title=None):
        if isinstance(object, str):
            return object, _title if _title else object

        if isinstance(object, pn.widgets.Widget):
            return object, _title if _title else object.name

        if isinstance(object, param.Parameter):
            return pn.Param(object, show_name=False)[0], object.doc

        raise NotImplementedError()

    def _update_object_and_title(self, object, title=None):
        widget, _title = self._to_widget_and_title(object, title)
        self.param.update(_widget=widget, _title=_title)
