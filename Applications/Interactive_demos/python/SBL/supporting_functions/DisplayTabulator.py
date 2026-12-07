import panel as pn

## Sets up a default version of the tabulator for the simple purpose
## of displaying a table
## It will not overwrite user defined parameters
class DisplayTabulator(pn.widgets.Tabulator) :
    def __init__(self,  *args, **kwargs):
        if 'show_index' not in kwargs :
            kwargs['show_index'] = False
        if 'selectable' not in kwargs :
            kwargs['selectable'] = False
        # Should be improved to merge configurations
        if 'configuration' not in kwargs :
            kwargs['configuration'] = \
            {
                'clipboard': True,
                'columnDefaults': {'headerSort': False}
            }
        if 'disabled' not in kwargs :
            kwargs['disabled'] = True
        if 'layout' not in kwargs :
            kwargs['layout'] = 'fit_data_stretch'
        if 'theme' not in kwargs :
            kwargs['theme'] = 'site'

        super().__init__(*args, **kwargs)
