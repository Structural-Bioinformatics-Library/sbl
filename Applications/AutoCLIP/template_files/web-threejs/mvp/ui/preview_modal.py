from __future__ import annotations
import panel as pn


class PreviewModal:
    """Reusable modal overlay to preview non-structure files.

    Usage:
      preview = PreviewModal()
      preview.show('Title', 'Markdown content')
      preview.hide()

    To ensure it renders, include `preview.backdrop` and `preview.modal` somewhere in the served layout.
    """

    def __init__(self) -> None:
        self.close_btn = pn.widgets.Button(name='Close', button_type='danger', width=80)
        self.title = pn.pane.Markdown('### File Preview', sizing_mode='stretch_width')
        self.body = pn.pane.Markdown('', sizing_mode='stretch_both', styles={'overflow': 'auto', 'background': '#ffffff'})
        self.modal = pn.Column(
            pn.Row(self.title, pn.layout.HSpacer(), self.close_btn, sizing_mode='stretch_width'),
            self.body,
            sizing_mode='stretch_both',
            visible=False,
            styles={
                'position': 'fixed',
                'top': '5%',
                'left': '5%',
                'width': '90%',
                'height': '90%',
                'z-index': '2000',
                'background': 'rgba(250,250,250,0.97)',
                'border': '2px solid #444',
                'box-shadow': '0 4px 16px rgba(0,0,0,0.45)',
                'padding': '8px',
            },
        )
        self.backdrop = pn.pane.HTML('', sizing_mode='stretch_both', visible=False, styles={
            'position': 'fixed',
            'top': '0',
            'left': '0',
            'width': '100%',
            'height': '100%',
            'z-index': '1999',
            'background': 'rgba(0,0,0,0.55)',
        })
        self.close_btn.on_click(self.hide)

    def show(self, title: str, markdown: str) -> None:
        self.title.object = f'### {title}'
        self.body.object = markdown
        self.modal.visible = True
        self.backdrop.visible = True

    def hide(self, event=None) -> None:  # event param for on_click compatibility
        self.modal.visible = False
        self.backdrop.visible = False
