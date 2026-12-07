from __future__ import annotations
from pathlib import Path
from typing import TYPE_CHECKING
import os
import base64
import panel as pn

try:
    import fitz  # PyMuPDF
    PYMUPDF_AVAILABLE = True
except Exception:
    PYMUPDF_AVAILABLE = False

from .base import BaseStrategy
if TYPE_CHECKING:
    from mvp.services.output_service import OutputService

class PdfStrategy(BaseStrategy):
    """Renders PDFs into an HTML pane using PyMuPDF with zoom UI and optional titles."""
    def can_handle(self, w, fpath: Path | None, post_dir: str) -> bool:
        if fpath is None:
            return False
        return fpath.suffix.lower() == '.pdf'

    def _load_pdf_titles(self, post_dir: str) -> dict[str, str]:
        titles: dict[str, str] = {}
        try:
            titles_file = os.path.join(post_dir, 'pdftitles.txt')
            if os.path.exists(titles_file):
                with open(titles_file, 'r', encoding='utf-8') as f:
                    for line in f:
                        line = line.strip()
                        if not line or ':' not in line:
                            continue
                        k, v = line.split(':', 1)
                        titles[k.strip()] = v.strip()
        except Exception:
            pass
        return titles

    def _render_pdf_html(self, file_path: Path, post_dir: str) -> str:
        if not PYMUPDF_AVAILABLE:
            return '[PDF viewing requires PyMuPDF (fitz)]'
        try:
            import fitz
            doc = fitz.open(str(file_path))
            pdf_titles = self._load_pdf_titles(post_dir)
            file_name = os.path.basename(str(file_path))
            title_text = pdf_titles.get(file_name, 'PDF Viewer')

            viewer_id = f"pdf_viewer_{abs(hash(str(file_path))) % 100000}"
            html_parts: list[str] = []
            html_parts.append(
                '<div style="height:100%; display:flex; flex-direction:column;" data-viewer-id="' + viewer_id + '" data-zoom="1.0">'
            )
            html_parts.append(
                '<div style="background:#f0f0f0; padding:8px; text-align:center; border-bottom:1px solid #ccc; flex-shrink:0;">'
            )
            html_parts.append('<h3 style="color:darkblue; margin:5px 0;">' + title_text + '</h3>')
            html_parts.append('<div style="margin:5px 0; font-size:12px;">Page Count: ' + str(len(doc)) + '</div>')
            html_parts.append(
                '<div style="margin:5px 0;">\n'
                '  <button onclick="var c=this.closest(\'[data-viewer-id]\');var z=parseFloat(c.dataset.zoom||\'1.0\');if(z>0.25){z=Math.max(0.25,z-0.25);c.dataset.zoom=z;var l=c.querySelector(\'.zoom-label\');if(l)l.textContent=Math.round(z*100)+\'%\';var imgs=c.querySelectorAll(\'.pdf-page\');imgs.forEach(function(img){if(z<=1.0){img.style.width=(z*95)+\'%\';img.style.maxWidth=\'none\';}else{img.style.width=(z*800)+\'px\';img.style.maxWidth=\'none\';}});}" style="margin:2px; padding:4px 8px;">Zoom Out</button>'
            )
            html_parts.append('<span class="zoom-label" style="margin:0 10px; font-weight:bold;">100%</span>')
            html_parts.append(
                '  <button onclick="var c=this.closest(\'[data-viewer-id]\');var z=parseFloat(c.dataset.zoom||\'1.0\');if(z<4.0){z=Math.min(4.0,z+0.25);c.dataset.zoom=z;var l=c.querySelector(\'.zoom-label\');if(l)l.textContent=Math.round(z*100)+\'%\';var imgs=c.querySelectorAll(\'.pdf-page\');imgs.forEach(function(img){if(z<=1.0){img.style.width=(z*95)+\'%\';img.style.maxWidth=\'none\';}else{img.style.width=(z*800)+\'px\';img.style.maxWidth=\'none\';}});}" style="margin:2px; padding:4px 8px;">Zoom In</button>'
            )
            html_parts.append(
                '  <button onclick="var c=this.closest(\'[data-viewer-id]\');c.dataset.zoom=\'1.0\';var l=c.querySelector(\'.zoom-label\');if(l)l.textContent=\'100%\';var imgs=c.querySelectorAll(\'.pdf-page\');imgs.forEach(function(img){img.style.width=\'95%\';img.style.maxWidth=\'none\';});" style="margin:2px; padding:4px 8px;">Reset</button>'
            )
            html_parts.append('</div>')
            html_parts.append(
                '<div style="flex:1; overflow:auto; text-align:center; padding:10px;" onwheel="if(event.ctrlKey||event.metaKey){event.preventDefault();var c=this.closest(\'[data-viewer-id]\');var z=parseFloat(c.dataset.zoom||\'1.0\');if(event.deltaY<0&&z<4.0){z=Math.min(4.0,z+0.25);}else if(event.deltaY>0&&z>0.25){z=Math.max(0.25,z-0.25);}c.dataset.zoom=z;var l=c.querySelector(\'.zoom-label\');if(l)l.textContent=Math.round(z*100)+\'%\';var imgs=c.querySelectorAll(\'.pdf-page\');imgs.forEach(function(img){if(z<=1.0){img.style.width=(z*95)+\'%\';img.style.maxWidth=\'none\';}else{img.style.width=(z*800)+\'px\';img.style.maxWidth=\'none\';}});}">'
            )
            for page_num in range(len(doc)):
                page = doc[page_num]
                pix = page.get_pixmap()
                img_bytes = pix.tobytes('png')
                b64 = base64.b64encode(img_bytes).decode('ascii')
                html_parts.append('<div style="margin:10px 0;">')
                html_parts.append('<div style="font-size:11px; color:gray; margin-bottom:5px;">Page ' + str(page_num + 1) + '</div>')
                html_parts.append('<img class="pdf-page" src="data:image/png;base64,' + b64 + '" style="max-width:none; width:95%; border:1px solid #ccc; margin-bottom:10px;"/>')
                html_parts.append('</div>')
            html_parts.append('</div>')
            html_parts.append('</div>')

            # Build the popout HTML document (embedded HTML without the pop-out button itself)
            popout_body = ''.join(html_parts)
            popout_doc = (
                '<!doctype html><html><head><meta charset="utf-8"><title>'
                + title_text + '</title>'
                '<style>html,body{margin:0;padding:0;height:100vh;overflow:hidden;}</style>'
                '</head><body>' + popout_body + '</body></html>'
            )
            b64_popout = base64.b64encode(popout_doc.encode('utf-8')).decode('ascii')
            popout_btn_html = (
                "<button onclick=\"var w=window.open('','_blank',"
                "'width=900,height=800,resizable=yes,scrollbars=yes');"
                "if(w){var s=atob('" + b64_popout + "');"
                "try{s=decodeURIComponent(escape(s));}catch(e){}"
                "w.document.open();w.document.write(s);w.document.close();}\" "
                "style=\"margin:2px; padding:4px 8px;\" title=\"Open this PDF in a separate window\">\u29c9 Pop out</button>"
            )
            # Inject the pop-out button into the embedded controls row (just before the page area opens)
            embedded_html = popout_body.replace(
                '</div><div style="flex:1; overflow:auto;',
                popout_btn_html + '</div><div style="flex:1; overflow:auto;',
                1,
            )
            return embedded_html
        except Exception as e:
            return f'[PDF Error: {e}]'

    def render(self, service: 'OutputService', w, fpath: Path | None, post_dir: str) -> None:
        if fpath is None:
            return
        target = getattr(w, 'pdf_pane', None)
        if target is None:
            target = pn.pane.HTML('', sizing_mode='stretch_both')
            setattr(w, 'pdf_pane', target)
        html_content = self._render_pdf_html(fpath, post_dir)
        target.object = html_content
        if hasattr(w, 'append'):
            try:
                w.clear()
            except Exception:
                pass
            w.append(target)
        if isinstance(w, pn.widgets.TextAreaInput):
            w.value = ''
