from __future__ import annotations
import tkinter as tk
from tkinter import ttk
from idlelib.tooltip import Hovertip
import uuid
from typing import Dict, Any


class WidgetBuilder:
    viewer_button_label = 'From VMD'

    def __init__(self):
        self.vars: Dict[str, Any] = {}
        self.output_widgets = []
        self.resizable_widgets = []
        # Optional metadata for input widgets (populated by codegen when used).
        self.entry_types: Dict[str, str] = {}
        # Track base window size to compute proportional scaling on resize
        self._base_root_size: tuple[int, int] | None = None
        self._main_frame: tk.Frame | None = None
        self._base_main_size: tuple[int, int] | None = None

    @staticmethod
    def _validate_numeric(proposed: str, as_int: bool = False) -> bool:
        """Accept only valid numeric input (and intermediate typing states) in ttk.Spinbox."""
        if proposed in ("", "+", "-"):
            return True
        if not as_int and proposed in (".", "+.", "-."):
            return True
        try:
            int(proposed) if as_int else float(proposed)
            return True
        except ValueError:
            # Allow incomplete scientific notation while typing floats (e.g. "1e", "1e-")
            if not as_int and proposed[-1:] in ("e", "E", "+", "-"):
                try:
                    float(proposed + "0")
                    return True
                except ValueError:
                    return False
            return False

    def wire_input_callbacks(
        self,
        components: Dict[str, Any],
        on_select_file,
        on_load_file,
        on_select_dir,
        on_run=None,
        on_update=None,
    ) -> None:
        """Wire callbacks to the input buttons created by build_input_widgets.

        Parameters
        - components: dict returned by build_input_widgets
        - on_select_file: callable to invoke when 'Select file' clicked
        - on_load_file: callable to invoke when 'Load' clicked
        - on_select_dir: callable to invoke when 'Select dir' clicked
        - on_run: optional callable for the Run button
        - on_update: optional callable for the Update button
        """
        if 'btn_select' in components:
            components['btn_select'].configure(command=on_select_file)
        if 'btn_load' in components:
            components['btn_load'].configure(command=on_load_file)
        if 'btn_select_dir' in components:
            components['btn_select_dir'].configure(command=on_select_dir)
        if on_run is not None and 'btn_run' in components:
            components['btn_run'].configure(command=on_run)
        if on_update is not None and 'btn_update' in components:
            components['btn_update'].configure(command=on_update)

    def build_input_widgets(
        self,
        parent_frame: tk.Frame,
        vmd_service=None,
        on_select_file=None,
        on_load_file=None,
        on_select_dir=None,
        on_run=None,
        on_update=None,
        on_select_viewer_model=None,
    ) -> Dict[str, Any]:
        """Build the input panel with all form controls and wire callbacks inline.

        The optional callback parameters are used to immediately attach commands to
        the created buttons, keeping the wiring adjacent to widget creation to aid
        code generation consistency.

        The optional `vmd_service` parameter allows generated widgets to query
        the current VMD state (e.g., auto-fill isInputStructure entries).
        """
        # TOGEN: The input widgets need to be built here
        pass

    def build_output_widgets(self, parent_frame: tk.Frame, mono_font) -> list:
        """Build all output widgets and return them."""
        
        # TOGEN: The output widgets need to be built here
        
        return self.output_widgets

    def setup_scrolling(self, root, main_frame):
        """Setup main window scrolling functionality."""
        # Create main scrollable container
        main_container = tk.Frame(root)
        main_container.pack(fill='both', expand=True)

        # Create canvas for scrolling
        main_canvas = tk.Canvas(main_container, highlightthickness=0)
        v_scrollbar = ttk.Scrollbar(main_container, orient='vertical', command=main_canvas.yview)
        h_scrollbar = ttk.Scrollbar(main_container, orient='horizontal', command=main_canvas.xview)
        
        # Configure canvas scrolling
        main_frame.bind(
            '<Configure>',
            lambda e: main_canvas.configure(scrollregion=main_canvas.bbox('all'))
        )
        
        # Set minimum size for scrollable content BEFORE creating canvas window
        # TOGEN: These dimensions need to be adjusted
        main_frame.configure(width=1200, height=800)
        self._main_frame = main_frame
        
        # Create canvas window with proper size
        canvas_window = main_canvas.create_window((0, 0), window=main_frame, anchor='nw')
        main_canvas.configure(yscrollcommand=v_scrollbar.set, xscrollcommand=h_scrollbar.set)
        
        # Configure canvas window to match main_frame size
        def update_canvas_window(event=None):
            main_canvas.configure(scrollregion=main_canvas.bbox('all'))
            canvas_width = main_canvas.winfo_width()
            frame_width = main_frame.winfo_reqwidth()
            main_canvas.itemconfig(canvas_window, width=max(canvas_width, frame_width))
        
        main_canvas.bind('<Configure>', update_canvas_window)
        main_frame.bind('<Configure>', update_canvas_window)
        
        # Pack scrollbars and canvas
        v_scrollbar.pack(side='right', fill='y')
        h_scrollbar.pack(side='bottom', fill='x')
        main_canvas.pack(side='left', fill='both', expand=True)
        
        # Mouse wheel scrolling
        def _on_mousewheel(event):
            main_canvas.yview_scroll(int(-1*(event.delta/120)), "units")
        
        def _on_shift_mousewheel(event):
            main_canvas.xview_scroll(int(-1*(event.delta/120)), "units")
        
        # Bind mouse wheel events
        def bind_mousewheel(widget):
            widget.bind("<MouseWheel>", _on_mousewheel)
            widget.bind("<Shift-MouseWheel>", _on_shift_mousewheel)
            widget.bind("<Button-4>", lambda e: main_canvas.yview_scroll(-1, "units"))
            widget.bind("<Button-5>", lambda e: main_canvas.yview_scroll(1, "units"))
        
        bind_mousewheel(main_canvas)
        bind_mousewheel(main_frame)
        
        # Enable proportional resize of absolute-placed widgets
        try:
            self.enable_resize(root)
        except Exception:
            pass

        return main_canvas, main_container

    def enable_resize(self, root) -> None:
        """Bind a resize handler that scales absolute widgets proportionally.

        It uses the original geometry captured in self.resizable_widgets as the
        baseline, and updates each widget's .place geometry based on the current
        root window size. Special handling is applied for tk.Text widgets with an
        attached vertical scrollbar (added by text output strategy), and for
        ttk.Label image containers to keep their max_width/max_height in sync.
        """
        import tkinter as tk
        from tkinter import ttk

        def on_resize(event=None):
            try:
                cur_w = max(1, root.winfo_width())
                cur_h = max(1, root.winfo_height())
                if self._base_root_size is None:
                    # First measured size becomes the base
                    self._base_root_size = (cur_w, cur_h)
                    # Also record base main frame size if available
                    if self._main_frame is not None:
                        root.update_idletasks()
                        mw = max(1, self._main_frame.winfo_width())
                        mh = max(1, self._main_frame.winfo_height())
                        self._base_main_size = (mw, mh)
                    return
                base_w, base_h = self._base_root_size
                if base_w <= 0 or base_h <= 0:
                    return
                sx = cur_w / base_w
                sy = cur_h / base_h

                # Proportionally resize the main_frame to drive layout
                if self._main_frame is not None:
                    if self._base_main_size is None:
                        mw = max(1, self._main_frame.winfo_width())
                        mh = max(1, self._main_frame.winfo_height())
                        self._base_main_size = (mw, mh)
                    bm_w, bm_h = self._base_main_size
                    new_mw = max(1, int(bm_w * sx))
                    new_mh = max(1, int(bm_h * sy))
                    try:
                        self._main_frame.configure(width=new_mw, height=new_mh)
                    except Exception:
                        pass
                for item in list(self.resizable_widgets):
                    wdg = item.get('widget')
                    if not wdg:
                        continue
                    try:
                        new_x = int(item['orig_x'] * sx)
                        new_y = int(item['orig_y'] * sy)
                        new_w = int(item['orig_width'] * sx)
                        new_h = int(item['orig_height'] * sy)
                        wdg.place(x=new_x, y=new_y, width=new_w, height=new_h)

                        # Adjust text scrollbar if present
                        if isinstance(wdg, tk.Text) and hasattr(wdg, 'scrollbar_v'):
                            sb = getattr(wdg, 'scrollbar_v', None)
                            if sb:
                                sb_width = max(14, int(20 * sx))
                                wdg.place(x=new_x, y=new_y, width=new_w - sb_width, height=new_h)
                                sb.place(x=new_x + new_w - sb_width, y=new_y, width=sb_width, height=new_h)

                        # Keep image container max dims in sync
                        if isinstance(wdg, ttk.Label) and hasattr(wdg, 'max_width'):
                            try:
                                wdg.max_width = new_w
                                wdg.max_height = new_h
                            except Exception:
                                pass
                    except Exception:
                        continue
            except Exception:
                pass

        root.bind('<Configure>', on_resize)
