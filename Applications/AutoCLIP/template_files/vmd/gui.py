#!/usr/bin/env python3

import tkinter as tk
import tkinter.font as tkfont
from tkinter import ttk
from pathlib import Path
import atexit
import webbrowser

from mvp.config import VMDConfig
from mvp.services.cmd_service import CmdService
from mvp.services.file_service import FileService
from mvp.services.vmd_service import VMDService, StructureInputDeclined
from mvp.services.notify_service import NotifyService
from mvp.services.output_service import OutputService
from mvp.services.cleanup_service import CleanupService
from mvp.presenter import Presenter
from mvp.ui.widget_builders import WidgetBuilder


class VMDApp:
    def __init__(self, root: tk.Tk):
        self.root = root
        # Initialize config and services (config first to use title/geometry)
        self.config = VMDConfig.discover()

        # Apply window title and geometry from config
        self.root.title(self.config.window_title)
        self.root.geometry(self.config.window_geometry)

        # Store original dimensions for scaling calculations parsed from geometry
        try:
            geom = self.config.window_geometry
            # geometry format WIDTHxHEIGHT[+X+Y], split by 'x' first
            size_part = geom.split('+', 1)[0]
            w_str, h_str = size_part.split('x', 1)
            self.original_width = int(w_str)
            self.original_height = int(h_str)
        except Exception:
            # Fallback to defaults if parsing fails
            self.original_width = 1200
            self.original_height = 800

        # Initialize services
        self.cmd_service = CmdService()
        self.file_service = FileService()
        self.vmd_service = VMDService(self.config.vmd_port)
        self.notify_service = NotifyService()
        self.output_service = OutputService()
        self.cleanup_service = CleanupService()
        
        # Initialize presenter with view adapter
        self.presenter = Presenter(config=self.config, files=self.file_service, vmd=self.vmd_service, notify=self.notify_service, view=ViewAdapter(self))
        
        # Initialize UI
        self.mono_font = self._select_mono_font(root)
        self.widget_builder = WidgetBuilder()
        self.input_file = ''
        self.output_dir = self.config.output_dir
        
        # Build UI
        self.build()
        
        # Setup resize handling
        self.root.bind('<Configure>', self.on_window_resize)
        
        # Register cleanup for window close event
        self.root.protocol("WM_DELETE_WINDOW", self._on_window_close)

    def build(self) -> None:
        """Build the main UI."""
        feedback_url = (getattr(self.config, 'feedback_url', '') or '').strip()
        if feedback_url:
            footer = tk.Frame(self.root)
            footer.pack(side='bottom', fill='x', padx=8, pady=(2, 4))
            link = tk.Label(
                footer,
                text='Feedback / Report a bug \u2197',
                fg='#1a73e8',
                cursor='hand2',
                font=('TkDefaultFont', 9, 'underline'),
            )
            link.pack(side='right')
            link.bind('<Button-1>', lambda _e, u=feedback_url: webbrowser.open(u))

        # Create main scrollable container (matching working gui.py approach)
        main_container = tk.Frame(self.root)
        main_container.pack(fill='both', expand=True)

        # Create canvas for scrolling
        main_canvas = tk.Canvas(main_container, highlightthickness=0)
        v_scrollbar = ttk.Scrollbar(main_container, orient='vertical', command=main_canvas.yview)
        h_scrollbar = ttk.Scrollbar(main_container, orient='horizontal', command=main_canvas.xview)
        
        # Create scrollable frame
        scrollable_frame = tk.Frame(main_canvas)
        
        # Configure canvas scrolling
        scrollable_frame.bind(
            '<Configure>',
            lambda e: main_canvas.configure(scrollregion=main_canvas.bbox('all'))
        )
        
        main_canvas.create_window((0, 0), window=scrollable_frame, anchor='nw')
        main_canvas.configure(yscrollcommand=v_scrollbar.set, xscrollcommand=h_scrollbar.set)
        
        # Pack scrollbars and canvas
        v_scrollbar.pack(side='right', fill='y')
        h_scrollbar.pack(side='bottom', fill='x')
        main_canvas.pack(side='left', fill='both', expand=True)
        
        # Set minimum size for scrollable content
        scrollable_frame.configure(width=self.original_width, height=self.original_height)
        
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
        bind_mousewheel(scrollable_frame)
        
        # Store references for other methods
        self.main_canvas = main_canvas
        self.main_container = main_container
        self.main_frame = scrollable_frame
        
        # Build input widgets and wire callbacks inline (to support code generation)
        self.widget_builder.build_input_widgets(
            scrollable_frame,
            vmd_service=self.vmd_service,
            on_select_file=self._select_file,
            on_load_file=self._load_file_to_viewer,
            on_select_dir=self._select_dir,
            on_run=self._run_command,
            on_update=self._update_analysis,
            on_select_viewer_model=self._select_viewer_model,
        )
        
        # Build output widgets
        self.widget_builder.build_output_widgets(scrollable_frame, self.mono_font)

        # If there is a single structure input and a single open structure, pre-fill it
        self._autofill_single_structure_from_viewer()

        # Force an initial layout update
        try:
            self.root.update_idletasks()
            print(f"After build - Canvas size: {main_canvas.winfo_width()}x{main_canvas.winfo_height()}")
            print(f"After build - Scroll region: {main_canvas.cget('scrollregion')}")
        except Exception as e:
            print(f"Layout update error: {e}")
            pass

    def _select_mono_font(self, root):
        """Pick a cross-platform monospaced font with fallbacks."""
        candidates = [
            ('Menlo', 11),              # macOS
            ('Consolas', 11),           # Windows
            ('DejaVu Sans Mono', 11),   # Linux
            ('Courier New', 11),
            ('Courier', 11),
            ('TkFixedFont', 11),
        ]
        for fam, size in candidates:
            try:
                f = tkfont.Font(root, family=fam, size=size)
                # Ensure it's usable
                _ = f.measure('M')  # forces initialization
                return f
            except Exception:
                continue
        return tkfont.Font(root, family='TkFixedFont', size=11)

    def _select_file(self, var_name: str) -> None:
        """Select a file and set the variable."""
        if var_name in self.widget_builder.vars:
            path = self.file_service.select_file(self.widget_builder.vars[var_name])
            if path:
                self.input_file = path

    def _autofill_single_structure_from_viewer(self) -> None:
        """Auto-fill when the plugin has one structure field and VMD has one open molecule."""
        structure_keys = [
            k for k, t in getattr(self.widget_builder, 'entry_types', {}).items()
            if t == 'isInputStructure'
        ]
        if len(structure_keys) != 1:
            return
        var_name = structure_keys[0]
        var = self.widget_builder.vars.get(var_name)
        if var is None:
            return
        try:
            if var.get().strip():
                return
        except Exception:
            return
        try:
            structures = self.vmd_service.list_open_structures()
        except Exception:
            return
        if len(structures) != 1:
            return
        try:
            exported = self.vmd_service.export_structure(structures[0])
            var.set(str(exported))
            self.input_file = str(exported)
            self.notify_service.print_message(f"Pre-filled VMD structure: {structures[0]['label']}")
        except Exception as e:
            print(f'Warning: failed to pre-fill VMD structure: {e}')

    def _pick_vmd_structure(self, structures: list[dict]) -> dict | None:
        """Show a modal Tk dialog to choose one structure from a list of VMD molecules."""
        chosen: dict | None = None
        dialog = tk.Toplevel(self.root)
        dialog.title('Select VMD Structure')
        dialog.transient(self.root)
        dialog.resizable(True, True)

        ttk.Label(dialog, text='Choose an open VMD molecule:').pack(anchor='w', padx=10, pady=(10, 4))
        listbox = tk.Listbox(dialog, width=52, height=min(10, max(3, len(structures))))
        for item in structures:
            listbox.insert('end', item['label'])
        listbox.selection_set(0)
        listbox.pack(fill='both', expand=True, padx=10, pady=4)

        def on_ok(_event=None):
            nonlocal chosen
            sel = listbox.curselection()
            if sel:
                chosen = structures[sel[0]]
            dialog.destroy()

        def on_cancel():
            dialog.destroy()

        listbox.bind('<Double-Button-1>', on_ok)
        btn_frame = ttk.Frame(dialog)
        btn_frame.pack(fill='x', padx=10, pady=(4, 10))
        ttk.Button(btn_frame, text='Cancel', command=on_cancel).pack(side='right', padx=(4, 0))
        ttk.Button(btn_frame, text='Select', command=on_ok).pack(side='right')

        # On X11, a grab fails until the window is viewable: wait for it to be mapped first
        try:
            dialog.wait_visibility()
            dialog.grab_set()
        except tk.TclError:
            pass  # the dialog still works without a modal grab
        dialog.wait_window()
        return chosen

    def _select_viewer_model(self, var_name: str) -> None:
        """Select an open molecule from VMD, export it to a staging file, and fill the entry."""
        if var_name not in self.widget_builder.vars:
            return
        structures = self.vmd_service.list_open_structures()
        if not structures:
            self.notify_service.show_info(
                'From VMD',
                'No atomic molecule is currently loaded in VMD.\n'
                'Load or download a structure in VMD first, or use "Select file".',
            )
            return
        chosen = structures[0] if len(structures) == 1 else self._pick_vmd_structure(structures)
        if chosen is None:
            return
        try:
            exported = self.vmd_service.export_structure(chosen)
            self.widget_builder.vars[var_name].set(str(exported))
            self.input_file = str(exported)
            self.notify_service.print_message(f"Using VMD structure: {chosen['label']} -> {exported}")
        except Exception as e:
            self.notify_service.show_warning(
                'From VMD',
                f"Failed to export VMD molecule {chosen['label']}:\n{e}",
            )

    def _select_dir(self, var_name: str) -> None:
        """Select a directory and set the variable."""
        if var_name in self.widget_builder.vars:
            path = self.file_service.select_directory(self.widget_builder.vars[var_name])
            if path:
                self.output_dir = path

    def _load_file_to_viewer(self, var_name: str) -> None:
        """Load a file into VMD, fetch a structure ID if given, or display text files."""
        if var_name not in self.widget_builder.vars:
            return
        file_path = self.widget_builder.vars[var_name].get().strip()
        if not file_path:
            return
        is_structure = getattr(self.widget_builder, 'entry_types', {}).get(var_name) == 'isInputStructure'
        run_dir = self._structure_run_dir() if is_structure else None
        if run_dir is not None and not Path(file_path).expanduser().is_file() and (run_dir / file_path).is_file():
            file_path = str(run_dir / file_path)  # the file the executable reads
        if is_structure and not Path(file_path).expanduser().is_file():
            matched = self.vmd_service.find_open_structure(file_path)
            if matched is not None:
                try:
                    exported = self.vmd_service.export_structure(matched)
                    self.widget_builder.vars[var_name].set(str(exported))
                    self.input_file = str(exported)
                    self.notify_service.print_message(f"Already loaded in VMD ({matched['label']}) -> {exported}")
                except Exception as e:
                    self.notify_service.show_warning('Load Structure', f"Failed to export {matched['label']}:\n{e}")
                return
            try:
                resolved = self.vmd_service.resolve_structure_input(file_path, allow_fetch=True, hide_fetched=False)
            except Exception as e:
                self.notify_service.show_warning('Fetch Structure', f'Failed to fetch "{file_path}" in VMD:\n{e}')
                return
            if resolved is not None:
                self.widget_builder.vars[var_name].set(str(resolved))
                self.input_file = str(resolved)
                self.notify_service.print_message(f'Fetched VMD structure {file_path} -> {resolved}')
                return
        self.vmd_service.load_file_to_viewer(file_path)

    def _structure_run_dir(self) -> Path | None:
        """The folder the executable runs in, where it finds relative input paths."""
        try:
            return self.cmd_service.detect_run_cwd(self.widget_builder.vars, self.input_file)
        except Exception:
            return None

    def _confirm_structure_input(self, var_name: str, value: str, replacement: str) -> bool:
        return self.notify_service.ask_yes_no(
            'From VMD', f'The {var_name} input "{value}" is not a file.\n\nRun with {replacement}?')

    def _refresh_viewer_exports(self) -> bool:
        """Resolve structure inputs (refresh staged exports, match open molecules, or fetch by ID).

        Inputs that are not files are replaced by a loaded molecule or a fetched structure only after
        the user agrees. Returns False when the user declines, or (after a warning) when a molecule
        cannot be exported or a fetch fails.
        """
        run_dir = self._structure_run_dir()
        for var_name, entry_type in getattr(self.widget_builder, 'entry_types', {}).items():
            var = self.widget_builder.vars.get(var_name)
            if entry_type != 'isInputStructure' or var is None:
                continue
            path = var.get().strip()
            if not path:
                continue
            try:
                resolve = getattr(self.vmd_service, 'resolve_structure_input', None)
                if resolve is None:
                    resolved = self.vmd_service.refresh_export(path)
                else:
                    resolved = resolve(
                        path, base_dir=run_dir,
                        confirm=lambda value, replacement, name=var_name: self._confirm_structure_input(
                            name, value, replacement))
            except StructureInputDeclined:
                return False
            except Exception as e:
                self.notify_service.show_warning('From VMD', f'Failed to resolve VMD structure for {var_name} ({path}):\n{e}')
                return False
            if resolved is not None and str(resolved) != path:
                var.set(str(resolved))
                self.notify_service.print_message(f'{var_name}: using {resolved}')
                if not self.input_file or self.input_file == path:
                    self.input_file = str(resolved)
        return True

    def _run_command(self) -> None:
        """Execute the main command and post-analysis."""
        if not self._refresh_viewer_exports():
            return
        try:
            self.notify_service.print_message('Starting analysis...')
            print(f"Post script: {self.config.post_script}")
            result = self.cmd_service.run_main_and_maybe_post(exe_name=self.config.exe_name, vars_dict=self.widget_builder.vars, post_script=self.config.post_script, input_file=self.input_file)
            if result['result'].returncode == 0:
                self.notify_service.print_message('Execution completed successfully')
                if result['post_dir']:
                    self.presenter.on_post_complete(result['post_dir'])
            else:
                error_msg = f"Execution failed: {result['result'].stderr}"
                self.notify_service.print_message(error_msg)
                self.notify_service.show_error('Execution Error', error_msg)
        except Exception as e:
            error_msg = f'Error executing command: {e}'
            self.notify_service.print_message(error_msg)
            self.notify_service.show_error('Execution Error', error_msg)

    def _refresh_output_panel(self, post_dir: Path) -> None:
        """Refresh all output widgets with data from post_dir."""
        self.output_service.refresh(self.widget_builder.output_widgets, post_dir)

    def _update_analysis(self) -> None:
        """Run update analysis with current parameters."""
        try:
            if not self.output_dir or not Path(self.output_dir).exists():
                self.notify_service.show_warning('Update Analysis', 
                                                'No analysis output found. Please run the main analysis first.')
                return
            
            print('Starting update analysis...')
            print(f"Post script: {self.config.post_script}")
            
            result = self.cmd_service.run_update(post_script=self.config.post_script, vars_dict=self.widget_builder.vars)          
            if result['result'].returncode == 0:
                self.notify_service.print_message('Update analysis completed successfully')
                self.presenter.on_post_complete(result['post_dir'])
            else:
                error_msg = f"Update analysis failed: {result['result'].stderr}"
                self.notify_service.show_error('Update Analysis Failed', error_msg)
        except Exception as e:
            error_msg = f'Error running update analysis: {e}'
            self.notify_service.show_error('Update Analysis Error', error_msg)

    def on_window_resize(self, event):
        """Handle window resize events and scale all panels proportionally."""
        # Only handle resize events for the root window
        if event.widget != self.root:
            return
            
        # Get current window size
        current_width = self.root.winfo_width()
        current_height = self.root.winfo_height()
        
        # Skip if window is being minimized
        if current_width <= 1 or current_height <= 1:
            return
        
        # Calculate scaling factors
        width_scale = current_width / self.original_width
        height_scale = current_height / self.original_height
        
        # Resize all stored widgets
        for widget_info in self.widget_builder.resizable_widgets:
            widget = widget_info['widget']
            orig_x = widget_info['orig_x']
            orig_y = widget_info['orig_y']
            orig_width = widget_info['orig_width']
            orig_height = widget_info['orig_height']

            # Calculate new dimensions
            new_x = int(orig_x * width_scale)
            new_y = int(orig_y * height_scale)
            new_width = int(orig_width * width_scale)
            new_height = int(orig_height * height_scale)

            # Handle scrollbars specially if marked (from text areas)
            if widget_info.get('is_scrollbar', False):
                parent_widget = widget_info.get('parent_widget')
                if parent_widget and hasattr(parent_widget, 'scrollbar_v'):
                    parent_info = parent_widget.place_info()
                    if parent_info:
                        parent_x = int(parent_info['x'])
                        parent_width = int(parent_info['width'])
                        scrollbar_width = widget_info['orig_width']
                        new_scrollbar_x = parent_x + parent_width
                        widget.place(x=new_scrollbar_x, y=new_y, width=scrollbar_width, height=new_height)
                        continue

            # If this is a text widget with an attached vertical scrollbar, resize both
            if isinstance(widget, tk.Text) and hasattr(widget, 'scrollbar_v'):
                sb = getattr(widget, 'scrollbar_v', None)
                if sb:
                    # Scale scrollbar width with window width (min 14px)
                    sb_width = max(14, int(20 * width_scale))
                    # Place text narrower to make room for scrollbar
                    widget.place(x=new_x, y=new_y, width=new_width - sb_width, height=new_height)
                    # Place scrollbar flush to the right of the text area
                    sb.place(x=new_x + new_width - sb_width, y=new_y, width=sb_width, height=new_height)
                else:
                    widget.place(x=new_x, y=new_y, width=new_width, height=new_height)
            else:
                # Regular widgets
                widget.place(x=new_x, y=new_y, width=new_width, height=new_height)

            # Update max_width and max_height for image widgets
            if hasattr(widget, 'max_width'):
                widget.max_width = new_width
                widget.max_height = new_height

        # Update the scrollable frame size to current window
        try:
            if hasattr(self, 'main_frame') and self.main_frame:
                self.main_frame.configure(width=current_width, height=current_height)
        except Exception:
            pass

    def _on_window_close(self) -> None:
        """Handle window close event."""
        self.root.destroy()

    def start(self) -> None:
        """Start the application."""
        self.notify_service.print_message('VMD Plugin started successfully')
        # Debug: print widget status
        print(f"Widgets created: {len(self.widget_builder.resizable_widgets)} resizable, {len(self.widget_builder.output_widgets)} output")
        print(f"Main frame size: {self.main_frame.winfo_reqwidth()}x{self.main_frame.winfo_reqheight()}")
        print(f"Canvas size: {self.main_canvas.winfo_reqwidth()}x{self.main_canvas.winfo_reqheight()}")
        print(f"Scroll region: {self.main_canvas.cget('scrollregion')}")


class ViewAdapter:
    """Adapter to make VMDApp compatible with Presenter ViewPort protocol."""
    
    def __init__(self, app: VMDApp):
        self.app = app
    
    def refresh_outputs(self, post_dir: Path) -> None:
        """Refresh output widgets with data from post_dir."""
        self.app._refresh_output_panel(post_dir)


if __name__ == '__main__':
    root = tk.Tk()
    app = VMDApp(root)
    app.start()
    root.mainloop()
