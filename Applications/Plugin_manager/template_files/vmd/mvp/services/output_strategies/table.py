from __future__ import annotations
from pathlib import Path
import tkinter as tk
from tkinter import ttk
import csv

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class TableStrategy(BaseStrategy):
    """Strategy for rendering CSV files into ttk.Treeview widgets with tooltips."""
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        return isinstance(widget, ttk.Treeview) and file_path is not None and file_path.suffix.lower() == '.csv' and file_path.exists()
    
    def render(self, service: 'OutputService', widget, file_path: Path | None, post_dir: str) -> None:
        if file_path is None:
            return
        try:
            # Clear previous content and column definitions
            for i in widget.get_children():
                widget.delete(i)
            widget['columns'] = ()
            for col_id in widget['columns']:
                widget.heading(col_id, text='')

            # Read CSV
            with file_path.open() as f:
                reader = csv.reader(f)
                rows = [row for row in reader if row]

            if not rows:
                raise ValueError('Empty table file')

            headers = rows[0]
            data_rows = rows[1:]

            # Last column is always tooltip - exclude it from display
            display_headers = headers[:-1]
            tooltips = {}
            
            widget['columns'] = display_headers[1:] if len(display_headers) > 1 else []
            widget.heading('#0', text=display_headers[0])
            widget.column('#0', width=200)  # Wider for icon + text

            for col in display_headers[1:]:
                widget.heading(col, text=col)
                widget.column(col, width=100)

            for row in data_rows:
                if len(row) > 1:
                    # Extract property name, values (except last), and tooltip (last)
                    property_name = row[0]
                    values = row[1:-1]  # All except first and last
                    tooltip_text = row[-1]  # Last column is tooltip
                    
                    # Add tooltip icon to property name
                    display_property = f'ⓘ {property_name}'
                    
                    # Insert row and store tooltip
                    widget.insert('', 'end', text=display_property, values=values)
                    tooltips[property_name] = tooltip_text
                else:
                    # Single column case
                    property_name = row[0]
                    display_property = f'ⓘ {property_name}'
                    widget.insert('', 'end', text=display_property, values=[])
                    tooltips[property_name] = f'Information about {property_name}'
            
            # Add tooltip functionality
            self._add_tooltip_handlers(widget, tooltips)
                    
        except Exception as e:
            widget.insert('', 'end', text='Error', values=[str(e)])

    def _add_tooltip_handlers(self, treeview, tooltip_dict):
        """Add tooltip functionality to the treeview."""
        # Clear any existing event bindings to prevent conflicts
        treeview.unbind('<Motion>')
        treeview.unbind('<Leave>')
        
        def on_motion(event):
            try:
                region = treeview.identify_region(event.x, event.y)
                
                # Handle both 'cell' and 'tree' regions
                if region in ['cell', 'tree']:
                    # Try to get the item under the mouse
                    item_id = treeview.identify_row(event.y)
                    
                    if item_id:
                        # Check which column the mouse is over
                        column = treeview.identify_column(event.x)
                        
                        # Only show tooltip when hovering over the first column (#0)
                        if column == '#0':
                            display_text = treeview.item(item_id, 'text')
                            # Extract original property name (remove 'ⓘ ' prefix)
                            property_name = display_text.replace('ⓘ ', '', 1) if display_text.startswith('ⓘ ') else display_text
                            tooltip_text = tooltip_dict.get(property_name, f'Information about {property_name}')
                        
                            # Show tooltip
                            if hasattr(treeview, 'tooltip_window'):
                                treeview.tooltip_window.destroy()
                            
                            # Get absolute coordinates for tooltip positioning
                            abs_x = treeview.winfo_rootx() + event.x + 10
                            abs_y = treeview.winfo_rooty() + event.y + 10
                            
                            treeview.tooltip_window = tk.Toplevel()
                            treeview.tooltip_window.wm_overrideredirect(True)
                            treeview.tooltip_window.wm_geometry(f'+{abs_x}+{abs_y}')
                            
                            label = tk.Label(treeview.tooltip_window, 
                                           text=tooltip_text, 
                                           bg='lightyellow', 
                                           relief='solid', 
                                           borderwidth=1,
                                           wraplength=300,
                                           justify='left',
                                           font=('Arial', 9),
                                           padx=5,
                                           pady=3)
                            label.pack()
                        else:
                            # Hide tooltip when not over first column
                            if hasattr(treeview, 'tooltip_window'):
                                treeview.tooltip_window.destroy()
                                delattr(treeview, 'tooltip_window')
                    else:
                        # Hide tooltip when no item under mouse
                        if hasattr(treeview, 'tooltip_window'):
                            treeview.tooltip_window.destroy()
                            delattr(treeview, 'tooltip_window')
                else:
                    # Hide tooltip when not over tree/cell region
                    if hasattr(treeview, 'tooltip_window'):
                        treeview.tooltip_window.destroy()
                        delattr(treeview, 'tooltip_window')
            except Exception as e:
                print(f'Tooltip error: {e}')

        def on_leave(event):
            try:
                # Hide tooltip when leaving widget
                if hasattr(treeview, 'tooltip_window'):
                    treeview.tooltip_window.destroy()
                    delattr(treeview, 'tooltip_window')
            except Exception as e:
                print(f'Tooltip cleanup error: {e}')
        
        treeview.bind('<Motion>', on_motion)
        treeview.bind('<Leave>', on_leave)
        