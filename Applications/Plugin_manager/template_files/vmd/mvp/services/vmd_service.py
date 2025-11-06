from __future__ import annotations
import socket
import os
from pathlib import Path
import tkinter as tk
from tkinter import messagebox


class VMDService:
    def __init__(self, vmd_port: int = 5555):
        self.vmd_port = vmd_port

    def load_file_to_viewer(self, file_path: str) -> None:
        """Load a PDB/CIF file into VMD or display other files in a text viewer."""
        if not file_path or not os.path.exists(file_path):
            messagebox.showwarning('File Not Found', f'The file was not found:\n{file_path}')
            return

        ext = os.path.splitext(file_path)[1].lower()
        if ext in ['.pdb', '.cif']:
            try:
                with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
                    s.connect(('localhost', self.vmd_port))
                    command = f'mol new \"{file_path}\"\n'
                    s.send(command.encode())
                    print(f'Load command sent to VMD for file: {file_path}')
            except Exception as e:
                messagebox.showwarning('VMD Connection Warning', f'Could not send load command to VMD.\nError: {e}')
        else:
            # Display content in a new window for other file types
            self._display_file_content(file_path)

    def _display_file_content(self, file_path: str) -> None:
        """Display file content in a new window."""
        try:
            content = Path(file_path).read_text(encoding='utf-8', errors='ignore')
            viewer = tk.Toplevel()
            viewer.title(os.path.basename(file_path))
            viewer.geometry('800x600')
            text_widget = tk.Text(viewer, wrap='word', state='normal')
            text_widget.insert('1.0', content)
            text_widget.configure(state='disabled')
            scrollbar = tk.Scrollbar(viewer, orient='vertical', command=text_widget.yview)
            text_widget.configure(yscrollcommand=scrollbar.set)
            scrollbar.pack(side='right', fill='y')
            text_widget.pack(side='left', fill='both', expand=True)
        except Exception as e:
            messagebox.showwarning('File Read Error', f'Failed to read or display file:\n{e}')

    def visualize(self, post_dir: str | Path) -> None:
        """Send a visualization command to VMD via socket."""
        if not post_dir:
            print('Missing post output directory; cannot visualize in VMD.')
            return
        
        try:
            with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
                s.connect(('localhost', self.vmd_port))
                command = f'vmd_visualize_sbl_plugin "{post_dir}"\n'
                s.send(command.encode())
                print(f'Visualization command sent to VMD with post directory: {post_dir}')
        except Exception as e:
            print(f'Could not connect to VMD socket: {e}')
            messagebox.showwarning('VMD Connection Warning', 
                                 f'Could not connect to VMD on port {self.vmd_port}.\nError: {e}')