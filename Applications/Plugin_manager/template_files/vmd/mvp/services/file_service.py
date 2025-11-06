from __future__ import annotations
import tkinter as tk
from tkinter import filedialog


class FileService:
    def select_file(self, var: tk.StringVar) -> str:
        """Select a file and set the StringVar with the path."""
        path = filedialog.askopenfilename()
        if path:
            var.set(path)
        return path

    def select_directory(self, var: tk.StringVar) -> str:
        """Select a directory and set the StringVar with the path."""
        path = filedialog.askdirectory()
        if path:
            var.set(path)
        return path