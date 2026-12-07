from __future__ import annotations
from tkinter import messagebox


class NotifyService:
    def show_error(self, title: str, message: str) -> None:
        """Show an error message box."""
        messagebox.showerror(title, message)

    def show_warning(self, title: str, message: str) -> None:
        """Show a warning message box."""
        messagebox.showwarning(title, message)

    def show_info(self, title: str, message: str) -> None:
        """Show an info message box."""
        messagebox.showinfo(title, message)

    def ask_yes_no(self, title: str, message: str) -> bool:
        """Ask a yes/no question; True for Yes."""
        return bool(messagebox.askyesno(title, message))

    def print_message(self, message: str) -> None:
        """Print a message to console."""
        print(message)