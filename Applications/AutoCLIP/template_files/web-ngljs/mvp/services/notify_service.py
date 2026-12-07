from __future__ import annotations
import panel as pn

class NotifyService:
    def __init__(self) -> None:
        pass

    def show(self, level: str, message: str, duration: int = 5000) -> None:
        try:
            if hasattr(pn.state, 'notifications') and pn.state.notifications is not None:
                getattr(pn.state.notifications, level)(message, duration=duration)
            else:
                print(f'[{level.upper()}] {message}')
        except Exception:
            print(f'[{level.upper()}] {message}')
