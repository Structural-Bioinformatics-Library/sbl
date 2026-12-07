from __future__ import annotations
import panel as pn

class NotifyService:
    def show(self, level: str, message: str, duration: int = 3000) -> None:
        try:
            if level == 'error':
                pn.state.notifications.error(message, duration=duration)
            elif level == 'warning':
                pn.state.notifications.warning(message, duration=duration)
            elif level == 'success':
                pn.state.notifications.success(message, duration=duration)
            else:
                pn.state.notifications.info(message, duration=duration)
        except Exception:
            print(f'[{level}] {message}')
