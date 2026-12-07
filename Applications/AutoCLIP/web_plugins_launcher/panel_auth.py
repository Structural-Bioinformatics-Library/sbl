"""Bokeh auth module for SBL plugin servers (local mode).

Validates the ``SBL_AUTH_TOKEN`` on the initial HTTP request that creates a
Bokeh/Panel session.  Subsequent WebSocket frames are authenticated by the
session ID that Bokeh generates after the successful initial load — no
per-message re-authentication is needed.

Usage:  panel serve gui.py --auth-module /path/to/panel_auth.py
"""
from __future__ import annotations

import os
import secrets
from tornado.web import RequestHandler

_EXPECTED_TOKEN: str = os.environ.get("SBL_AUTH_TOKEN", "")


def get_user(request_handler: RequestHandler) -> str | None:
    """Called by Bokeh on every new session request.

    Returns a non-``None`` value to grant access, or ``None`` to reject.
    """
    token = request_handler.get_argument("token", None)
    if token and _EXPECTED_TOKEN and secrets.compare_digest(token, _EXPECTED_TOKEN):
        return "authenticated"
    return None  # Bokeh will redirect to get_login_url()


def get_login_url(request_handler: RequestHandler) -> str:
    """Redirect target for unauthenticated users.

    There is no login page — the user simply sees a 403-style message.
    """
    return "/unauthorized"
