"""
PyMOL Plugin Package

This plugin integrates with PyMOL using pymol.Qt for Qt bindings.
It is registered via PyMOL's plugin system using addmenuitemqt.
"""


def __init_plugin__(app=None):
    """
    PyMOL's plugin initialization hook.
    Called automatically when PyMOL loads plugins from the startup directory.
    """
    from pymol.plugins import addmenuitemqt
    from .gui import show_plugin_gui, PLUGIN_TITLE

    # Register menu item in PyMOL's Plugin menu
    addmenuitemqt(PLUGIN_TITLE, show_plugin_gui)
    print(f"{PLUGIN_TITLE} plugin loaded successfully!")
