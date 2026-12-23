"""PyMOL plugin for MDShO files: commands and windows (the ChimeraX bundle's, for PyMOL).

Usage (each model of the file becomes an object, in a group named after the file)::

    load gb1.cif                                group gb1: gb1_m1, gb1_m2, ... (or mdsho_load)
    mdsho_modes gb1                             list models, populations and modes again
    mdsho_porcupine gb1_m1, mode=1, scale=3     CGO arrows gb1_m1_mode1_porcupine
    mdsho_animate gb1_m1, mode=1                new object gb1_m1_mode1 swinging along mode 1
    mdsho_animate gb1_m2, mode=1, scope=global  ... along global PC1 (the clustering axis)
    mdsho_morph gb1, frames=20                  new object gb1_morph through the models
    mdsho_plot distance, gb1_m1///10/CA, gb1_m1///40/CA     a distance at every frame of a mode
    mdsho_movie gb1_m1_mode1.gif, gb1_m1_mode1  one cycle of the animation as a movie
    mdsho_info gb1_m2, md                       what the file holds (provenance, clusters, modes,
                                                ...): the File Info window on that section, or
                                                printed without the window
    mdsho_window porcupine                      a window of the MDShO menu (also animate,
                                                analyze, info)
    mdsho                                       the plugin's status

``amplitude`` / ``scale`` are in standard deviations of the mode (k in k * sigma * v, sigma in
angstroms: sqrt(lambda) for PCA, with the elements' standard masses taken out for quasi-harmonic
modes). Self-contained: needs only PyMOL and numpy (and matplotlib for the plot window and plot
images).

Modules: ``attach`` (the load hook, the registry of MDShO objects, sessions), ``commands``
(the commands and their Qt-free helpers), ``plot`` (plots: data, drawing, files),
``mdsho_data`` (the file, shared with the ChimeraX bundle). The windows (Qt, imported only with
the GUI) are in the MDShO menu (``menu.py``) and under Plugin > MDShO: "MDShO Porcupine"
(``porcupine_tool.py``), "MDShO Animate" (``animate_tool.py``) and "MDShO Analyze"
(``analyze_tool.py``, whose Geometry tab, ``geometry_tab.py``, is also opened by
``mdsho_plot``) and "MDShO File Info" (``info_tool.py``, the MDShO > File info submenu and
``mdsho_info``); shared Qt pieces in ``widgets.py``.
"""

__version__ = "0.4.0"

from .commands import (  # noqa: E402  (the modules import __version__ from here)
    mdsho,
    mdsho_animate,
    mdsho_info,
    mdsho_load,
    mdsho_modes,
    mdsho_morph,
    mdsho_movie,
    mdsho_plot,
    mdsho_porcupine,
    mdsho_window,
)

_OBJECT_ARG = ("mdsho_modes", "mdsho_morph", "mdsho_animate", "mdsho_porcupine", "mdsho_info")


def __init_plugin__(app=None):
    """The plugin's init (PyMOL's plugin manager, or by hand): the commands, the load hook,
    the session tasks, and the MDShO menu when PyMOL has its window. Safe to call again."""
    from pymol import cmd

    from . import attach, commands

    attach.register()
    for f in (mdsho, mdsho_load, mdsho_modes, mdsho_morph, mdsho_animate, mdsho_porcupine,
              mdsho_plot, mdsho_movie, mdsho_info, mdsho_window):
        cmd.extend(f.__name__, f)
    cmd.extend("mdsho_open", mdsho_load)
    try:                                            # Tab completes object names
        for name in _OBJECT_ARG:
            cmd.auto_arg[0][name] = cmd.auto_arg[0]["enable"]
    except Exception:
        pass
    if commands.gui_window() is not None:
        from . import menu

        menu.register()
    print(f" mdsho_pymol {__version__} loaded: mdsho_load, mdsho_modes, mdsho_morph, "
          "mdsho_animate, mdsho_porcupine, mdsho_plot, mdsho_movie, mdsho_info, mdsho_window "
          "(type 'mdsho' for more)")
