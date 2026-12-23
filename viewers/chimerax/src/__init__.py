"""ChimeraX-MDShO bundle: viewer commands and windows for MDShO files.

Self-contained on purpose: depends only on ChimeraX and numpy, never on the
``mdsho`` core package (ChimeraX has its own Python environment).

Custom init (``custom-init = true`` in pyproject.toml): ``initialize`` runs at startup
and puts the "add models" handler of ``attach`` in place, so MDShO files opened any way
get their data, and adds the MDShO menu to the menu bar (``menu``, with the window);
``finish`` removes both when the bundle is unloaded (reinstall). ChimeraX 1.12 does not call
``finish`` on 'toolshed uninstall' (it deregisters without a session), so ``initialize`` also
watches the toolshed's "bundle uninstalled" trigger and then removes the menu and the handler
and closes the MDShO windows; otherwise the next 'open' raised ModuleNotFoundError in the
handler and the stale menu entries gave error dialogs.

The windows (Qt, imported only with the GUI), in the MDShO menu and in Tools > Structure
Analysis: "MDShO Porcupine" (``porcupine_tool.py``), "MDShO Animate" (``animate_tool.py``),
"MDShO Analyze" (``analyze_tool.py``, whose Geometry tab, ``geometry_tab.py``, is also
opened by ``mdsho plot``) and "MDShO File Info" (``info_tool.py``, the MDShO > File info
submenu and ``mdsho info``). Shared Qt pieces are in ``widgets.py``.
"""

from chimerax.core.toolshed import BundleAPI

__version__ = "0.7.0"

# Command name (as declared in pyproject.toml) -> function name in cmd.py
_COMMANDS = {
    "mdsho": "mdsho",
    "mdsho open": "mdsho_open",
    "mdsho modes": "mdsho_modes",
    "mdsho morph": "mdsho_morph",
    "mdsho animate": "mdsho_animate",
    "mdsho porcupine": "mdsho_porcupine",
    "mdsho plot": "mdsho_plot",
    "mdsho info": "mdsho_info",
}


_uninstall_handlers = {}                # id(session) -> toolshed "bundle uninstalled" handler


def _watch_uninstall(session, bundle_info):
    """On 'toolshed uninstall' of this bundle: what ``finish`` would do, plus closing the
    windows. The modules are bound here: once uninstalled, ``chimerax.mdsho`` is out of
    ``sys.modules`` and its files are gone, so a relative import would fail."""
    from chimerax.core.toolshed import TOOLSHED_BUNDLE_UNINSTALLED, get_toolshed
    from chimerax.core.triggerset import DEREGISTER

    from . import attach, menu

    def uninstalled(_trigger, bi):
        if getattr(bi, "name", None) != bundle_info.name:
            return None
        menu.close_windows(session)
        attach.unregister(session)
        menu.unregister(session)
        _uninstall_handlers.pop(id(session), None)
        return DEREGISTER

    _unwatch_uninstall(session)
    _uninstall_handlers[id(session)] = get_toolshed().triggers.add_handler(
        TOOLSHED_BUNDLE_UNINSTALLED, uninstalled)


def _unwatch_uninstall(session):
    from chimerax.core.toolshed import get_toolshed

    handler = _uninstall_handlers.pop(id(session), None)
    if handler is not None:
        get_toolshed().triggers.remove_handler(handler)


class _MDShOAPI(BundleAPI):
    api_version = 1

    @staticmethod
    def initialize(session, bundle_info):
        from . import attach, menu

        attach.register(session)
        menu.register(session)
        _watch_uninstall(session, bundle_info)

    @staticmethod
    def finish(session, bundle_info):
        from . import attach, menu

        _unwatch_uninstall(session)
        attach.unregister(session)
        menu.unregister(session)

    @staticmethod
    def register_command(bi, ci, logger):
        from chimerax.core.commands import register

        from . import cmd

        name = _COMMANDS[ci.name]
        register(ci.name, getattr(cmd, name + "_desc"), getattr(cmd, name), logger=logger)

    @staticmethod
    def start_tool(session, bi, ti):
        """The windows of the MDShO menu (Qt: GUI only). Porcupine, Animate and File Info
        are one per session; Analyze: an empty window, else the newest, else a new one."""
        from chimerax.core.tools import get_singleton

        from .menu import ANIMATE, INFO, PORCUPINE

        if ti.name == PORCUPINE:
            from .porcupine_tool import MdshoPorcupine

            return get_singleton(session, MdshoPorcupine, PORCUPINE)
        if ti.name == ANIMATE:
            from .animate_tool import MdshoAnimate

            return get_singleton(session, MdshoAnimate, ANIMATE)
        if ti.name == INFO:
            from .info_tool import MdshoInfo

            return get_singleton(session, MdshoInfo, INFO)
        from .analyze_tool import menu_window

        return menu_window(session)


bundle_api = _MDShOAPI()
