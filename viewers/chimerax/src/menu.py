"""The MDCIF menu in ChimeraX's menu bar, just before Help (GUI only):

    MDCIF > Porcupine...    the window "MDCIF Porcupine" (porcupine_tool.py)
            Animate...      the window "MDCIF Animate"   (animate_tool.py)
            Analyze...      the window "MDCIF Analyze"   (analyze_tool.py)
            ─────────
            File info  >    File, System, MD, ... (mdcif_data.INFO_SECTIONS): the window
                            "MDCIF File Info" (info_tool.py) on that section's tab

Each window entry runs 'ui tool show "MDCIF ..."', logged, which starts the window or brings it
to the front (the windows are also in Tools > Structure Analysis). Porcupine, Animate and File
Info are one per session. Analyze is one per plot: 'ui tool show' raises all of them, and the
menu then puts an empty one on top, else the newest. A File info entry runs 'mdcif info section
KEY', logged.

ChimeraX puts a new submenu among a menu's entries in alphabetical order, so File info (made
before its entries) is added by hand at the bottom, after a separator, with the menu's own
``addMenu``; ``add_menu_entry`` then finds it by object name.

``register`` (bundle custom init) adds the entries with ``MainWindow.add_menu_entry``, which
makes a missing top-level menu before Help (chimerax/ui/gui.py). At startup ChimeraX
initializes the bundle before its main window exists, so the entries are added on the GUI's
'ready' trigger, as ChimeraX's own open_command adds its File menu entries; a 'devel install'
during a session finds the window and adds them at once.

``unregister`` takes the entries and the menu out of the menu bar at once. ChimeraX 1.12 does
not call a bundle's ``finish`` on 'toolshed uninstall', so ``__init__.py`` also calls it (and
``close_windows``) from the toolshed's "bundle uninstalled" trigger. ChimeraX's
``remove_menu`` only schedules the menu's deletion (``deleteLater``), and a 'devel install' in
the same session would find that dying menu by name and add its entries to it. ``register``
also removes an MDCIF menu that is already there, so the menu bar never has two.

No Qt imports: the menu bar is reached through the main window (Qt objects' own methods), so the
tests can use stand-ins.
"""

MENU = "MDCIF"
PORCUPINE, ANIMATE, ANALYZE = "MDCIF Porcupine", "MDCIF Animate", "MDCIF Analyze"
INFO = "MDCIF File Info"
INFO_MENU = "File info"                 # the submenu of the file information sections
ENTRIES = (
    ("Porcupine...", PORCUPINE, "Arrows for one or more modes of an mdcif model, with sliders"),
    ("Animate...", ANIMATE, "Play a model along one of its modes, with sliders; save a movie"),
    ("Analyze...", ANALYZE, "Plot distances, angles and dihedrals along a mode animation"),
)

_registered = {}                        # id(session) -> {"actions": [...], "ready": handler}


def register(session):
    """Add the MDCIF menu (now if the main window exists, else when the GUI is ready)."""
    ui = session.ui
    if not getattr(ui, "is_gui", False):
        return
    unregister(session)
    state = _registered[id(session)] = {"actions": [], "ready": None}
    if getattr(ui, "main_window", None) is not None:
        _add_entries(session)
    else:
        state["ready"] = ui.triggers.add_handler("ready", lambda *_: _add_entries(session))


def unregister(session):
    """Take the MDCIF menu out of the menu bar, at once."""
    state = _registered.pop(id(session), None)
    ui = session.ui
    if state is not None and state["ready"] is not None:
        ui.triggers.remove_handler(state["ready"])
    main_window = getattr(ui, "main_window", None)
    if getattr(ui, "is_gui", False) and main_window is not None:
        _remove_menus(main_window)


def is_registered(session):
    return id(session) in _registered


def close_windows(session):
    """Close the open MDCIF windows (the bundle is uninstalled: their code is gone, and a
    window would go on logging commands that no longer exist). Arrows and copies stay."""
    names = {name for _, name, _ in ENTRIES} | {INFO}
    for tool in list(session.tools.list()):
        if getattr(tool, "tool_name", None) in names:
            discard = getattr(tool, "discard_pending", None)
            if discard is not None:                 # no Log line for a command that is gone
                discard()
            tool.delete()


def _add_entries(session):
    state = _registered.get(id(session))
    if state is None:                           # unregistered before the GUI was ready
        return
    from .mdcif_data import INFO_SECTIONS, INFO_TIPS

    main_window = session.ui.main_window
    _remove_menus(main_window)                  # never two MDCIF menus, never entries twice
    actions = [
        main_window.add_menu_entry([MENU], label, lambda *_, name=name: show_tool(session, name),
                                   tool_tip=tip)
        for label, name, tip in ENTRIES]
    [menu] = _menus(main_window)
    menu.addSeparator()
    submenu = menu.addMenu(INFO_MENU)           # at the bottom, before its entries
    submenu.setObjectName(INFO_MENU)
    submenu.setToolTipsVisible(True)
    actions += [
        main_window.add_menu_entry([MENU, INFO_MENU], name,
                                   lambda *_, key=key: show_info(session, key),
                                   tool_tip=INFO_TIPS.get(key))
        for key, name in INFO_SECTIONS]
    state["actions"] = actions


def _child_menus(widget, name=None):
    """The menus among a widget's children (named ``name``): found by object name, as
    ``add_menu_entry`` does."""
    return [c for c in widget.children()
            if hasattr(c, "menuAction") and (name is None or c.objectName() == name)]


def _menus(main_window):
    """The MDCIF menus in the menu bar."""
    return _child_menus(main_window.menuBar(), MENU)


def _clear(menu):
    """Take the entries out of ``menu`` and its submenus. The entries belong to the main
    window, so they are deleted too; a submenu's own action and the separator go with their
    menus. Submenus lose their name (``add_menu_entry`` finds menus by name)."""
    submenus = _child_menus(menu)
    own = [sub.menuAction() for sub in submenus]
    for sub in submenus:
        _clear(sub)
        sub.setObjectName(f"{sub.objectName()} (removed)")
    for action in menu.actions():
        menu.removeAction(action)
        if not any(action is a for a in own):
            action.deleteLater()


def _remove_menus(main_window):
    """Remove the MDCIF menus now: their entries, their place in the menu bar and their name;
    Qt deletes the menus later."""
    bar = main_window.menuBar()
    for menu in _menus(main_window):
        _clear(menu)
        bar.removeAction(menu.menuAction())
        menu.setObjectName(f"{MENU} (removed)")     # add_menu_entry finds menus by this name
        menu.deleteLater()


def show_tool(session, name):
    """A menu entry: 'ui tool show NAME' (logged); for Analyze, then an empty window on top,
    else the newest. Returns the window."""
    from chimerax.core.commands import StringArg, run

    tool = run(session, f"ui tool show {StringArg.unparse(name)}")
    if name == ANALYZE:
        from .analyze_tool import menu_window

        tool = menu_window(session, create=False) or tool
        if tool is not None:
            tool.display(True)
    return tool


def show_info(session, key):
    """A File info entry: 'mdcif info section KEY' (logged), which opens the File Info window
    on that section."""
    from chimerax.core.commands import run

    return run(session, f"mdcif info section {key}")
