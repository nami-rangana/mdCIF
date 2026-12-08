"""ChimeraX side of :mod:`mdcif.chimerax`, run inside ChimeraX with ``chimerax --script``.

It runs in ChimeraX's own Python, so it uses the standard library and chimerax only (never the
mdcif package). It connects back to the Python process that started ChimeraX (127.0.0.1, port
in $MDCIF_CHIMERAX_PORT), proves who it is with the secret in $MDCIF_CHIMERAX_TOKEN, and then
answers requests, one JSON object per line in each direction:

    {"op": "run", "command": "open x.cif"}  ->  {"ok": true, "log": "..."}
    {"op": "window", "path": "w.png"}       ->  {"ok": true, "log": "", "size": [w, h],
                                                 "closed": [text of message boxes closed]}
    {"op": "open_dialog", "file": "x.cif", "path": "d.png"}  File > Open with a screenshot
    {"op": "resize", "size": [w, h]}        ->  {"ok": true, "log": ""}
    a failed request                        ->  {"ok": false, "error": "...", "log": "..."}

Each request runs on ChimeraX's main thread (``session.ui.thread_safe``), one at a time; the
thread that reads the socket only waits for it. Nothing here listens for connections. When the
connection closes (the notebook's kernel stopped), ChimeraX exits.
"""

import html
import json
import os
import queue
import re
import socket
import threading
import time
import traceback

from chimerax.core.commands import run
from chimerax.core.errors import UserError
from chimerax.core.logger import HtmlLog

# the command line ChimeraX echoes in the Log, from log_command in chimerax.core.commands.cli
ECHO = re.compile(r'class="cxcmd_as_cmd"><a href="[^"]*">(.*?)</a>', re.S)
LEVELS = ("", "Warning: ", "Error: ", "Bug: ")


def _plain(text):
    """HTML from the Log as plain text (html2text ships with ChimeraX)."""
    try:
        import html2text
    except ImportError:
        text = html.unescape(re.sub(r"<[^>]+>", " ", re.sub(r"<br\s*/?>|</tr>", "\n", text)))
    else:
        h = html2text.HTML2Text()
        h.ignore_links = h.ignore_images = h.ignore_emphasis = h.ignore_tables = True
        h.body_width = 0
        text = h.handle(text)
    lines = (line.rstrip() for line in text.splitlines())
    return "\n".join(line for line in lines if line.strip(" -|"))


class _Capture(HtmlLog):
    """What the Log shows while one request runs, as lines of plain text."""

    excludes_other_logs = False

    def __init__(self, command=None):
        super().__init__()
        self.command, self.lines = command, []

    def log(self, level, msg, image_info, is_html):
        if is_html:
            echo = ECHO.search(msg)
            if echo:                    # a command line: skip the request's own, keep others
                text = html.unescape(echo.group(1))
                if text != self.command:
                    self.lines.append(f"> {text}")
                return False
            msg = _plain(msg)
        prefix = LEVELS[level] if 0 <= level < len(LEVELS) else ""
        self.lines.append(prefix + msg.strip("\n"))
        return False


def _settle(seconds):
    """Let Qt work for a while: the Log (a web page) and the panels repaint late."""
    from Qt.QtWidgets import QApplication

    end = time.time() + seconds
    while time.time() < end:
        QApplication.processEvents()
        time.sleep(0.02)


def _save(picture, path):
    if not picture.save(path, "PNG"):
        raise OSError(f"could not save {path}")
    return [picture.width(), picture.height()]


def _close_messages():
    """Close message boxes left open (e.g. an error ChimeraX logged); returns their text."""
    from Qt.QtWidgets import QApplication, QErrorMessage, QMessageBox, QTextEdit

    texts = []
    for box in QApplication.topLevelWidgets():
        for _ in range(50):             # a QErrorMessage shows its queued messages one by one
            if not (box.isVisible() and isinstance(box, (QErrorMessage, QMessageBox))):
                break
            if isinstance(box, QMessageBox):
                texts.append(box.text())
            else:
                edit = box.findChild(QTextEdit)
                texts.append(edit.toPlainText() if edit is not None else "")
            box.done(0)
    return [t.strip() for t in texts]


def _grab_window(path, settle, reply):
    """Screenshot of the main window as it is on the screen: graphics, Log, panels."""
    _settle(settle)
    reply["closed"] = _close_messages()     # they would cover the window
    if reply["closed"]:
        _settle(0.5)                        # repaint what they covered
    window = session.ui.main_window     # noqa: F821  (session: set by ChimeraX's runscript)
    return _save(window.screen().grabWindow(int(window.winId())), path)


def _open_dialog(path, shot, settle):
    """File > Open...: pick ``path`` in the dialog, save a screenshot, click Open."""
    from Qt.QtCore import Qt, QTimer
    from Qt.QtWidgets import QApplication, QFileDialog, QLineEdit, QPushButton

    state = {"tries": 0}

    def pick():
        dialog = QApplication.activeModalWidget()
        if not isinstance(dialog, QFileDialog):
            state["tries"] += 1
            if state["tries"] < 100:
                QTimer.singleShot(100, pick)
            return
        dialog.setDirectory(os.path.dirname(path))
        dialog.findChild(QLineEdit).setText(path)          # typed into "File name"
        QTimer.singleShot(int(1000 * settle), lambda: click(dialog))

    def click(dialog):
        state["size"] = _save(dialog.grab(), shot)
        buttons = [b for b in dialog.findChildren(QPushButton)
                   if b.text().replace("&", "") == "Open"]
        if buttons and buttons[0].isEnabled():
            buttons[0].click()
        if dialog.isVisible():                                  # never leave it blocking
            state["error"] = f"could not pick {path} in the dialog"
            dialog.reject()

    window = session.ui.main_window                                    # noqa: F821
    menu = next(a.menu() for a in window.menuBar().actions()
                if a.text().replace("&", "") == "File")
    action = next(a for a in menu.actions() if a.text().replace("&", "").startswith("Open"))

    def give_up():
        dialog = QApplication.activeModalWidget()
        if isinstance(dialog, QFileDialog):
            state["error"] = "the File > Open dialog did not take the file in 30 s"
            dialog.reject()

    watchdog = QTimer()
    watchdog.setSingleShot(True)
    watchdog.timeout.connect(give_up)
    watchdog.start(30000)
    QTimer.singleShot(100, pick)
    native = Qt.ApplicationAttribute.AA_DontUseNativeDialogs
    was = QApplication.testAttribute(native)
    QApplication.setAttribute(native, True)     # Qt's own dialog (Windows, macOS): one we can fill
    try:
        action.trigger()                # returns when the dialog closes
    finally:
        QApplication.setAttribute(native, was)
        watchdog.stop()
    _settle(settle)                     # ChimeraX opens the file just after that
    if "size" not in state or "error" in state:
        raise RuntimeError(state.get("error", "the File > Open dialog did not appear"))
    return state["size"]


def _show_command(command):
    """Put a command in ChimeraX's command line, as if it had been typed there."""
    try:
        from chimerax.cmd_line.tool import CommandLine
    except ImportError:
        return
    for tool in session.tools.list():                                  # noqa: F821
        if isinstance(tool, CommandLine):
            tool.cmd_replace(command)


def _handle(request, replies):
    """Run one request on the main thread and put its reply on ``replies``."""
    capture = _Capture(request.get("command"))
    session.logger.add_log(capture)     # noqa: F821
    reply = {"ok": True}
    try:
        if request["op"] == "run":
            _show_command(request["command"])
            run(session, request["command"])                            # noqa: F821
        elif request["op"] == "window":
            reply["size"] = _grab_window(request["path"], request.get("settle", 1.0), reply)
        elif request["op"] == "open_dialog":
            reply["size"] = _open_dialog(request["file"], request["path"],
                                         request.get("settle", 1.0))
        elif request["op"] == "resize":                 # fill a virtual screen
            window = session.ui.main_window                             # noqa: F821
            window.move(0, 0)
            window.resize(*request["size"])
        else:
            raise ValueError(f"unknown request {request['op']!r}")
    except UserError as exc:
        reply = {"ok": False, "error": str(exc)}
    except Exception:
        reply = {"ok": False, "error": traceback.format_exc()}
    finally:
        session.logger.remove_log(capture)                             # noqa: F821
    # Qt's file dialog warns about its file watcher where inotify is short (HiPerGator)
    reply["log"] = "\n".join(line for line in capture.lines
                             if line.strip() and "inotify_add_watch" not in line)
    replies.put(reply)


def _serve(port, token):
    sock = socket.create_connection(("127.0.0.1", port))
    sock.sendall((json.dumps({"token": token, "pid": os.getpid()}) + "\n").encode())
    replies = queue.Queue()
    with sock, sock.makefile("rb") as reader:
        for line in reader:
            request = json.loads(line)
            session.ui.thread_safe(_handle, request, replies)          # noqa: F821
            sock.sendall((json.dumps(replies.get()) + "\n").encode())
    session.ui.thread_safe(run, session, "exit")                       # noqa: F821


threading.Thread(target=_serve, name="mdcif driver", daemon=True,
                 args=(int(os.environ.pop("MDCIF_CHIMERAX_PORT")),
                       os.environ.pop("MDCIF_CHIMERAX_TOKEN"))).start()
