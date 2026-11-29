"""Drive ChimeraX from Python (a notebook): start it with its window and send it commands.

Every command is what you would type at ChimeraX's command line::

    with ChimeraX() as cx:
        cx.run("open gb1_meld_300K.cif")         # prints what the Log shows; errors raise
        cx.image("porcupine.png", width=800)     # the 3D view, via ChimeraX's 'save'
        cx.window("window.png")                  # the whole window: Log, Models panel, ...
        cx.movie("mode1.mp4", "mdcif animate #1.1", frames=60)

ChimeraX (found by :func:`find_chimerax`) runs ``_chimerax_driver.py`` at startup, which
connects back to this process over a private channel: this process listens on 127.0.0.1 for a
single connection and accepts it only with a random token that it passed to ChimeraX in its
environment. ChimeraX itself never listens; 'remotecontrol rest' would accept commands from
anyone on the machine (a shared HiPerGator node), and such commands can run Python as you.
On Linux without a display, ChimeraX gets its own Xvfb display, locked with an X cookie.

Each ChimeraX keeps its temporary files (the X cookie, ChimeraX's terminal output) in one
private folder, ``mdcif-chimerax-*`` in the temporary directory, removed by :meth:`close`. On
Linux, ChimeraX and its Xvfb also stop if this process is killed; a folder left behind then
is removed the next time a ChimeraX starts.
"""

import hmac
import json
import os
import secrets
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import weakref
from glob import glob
from pathlib import Path

DRIVER = Path(__file__).with_name("_chimerax_driver.py")
FOLDER_PREFIX = "mdcif-chimerax-"

# ChimeraX, when neither `exe` nor $CHIMERAX names one and none is on PATH
CHIMERAX_NAMES = ("chimerax", "ChimeraX")
CHIMERAX_PATHS = (
    # HiPerGator (UF): 1.12 unpacked from the rpm; the launcher clears PYTHONPATH and adds
    # the libxcb-cursor that Qt needs and HiPerGator lacks
    "/blue/alberto.perezant/t.desilva/mdcif/scratch/chimerax/chimerax-gui.sh",
    "/usr/bin/chimerax",
    "/opt/UCSF/ChimeraX*/bin/ChimeraX",
    "/Applications/ChimeraX*.app/Contents/MacOS/ChimeraX",
    "C:/Program Files/ChimeraX*/bin/ChimeraX.exe",
)


class ChimeraXError(RuntimeError):
    """A ChimeraX command failed; ``log`` holds what the Log showed."""

    def __init__(self, message, log=""):
        super().__init__(message)
        self.log = log


class LogText(str):
    """What the Log showed for a command: a string that a notebook shows as plain text."""

    shown = False

    def _ipython_display_(self):
        if not self.shown and self:
            print(self)


def find_chimerax(exe=None):
    """Path of ChimeraX: ``exe``, $CHIMERAX, PATH, then the usual places; or None.

    The newest match of a pattern in :data:`CHIMERAX_PATHS` wins (ChimeraX-1.12 over 1.9).
    """
    for c in (exe, os.environ.get("CHIMERAX"), *map(shutil.which, CHIMERAX_NAMES)):
        if c and Path(c).exists():
            return str(c)
    for pattern in CHIMERAX_PATHS:
        found = sorted(glob(pattern), key=_version_key)
        if found:
            return found[-1]
    return None


def _version_key(path):
    digits = "".join(c if c.isdigit() else " " for c in path)
    return [int(n) for n in digits.split()]


def _die_with_us(command):
    """``command`` run so that it gets SIGTERM when this process dies, even by SIGKILL (Linux,
    util-linux setpriv; a preexec_fn would not be safe in a threaded notebook kernel)."""
    setpriv = shutil.which("setpriv") if sys.platform.startswith("linux") else None
    return [setpriv, "--pdeathsig", "TERM", "--", *command] if setpriv else list(command)


def _sweep():
    """Remove the folders of ChimeraX runs whose Python process died without cleaning up."""
    if os.name != "posix":                      # os.kill(pid, 0) would kill on Windows
        return
    for folder in Path(tempfile.gettempdir()).glob(FOLDER_PREFIX + "*"):
        try:
            if folder.stat().st_uid != os.getuid():
                continue
            pid = int((folder / "pid").read_text())
            os.kill(pid, 0)                     # still running: keep it
        except ProcessLookupError:
            shutil.rmtree(folder, ignore_errors=True)
        except (OSError, ValueError):
            continue


class _Xvfb:
    """A private X display: Xvfb with a random cookie (-auth) and no TCP.

    xvfb-run on RHEL 9 starts Xvfb without -auth, which lets every user on the node connect
    to the display (and type into ChimeraX). ``-terminate``: Xvfb exits when its last client
    (ChimeraX) disconnects; it also exits if the process that started it dies.
    """

    def __init__(self, size, folder, timeout=20):
        program = shutil.which("Xvfb")
        if program is None or shutil.which("xauth") is None:
            raise FileNotFoundError("no display and no Xvfb/xauth to make one: set DISPLAY")
        auth = Path(folder) / "Xauthority"
        cookie = secrets.token_hex(16)
        # the server loads every cookie in the file; the client looks it up by display number
        self._xauth(auth, ":0", cookie)
        read, write = os.pipe()
        self.proc = subprocess.Popen(
            _die_with_us([program, "-displayfd", str(write), "-auth", str(auth),
                          "-nolisten", "tcp", "-terminate",
                          "-screen", "0", f"{size[0]}x{size[1]}x24", "-dpi", "96"]),
            pass_fds=[write], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.close(write)
        number = _read_line(read, timeout).strip()
        os.close(read)
        if not number.isdigit():
            self.close()
            raise RuntimeError("Xvfb did not start")
        self._xauth(auth, f":{number}", cookie)
        self.env = {"DISPLAY": f":{number}", "XAUTHORITY": str(auth)}

    @staticmethod
    def _xauth(auth, display, cookie):
        subprocess.run(["xauth", "-q", "-f", str(auth), "add", display, ".", cookie],
                       check=True, capture_output=True)

    def close(self):
        if self.proc.poll() is None:
            self.proc.terminate()
            self.proc.wait(10)


def _read_line(fd, timeout):
    import select

    data, end = b"", time.time() + timeout
    while not data.endswith(b"\n") and time.time() < end:
        if select.select([fd], [], [], 0.5)[0]:
            chunk = os.read(fd, 64)
            if not chunk:
                break
            data += chunk
    return data.decode()


def _shutdown(proc, sock, xvfb, folder, timeout=20):
    """Stop ChimeraX (politely, then not) and its display, remove the folder; safe twice."""
    if proc is not None and proc.poll() is None:
        try:
            sock.sendall(b'{"op": "run", "command": "exit"}\n')
        except (AttributeError, OSError):         # never connected, or gone
            proc.terminate()
    if proc is not None:
        try:
            proc.wait(timeout)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()
    if sock is not None:
        sock.close()
    if xvfb is not None:
        xvfb.close()
    if folder is not None:
        shutil.rmtree(folder, ignore_errors=True)


class ChimeraX:
    """A ChimeraX with its window, driven from Python.

    ``exe``: the ChimeraX program (see :func:`find_chimerax`). ``xvfb``: run it on a private
    virtual display; by default only on Linux without $DISPLAY. ``size``: that display's size
    in pixels (the window fills it). ``echo``: print what the Log shows for each command.
    """

    def __init__(self, exe=None, *, xvfb=None, size=(1280, 800), echo=True, timeout=180):
        self.program = find_chimerax(exe)
        if self.program is None:
            raise FileNotFoundError("ChimeraX not found: pass exe= or set CHIMERAX")
        self.echo, self.timeout = echo, timeout
        self._proc = self._sock = self._reader = self._xvfb = None
        _sweep()
        self.folder = Path(tempfile.mkdtemp(prefix=FOLDER_PREFIX))   # private (0700)
        (self.folder / "pid").write_text(str(os.getpid()))
        self.output = self.folder / "chimerax.txt"   # ChimeraX's terminal output, for errors
        token = secrets.token_hex(16)
        listener = socket.create_server(("127.0.0.1", 0))
        env = dict(os.environ, PYTHONPATH="", MDCIF_CHIMERAX_PORT=str(listener.getsockname()[1]),
                   MDCIF_CHIMERAX_TOKEN=token)
        if xvfb is None:
            xvfb = sys.platform.startswith("linux") and not os.environ.get("DISPLAY")
        try:
            if xvfb:
                self._xvfb = _Xvfb(size, self.folder)
                env.update(self._xvfb.env)
            with open(self.output, "wb") as out:
                self._proc = subprocess.Popen(
                    _die_with_us([self.program, "--script", _quote(DRIVER)]), env=env,
                    stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT)
            self._accept(listener, token)
        except BaseException:
            _shutdown(self._proc, None, self._xvfb, self.folder)
            raise
        finally:
            listener.close()
        self._finalizer = weakref.finalize(self, _shutdown, self._proc, self._sock, self._xvfb,
                                           self.folder)
        if self._xvfb is not None:                   # the window fills the virtual screen
            self._request({"op": "resize", "size": list(size)})

    def _accept(self, listener, token):
        """Wait for ChimeraX to connect back with the right token; ignore anyone else."""
        listener.settimeout(1.0)
        end = time.time() + self.timeout
        while time.time() < end:
            if self._proc.poll() is not None:
                raise ChimeraXError(f"ChimeraX exited ({self._proc.returncode}):\n"
                                    + self.output.read_text(errors="replace")[-3000:])
            try:
                conn, _ = listener.accept()
            except TimeoutError:
                continue
            conn.settimeout(2)                   # the token comes at once; don't wait on others
            reader = conn.makefile("rb")
            try:
                hello = json.loads(reader.readline() or b"{}")
            except (OSError, ValueError):
                hello = {}
            if hmac.compare_digest(str(hello.get("token", "")), token):
                conn.settimeout(None)
                self._sock, self._reader = conn, reader
                return
            reader.close()
            conn.close()
        raise ChimeraXError(f"ChimeraX did not connect within {self.timeout} s; its output:\n"
                            + self.output.read_text(errors="replace")[-3000:])

    def _request(self, request):
        if self._sock is None:
            raise ChimeraXError("ChimeraX is closed")
        self._sock.sendall((json.dumps(request) + "\n").encode())
        line = self._reader.readline()
        if not line:
            raise ChimeraXError("ChimeraX stopped; its output:\n"
                                + self.output.read_text(errors="replace")[-3000:])
        return json.loads(line)

    def run(self, command, *, echo=None):
        """Run a ChimeraX command (several with ';'); returns what the Log showed.

        Prints that text unless ``echo=False``. A failed command raises ChimeraXError.
        """
        reply = self._request({"op": "run", "command": command})
        text = LogText(reply.get("log", ""))
        if not reply["ok"]:
            raise ChimeraXError(f"{command}: {reply['error']}", text)
        if self.echo if echo is None else echo:
            if text:
                print(text)
            text.shown = True
        return text

    def image(self, path, width=800, height=None, supersample=3, show=True):
        """Save the 3D view as a picture (ChimeraX 'save'); returns it for the notebook."""
        path = Path(path)
        size = f"width {width}" + (f" height {height}" if height else "")
        self.run(f"save {_quote(path.resolve())} {size} supersample {supersample}", echo=False)
        return _picture(path, show)

    def window(self, path, settle=1.0, show=True):
        """Screenshot of the whole ChimeraX window as it is on screen (panels included).

        ``settle``: seconds to let the Log and the panels catch up before the picture. Message
        boxes left open (an error ChimeraX showed) are closed first, and their text printed.
        """
        path = Path(path)
        time.sleep(settle)
        reply = self._request({"op": "window", "path": str(path.resolve()), "settle": settle})
        if not reply["ok"]:
            raise ChimeraXError(f"window: {reply['error']}", reply.get("log", ""))
        for text in reply.get("closed", []):        # it would have covered the window
            print(f"(closed a ChimeraX message box: {text})")
        return _picture(path, show)

    def open_dialog(self, file, path, settle=1.0, show=True):
        """Open ``file`` the way a user does with File > Open...; returns a screenshot of the
        dialog with the file picked (saved to ``path``) and prints what the Log showed."""
        path = Path(path)
        reply = self._request({"op": "open_dialog", "file": str(Path(file).resolve()),
                               "path": str(path.resolve()), "settle": settle})
        if not reply["ok"]:
            raise ChimeraXError(f"File > Open: {reply['error']}", reply.get("log", ""))
        if self.echo and reply.get("log"):
            print(reply["log"])
        return _picture(path, show)

    def movie(self, path, commands, frames, *, width=480, framerate=25, quality="good",
              show=True):
        """Record ``frames`` frames while ``commands`` play, as an mp4 (ChimeraX 'movie').

        The commands should start something that moves (``mdcif animate``, ``mdcif morph``,
        ``turn y 2 180``). ``width`` in pixels; the height follows the 3D view's shape.
        Returns the movie for the notebook, embedded.
        """
        path = Path(path)
        w, h = (int(v) for v in self.run("windowsize", echo=False).split()[-2:])
        height = 2 * round(width * h / w / 2)           # even, for the h264 encoder
        self.run(f"movie record size {width},{height}", echo=False)
        try:
            self.run(commands)
            self.run(f"wait {frames}", echo=False)
        except BaseException:
            self.run("movie abort", echo=False)
            raise
        self.run(f"movie encode {_quote(path.resolve())} framerate {framerate} "
                 f"quality {quality} wait true", echo=False)
        if not show:
            return path
        from IPython.display import Video

        return Video(str(path), embed=True, width=width,
                     html_attributes="controls loop autoplay muted")

    def close(self):
        """Exit ChimeraX (and its virtual display)."""
        self._finalizer()
        self._sock = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def _quote(path):
    """A path as a ChimeraX command argument."""
    path = str(path)
    return f'"{path}"' if any(c.isspace() or c in ";#'" for c in path) else path


def _picture(path, show):
    if not show:
        return path
    from IPython.display import Image

    return Image(filename=str(path))
