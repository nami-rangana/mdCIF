"""mdcif.chimerax: finding ChimeraX, the private channel and its errors (with a fake ChimeraX),
and one run of the real ChimeraX when it is installed."""

import os
import shutil
import stat
import sys
from pathlib import Path

import pytest

from mdcif import chimerax
from mdcif.chimerax import ChimeraX, ChimeraXError, LogText, find_chimerax

# A stand-in for ChimeraX + _chimerax_driver.py: connects back like the driver (after an
# intruder with a wrong token, which must be turned away) and answers requests.
FAKE = r'''
import json, os, socket, sys
port, token = int(os.environ["MDCIF_CHIMERAX_PORT"]), os.environ["MDCIF_CHIMERAX_TOKEN"]
assert os.environ["PYTHONPATH"] == "" and sys.argv[1] == "--script"
intruder = socket.create_connection(("127.0.0.1", port))
intruder.sendall(b'{"token": "guess"}\n')
assert intruder.recv(1) == b""                      # closed on us
sock = socket.create_connection(("127.0.0.1", port))
sock.sendall((json.dumps({"token": token}) + "\n").encode())
for line in sock.makefile("rb"):
    req = json.loads(line)
    reply = {"ok": True, "log": ""}
    if req["op"] == "run":
        cmd = req["command"]
        if cmd == "exit":
            break
        if cmd.startswith("fail"):
            reply = {"ok": False, "error": "no such thing", "log": "half done"}
        elif cmd.startswith("save "):
            open(cmd.split()[1], "wb").write(b"png")
        else:
            reply["log"] = "ran " + cmd
    elif req["op"] == "window":
        open(req["path"], "wb").write(b"png")
    sock.sendall((json.dumps(reply) + "\n").encode())
'''


def _program(tmp_path, body):
    """An executable that runs ``body`` with this Python (a fake ChimeraX)."""
    script = tmp_path / "fake.py"
    script.write_text(body)
    exe = tmp_path / "fake_chimerax"
    exe.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{script}" "$@"\n')
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    return str(exe)


def test_find_chimerax(tmp_path, monkeypatch):
    monkeypatch.delenv("CHIMERAX", raising=False)
    monkeypatch.setattr(chimerax.shutil, "which", lambda name: None)
    for version in ("1.9", "1.12", "1.10"):
        exe = tmp_path / f"ChimeraX-{version}" / "bin" / "ChimeraX"
        exe.parent.mkdir(parents=True)
        exe.touch()
    monkeypatch.setattr(chimerax, "CHIMERAX_PATHS", (str(tmp_path / "ChimeraX*/bin/ChimeraX"),))
    assert find_chimerax().endswith("ChimeraX-1.12/bin/ChimeraX")      # newest, not 1.9
    on_path = tmp_path / "chimerax"
    on_path.touch()
    monkeypatch.setattr(chimerax.shutil, "which", lambda name: str(on_path))
    assert find_chimerax() == str(on_path)
    monkeypatch.setenv("CHIMERAX", str(tmp_path / "ChimeraX-1.9/bin/ChimeraX"))
    assert find_chimerax().endswith("1.9/bin/ChimeraX")                 # $CHIMERAX first
    assert find_chimerax(str(on_path)) == str(on_path)                 # exe= before all
    monkeypatch.setattr(chimerax, "CHIMERAX_PATHS", ())
    monkeypatch.delenv("CHIMERAX")
    monkeypatch.setattr(chimerax.shutil, "which", lambda name: None)
    assert find_chimerax() is None
    with pytest.raises(FileNotFoundError, match="ChimeraX not found"):
        ChimeraX()


@pytest.mark.skipif(sys.platform == "win32", reason="the fake is a shell script")
def test_channel_with_fake_chimerax(tmp_path, capsys):
    cx = ChimeraX(_program(tmp_path, FAKE), xvfb=False, timeout=30)
    text = cx.run("open x.cif")
    assert text == "ran open x.cif" and isinstance(text, LogText)
    assert capsys.readouterr().out == "ran open x.cif\n"
    assert cx.run("view", echo=False) == "ran view" and capsys.readouterr().out == ""
    with pytest.raises(ChimeraXError, match="fail me: no such thing") as err:
        cx.run("fail me")
    assert err.value.log == "half done"
    assert cx.image(tmp_path / "a.png", width=10, show=False).read_bytes() == b"png"
    assert cx.window(tmp_path / "w.png", settle=0, show=False).exists()
    proc = cx._proc
    cx.close()
    assert proc.returncode == 0
    with pytest.raises(ChimeraXError, match="closed"):
        cx.run("view")
    cx.close()                                          # twice is fine


@pytest.mark.skipif(sys.platform == "win32", reason="the fake is a shell script")
def test_chimerax_that_dies(tmp_path):
    exe = _program(tmp_path, 'print("no display, giving up"); raise SystemExit(3)')
    with pytest.raises(ChimeraXError, match=r"exited \(3\)[\s\S]*no display, giving up"):
        ChimeraX(exe, xvfb=False, timeout=30)


KILLED = r'''
import os, sys
from mdcif.chimerax import ChimeraX
cx = ChimeraX(sys.argv[1], xvfb=True, timeout=30)
print(cx._xvfb.proc.pid, cx._proc.pid, cx.folder, flush=True)
os.kill(os.getpid(), 9)                               # a kernel killed by the OOM killer
'''


@pytest.mark.skipif(not (sys.platform.startswith("linux") and shutil.which("Xvfb")
                         and shutil.which("xauth") and shutil.which("setpriv")),
                    reason="needs Linux with Xvfb, xauth and setpriv")
def test_killed_python_leaves_nothing(tmp_path):
    import subprocess
    import time

    script = tmp_path / "killed.py"
    script.write_text(KILLED)
    out = subprocess.run([sys.executable, str(script), _program(tmp_path, FAKE)],
                         capture_output=True, text=True, timeout=60)
    xvfb, child, folder = out.stdout.split()
    assert out.returncode == -9 and Path(folder).is_dir()
    for _ in range(50):                                 # SIGTERM from the dead parent
        alive = [p for p in (xvfb, child) if Path(f"/proc/{p}").exists()
                 and "zombie" not in Path(f"/proc/{p}/status").read_text().lower()]
        if not alive:
            break
        time.sleep(0.1)
    assert not alive
    chimerax._sweep()                                   # what the next ChimeraX() does
    assert not Path(folder).exists()


def test_log_text_display(capsys):
    text = LogText("window size 600 400")
    text._ipython_display_()
    text.shown = True
    text._ipython_display_()
    assert capsys.readouterr().out == "window size 600 400\n"
    assert chimerax._quote(Path("/a b/c.cif")) == '"/a b/c.cif"'
    assert chimerax._quote("/a/c.cif") == "/a/c.cif"


def _can_show_chimerax():
    if find_chimerax() is None:
        return False
    if sys.platform.startswith("linux") and not os.environ.get("DISPLAY"):
        return bool(shutil.which("Xvfb") and shutil.which("xauth"))
    return True


@pytest.mark.skipif(not _can_show_chimerax(), reason="no ChimeraX (or no display) here")
def test_real_chimerax(tmp_path):
    with ChimeraX(echo=False) as cx:
        assert "UCSF ChimeraX version" in cx.run("version")
        with pytest.raises(ChimeraXError, match="Unknown command"):
            cx.run("no_such_command")
        assert cx.image(tmp_path / "view.png", width=120, show=False).stat().st_size > 0
        assert cx.window(tmp_path / "window.png", show=False).stat().st_size > 0
