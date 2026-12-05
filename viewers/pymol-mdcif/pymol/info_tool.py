"""The MDCIF File Info window: what an mdcif file holds, one tab per section (GUI only).

    ┌ MDCIF File Info ─────────────────────────────────────────────────┐
    │ File  [gb1_meld_300K.cif  (gb1)                      ▾]  [Copy]  │
    │ [File][System][MD][Sources][Cluster][Modes][Landscape]...        │
    │  Engine          AMBER 24 (pmemd.cuda.MPI, multipmemd)           │
    │  Force field     ff19SB                                          │
    │  Temperature     300 K                                           │
    │  ...                                                             │
    └──────────────────────────────────────────────────────────────────┘

One per session (MDCIF > File info > a section, Plugin > MDCIF > File info, 'mdcif_window
info'). Ported from the ChimeraX bundle. A File info entry runs 'mdcif_info section=KEY', which
opens the window (or brings it to the front) on that section's tab; 'mdcif_info gb1_m2,
cluster' also chooses the file (of object gb1_m2). Everything shown comes from the file, the
same for each of its objects, so the window chooses among the loaded files (``FileBox``), not
objects, and highlights no model's rows. The tabs are ``mdcif_data.INFO_SECTIONS`` and show
``info_sections`` of the chosen file, as HTML (``section_html``) with working links. A tab is
filled when it is first shown for a file; All data reads the file again. Copy puts the tab on
the clipboard as text (``section_text``).
"""

import html
import os

from pymol.Qt import QtWidgets

from .mdcif_data import (
    INFO_KEYS,
    INFO_SECTIONS,
    INFO_TIPS,
    info_sections,
    section_html,
    section_text,
)
from .menu import INFO
from .widgets import NOTE_COLOR, FileBox, Note, ToolWindow, guarded_call


class MdcifInfo(ToolWindow):

    def __init__(self):
        super().__init__(INFO, width=620)
        self.data = None                    # the MdcifFile shown
        self.sections = {}                  # key -> section shown for self.data
        self._filled = set()                # keys whose tab shows self.data
        self._build(self.ui_area)
        self._picked(self.box.current())

    def _build(self, area):
        layout = QtWidgets.QVBoxLayout(area)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)
        top = QtWidgets.QHBoxLayout()
        top.addWidget(QtWidgets.QLabel("File"))
        self.box = FileBox()
        self.box.setToolTip("The mdcif file shown (with several files loaded, choose one)")
        self.box.picked.connect(lambda e: guarded_call(self._picked, e))
        top.addWidget(self.box, stretch=1)
        self.copy_button = QtWidgets.QPushButton("Copy")
        self.copy_button.setToolTip("Copy this tab as text")
        self.copy_button.clicked.connect(lambda *_: guarded_call(self.copy))
        top.addWidget(self.copy_button)
        layout.addLayout(top)
        self.tabs = QtWidgets.QTabWidget()
        self.pages = {}
        for key, name in INFO_SECTIONS:
            view = QtWidgets.QTextBrowser()
            view.setOpenExternalLinks(True)
            view.setMinimumSize(520, 320)
            self.tabs.addTab(view, name)
            self.tabs.setTabToolTip(self.tabs.count() - 1, INFO_TIPS.get(key, ""))
            self.pages[key] = view
        self.tabs.currentChanged.connect(
            lambda *_: guarded_call(self._fill, self.current_section()))
        layout.addWidget(self.tabs, stretch=1)
        self.note = Note()
        layout.addWidget(self.note)

    # ------------------------------------------------------------------ API
    def current_section(self):
        return INFO_KEYS[self.tabs.currentIndex()]

    def show_section(self, key):
        """Bring the tab of section ``key`` to the front (filled)."""
        self.tabs.setCurrentIndex(INFO_KEYS.index(key))
        self._fill(key)

    def set_entry(self, e):
        """Show the file of entry ``e`` (an mdcif object)."""
        self.box.set_current(e)
        self._picked(self.box.current())

    def text(self, key=None):
        """The tab of section ``key`` (default: the current one) as text, after the path of
        its file; '' with no file."""
        key = key or self.current_section()
        section = self._section(key)
        if section is None:
            return ""
        return f"{self.data.path}\n\n" + section_text(section)

    def copy(self):
        text = self.text()
        if text:
            QtWidgets.QApplication.clipboard().setText(text)
            self.note.show_text(f"Copied the {self.tabs.tabText(self.tabs.currentIndex())} "
                                "tab as text.")

    # ------------------------------------------------------------------ filling
    def _picked(self, e):
        data = e.data if e is not None else None
        if data is not None and data is self.data:      # another object of the same file
            return
        self.data, self.sections, self._filled = data, {}, set()
        name = os.path.basename(data.path) if data is not None else ""
        self.title = f"{INFO}: {name}" if name else INFO
        self.note.show_text("")
        self._fill(self.current_section())

    def _section(self, key):
        if self.data is None:
            return None
        if key not in self.sections:
            [self.sections[key]] = info_sections(self.data, None, [key])
        return self.sections[key]

    def _fill(self, key):
        """Fill the tab of ``key`` for the chosen file, once (keeps its scroll position)."""
        if key in self._filled:
            return
        view = self.pages[key]
        self._filled.add(key)
        try:
            section = self._section(key)
        except (OSError, ValueError) as exc:            # All data: the file moved since
            view.setHtml(f'<p style="color:{NOTE_COLOR}">{html.escape(str(exc))}</p>')
            return
        if section is None:
            view.setHtml(f'<p style="color:{NOTE_COLOR}">No mdcif object: load an mdcif file '
                         "('load FILE' or File &gt; Open).</p>")
            return
        view.setHtml(section_html(section))

    def cleanup(self):
        self.box.delete()
