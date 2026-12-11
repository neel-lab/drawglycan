"""Desktop GUI for rendering glycans and glycopeptides with pyDrawGlycan.

The interface accepts one extended IUPAC-condensed structure, renders it with
``draw_glycan`` or ``draw_glycopeptide``, previews the Matplotlib figure, and
exports publication-ready PNG, SVG, or PDF files.

Run the installed desktop application::

    pydrawglycan-gui

PySide6 is required::

    pip install PySide6 matplotlib
"""

from __future__ import annotations

import os
from pathlib import Path
import sys
from typing import Literal, Optional

os.environ.setdefault("QT_API", "pyside6")

try:
    from PySide6 import QtCore, QtGui, QtWidgets
except ImportError as exc:  # pragma: no cover - depends on optional GUI package
    raise ImportError(
        "The pyDrawGlycan GUI requires PySide6. Install it with: pip install PySide6"
    ) from exc

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT
from matplotlib.figure import Figure

try:
    from .analyte import AnalyteType, detect_analyte_type
    from .draw_glycan import draw_glycan
    from .draw_glycopeptide import draw_glycopeptide
    from .draw_param import DrawOptions
    from .background import BACKGROUND_MODES, _background_savefig_kwargs
except ImportError:
    from analyte import AnalyteType, detect_analyte_type
    from draw_glycan import draw_glycan
    from draw_glycopeptide import draw_glycopeptide
    from draw_param import DrawOptions
    from background import BACKGROUND_MODES, _background_savefig_kwargs


_GLYCAN_EXAMPLE = ("Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc")
_GLYCOPEPTIDE_EXAMPLE = ("PEPTN[Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc]ITEK")


class DrawingCanvas(QtWidgets.QWidget):
    """Display a Matplotlib figure and navigation toolbar in the preview pane.

    Attributes:
        figure: Figure containing the current structure drawing.
        canvas: Qt-compatible widget that displays `figure`.
        toolbar: Matplotlib navigation toolbar associated with `canvas`.
    """

    def __init__(self, parent: Optional[QtWidgets.QWidget] = None) -> None:
        """Initialize an empty drawing canvas.

        Args:
            parent: Optional owning Qt widget.
        """
        super().__init__(parent)
        self.figure = Figure(figsize=(6.0, 6.0), dpi=120)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.toolbar.setIconSize(QtCore.QSize(18, 18))

        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(self.toolbar)
        layout.addWidget(self.canvas, 1)

    def reset_axes(self):
        """Clear the preview and create a fresh plotting area.

        Returns:
            A new Matplotlib axes occupying the figure's default subplot.
        """
        self.figure.clear()
        return self.figure.add_subplot(111)


class MainWindow(QtWidgets.QMainWindow):
    """Provide the main structure-rendering and figure-export interface.

    The window owns the structure input, drawing controls, export controls,
    preview canvas, and transient render state.
    """

    def __init__(self) -> None:
        """Construct the controls, preview canvas, and initial example."""
        super().__init__()
        self.setWindowTitle("pyDrawGlycan")
        self.resize(1320, 820)
        self.setMinimumSize(980, 650)

        self._render_valid = False
        self._last_analyte: Optional[AnalyteType] = None

        self.preview = DrawingCanvas()
        controls = self._build_controls()

        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        splitter.addWidget(controls)
        splitter.addWidget(self.preview)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([390, 930])
        self.setCentralWidget(splitter)

        self.statusBar().showMessage("Enter an IUPAC structure and click Render.")
        self._connect_shortcuts()
        self._update_analyte_controls()

        # Start with a useful example rather than an empty window.
        self.structure_edit.setPlainText(_GLYCAN_EXAMPLE)
        QtCore.QTimer.singleShot(0, self.render_structure)

    # ------------------------------------------------------------------
    # Interface construction
    # ------------------------------------------------------------------

    def _build_controls(self) -> QtWidgets.QWidget:
        """Construct the structure, drawing, and export control panel.

        Returns:
            A populated widget suitable for the split window's left pane.
        """
        defaults = DrawOptions()
        panel = QtWidgets.QWidget()
        panel.setMinimumWidth(340)
        panel.setMaximumWidth(470)

        outer = QtWidgets.QVBoxLayout(panel)
        outer.setContentsMargins(18, 18, 18, 18)
        outer.setSpacing(14)

        title = QtWidgets.QLabel("pyDrawGlycan")
        title_font = title.font()
        title_font.setPointSize(18)
        title_font.setBold(True)
        title.setFont(title_font)
        outer.addWidget(title)

        subtitle = QtWidgets.QLabel(
            "Render an extended IUPAC glycan or glycopeptide as an SNFG figure."
        )
        subtitle.setWordWrap(True)
        subtitle.setStyleSheet("color: palette(mid);")
        outer.addWidget(subtitle)

        input_group = QtWidgets.QGroupBox("Structure")
        input_layout = QtWidgets.QVBoxLayout(input_group)

        type_row = QtWidgets.QHBoxLayout()
        type_row.addWidget(QtWidgets.QLabel("Type"))
        self.analyte_combo = QtWidgets.QComboBox()
        self.analyte_combo.addItem("Auto detect", "auto")
        self.analyte_combo.addItem("Glycan", "glycan")
        self.analyte_combo.addItem("Glycopeptide", "glycopeptide")
        self.analyte_combo.currentIndexChanged.connect(self._update_analyte_controls)
        type_row.addWidget(self.analyte_combo, 1)
        input_layout.addLayout(type_row)

        self.structure_edit = QtWidgets.QPlainTextEdit()
        self.structure_edit.setPlaceholderText(
            "Glycan: Gal(b1-4)GlcNAc\n\n"
            "Glycopeptide: PEPTN[Gal(b1-4)GlcNAc]IDEK"
        )
        self.structure_edit.setMinimumHeight(170)
        fixed_font = QtGui.QFontDatabase.systemFont(
            QtGui.QFontDatabase.SystemFont.FixedFont
        )
        fixed_font.setPointSize(10)
        self.structure_edit.setFont(fixed_font)
        self.structure_edit.textChanged.connect(self._mark_preview_stale)
        input_layout.addWidget(self.structure_edit)

        example_row = QtWidgets.QHBoxLayout()
        glycan_example = QtWidgets.QPushButton("Glycan example")
        glycan_example.clicked.connect(
            lambda: self._set_example("glycan")
        )
        glycopeptide_example = QtWidgets.QPushButton("Glycopeptide example")
        glycopeptide_example.clicked.connect(
            lambda: self._set_example("glycopeptide")
        )
        clear_button = QtWidgets.QPushButton("Clear")
        clear_button.clicked.connect(self.structure_edit.clear)
        example_row.addWidget(glycan_example)
        example_row.addWidget(glycopeptide_example)
        example_row.addWidget(clear_button)
        input_layout.addLayout(example_row)
        outer.addWidget(input_group)

        self.render_button = QtWidgets.QPushButton("Make Drawing!")
        self.render_button.setObjectName("primaryButton")
        self.render_button.setMinimumHeight(42)
        self.render_button.clicked.connect(self.render_structure)
        outer.addWidget(self.render_button)

        drawing_group = QtWidgets.QGroupBox("Drawing Options")
        drawing_form = QtWidgets.QFormLayout(drawing_group)

        self.orientation_combo = QtWidgets.QComboBox()
        self.orientation_combo.addItem("Reducing end at right", "left")
        self.orientation_combo.addItem("Reducing end at bottom", "up")
        self.orientation_combo.currentIndexChanged.connect(self._mark_preview_stale)
        drawing_form.addRow("Glycan orientation", self.orientation_combo)

        self.linkage_combo = QtWidgets.QComboBox()
        self.linkage_combo.addItem("Known linkages", "known")
        self.linkage_combo.addItem("All linkages", "all")
        self.linkage_combo.addItem("No linkage labels", "none")
        self.linkage_combo.setCurrentIndex(
            self.linkage_combo.findData(defaults.bond.linkage_display)
        )
        self.linkage_combo.currentIndexChanged.connect(self._mark_preview_stale)
        drawing_form.addRow("Linkage labels", self.linkage_combo)

        self.mono_size_spin = QtWidgets.QDoubleSpinBox()
        self.mono_size_spin.setRange(0.35, 1.20)
        self.mono_size_spin.setDecimals(2)
        self.mono_size_spin.setSingleStep(0.05)
        self.mono_size_spin.setValue(defaults.mono.size)
        self.mono_size_spin.valueChanged.connect(self._mark_preview_stale)
        drawing_form.addRow("Symbol size", self.mono_size_spin)

        self.title_edit = QtWidgets.QLineEdit()
        self.title_edit.setPlaceholderText("Optional")
        self.title_edit.textChanged.connect(self._mark_preview_stale)
        drawing_form.addRow("Figure title", self.title_edit)
        outer.addWidget(drawing_group)

        export_group = QtWidgets.QGroupBox("Export Options")
        export_form = QtWidgets.QFormLayout(export_group)

        size_widget = QtWidgets.QWidget()
        size_layout = QtWidgets.QHBoxLayout(size_widget)
        size_layout.setContentsMargins(0, 0, 0, 0)
        size_layout.setSpacing(6)
        self.width_spin = QtWidgets.QDoubleSpinBox()
        self.width_spin.setRange(2.0, 20.0)
        self.width_spin.setDecimals(1)
        self.width_spin.setValue(defaults.figure.figsize[0])
        self.width_spin.setSuffix(" in")
        self.width_spin.valueChanged.connect(self._mark_preview_stale)
        self.height_spin = QtWidgets.QDoubleSpinBox()
        self.height_spin.setRange(2.0, 20.0)
        self.height_spin.setDecimals(1)
        self.height_spin.setValue(defaults.figure.figsize[1])
        self.height_spin.setSuffix(" in")
        self.height_spin.valueChanged.connect(self._mark_preview_stale)
        size_layout.addWidget(self.width_spin)
        size_layout.addWidget(QtWidgets.QLabel("×"))
        size_layout.addWidget(self.height_spin)
        export_form.addRow("Canvas", size_widget)

        self.dpi_spin = QtWidgets.QSpinBox()
        self.dpi_spin.setRange(72, 1200)
        self.dpi_spin.setSingleStep(50)
        self.dpi_spin.setValue(defaults.figure.dpi)
        self.dpi_spin.valueChanged.connect(self._mark_preview_stale)
        export_form.addRow("PNG resolution", self.dpi_spin)

        self.background_combo = QtWidgets.QComboBox()
        for mode in BACKGROUND_MODES:
            self.background_combo.addItem(mode.title(), mode)
        self.background_combo.currentIndexChanged.connect(self._mark_preview_stale)
        export_form.addRow("Background", self.background_combo)
        outer.addWidget(export_group)

        save_row = QtWidgets.QHBoxLayout()
        self.save_png_button = QtWidgets.QPushButton("Save PNG")
        self.save_svg_button = QtWidgets.QPushButton("Save SVG")
        self.save_pdf_button = QtWidgets.QPushButton("Save PDF")
        self.save_png_button.clicked.connect(lambda: self.save_figure("png"))
        self.save_svg_button.clicked.connect(lambda: self.save_figure("svg"))
        self.save_pdf_button.clicked.connect(lambda: self.save_figure("pdf"))
        save_row.addWidget(self.save_png_button)
        save_row.addWidget(self.save_svg_button)
        save_row.addWidget(self.save_pdf_button)
        outer.addLayout(save_row)

        self.detected_label = QtWidgets.QLabel("")
        self.detected_label.setWordWrap(True)
        self.detected_label.setStyleSheet("color: palette(mid);")
        outer.addWidget(self.detected_label)
        outer.addStretch(1)

        return panel

    def _connect_shortcuts(self) -> None:
        """Connect keyboard shortcuts for rendering and SVG export."""
        render_shortcut = QtGui.QShortcut(QtGui.QKeySequence("Ctrl+Return"), self)
        render_shortcut.activated.connect(self.render_structure)
        save_shortcut = QtGui.QShortcut(QtGui.QKeySequence.StandardKey.Save, self)
        save_shortcut.activated.connect(lambda: self.save_figure("svg"))

    # ------------------------------------------------------------------
    # State and option handling
    # ------------------------------------------------------------------

    def _set_example(self, analyte: AnalyteType) -> None:
        """Load and render the bundled example for an analyte type.

        Args:
            analyte: Example type to load.
        """
        self.analyte_combo.setCurrentIndex(self.analyte_combo.findData("auto"))
        if analyte == "glycopeptide":
            self.structure_edit.setPlainText(_GLYCOPEPTIDE_EXAMPLE)
        else:
            self.structure_edit.setPlainText(_GLYCAN_EXAMPLE)
        self.render_structure()

    def _selected_analyte(self, structure: str) -> AnalyteType:
        """Resolve the effective analyte type from the selector and input.

        Args:
            structure: Structure text used when automatic detection is active.

        Returns:
            The explicitly selected or automatically detected analyte type.
        """
        selected = str(self.analyte_combo.currentData())
        if selected == "auto":
            return detect_analyte_type(structure)
        return "glycopeptide" if selected == "glycopeptide" else "glycan"

    def _update_analyte_controls(self) -> None:
        """Update orientation controls after the analyte selection changes."""
        explicit_glycopeptide = self.analyte_combo.currentData() == "glycopeptide"
        self.orientation_combo.setEnabled(not explicit_glycopeptide)
        self.orientation_combo.setToolTip(
            "Attached glycans in a glycopeptide are always drawn upward."
            if explicit_glycopeptide
            else "Choose the orientation for standalone glycans."
        )
        self._mark_preview_stale()

    def _mark_preview_stale(self) -> None:
        """Invalidate the preview after an input or option changes."""
        self._render_valid = False
        if hasattr(self, "detected_label"):
            self.detected_label.setText("Preview needs updating.")

    def _build_options(self, analyte: AnalyteType) -> DrawOptions:
        """Translate current widget values into renderer options.

        Args:
            analyte: Effective type of the structure being rendered.

        Returns:
            Drawing options configured for the preview. Preview DPI is fixed
            at 120; the selected export DPI is applied only while saving.
        """
        opts = DrawOptions()
        opts.figure.figsize = (
            float(self.width_spin.value()),
            float(self.height_spin.value()),
        )
        # The preview uses a moderate DPI; export DPI is applied in save_figure().
        opts.figure.dpi = 120
        opts.figure.background_mode = str(self.background_combo.currentData())
        opts.mono.size = float(self.mono_size_spin.value())
        opts.bond.linkage_display = str(self.linkage_combo.currentData())
        if analyte == "glycan":
            opts.glycan_layout.orientation = str(self.orientation_combo.currentData())
        else:
            opts.glycan_layout.orientation = "up"
        return opts

    # ------------------------------------------------------------------
    # Rendering and export
    # ------------------------------------------------------------------

    @QtCore.Slot()
    def render_structure(self) -> bool:
        """Render the current structure into the preview canvas.

        Returns:
            ``True`` when rendering succeeds; ``False`` for missing input or
            when the renderer raises an exception.

        Notes:
            User-facing validation and rendering failures are reported with
            Qt message boxes rather than propagated to the event loop.
        """
        structure = self.structure_edit.toPlainText().strip()
        if not structure:
            QtWidgets.QMessageBox.warning(
                self,
                "Missing structure",
                "Enter a glycan or glycopeptide IUPAC string.",
            )
            return False

        analyte = self._selected_analyte(structure)
        opts = self._build_options(analyte)
        title = self.title_edit.text().strip() or None

        self.render_button.setEnabled(False)
        QtWidgets.QApplication.setOverrideCursor(
            QtCore.Qt.CursorShape.WaitCursor
        )
        try:
            self.preview.figure.set_size_inches(
                self.width_spin.value(),
                self.height_spin.value(),
                forward=True,
            )
            self.preview.figure.set_dpi(120)
            ax = self.preview.reset_axes()

            if analyte == "glycopeptide":
                draw_glycopeptide(
                    structure,
                    opts=opts,
                    ax=ax,
                    title=title,
                )
            else:
                draw_glycan(
                    structure,
                    opts=opts,
                    ax=ax,
                    title=title,
                )

            # Fill any widget area outside the requested figure dimensions too.
            palette = self.preview.canvas.palette()
            palette.setColor(
                QtGui.QPalette.ColorRole.Window,
                QtGui.QColor("black" if opts.figure.background_mode == "dark" else "white"),
            )
            self.preview.canvas.setPalette(palette)
            self.preview.figure.tight_layout()
            self.preview.canvas.draw()
            self._render_valid = True
            self._last_analyte = analyte
            display_name = "glycopeptide" if analyte == "glycopeptide" else "glycan"
            self.detected_label.setText(f"Rendered as {display_name}.")
            self.statusBar().showMessage(
                f"Rendered {display_name}. Save as PNG, SVG, or PDF.",
                8000,
            )
            return True
        except Exception as exc:
            self._render_valid = False
            self.preview.figure.clear()
            self.preview.canvas.draw_idle()
            QtWidgets.QMessageBox.critical(
                self,
                "Rendering failed",
                str(exc),
            )
            self.statusBar().showMessage("Rendering failed.", 8000)
            return False
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
            self.render_button.setEnabled(True)

    def _default_filename(self, extension: str) -> str:
        """Build an export filename from the last rendered analyte.

        Args:
            extension: File extension without a leading period.

        Returns:
            A filename such as ``"glycan.svg"`` or ``"glycopeptide.png"``.
        """
        base = "glycopeptide" if self._last_analyte == "glycopeptide" else "glycan"
        return f"{base}.{extension}"

    def save_figure(self, extension: Literal["png", "svg", "pdf"]) -> None:
        """Prompt for a path and export the current preview figure.

        A stale preview is rendered before the file dialog opens. The selected
        extension is appended when the chosen filename does not already use it.

        Args:
            extension: Supported output format: ``"png"``, ``"svg"``, or
                ``"pdf"``.

        Notes:
            Cancellation and rendering failures return without writing a file.
            Save errors are displayed in a Qt message box.
        """
        if not self._render_valid and not self.render_structure():
            return

        filters = {
            "png": "PNG image (*.png)",
            "svg": "SVG vector image (*.svg)",
            "pdf": "PDF document (*.pdf)",
        }
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self,
            f"Save {extension.upper()}",
            self._default_filename(extension),
            filters[extension],
        )
        if not path:
            return

        output = Path(path)
        if output.suffix.lower() != f".{extension}":
            output = output.with_suffix(f".{extension}")

        try:
            self.preview.figure.savefig(
                output,
                format=extension,
                bbox_inches="tight",
                pad_inches=0.05,
                **_background_savefig_kwargs(str(self.background_combo.currentData())),
                dpi=int(self.dpi_spin.value()),
            )
        except Exception as exc:
            QtWidgets.QMessageBox.critical(self, "Save failed", str(exc))
            self.statusBar().showMessage("Save failed.", 8000)
            return

        self.statusBar().showMessage(f"Saved {output}", 10000)


_STYLE_SHEET = """
QGroupBox {
    font-weight: 600;
    margin-top: 8px;
    padding-top: 8px;
}
QGroupBox::title {
    subcontrol-origin: margin;
    left: 8px;
    padding: 0 4px;
}
QPushButton {
    padding: 6px 10px;
}
QPushButton#primaryButton {
    font-size: 14px;
    font-weight: 600;
    padding: 9px 14px;
}
QPlainTextEdit {
    padding: 6px;
}
"""


def main() -> int:
    """Launch the pyDrawGlycan desktop application.

    Returns:
        The Qt event-loop exit code.
    """
    app = QtWidgets.QApplication(sys.argv)
    app.setApplicationName("pyDrawGlycan")
    app.setOrganizationName("pyDrawGlycan")
    app.setStyle("Fusion")
    app.setStyleSheet(_STYLE_SHEET)

    window = MainWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
