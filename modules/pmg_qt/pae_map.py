import sys
import os
import math
import json
from enum import IntEnum

from pymol import cmd
from pymol.Qt import QtWidgets, QtGui, QtCore


def clamp(value: float, low: float, high: float) -> float:
    """
    Limits a value to the range [low, high].
    """
    return max(low, min(value, high))


def remap(in_min: float, in_max: float, out_min: float, out_max: float,
          value: float) -> float:
    """
    Linearly maps a value from the input range to the output range.
    """
    fraction = (value - in_min) / (in_max - in_min)
    return out_min + fraction * (out_max - out_min)


class PAEViewer(QtWidgets.QWidget):
    """
    A QWidget to fetch, process, and display a Predicted Aligned Error (PAE)
    map from the AlphaFold database.

    This widget creates an interactive heatmap of the PAE data, allowing users
    to click and drag to zoom into specific regions. Zooming in the PAE map
    also zooms the corresponding region in the PyMOL 3D view. It includes
    dynamic axes and a color key legend.
    """
    def __init__(self, parent=None):
        """Initializes the PAEViewer widget.

        :param parent: The parent widget. Defaults to None.
        """
        super().__init__(parent)
        self.setWindowTitle("AlphaFold PAE Map Viewer")
        self.wasSelected = 0
        self.scalar = 1
        self.name = None
        self.num_residues = 0
        self.max_pae = 0
        self.top = 0
        self.bot = 0
        self.left = 0
        self.right = 0
        self.PAE_VIEWER_SIZE = 400  #400px is big enough to be visible but not take up excess space
        self._init_ui()

    def _init_ui(self):
        """
        Initializes the user interface, layout, and graphical components.
        
        This method sets up the QGraphicsScene for the PAE map, the custom
        ClickableGraphicsView to display it, and connects all necessary signals
        for interactivity (click, drag, hover, double-click). It also
        arranges the axis widgets, reset button, and spectrum key in a grid layout.
        """
        self.layout = QtWidgets.QGridLayout(self)
        self.layout.setSpacing(0)

        self.scene = QtWidgets.QGraphicsScene(0, 0, self.PAE_VIEWER_SIZE, self.PAE_VIEWER_SIZE, self)
        self.view = ClickableGraphicsView(self.scene, self)
        self.view.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)
        self.view.setMouseTracking(True)

        self.view.pressed.connect(self._onMapPressed)
        self.view.released.connect(self._onMapReleased)
        self.view.held.connect(self._onMapHeld)
        self.view.doubleclick.connect(self._resetView)
        self.view.hovered.connect(self._onMapHovered)

        self.view.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.view.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)

        self.pixmap_item = QtWidgets.QGraphicsPixmapItem()
        self.scene.addItem(self.pixmap_item)

        self.y_axis_widget = self.AxisWidget(self.AxisWidget.AxisDirection.Vertical)
        self.x_axis_widget = self.AxisWidget(self.AxisWidget.AxisDirection.Horizontal)
        self.zoomout = QtWidgets.QPushButton("Reset")
        self.zoomout.clicked.connect(self._resetView)
        self.spectrum_key = self.Spectrum(self.max_pae)

        self.layout.addWidget(self.y_axis_widget, 1, 0)
        self.layout.addWidget(self.zoomout, 2, 0)
        self.layout.addWidget(self.view, 1, 1)
        self.layout.addWidget(self.x_axis_widget, 0, 1)
        self.layout.addWidget(self.spectrum_key, 2, 1)

        self.layout.setRowStretch(1, 1)
        self.layout.setColumnStretch(1, 1)

        self.selection_rect_item = QtWidgets.QGraphicsRectItem()
        pen = QtGui.QPen(QtCore.Qt.GlobalColor.red, 1, QtCore.Qt.PenStyle.SolidLine)
        self.selection_rect_item.setPen(pen)
        # Semi-transparent red
        self.selection_rect_item.setBrush(QtGui.QColor(255, 0, 0, 50))
        self.selection_rect_item.setZValue(1)
        self.selection_rect_item.hide()
        self.scene.addItem(self.selection_rect_item)

        QtCore.QTimer.singleShot(0, self._resetView)

    def _onSelection(self, final_rect: QtWidgets.QGraphicsRectItem):
        """
        Handles the zoom action after a selection is made on the map.

        This method is called when the user finishes dragging a selection box.
        It zooms the map view to the selected rectangle, creates a new selection
        in PyMOL corresponding to the residue range, and updates the axis labels.

        :param final_rect: The rectangle defining the selected area in scene coordinates.
        """
        self.view.fitInView(final_rect)
        x1 = int(final_rect.left())
        y1 = int(final_rect.top())
        x2 = int(final_rect.right())
        y2 = int(final_rect.bottom())

        self.left = x1/self.scalar
        self.top = y1/self.scalar
        self.right = x2/self.scalar
        self.bot = y2/self.scalar

        lower = min(x1, x2, y1, y2)
        upper = max(x1, x2, y1, y2)

        lower_scaled = int(lower / self.scalar)
        upper_scaled = int(upper / self.scalar)
        cmd.select(f"zoomed_{self.name}", f"{self.name} & resi {lower_scaled}-{upper_scaled}")
        cmd.zoom(f"zoomed_{self.name}")
        self._generateMapLabels(final_rect)

    def _resetView(self):
        """
        Resets the view to the full PAE map and zooms out in PyMOL.
        
        This is triggered by a double-click on the map or the 'Reset' button.
        It fits the entire PAE map in the view, deletes the zoomed PyMOL selection,
        resets the PyMOL camera, and updates the axes for the full view.
        """
        overall_rect = self.pixmap_item.boundingRect()
        self.view.fitInView(overall_rect)
        cmd.delete(f"zoomed_{self.name}")
        cmd.zoom("all")
        self.selection_rect_item.hide()
        self._generateMapLabels()
        self.top = 0 
        self.bot = self.num_residues 
        self.right = self.num_residues
        self.left = 0

    def _onMapHovered(self, pos: QtCore.QPoint):
        """
        Displays a tooltip with residue coordinates when hovering over the map.

        :param pos: The position of the cursor in scene coordinates.
        """
        map_x = pos.x() / self.scalar
        map_y = pos.y() / self.scalar

        clamped_x = clamp(map_x, self.left, self.right)
        clamped_y = clamp(map_y, self.top, self.bot)

        disp_x = int(clamped_x)
        disp_y = int(clamped_y)

        global_pos = self.view.mapToGlobal(self.view.mapFromScene(QtCore.QPointF(pos)))
        tooltip_text = f"{disp_x}, {disp_y}"
        QtWidgets.QToolTip.showText(global_pos, tooltip_text, self.view)

    def _onMapPressed(self, pos: QtCore.QPoint):
        """
        Starts the selection process when the left mouse button is pressed.

        It records the starting position of the drag and shows the selection
        rectangle.

        :param pos: The position of the cursor in scene coordinates.
        """
        self.view.setDragMode(QtWidgets.QGraphicsView.DragMode.NoDrag)
        self.drag_start_pos = QtCore.QPointF(pos)
        rect = QtCore.QRectF(self.drag_start_pos, self.drag_start_pos)
        self.selection_rect_item.setRect(rect)
        self.selection_rect_item.show()
        self.wasSelected = 0

    def _onMapReleased(self):
        """
        Finalizes the selection when the left mouse button is released.

        If the drag was significant enough, it triggers the `_onSelection` method
        to perform the zoom.

        :param pos: The position of the cursor in scene coordinates.
        """
        DRAG_SENSE_MIN = 5
        if self.drag_start_pos and self.wasSelected > DRAG_SENSE_MIN:
            # Get the final rectangle coordinates before hiding it
            self.final_rect = self.selection_rect_item.rect()
            self._onSelection(self.final_rect)

    def _onMapHeld(self, pos: QtCore.QPoint):
        """
        Updates the selection rectangle as the mouse is dragged.

        :param pos: The current position of the cursor in scene coordinates.
        """
        if self.drag_start_pos:
            clamped_x = clamp(pos.x(), int(self.left*self.scalar), int(self.right*self.scalar))
            clamped_y = clamp(pos.y(), int(self.top*self.scalar), int(self.bot*self.scalar))

            newPos = QtCore.QPointF(clamped_x, clamped_y)

            rect = QtCore.QRectF(QtCore.QPointF(self.drag_start_pos), newPos).normalized()
            self.selection_rect_item.setRect(rect)
        self.wasSelected += 1

    def _generateMapLabels(self, rectang: QtWidgets.QGraphicsRectItem=None):
        """
        Updates the X and Y axis widgets to reflect the current view range.

        :param rectang: The rectangle of the current view in scene coordinates.
                        If None, the full range is used. Defaults to None.
        """
        if rectang is None:  # Default view
            min_x = min_y = 0
            max_x = max_y = self.num_residues
        else:
            min_x = int(rectang.left() / self.scalar)
            max_x = int(rectang.right() / self.scalar)
            min_y = int(rectang.top() / self.scalar)
            max_y = int(rectang.bottom() / self.scalar)
        self.x_axis_widget._updateRange(min_x, max_x)
        self.y_axis_widget._updateRange(min_y, max_y)

    def _getColorForPae(self, pae_value:float, pae_max:float) -> QtGui.QColor:
        """
        Calculates the color for a given PAE value.

        The color is interpolated from dark green (low error) to white (high error).

        :param pae_value: The Predicted Aligned Error value.
        :param pae_max: The maximum possible PAE value for the protein.
        :return: The calculated color for the given PAE value.
        """
        if pae_max == 0:
            return QtGui.QColor.fromRgbF(0, 0.715, 0.285)

        # Interpolate from dark green to white
        red = remap(0, pae_max, 0.13, 1, pae_value)
        green = remap(0, pae_max, 0.55, 1, pae_value)
        blue = remap(0, pae_max, 0.13, 1, pae_value)

        return QtGui.QColor.fromRgbF(red, green, blue)

    def _generatePaeMap(self, alphafold_id: str, name: str):
        """
        Fetches PAE data for a given AlphaFold ID and generates the map image.
        
        This method queries the AlphaFold database API, retrieves the PAE data,
        and then constructs a QImage where each pixel's color corresponds to a
        PAE value. This image is then set as the pixmap in the scene.

        :param alphafold_id: The UniProt accession ID for the desired structure.
        :param name: The name of the object in PyMOL.
        """
        try:
            self.name = name
            self.view.fitInView(self.pixmap_item)
            url = f"https://alphafold.ebi.ac.uk/api/prediction/{alphafold_id}"
            data = json.loads(cmd.file_read(url))
            url_to_fetch = data[0].get('paeDocUrl')
            api_data = json.loads(cmd.file_read(url_to_fetch))[0]

            paes = api_data.get('predicted_aligned_error')
            self.max_pae = api_data.get('max_predicted_aligned_error')
            self.spectrum_key._updateValue(self.max_pae)
            self.num_residues = self.right = self.bot = len(paes)
            self.scalar = self.PAE_VIEWER_SIZE / len(paes)

            image = QtGui.QImage(len(paes), len(paes), QtGui.QImage.Format.Format_RGB32)

            for i in range(len(paes)):
                for j in range(len(paes[i])):
                    color = self._getColorForPae(paes[i][j], self.max_pae)
                    image.setPixelColor(i, j, color)

            pixmap = QtGui.QPixmap.fromImage(image).scaled(400, 400)
            self.pixmap_item.setPixmap(pixmap)
            self._generateMapLabels()

        except Exception as e:
            print(f"Error: Could not generate PAE map. {e}")
            self.scene.clear()

    class AxisWidget(QtWidgets.QWidget):
        """A widget for drawing a horizontal or vertical axis with ticks."""
        def __init__(self, direction, parent=None):
            """
            Initializes the AxisWidget.

            :param direction: The orientation of the axis
            :param parent: The parent widget. Defaults to None.
            """
            super().__init__(parent)
            self.min_val = 0
            self.max_val = 100
            self.ticks = []
            self.setStyleSheet("padding: 0 px;")
            self.direction = direction
            if direction == 0:
                self.setMinimumHeight(30)
            else:
                self.setMinimumWidth(40)

            self.tick_list = (
                5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 200, 300, 400,
                500, 600, 700, 800, 900, 10000, 20000, 30000, 40000, 50000,
                60000, 70000, 80000, 90000)
        
        class AxisDirection(IntEnum):
                Horizontal = 0
                Vertical = 1 

        def _updateRange(self, min_val: float, max_val: float):
            """
            Updates the range of the axis and triggers a repaint.

            :param min_val: The minimum value of the axis.
            :param max_val: The maximum value of the axis.
            """
            self.min_val = min_val
            self.max_val = max_val
            self.ticks = self._calcTicks(self.min_val, self.max_val)
            self.update()

        def _calcTicks(self, minim: float, maxim: float) -> list[float]:
            """
            Calculates the positions of ticks to be displayed on the axis.
            
            It aims for approximately 5 ticks within the given range, choosing
            a "nice" interval from a predefined list.

            :param minim: The minimum value of the current range.
            :param maxim: The maximum value of the current range.
            :return: A list of integer values where ticks should be drawn.
            """
            range_val = maxim - minim
            if range_val <= 0:
                return []
            
            tick_approx = range_val / 5
            tick_dist = min(self.tick_list, key=lambda x: abs(tick_approx - x))
            ticks = []

            start = (math.ceil(minim / tick_dist)) * tick_dist
            if start == int(minim):
                start += tick_dist
            ticks.append(start)

            while (maxim - ticks[-1]) > tick_dist:
                ticks.append(ticks[-1] + tick_dist)

            return ticks

        def paintEvent(self, event):
            """
            Overrides the paint event to draw the axis, ticks, and labels.

            :param event: The paint event.
            """
            if self.max_val == self.min_val:
                return

            painter = QtGui.QPainter(self)
            painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
            font_metrics = painter.fontMetrics()
            TICK_PADDING = 2
            TICK_LENGTH = 5

            for tick in self.ticks:
                ratio = (tick - self.min_val) / (self.max_val - self.min_val)
                pos = ratio * self.height()
                tick_text = str(tick)
                text_width = font_metrics.horizontalAdvance(tick_text)
                if self.direction == self.AxisDirection.Vertical:
                    y_pos = ratio * self.height()
                    point1 = QtCore.QPointF(self.width() - TICK_LENGTH, pos)
                    point2 = QtCore.QPointF(self.width(), y_pos)
                    rect_x = self.width() - (TICK_LENGTH + TICK_PADDING) - text_width
                    rect_y = y_pos - font_metrics.height() / 2
                elif self.direction == self.AxisDirection.Horizontal:
                    x_pos = ratio * self.width()
                    point1 = QtCore.QPointF(x_pos, self.height())
                    point2 = QtCore.QPointF(x_pos, self.height() - TICK_LENGTH)
                    rect_x = x_pos - text_width / 2
                    rect_y = self.height() - TICK_LENGTH - font_metrics.height()

                painter.drawLine(point1, point2)
                text_rect = QtCore.QRectF(rect_x, rect_y, text_width, font_metrics.height())
                painter.drawText(text_rect, tick_text)

    class Spectrum(QtWidgets.QWidget):
        """A widget that displays the PAE color spectrum legend."""
        def __init__(self, max_pae_value, parent=None):
            """
            Initializes the Spectrum widget.

            :param max_pae_value: The initial maximum PAE value for the legend.
            :param parent: The parent widget. Defaults to None.
            """
            super().__init__(parent)
            self.setFixedHeight(50)
            self.setFixedWidth(400)
            self.width, self.height = 200, 20
            self.start_x, self.start_y = 100, 10
            self.max_pae = max_pae_value

        def _drawTicks(self, painter):
            """
            Draws the ticks and labels (0 and max PAE) for the spectrum.

            :param painter: The painter object to use for drawing.
            """
            tick_length = 5
            start_x, start_y = self.start_x, (self.start_y + self.height)
            end_x, end_y = (start_x + self.width), start_y

            painter.setPen(QtCore.Qt.GlobalColor.black)
            painter.drawLine(QtCore.QPointF(start_x, start_y), QtCore.QPointF(start_x, start_y + tick_length))
            painter.drawLine(QtCore.QPointF(end_x, end_y), QtCore.QPointF(end_x, end_y + tick_length))

            font_metrics = painter.fontMetrics()
            text_width_zero = font_metrics.horizontalAdvance('0')
            text_rect_y = start_y + tick_length
            
            text_rect_zero = QtCore.QRectF(start_x - text_width_zero / 2, text_rect_y, text_width_zero, font_metrics.height())
            painter.drawText(text_rect_zero, '0')

            max_pae_text = str(self.max_pae)
            text_width_max = font_metrics.horizontalAdvance(max_pae_text)
            text_rect_max = QtCore.QRectF(end_x - text_width_max / 2, text_rect_y, text_width_max, font_metrics.height())
            painter.drawText(text_rect_max, max_pae_text)

        def paintEvent(self, event):
            """
            Overrides the paint event to draw the color gradient bar and ticks.

            :param event: The paint event.
            """
            painter = QtGui.QPainter(self)
            painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
            painter.setPen(QtCore.Qt.GlobalColor.black)
            painter.drawRect(self.start_x, self.start_y, self.width, self.height)
            MAX_RED = 0.13 
            MAX_GREEN = 0.55
            MAX_BLUE = 0.13

            for x in range(self.width + 1):
                red = remap(0, self.width, 1, MAX_RED, x)
                green = remap(0, self.width, 1, MAX_GREEN, x)
                blue = remap(0, self.width, 1, MAX_BLUE, x)
                color = QtGui.QColor.fromRgbF(red, green, blue)

                painter.setPen(color)
                painter.drawLine(self.start_x + x, self.start_y, self.start_x + x, self.height + self.start_y)
            self._drawTicks(painter)

        def _updateValue(self, new_max_pae: float):
            """
            Updates the maximum PAE value and triggers a repaint.

            :param new_max_pae: The new maximum PAE value.
            """
            self.max_pae = new_max_pae
            self.update()


class ClickableGraphicsView(QtWidgets.QGraphicsView):
    """
    A custom QGraphicsView that emits signals for various mouse events.
    
    This subclass provides more convenient signals for mouse interactions,
    emitting the coordinates in the scene's coordinate system, which simplifies
    event handling in the main widget.
    """
    pressed = QtCore.Signal(QtCore.QPoint)
    released = QtCore.Signal(QtCore.QPoint)
    held = QtCore.Signal(QtCore.QPoint)
    hovered = QtCore.Signal(QtCore.QPoint)
    doubleclick = QtCore.Signal()

    def __init__(self, scene, parent=None):
        """
        Initializes the ClickableGraphicsView.

        :param scene: The scene to be viewed.
        :param parent: The parent widget. Defaults to None.
        """
        super().__init__(scene, parent)
    
    def mouseMoveEvent(self, event):
        """
        Overrides mouseMoveEvent to emit hovered and held signals.

        :param event: The mouse event.
        """
        scene_pos = self.mapToScene(event.pos())
        self.hovered.emit(scene_pos.toPoint())
        if event.buttons() & QtCore.Qt.MouseButton.LeftButton:
            self.held.emit(scene_pos.toPoint())

        super().mouseMoveEvent(event)

    def mousePressEvent(self, event):
        """
        Overrides mousePressEvent to emit a pressed signal.

        :param event: The mouse event.
        """
        if event.button() == QtCore.Qt.MouseButton.LeftButton:
            scene_pos = self.mapToScene(event.pos())
            self.pressed.emit(scene_pos.toPoint())

        super().mousePressEvent(event)

    def mouseDoubleClickEvent(self, event):
        """
        Overrides mouseDoubleClickEvent to emit a doubleclick signal.

        :param event: The mouse event.
        """
        if event.button() == QtCore.Qt.MouseButton.LeftButton:
            self.doubleclick.emit()

        super().mouseDoubleClickEvent(event)

    def mouseReleaseEvent(self, event):
        """
        Overrides mouseReleaseEvent to emit a released signal.

        :param event: The mouse event.
        """
        if event.button() == QtCore.Qt.MouseButton.LeftButton:
            scene_pos = self.mapToScene(event.pos())
            self.released.emit(scene_pos.toPoint())

        super().mouseReleaseEvent(event)


def launch_pae_viewer(alphafold_id, name=None, parent=None) -> tuple:
    """
    Launches the PAEViewer widget in a new window.

    This is a convenience function to easily display the PAE viewer for a given
    AlphaFold ID. It handles the creation of the QApplication and QMainWindow.

    :param alphafold_id: The UniProt accession ID for the desired structure.
    :param name: The name for the PyMOL object. If None, the
                 alphafold_id is used. Defaults to None.
    :param parent: The parent widget for the main window.
                   Defaults to None.
    :return: A tuple containing the QMainWindow and the QApplication instance.
    """
    if name is None:
        name = alphafold_id

    app = QtWidgets.QApplication.instance()
    if not app:
        app = QtWidgets.QApplication(sys.argv)

    main_window = QtWidgets.QMainWindow(parent)
    main_window.setWindowTitle(f"PAE Viewer, {name}")

    viewer = PAEViewer(main_window)
    main_window.setCentralWidget(viewer)
    viewer._generatePaeMap(alphafold_id, name)

    main_window.setFixedSize(500, 500)
    main_window.show()

    return main_window, app