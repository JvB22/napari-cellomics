import os
from pathlib import Path

import napari
from magicgui.widgets import FileEdit
from napari.qt.threading import thread_worker
from napari.utils.notifications import show_info
from qtpy.QtWidgets import (
    QComboBox,
    QFrame,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from napari_cellomics._functions import (
    extract_features,
    get_neurites,
    get_nuclei,
    get_puncta,
    validate_synapses,
)


def create_text_divider(text):
    """Creates a horizontal line divider with text in the middle."""
    container = QWidget()
    layout = QHBoxLayout(container)
    layout.setContentsMargins(0, 5, 0, 5)

    left_line = QFrame()
    left_line.setFrameShape(QFrame.Shape.HLine)
    left_line.setFrameShadow(QFrame.Shadow.Sunken)

    label = QLabel(text)

    right_line = QFrame()
    right_line.setFrameShape(QFrame.Shape.HLine)
    right_line.setFrameShadow(QFrame.Shadow.Sunken)

    layout.addWidget(left_line)
    layout.addWidget(label)
    layout.addWidget(right_line)

    return container


@thread_worker(progress={"total": 5, "desc": "Cellomics Analysis"})
def analysis_worker(
    img, nuclei_ch, synapse_ch, neurite_ch, stardist_model, synapseg_model, outputdir
):

    # Segment Nuclei
    nuclei_labels = get_nuclei(img[nuclei_ch], stardist_model, outputdir)
    yield ("nuclei", nuclei_labels)

    # Segment Synapses
    synapse_labels = get_puncta(img[synapse_ch], synapseg_model, outputdir)
    yield ("synapses", synapse_labels)

    # Segment Neurites
    neurite_results = get_neurites(img[neurite_ch], outputdir, 50)
    yield ("neurites", neurite_results)

    # Validate Synapses
    validated_synapses = validate_synapses(
        neurite_results[3], synapse_labels, img, outputdir
    )
    yield ("validated_synapses", validated_synapses)

    # Calculate Features
    features = extract_features(
        img,
        outputdir,
        nuclei_labels,
        validated_synapses,
        neurite_results[3],
        neurite_results[4],
        nuclei_ch,
        neurite_ch,
        synapse_ch,
    )
    features.to_csv(os.path.join(outputdir, "features.csv"))
    yield ("features", features)


class CellomicsWidget(QWidget):
    def __init__(self, napari_viewer: "napari.viewer.Viewer"):
        super().__init__()
        self.viewer = napari_viewer

        # Init stardist
        from stardist.models import StarDist2D

        self.StarDist2D = StarDist2D

        # Model placeholders
        self.stardist_model = None
        self.synapseg_model = None

        # UI Components
        self.main_layout = QVBoxLayout()
        self.setLayout(self.main_layout)

        # Image layer selection
        self.main_layout.addWidget(create_text_divider("Working Image"))

        self.layer_selector = QComboBox()
        self._reset_layer_choices()
        self.main_layout.addWidget(self.layer_selector)

        self.viewer.layers.events.inserted.connect(self._reset_layer_choices)
        self.viewer.layers.events.removed.connect(self._reset_layer_choices)

        self.layer_selector.currentTextChanged.connect(self._get_and_apply_num_channels)

        # SynapSeg model path
        self.main_layout.addWidget(create_text_divider("Synapseg Model"))
        self.synapseg_folder_selector = FileEdit(label="Data Directory:", mode="d")
        self.main_layout.addWidget(self.synapseg_folder_selector.native)

        self.load_synapseg_button = QPushButton("Load Model")
        self.load_synapseg_button.clicked.connect(self._load_synapseg_model)
        self.main_layout.addWidget(self.load_synapseg_button)

        # Different channel selectors - these will indicate which channels contain which stainings
        self.main_layout.addWidget(create_text_divider("Channel Selectors"))
        self.main_layout.addWidget(QLabel("Nuclei Channel"))
        self.nuclei_channel_selector = QComboBox()
        self.main_layout.addWidget(self.nuclei_channel_selector)

        self.main_layout.addWidget(QLabel("Synapse Channel"))
        self.synapse_channel_selector = QComboBox()
        self.main_layout.addWidget(self.synapse_channel_selector)

        self.main_layout.addWidget(QLabel("Neurite Channel"))
        self.neurite_channel_selector = QComboBox()
        self.main_layout.addWidget(self.neurite_channel_selector)

        # Start analysis
        self.start_analysis_button = QPushButton("Run Analysis (Single Image)")
        self.start_analysis_button.clicked.connect(self._process_image)
        self.main_layout.addWidget(self.start_analysis_button)

        # Stretch
        self.main_layout.addStretch(1)

    # Functions for getting the current napari layers
    def _get_image_layers(self):
        return [
            layer.name
            for layer in self.viewer.layers
            if isinstance(layer, napari.layers.Image)
        ]

    def _reset_layer_choices(self):
        self.layer_selector.clear()
        self.layer_selector.addItems(self._get_image_layers())

    def _get_and_apply_num_channels(self):
        selected_layer = self.layer_selector.currentText()
        if selected_layer is None or selected_layer == "":
            return 0

        try:
            img = self.viewer.layers[selected_layer].data
        except:
            return

        options = range(img.shape[0])

        selectors = [
            self.nuclei_channel_selector,
            self.synapse_channel_selector,
            self.neurite_channel_selector,
        ]
        for selector in selectors:
            previous = (
                int(selector.currentText()) if selector.currentText() != "" else 0
            )
            selector.clear()
            selector.addItems([str(option) for option in options])
            if previous in options:
                selector.setCurrentText(str(previous))

    def _load_synapseg_model(self):
        model_path = self.synapseg_folder_selector.get_value()
        if model_path is None:
            raise ValueError(
                "Please select a valid model folder for the SynapSeg model"
            )
        path = Path(model_path)
        basedir = path.parent
        name = path.name

        try:
            self.synapseg_model = self.StarDist2D(None, name=name, basedir=basedir)
            show_info(f"Successfully loaded model: '{name}'")
        except Exception as e:
            raise ValueError(f"Could not load the model '{name}':\n{e}")

    def _load_stardist_model(self):
        try:
            self.stardist_model = self.StarDist2D.from_pretrained("2D_versatile_fluo")
        except Exception as e:
            raise ValueError(f"Could not load the StarDist model:\n{e}")

    def _on_worker_yielded(self, data):
        data_type, result = data
        selected_layer = self.layer_selector.currentText()

        if data_type == "nuclei":
            self.viewer.add_labels(result, name=f"{selected_layer}_nuclei_labels")

        elif data_type == "synapses":
            self.viewer.add_labels(result, name=f"{selected_layer}_synapse_labels")

        elif data_type == "validated_synapses":
            self.viewer.add_labels(
                result, name=f"{selected_layer}_validated_synapse_labels"
            )

        elif data_type == "neurites":
            restored, meijering, meijering_mask, meijering_mask_no_small, skeleton = (
                result
            )
            self.viewer.add_image(restored, name=f"{selected_layer}_neurites_restored")
            self.viewer.add_image(meijering, name=f"{selected_layer}_meijering_filter")
            self.viewer.add_image(
                meijering_mask, name=f"{selected_layer}_meijering_mask"
            )
            self.viewer.add_image(
                meijering_mask_no_small,
                name=f"{selected_layer}_meijering_mask_no_small",
            )

    def _on_worker_finished(self):
        self.start_analysis_button.setEnabled(True)
        self.start_analysis_button.setText("Run Analysis")
        show_info("Cellomics analysis completed successfully!")

    def _on_worker_errored(self, exception):
        self.start_analysis_button.setEnabled(True)
        self.start_analysis_button.setText("Run Analysis")
        raise exception

    def _process_image(self):
        # Check if models are loaded:
        if self.stardist_model is None:
            self._load_stardist_model()
        if self.synapseg_model is None:
            raise ValueError("Please load a valid SynapSeg model")

        # Find the location of the original image
        selected_layer = self.layer_selector.currentText()
        if selected_layer == "":
            raise ValueError("Please select a valid working image first")
        layer = self.viewer.layers[selected_layer]
        if layer.source and layer.source.path:
            path = Path(layer.source.path)
        else:
            raise ValueError(f"Could not find the source of layer '{selected_layer}'")

        outputdir = os.path.join(path.parent, str(path.stem) + "_output")
        if not os.path.isdir(outputdir):
            os.mkdir(outputdir)
        img = layer.data

        nuclei_ch = int(self.nuclei_channel_selector.currentText())
        synapse_ch = int(self.synapse_channel_selector.currentText())
        neurite_ch = int(self.neurite_channel_selector.currentText())

        self.start_analysis_button.setEnabled(False)
        self.start_analysis_button.setText("Analyzing...")

        worker = analysis_worker(
            img,
            nuclei_ch,
            synapse_ch,
            neurite_ch,
            self.stardist_model,
            self.synapseg_model,
            outputdir,
        )

        # Connect signals
        worker.yielded.connect(self._on_worker_yielded)
        worker.finished.connect(self._on_worker_finished)
        worker.errored.connect(self._on_worker_errored)

        worker.start()
