import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import skimage.filters as filters
import skimage.morphology as morphology
from csbdeep.utils import normalize
from skan import Skeleton, summarize
from skan.draw import overlay_euclidean_skeleton_2d
from skimage import restoration
from tifffile import imwrite


def save_img(img, path, cmap="viridis"):
    height, width = img.shape[:2]
    dpi = 100

    fig = plt.figure(figsize=(width / dpi, height / dpi), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")

    ax.imshow(img, interpolation="nearest", cmap=cmap)
    plt.savefig(path, pad_inches=0)
    plt.close(fig)


def get_nuclei_stardist(img, stardist_model, outputdir):
    labels, _ = stardist_model.predict_instances(normalize(img))
    imwrite(os.path.join(outputdir, "nuclei_labels.tif"), labels)
    return labels


def get_nuclei_cellpose(img, cellpose_model, diameter, outputdir):
    masks, flows, styles, diams = cellpose_model.eval(img, diameter=diameter)
    imwrite(os.path.join(outputdir, "nuclei_labels.tif"), masks)
    return masks


def get_puncta(img, synapse_model, outputdir):
    masks, details = synapse_model.predict_instances(
        normalize(img), prob_thresh=0.5, nms_thresh=0.3, n_tiles=(2, 2)
    )
    imwrite(os.path.join(outputdir, "detected_puncta.tif"), masks)

    return masks


def get_neurites(img, outputdir, min_object_size):

    # Denoise
    restored = restoration.denoise_nl_means(img, h=0.001, fast_mode=True)

    # Meijering filter
    meijering = filters.meijering(restored, sigmas=range(1, 6, 1), black_ridges=False)
    imwrite(os.path.join(outputdir, "neurites_meijering.tif"), meijering)

    # Thresholding
    threshold = filters.threshold_li(meijering)
    meijering_mask = meijering > threshold

    # Remove small objects
    meijering_mask_no_small = morphology.remove_small_objects(
        meijering_mask, min_size=min_object_size
    )
    imwrite(
        os.path.join(outputdir, "neurites_meijering_mask.tif"), meijering_mask_no_small
    )

    # Skeletonize
    skeleton = morphology.skeletonize(meijering_mask_no_small)

    imwrite(os.path.join(outputdir, "neurites_skeleton.tif"), skeleton)

    return restored, meijering, meijering_mask, meijering_mask_no_small, skeleton


# Detect synapses (colocalization of neurites and presynaptic puncta)


def validate_synapses(neurite_mask, puncta_mask, img, outputdir):
    # Identify all puncta that have at least 1 pixel overlap with a neurite
    overlapping_labels = np.unique(puncta_mask[neurite_mask > 0])

    # Remove background
    overlapping_labels = overlapping_labels[overlapping_labels != 0]

    # Create new mask with validated puncta
    validated_mask = np.where(np.isin(puncta_mask, overlapping_labels), puncta_mask, 0)

    imwrite(os.path.join(outputdir, "validated_puncta.tif"), validated_mask)

    return validated_mask


def extract_features(
    img,
    outputdir,
    nuclei,
    validated_puncta,
    neurites,
    skeleton,
    nuclei_channel,
    neurite_channel,
    synapse_channel,
):
    # Mean nuclei intensity/std
    nuclei_intensities = [
        np.mean(img[nuclei_channel, nuclei == nucleus])
        for nucleus in np.unique(nuclei[nuclei != 0])
    ]
    mean_nuclei_intensity = np.mean(nuclei_intensities)
    std_nuclei_intensity = np.std(nuclei_intensities)

    # Mean neurite intensity/std
    mean_neurite_intensity = np.mean(img[neurite_channel, neurites])
    std_neurite_intensity = np.std(img[neurite_channel, neurites])

    # Mean synapse intensity/std
    synapse_intensities = [
        np.mean(img[synapse_channel, validated_puncta == synapse])
        for synapse in np.unique(validated_puncta[validated_puncta != 0])
    ]
    mean_synapse_intensity = np.mean(synapse_intensities)
    std_synapse_intensity = np.std(synapse_intensities)

    # Nuclei area
    nuclei_area = np.sum(nuclei != 0)

    # Neurite area
    neurite_area = np.sum(neurites)
    percentage_covered_by_neurites = neurite_area / np.sum(
        np.ones_like(img[nuclei_channel])
    )

    # Synapse area
    synapse_area = np.sum(validated_puncta != 0)

    # Number of nuclei
    number_of_nuclei = len(np.unique(nuclei[nuclei != 0]))

    # Number of synapses
    number_of_synapses = len(np.unique(validated_puncta[validated_puncta != 0]))

    skan_skeleton = Skeleton(skeleton)
    branch_data = summarize(skan_skeleton, separator="_")

    # Total branch distance
    total_branch_distance = branch_data["branch_distance"].sum()
    # Number of branches
    number_of_branches = len(branch_data)
    # Average branch distance
    average_branch_distance = total_branch_distance / number_of_branches

    # Save figure
    overlay_euclidean_skeleton_2d(img[2], branch_data)
    plt.savefig(os.path.join(outputdir, "skan_branches.png"))

    data = {
        "mean_nuclei_intensity": mean_nuclei_intensity,
        "std_nuclei_intensity": std_nuclei_intensity,
        "mean_neurite_intensity": mean_neurite_intensity,
        "std_neurite_intensity": std_neurite_intensity,
        "mean_synapse_intensity": mean_synapse_intensity,
        "std_synapse_intensity": std_synapse_intensity,
        "nuclei_area (pixels)": nuclei_area,
        "neurite_area (pixels)": neurite_area,
        "percentage_covered_by_neurites (confluency)": percentage_covered_by_neurites,
        "synapse_area (pixels)": synapse_area,
        "number_of_nuclei": number_of_nuclei,
        "number_of_synapses": number_of_synapses,
        "total_branch_distance": total_branch_distance,
        "number_of_branches": number_of_branches,
        "average_branch_distance": average_branch_distance,
    }

    return pd.DataFrame([data])
