### Nuclei Segmentation
Nuclei segmentation is performed using [StarDist](https://arxiv.org/abs/1806.03535).

<div style="display: flex; gap: 10px; justify-content: space-between;">
  <img src="../assets/images/nuclei_before.PNG" style="width: 50%; object-fit: cover;">
  <img src="../assets/images/nuclei_after.PNG" style="width: 50%; object-fit: cover;">
</div>

### Synapse Detection
Synapse detection is performed using the [SynAPSeg](https://www.biorxiv.org/content/10.64898/2026.03.12.711395v1.full) StarDist2D model.

<div style="display: flex; gap: 10px; justify-content: space-between;">
  <img src="../assets/images/synapse_before.PNG" style="width: 50%; object-fit: cover;">
  <img src="../assets/images/synapse_after.PNG" style="width: 50%; object-fit: cover;">
</div>

After the neurite detection, synapses located outside of the neurites are removed from the analysis.
<img src="../assets/images/synapse_validated.PNG">

# Neurite Detection
First, the neurite channel is [denoised](https://scikit-image.org/docs/stable/auto_examples/filters/plot_nonlocal_means.html) and a [Meijering](https://scikit-image.org/docs/stable/api/skimage.filters.html#skimage.filters.meijering) filter is applied.

<div style="display: flex; gap: 10px; justify-content: space-between;">
  <img src="../assets/images/neurites_before.PNG" style="width: 50%; object-fit: cover;">
  <img src="../assets/images/neurites_restored_meijering.PNG" style="width: 50%; object-fit: cover;">
</div>

Next, the resulting image is thresholded using [Li thresholding](https://scikit-image.org/docs/stable/api/skimage.filters.html#skimage.filters.threshold_li), and small remaining particles are removed from the image.

<div style="display: flex; gap: 10px; justify-content: space-between;">
  <img src="../assets/images/neurites_restored_meijering.PNG" style="width: 50%; object-fit: cover;">
  <img src="../assets/images/thresholded_removed.PNG" style="width: 50%; object-fit: cover;">
</div>

Lastly, the resulting image is [skeletonized](https://scikit-image.org/docs/stable/auto_examples/edges/plot_skeleton.html) and passed onto [Skan](https://skeleton-analysis.org/stable/getting_started/getting_started.html) for further analysis.