For each image that is processed, the plugin will create an outputfolder for the image, containing the results of the analysis. The folder will be named ```{input_image_name}_output```.<br>
The folder will contain the following files:

- nuclei_labels.tif - File containing labels for the nuclei. The background is indicated with a value of 0, while nuclei are labeled using incremental positive integers.
- detected_puncta.tif - File containing labels for the puncta. The background is indicated with a value of 0, while puncta are labeled using incremental positive integers.
- validated_puncta.tif - File containing labels for the puncta that have overlap with the detected neurites.
- neurites_meijering.tif - Image showing the neurite channel after applying the meijering filter.
- neurites_meijering_mask.tif - A binary mask of the neurites using an automatic threshold after applying the meijering filter.
- neurites_skeleton.tif - A skeletonized representation of the neurites_meijering_mask.
- skan_branches.png - A visual representation of the various branches detected by Skan.
- features.csv - A comma-separated values file containing various output features of the original input file. The file contains the following features:
    - mean_nuclei_intensity - Obtained by calculating the mean intensity for each nuclei and dividing by the total number of nuclei.
    - std_nuclei_intensity - Obtained by calculating the mean intensity for each nuclei and taking the standard deviation of the resulting values.
    - mean_neurite_intensity - Obtained by calculating the mean value of all pixels belonging to a neurite.
    - std_neurite_intensity - Obtained by calculating the standard deviation of all pixels belonging to a neurite.
    - mean_synapse_intensity - Obtained by calculating the mean intensity for each synapse, and dividing by the total number of synapses.
    - std_synapse_intensity - Obtained by calculating the mean intensity of each synapse and taking the standard deviation of the resulting values.
    - nuclei_area (pixels) - The total number of pixels in the image belonging to a nuclei.
    - neurite_area (pixels) - The total number of pixels in the image belonging to a neurite.
    - percentage_covered_by_neurites (confluency) - Obtained by dividing neurite_area by the total number of pixels in the image.
    - synapse_area (pixels) - The total number of pixels in the image belonging to a synapse.
    - number_of_nuclei - The total number of nuclei in the image.
    - number_of_synapses - The total number of synapses in the image.
    - total_branch_distance - The total branch distance as detected by Skan.
    - number_of_branches - The total number of branches as detected by Skan.
    - average_branch_distance - The average branch distance as detected by Skan.