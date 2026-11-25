# Nucleol_in

* **Developed by:** Thomas 
* **Developed for:** Shannon
* **Team:** Prochiantz
* **Date:** May 2026
* **Software:** Fiji


### Images description

3D images taken with x40 objective on a zeiss confocal microscope.

3 channels:
  1. Nucleolin
  2. GFP motoneurons(not used)
  3. Dapi nucleus

### Macro description

Parameters are asked once, with the first image (defaults: nucleolin channel 1, DAPI = last channel, DAPI threshold Triangle, 10000 px, 10 %; nucleolin and nucleolus thresholds to choose, June 2026 values: Triangle and Moments).

* Segment the nucleolin channel on a sum Z projection (median 5) and the DAPI channel on a max Z projection (median 10)
* Nuclei, two methods:
  * **Watershed on DAPI** (default): DAPI mask filled and opened (radius 5), touching nuclei split by a watershed on the distance map (split depth 8 px); a nucleus is kept when at least 30 % of it is nucleolin-positive. The nucleus keeps its whole DAPI outline.
  * **DAPI x nucleolin masks (June 2026)**: the pixel-wise intersection of the DAPI particles and the nucleolin mask, as in version 1 (cuts nuclei where nucleolin is weak, merges touching nuclei).
* Median 3D (2, 2, 2) of the nucleolin stack, then for each nucleus a "Find focused slices"
* Nucleolus: largest nucleolin particle of the nucleus, on the max projection of the focused slices
* All intensities on the average projection of the focused slices:
  * Nucleoplasm (nucleus XOR nucleolus): Area, Mean intensity, Integrated Density / Integrated Density Normalised
  * Nucleolus: Circularity, Aspect Ratio, Mean intensity, Integrated Density / Normalised, Area, Perimeter, Feret, Equivalent diameter
  * Ring-shaped nucleoli: nucleoplasm mean outside the nucleolus outline, mean and area of the hole
  * Nucleolus intensities on the sharpest slice (what version 1 reported as nucleolus intensities)
* Outputs, in `Results of <date>`: `results.csv` and one ROI set per image (nucleus_k, nucleolus_k, nucleolus_hole_k, nucleoplasm_k)

### Dependencies

* **Find Focus Slices** (installable via Update Sites)

### Version history

Version 1 released on May 19, 2026.

Version 2, November 25, 2026:
* results.csv was left empty (file never closed)
* nucleolus intensities measured on the average projection, like the nucleoplasm (version 1: sharpest slice; kept as extra columns)
* watershed nucleus segmentation (default); the June method kept as a choice
* nucleolus size and ring-shaped nucleolus columns
* no crash on a nucleus without nucleolus, or when the first file of the folder is not an image
* Median 3D computed once per image, working images closed, all ROIs saved

