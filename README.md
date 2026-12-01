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

The channels, the three thresholds and the nucleus min area are asked once, with the first image; the other settings are variables at the top of the macro, with the values given below (defaults: nucleolin channel 1, DAPI = last channel, DAPI threshold Triangle, 11000 px, 10 %; nucleolin and nucleolus thresholds to choose, June 2026 values: Triangle and Moments).

* Segment the nucleolin channel on a sum Z projection (median 5) and the DAPI channel on a max Z projection (median 10)
* Nuclei: DAPI mask filled and opened (radius 5); the nuclei of interest are pale in DAPI, so large bright areas (above 1.5 x Otsu of the DAPI inside the mask) are removed; inside each cluster, the nuclei brighter than the others are removed too when bright / pale DAPI is above 1.5 and a large pale part remains (local Otsu, at most twice; a bright spot inside a nucleus is kept); touching nuclei split by a watershed on the distance map (split depth 8 px); in each nucleus, parts whose nucleolin / DAPI ratio is below 0.45 x the 75th percentile of that nucleus are cut only where a disk of radius 20 px fits in the removed part (attached nucleus; the rim is given back), and the largest piece is kept; a nucleus is kept when at least 30 % of it is nucleolin-positive, its nucleolin mean is at least 3.1 times and its nucleolin median at least 2.4 times the mean of the whole image (the median is not raised by a few bright spots), and its nucleolin SD at least 1.0 times the SD of the whole image (sum projection, no filtering; 0 = no filter), and its nucleolin mean ratio divided by its DAPI level (median of the nucleus / Otsu of the DAPI inside the mask) at least 2.5. Rejected nuclei are listed in the log with these values; the three ratios of kept nuclei are the last columns of results.csv. The outline therefore depends partly on nucleolin; the log gives the percentage of area cut from each kept nucleus. With the three steps at 0, the nucleus keeps its whole DAPI outline.
* Notched nuclei (solidity below 0.98; 0 = off): a bright nucleus lying at another depth hides part of the nucleus on the max projection, and removing it notches the outline. The outline is completed on the nucleus' own slices (nucleolin at least half of its maximum), within 60 pixels, where nucleolin and DAPI are at least half of the median of the nucleus and DAPI not above 3 times it; kept only if the area grows by at least 5 % and the solidity does not drop. The filters above are not applied again. Completed nuclei are listed in the log
* Median 3D (2, 2, 2) of the nucleolin stack, then for each nucleus a "Find focused slices"
* Nucleolus: largest nucleolin particle of the nucleus, on the max projection of the focused slices. When it covers more than 0.28 of the nucleus (threshold too permissive; 0 = off), a stricter search is made inside it: levels from the median to the 98th percentile are tried, and the compact particle (3 % to 28 % of the nucleus, circularity at least 0.5) with the highest circularity x contrast with its surroundings is kept; below the min contrast (0.15) the nucleus has no nucleolus, and its nucleoplasm is the whole nucleus. The log lists these nuclei
* Nucleolus outline filled: the hole of a ring-shaped nucleolus belongs to the nucleolus
* All intensities on the raw nucleolin channel (no filter), average projection of the focused slices:
  * Nucleoplasm (nucleus XOR nucleolus): Area, Mean intensity, Integrated Density / Integrated Density Normalised
  * Nucleolus: Circularity, Aspect Ratio, Mean intensity, Integrated Density / Normalised, Area, Perimeter, Feret, Equivalent diameter
  * Ring-shaped nucleoli: mean and area of the hole (also counted in the nucleolus); "Nucleoplasm Mean (outside nucleol outline)" now equals the nucleoplasm mean
  * Nucleolus intensities on the slice of the nucleolus, raw (among the slices in focus, the one where the nucleolus is the brightest on the filtered stack; same slice as the plot profile)
* Outputs, in `Results of <date>`: `results.csv` and one ROI set per image (nucleus_k, nucleolus_k, nucleolus_hole_k, nucleoplasm_k, profile_k), and one plot profile window per nucleolus (`<image>_nucleolus_<k>_profile`, .tif, .png, and .csv with the values): from its leftmost to its rightmost pixel, on the raw nucleolin channel (no filter, no projection), in the slice of the nucleolus (among the slices in focus, the one where the nucleolus found is the brightest on the filtered stack), whose number is in the .csv header

### Dependencies

* **Find Focus Slices** (installable via Update Sites)

### Version history

Version 1 released on May 19, 2026.

Version 2, November 25, 2026:
* results.csv was left empty (file never closed)
* nucleolus intensities measured on the average projection, like the nucleoplasm (version 1: sharpest slice; kept as extra columns)
* watershed nucleus segmentation on DAPI, nucleolin used to choose the nuclei (replaces the DAPI x nucleolin intersection)
* nucleolus size and ring-shaped nucleolus columns
* no crash on a nucleus without nucleolus, or when the first file of the folder is not an image
* Median 3D computed once per image, working images closed, all ROIs saved

