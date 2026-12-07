/*
 * Description:
 * 		Nucleolin in the nucleus and in the nucleolus of motoneurons (3D confocal stacks, .czi).
 * 		1. Nuclei: DAPI max projection + nucleolin sum projection. The nuclei of interest are large and PALE in DAPI:
 * 		   bright DAPI areas and bright neighbours are removed, touching nuclei are split (watershed), attached nuclei
 * 		   poor in nucleolin are cut, then nuclei are kept on their nucleolin (coverage, mean, median, SD, nucleolin / DAPI).
 * 		   A notched outline (part hidden by a bright nucleus at another depth) is completed on the nucleus' own slices.
 * 		2. Focus: for each nucleus, the slices in focus (Find focused slices, on the median-3D filtered nucleolin).
 * 		3. Nucleoli: threshold on the max projection of these slices (stricter search when the threshold takes most of
 * 		   the nucleus); the largest particle and the other bright ones; outlines filled.
 * 		4. Measures on the RAW nucleolin channel: average projection of the focused slices (nucleoplasm, nucleoli), and
 * 		   slice of the nucleolus (intensities, plot profile, radial profile and donut / full shape).
 * 		Outputs, in "Results of <date>": results.csv (one row per nucleolus, all images) and one folder per image
 * 		with its ROIs (<image>_ROI.zip) and the .png plots of its nucleoli.
 *
 * Developed for: Shannon, Prochiantz's team
 * Author: Thomas Caille @ ORION-CIRB
 * Date: May 2026, revised November-December 2026
 * Repository: https://github.com/orion-cirb/Orion_Macros.git
 * Dependencies: Find focused slices (update site)
*/

    /* VARIABLES TO CHECK */
////////////////////////////////
extension = ".czi";

// Advanced settings (not in the dialog). 0 switches a step off where written.
// --- Nuclei detection
bright_factor = 1.5;		// Remove large bright DAPI areas: above bright_factor x Otsu of the DAPI inside the mask (0 = off)
local_ratio = 1.5;			// In a cluster, remove the nuclei brighter than the others: bright / pale DAPI above (0 = off)
split_depth = 8;			// Watershed split depth (pixels, larger = fewer splits)
cut_ratio = 0.45;			// Cut attached nuclei: nucleolin/DAPI below cut_ratio x 75th percentile of the nucleus (0 = off)
// --- Nuclei kept (nucleolin on the sum projection, compared with the whole image)
nucleolin_coverage = 0.3;	// Min nucleolin-positive fraction of the nucleus
min_mean_ratio = 3.1;		// Min nucleolin mean (nucleus / whole image, 0 = no filter)
min_median_ratio = 2.4;		// Min nucleolin median (nucleus / whole image mean, 0 = no filter)
min_sd_ratio = 1.0;			// Min nucleolin SD (nucleus / whole image, 0 = no filter)
min_nd_ratio = 2.5;			// Min nucleolin / DAPI of the nucleus (0 = no filter)
min_solidity = 0.98;		// Notched nucleus (solidity below): outline completed on its own slices (0 = off)
// --- Focus
variance = 10;				// Keep slices with a variance above (% of the max)
// --- Nucleoli
max_nucleol = 0.28;			// Stricter nucleolus search when it covers more than (fraction of the nucleus, 0 = off)
min_contrast = 0.15;		// Stricter search: min contrast with the surroundings (below: no nucleolus)
second_fraction = 0.05;		// Other nucleoli in the same nucleus: min area (fraction of the largest, 0 = only the largest)
min_second_area = 1;		// Other nucleoli: min area (um2)
min_second_ratio = 2.0;		// Other nucleoli: min mean (x the nucleus mean, filtered max projection)
// --- Radial profile of the nucleolus
ring_width = 2;				// Width of the rings (pixels)
center_fraction = 0.2;		// Center = pixels closer than this fraction of the equivalent radius (at least 2 pixels)
donut_dip = 0.4;			// "donut" when the center is darker than the brightest ring by more than (1 - center / max)
/////////////////////////////

setBatchMode(true);

// Make sure nothing is open
close("*");
clearRois();
// Black background for binary images, black for Clear Outside
run("Options...", "iterations=1 count=1 black edm=Overwrite");
setBackgroundColor(0, 0, 0);

// Prompt user to select directory containing input images
inputDir = getDirectory("Please select a directory containing images to analyze");

// Generate results directory with timestamp
getDateAndTime(year, month, dayOfWeek, dayOfMonth, hour, minute, second, msec);
resultDir = inputDir + "Results of "+ (month+1) + "-" + dayOfMonth + " at " + hour + "H " + minute + File.separator();
if (!File.isDirectory(resultDir)) {
	File.makeDirectory(resultDir);
}

// Retrieve list of all files in input directory
inputFiles = getFileList(inputDir);

// Create a file named "results.csv" and write headers in it (29 columns)
fileResults = File.open(resultDir + "results.csv");
print(fileResults, "Image name,Nucleus ID,Nucleolus ID,Nb nucleoli,Nucleoplasm Area,Nucleoplasm Mean Intensity,Nucleoplasm Raw int,Nucleoplasm int norm,circularity,Aspect Ratio,"
	+ "Nucleol Mean Intensity,Nucleol Raw int,Nucleol int norm,nb slices,"
	+ "Nucleol Area,Nucleol Perimeter,Nucleol Feret,Nucleol Equivalent Diameter,"
	+ "Nucleoplasm Mean (outside nucleol outline),Nucleol Hole Mean,Nucleol Hole Area,"
	+ "Nucleol Mean Intensity (nucleolus slice),Nucleol Raw int (nucleolus slice),Nucleol int norm (nucleolus slice),"
	+ "Nucleus / image nucleolin mean,Nucleus / image nucleolin SD,Nucleus median / image mean,"
	+ "Nucleol radial dip,Nucleol shape");

paramsSet = false;

// Process each image of the input directory
for (i = 0; i < inputFiles.length; i++) {
	if (!endsWith(inputFiles[i], extension)) continue;
	print("- Analyzing file " + inputFiles[i] + " -");
	img_root = substring(inputFiles[i], 0, lengthOf(inputFiles[i]) - lengthOf(extension));

	// Open image one by one
	run("Bio-Formats Importer", "open=["+inputDir + inputFiles[i]+"] autoscale color_mode=Default view=Hyperstack stack_order=XYCZT ");
	img = getTitle();
	getDimensions(width, height, channels, slices, frames);

	// Parameters, asked once with the first image (its number of channels sets the channel menus)
	if (!paramsSet) {
		items = getList("threshold.methods");
		chan = newArray(channels);
		for (c = 1; c <= channels; c++) chan[c-1] = "" + c;
		Dialog.create("Enter parameters");
		Dialog.addMessage("________________________", 22 ,"black");
		Dialog.addMessage("     Channels    ", 22, "blue");
		Dialog.addChoice("Nucleolin Channel:", chan, "1");
		Dialog.addChoice("DAPI Channel:", chan, "" + channels);

		Dialog.addMessage("________________________", 22 ,"black");
		Dialog.addMessage("     Threshold Method    ", 22 , "blue");
		Dialog.addChoice("Nucleolin Threshold:", items);
		Dialog.addChoice("DAPI Threshold:", items, "Triangle");

		Dialog.addMessage("________________________", 22 ,"black");
		Dialog.addMessage("     Nucleus Segmentation     ", 22 , "blue");
		Dialog.addNumber("Nucleus min area (pixels, on the projection)", 10000);

		Dialog.addMessage("________________________", 22 ,"black");
		Dialog.addMessage("     Nucleol Threshold     ", 22 , "blue");
		Dialog.addChoice("Nucleol Threshold:", items);

		Dialog.show();
		nucleolin_channel = parseInt(Dialog.getChoice());
		nucleus_channel = parseInt(Dialog.getChoice());
		nucleolin_threshold = Dialog.getChoice();
		nucleus_threshold = Dialog.getChoice();
		Nucleus_min_size = Dialog.getNumber();
		nucleol_threshold = Dialog.getChoice();
		paramsSet = true;
	}

	// An image with fewer channels than asked (other experiment in the folder) is skipped
	if (nucleolin_channel > channels || nucleus_channel > channels) {
		print("  skipped: " + channels + " channels, channel " + maxOf(nucleolin_channel, nucleus_channel) + " asked");
		close("*");
		continue;
	}

	//==================================================================
	// 1. NUCLEI
	//==================================================================

	// Nucleolin: stack (kept for the measures), sum projection (kept unfiltered: mean and SD of each nucleus are
	// compared with those of the whole image) and its mask (median 5, threshold)
	selectImage(img);
	run("Duplicate...", "title=nucleolin duplicate channels="+nucleolin_channel);
	nucleolin_title = getTitle();
	run("Z Project...", "projection=[Sum Slices]");
	rename("nucleolin_mask");
	nucleolin_mask = getTitle();
	run("Duplicate...", "title=nucleolin_sum");
	nucleolin_sum = getTitle();
	getStatistics(area, image_mean, min, max, image_sd);
	selectImage(nucleolin_mask);
	run("Median...", "radius=5");
	setAutoThreshold(nucleolin_threshold + " dark");
	run("Convert to Mask");

	// DAPI: stack, max projection (dapi_max, unfiltered), its median 10 (dapi_med) and its mask (dapi_mask)
	selectImage(img);
	run("Duplicate...", "title=dapi duplicate channels="+nucleus_channel);
	dapi_title = getTitle();
	run("Z Project...", "projection=[Max Intensity]");
	rename("dapi_mask");
	dapi_mask = getTitle();
	run("Duplicate...", "title=dapi_max");
	selectImage(dapi_mask);
	run("Median...", "radius=10");
	run("Duplicate...", "title=dapi_med");
	selectImage(dapi_mask);
	setAutoThreshold(nucleus_threshold + " dark");
	run("Convert to Mask");

	// Whole DAPI outline: holes filled, opened; kept as dapi_first (limit for the completion of notched nuclei)
	selectImage(dapi_mask);
	run("Fill Holes");
	run("Minimum...", "radius=5");
	run("Maximum...", "radius=5");
	run("Duplicate...", "title=dapi_first");

	// Reference DAPI level: Otsu of the DAPI (median 10) inside the DAPI mask
	selectImage(dapi_mask);
	getStatistics(area, mean, min, max);
	mask_found = (max == 255);
	dapi_otsu = 0;
	if (mask_found && (min_nd_ratio > 0 || bright_factor > 0)) dapi_otsu = otsuInDapiMask();
	dapi_level = 0;
	if (min_nd_ratio > 0 && mask_found) dapi_level = dapi_otsu;

	// The nuclei of interest are pale in DAPI: large bright areas are removed (small bright spots of pale nuclei are kept)
	edm_sigma = 2;
	if (bright_factor > 0 && mask_found) {
		edm_sigma = 4;
		selectImage("dapi_med");
		run("Duplicate...", "title=dapi_bright");
		setThreshold(minOf(65535, dapi_otsu * bright_factor), 65535);
		run("Convert to Mask");
		run("Minimum...", "radius=20");
		run("Maximum...", "radius=24");
		imageCalculator("Subtract", dapi_mask, "dapi_bright");
		selectImage(dapi_mask);
		run("Fill Holes");
		run("Minimum...", "radius=32");
		run("Maximum...", "radius=32");
	}

	// In each cluster, the nuclei brighter than the others are removed
	selectImage(dapi_mask);
	getStatistics(area, mean, min, max);
	if (local_ratio > 0 && max == 255) {
		edm_sigma = 4;
		keepPalest();
	}

	// Touching nuclei split: watershed on the smoothed distance map
	run("Duplicate...", "title=dapi_edm");
	run("Distance Map");
	run("32-bit");
	run("Gaussian Blur...", "sigma="+edm_sigma);
	run("Find Maxima...", "prominence="+split_depth+" output=[Segmented Particles]");
	rename("dapi_split_lines");
	imageCalculator("AND create", dapi_mask, "dapi_split_lines");
	rename("dapi_split");
	setThreshold(255, 255);
	run("Analyze Particles...", "size="+Nucleus_min_size+"-Infinity pixel exclude include add");

	// Each nucleus: attached nucleus cut, then kept only if its nucleolin is high enough (from the last ROI, as ROIs are deleted)
	if (cut_ratio > 0 && roiManager("count") > 0) makeRatio();
	for (r = roiManager("count") - 1; r >= 0; r--) {
		removed = 0;
		if (cut_ratio > 0) {
			removed = cutNucleus(r);
			selectImage(nucleolin_mask);
			roiManager("select", r);
			getRawStatistics(nPixels);
			if (removed == 100 || nPixels < Nucleus_min_size) {
				print("  nucleus rejected: too small after the cut (" + d2s(removed, 1) + " % removed)");
				roiManager("delete");
				continue;
			}
		}
		// nucleolin-positive fraction (mask), mean, SD and median ratios to the whole image (sum projection)
		selectImage(nucleolin_mask);
		roiManager("select", r);
		getStatistics(area, mean);
		coverage = mean / 255;
		selectImage(nucleolin_sum);
		roiManager("select", r);
		getStatistics(area, mean, min, max, std);
		mean_ratio = mean / image_mean;
		sd_ratio = std / image_sd;
		median_ratio = getValue("Median") / image_mean;
		// nucleolin / DAPI: nucleolin mean ratio divided by the DAPI level of the nucleus (median / reference level)
		if (dapi_level > 0) {
			selectImage("dapi_max");
			roiManager("select", r);
			nd_ratio = mean_ratio / (getValue("Median") / dapi_level);
			if (nd_ratio < min_nd_ratio) {
				print("  nucleus rejected: nucleolin / DAPI " + d2s(nd_ratio, 2) + ", mean ratio " + d2s(mean_ratio, 2));
				roiManager("select", r);
				roiManager("delete");
				continue;
			}
			print("  nucleolin / DAPI " + d2s(nd_ratio, 2) + ", mean ratio " + d2s(mean_ratio, 2) + ", median ratio " + d2s(median_ratio, 2) + ", SD ratio " + d2s(sd_ratio, 2));
		}
		if (coverage < nucleolin_coverage || mean_ratio < min_mean_ratio || median_ratio < min_median_ratio || sd_ratio < min_sd_ratio) {
			print("  nucleus rejected: mean ratio " + d2s(mean_ratio, 2) + ", median ratio " + d2s(median_ratio, 2) + ", SD ratio " + d2s(sd_ratio, 2) + ", positive fraction " + d2s(coverage, 2));
			roiManager("select", r);
			roiManager("delete");
		} else if (removed > 0) {
			print("  nucleus kept: " + d2s(removed, 1) + " % of its DAPI area removed by the cut");
		}
	}
	run("Select None");

	count = roiManager("count");
	print("  " + count + " nuclei");
	if (count == 0) {
		clearRois();
		close("*");
		continue;
	}
	// One folder per image: its ROIs and the plots of its nucleoli
	imgDir = resultDir + img_root + File.separator();
	if (!File.isDirectory(imgDir)) File.makeDirectory(imgDir);
	for (k = 0; k < count; k++) {
		roiManager("select", k);
		roiManager("rename", "nucleus_" + (k+1));
	}

	// Notched nuclei: the part hidden under a bright nucleus lying at another depth is given back
	if (min_solidity > 0) {
		for (k = 0; k < count; k++) completeNucleus(k, count);
	}

	//==================================================================
	// 2-4. FOR EACH NUCLEUS: FOCUS, NUCLEOLI, MEASURES
	//==================================================================

	// Nucleolin stack filtered once for all nuclei (used to find focus, nucleoli and their slice; never measured)
	selectImage(nucleolin_title);
	run("Select None");
	run("Duplicate...", "title=nucleolin_med3d duplicate");
	med3d = getTitle();
	run("Median 3D...", "x=2 y=2 z=2");

	for (k = 0; k < count; k++) {
		// --- Slices in focus (consecutive): z_first to z_last; leaves them open as tmp_focus
		z_range = focusedSlices(k);
		z_first = z_range[0];
		z_last = z_range[1];
		nz = z_last - z_first + 1;

		// --- Nucleoli (ROIs added to the ROI Manager): indices of the nucleoli (largest first), then of their holes (-1: none)
		rois = findNucleoli(k, nz);
		nb_nucleoli = rois.length / 2;
		nucleoli = newArray(0);
		holes = newArray(0);
		if (nb_nucleoli > 0) {
			nucleoli = Array.slice(rois, 0, nb_nucleoli);
			holes = Array.slice(rois, nb_nucleoli);
		}
		if (nb_nucleoli > 1) print("  nucleus " + (k+1) + ": " + nb_nucleoli + " nucleoli");

		// --- Nucleoplasm = nucleus minus the (filled) nucleoli
		if (nb_nucleoli > 0) {
			sel = Array.concat(newArray(1), nucleoli);
			sel[0] = k;
			roiManager("select", sel);
			roiManager("XOR");
			roiManager("add");
		} else {
			roiManager("select", k);
			roiManager("add");
		}
		nucleoplasm = roiManager("count") - 1;
		roiManager("select", nucleoplasm);
		roiManager("rename", "nucleoplasm_" + (k+1));

		// --- Raw nucleolin (no filter), average projection of the slices in focus: all intensities but the nucleolus-slice columns
		selectImage(nucleolin_title);
		run("Select None");
		if (nz > 1) {
			run("Z Project...", "start="+z_first+" stop="+z_last+" projection=[Average Intensity]");
			rename("tmp_avg");
		} else {
			setSlice(z_first);
			run("Duplicate...", "title=tmp_avg");
		}
		roiManager("select", nucleoplasm);
		List.setMeasurements;
		nucleoplasm_cols = "," + List.getValue("Area") + "," + List.getValue("Mean") + "," + List.getValue("RawIntDen") + "," + List.getValue("IntDen");
		nucleoplasm_mean = List.getValue("Mean");
		// ratios of the nucleus to the whole image (sum projection), as used to keep it
		selectImage(nucleolin_sum);
		roiManager("select", k);
		getStatistics(area, mean, min, max, std);
		ratio_cols = "," + (mean / image_mean) + "," + (std / image_sd) + "," + (getValue("Median") / image_mean);

		// --- No nucleolus: one row with Nucleolus ID 0, nucleolus columns NaN
		if (nb_nucleoli == 0) {
			print(fileResults, img_root + "," + (k+1) + ",0,0" + nucleoplasm_cols + ",NaN,NaN,NaN,NaN,NaN," + nz + ",NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN" + ratio_cols + ",NaN,none");
			print("  nucleus " + (k+1) + ": no nucleolus found");
		}

		// --- One row per nucleolus (the nucleus and nucleoplasm columns are repeated)
		for (j = 0; j < nb_nucleoli; j++) {
			nucleolus = nucleoli[j];
			hole = holes[j];
			tag = "" + (k+1) + "_" + (j+1);
			// shape and intensities on the average projection
			selectImage("tmp_avg");
			roiManager("select", nucleolus);
			List.setMeasurements;
			n_area = List.getValue("Area");
			line = img_root + "," + (k+1) + "," + (j+1) + "," + nb_nucleoli + nucleoplasm_cols;
			line = line + "," + List.getValue("Circ.") + "," + List.getValue("AR") + "," + List.getValue("Mean") + "," + List.getValue("RawIntDen") + "," + List.getValue("IntDen") + "," + nz;
			line = line + "," + n_area + "," + List.getValue("Perim.") + "," + List.getValue("Feret") + "," + (2 * sqrt(n_area / PI));
			line = line + "," + nucleoplasm_mean;
			// hole of a ring-shaped nucleolus
			if (hole >= 0) {
				roiManager("select", hole);
				line = line + "," + getValue("Mean") + "," + getValue("Area");
			} else {
				line = line + ",NaN,0";
			}
			// intensities on the slice of the nucleolus (raw stack)
			profile_slice = nucleolusSlice(nucleolus, z_first, z_last);
			selectImage(nucleolin_title);
			setSlice(profile_slice);
			roiManager("select", nucleolus);
			setSlice(profile_slice);
			List.setMeasurements;
			line = line + "," + List.getValue("Mean") + "," + List.getValue("RawIntDen") + "," + List.getValue("IntDen");
			// radial profile: dip and shape
			radial_dip = radialProfile(nucleolus, profile_slice, imgDir + img_root + "_nucleolus_" + tag + "_radial");
			if (isNaN(radial_dip)) radial_shape = "NaN";
			else if (radial_dip > donut_dip) radial_shape = "donut";
			else radial_shape = "full";
			line = line + ratio_cols + "," + radial_dip + "," + radial_shape;
			print(fileResults, line);

			// plot profile
			if (plotProfile(nucleolus, profile_slice, tag, imgDir + img_root + "_nucleolus_" + tag + "_profile.png") == false)
				print("  nucleus " + (k+1) + ", nucleolus " + (j+1) + ": one pixel wide, no profile");
		}
		close("tmp_*");
	}

	roiManager("deselect");
	roiManager("save", imgDir + img_root + "_ROI.zip");
	clearRois();
	close("*");
}
File.close(fileResults);
setBatchMode(false);
print("Done: " + resultDir);


//======================================================================
// FUNCTIONS
// (a function reads the variables of the main body but cannot change them: results are returned)
//======================================================================

// ---------------------------------------------------------------- Tools

// Empty the ROI Manager (roiManager("reset") can detach it from Analyze Particles in batch runs)
function clearRois() {
	if (roiManager("count") > 0) {
		roiManager("deselect");
		roiManager("delete");
	}
}

// Adds the current selection to the ROI Manager under the given name, returns its index
function addRoi(name) {
	roiManager("add");
	index = roiManager("count") - 1;
	roiManager("select", index);
	roiManager("rename", name);
	return index;
}

// Areas (calibrated) of the particles of the thresholded current image (inside its selection), read on their count mask,
// which is left open and active (particle i+1 of the mask = areas[i]); no Results table, whose window would pop up
function particleAreas() {
	getPixelSize(unit, pw, ph);
	run("Analyze Particles...", "size=0-Infinity pixel show=[Count Masks] clear");
	run("Select None");
	getStatistics(a, m, mn, n_labels);
	areas = newArray(n_labels);
	if (n_labels > 0) {
		// count mask: 16-bit, one bin per label
		getHistogram(values, counts, 65536);
		for (c = 1; c <= n_labels; c++) areas[c-1] = counts[c] * pw * ph;
	}
	return areas;
}

// Value below which a fraction p of the pixels of the image (or selection) lies
function percentile(p) {
	getStatistics(area, mean, min, max);
	if (max <= min) return max;
	getHistogram(values, counts, 4096, min, max);
	total = 0;
	for (b = 0; b < counts.length; b++) total += counts[b];
	sum = 0;
	for (b = 0; b < counts.length; b++) {
		sum += counts[b];
		if (sum >= p * total) return values[b];
	}
	return max;
}

// Keeps the largest particle of a count mask of n particles, selects it and returns its size in pixels
function selectLargest(n) {
	getHistogram(values, counts, 65536);
	best = 1;
	for (c = 2; c <= n; c++) if (counts[c] > counts[best]) best = c;
	setThreshold(best, best);
	run("Convert to Mask");
	setThreshold(255, 255);
	run("Create Selection");
	return counts[best];
}

// ---------------------------------------------------------------- 1. Nuclei

// Otsu level of dapi_med inside the DAPI mask (mask and dapi_med are left without selection or threshold)
function otsuInDapiMask() {
	selectImage(dapi_mask);
	setThreshold(255, 255);
	run("Create Selection");
	selectImage("dapi_med");
	run("Restore Selection");
	setAutoThreshold("Otsu dark");
	getThreshold(level, upper);
	resetThreshold();
	run("Select None");
	selectImage(dapi_mask);
	run("Select None");
	resetThreshold();
	return level;
}

// In each cluster of the DAPI mask, removes the nuclei brighter than the others and keeps the large pale part:
// bright and pale pixels are separated by Otsu inside the cluster (twice at most). Each cluster is worked on in a
// small image with a margin, then pasted back
function keepPalest() {
	margin = 40;
	selectImage(dapi_mask);
	setThreshold(255, 255);
	run("Analyze Particles...", "size=8000-Infinity pixel show=[Count Masks]");
	rename("loc_count");
	getStatistics(area, mean, min, n);
	newImage("loc_out", "8-bit black", width, height, 1);
	for (c = 1; c <= n; c++) {
		// cluster c (tmpl_k) and its DAPI (tmpl_d)
		selectImage("loc_count");
		setThreshold(c, c);
		run("Create Selection");
		if (selectionType() == -1) continue;
		getSelectionBounds(bx, by, bw, bh);
		Roi.copy;
		resetThreshold();
		run("Select None");
		newImage("tmpl_k", "8-bit black", bw+2*margin, bh+2*margin, 1);
		Roi.paste;
		setSelectionLocation(margin, margin);
		setColor(255);
		fill();
		run("Select None");
		selectImage("dapi_med");
		makeRectangle(bx, by, bw, bh);
		run("Duplicate...", "title=tmpl_d");
		run("Select None");
		run("Canvas Size...", "width="+(bw+2*margin)+" height="+(bh+2*margin)+" position=Center zero");
		for (pass = 0; pass < 2; pass++) {
			// bright part (tmpl_b): above Otsu inside the cluster
			selectImage("tmpl_k");
			setThreshold(255, 255);
			run("Create Selection");
			Roi.copy;
			run("Select None");
			resetThreshold();
			selectImage("tmpl_d");
			Roi.paste;
			getRawStatistics(total, total_mean);
			setAutoThreshold("Otsu dark");
			getThreshold(lower, upper);
			resetThreshold();
			run("Select None");
			run("Duplicate...", "title=tmpl_b");
			setThreshold(lower, 65535);
			run("Convert to Mask");
			imageCalculator("AND", "tmpl_b", "tmpl_k");
			selectImage("tmpl_b");
			getStatistics(area, mean, min, max);
			// removed only if much brighter than the pale part...
			ok = false;
			if (max == 255) {
				setThreshold(255, 255);
				run("Create Selection");
				Roi.copy;
				run("Select None");
				resetThreshold();
				selectImage("tmpl_d");
				Roi.paste;
				getRawStatistics(nb, bright_mean);
				run("Select None");
				if (nb < total) ok = bright_mean > local_ratio * (total * total_mean - nb * bright_mean) / (total - nb);
			}
			// ...thick (a disk of radius 20 pixels fits in it)...
			if (ok) {
				selectImage("tmpl_b");
				run("Minimum...", "radius=20");
				getStatistics(area, mean, min, max);
				ok = max == 255;
			}
			// ...and if a large pale part remains (at least 9600 pixels)
			if (ok) {
				run("Maximum...", "radius=24");
				imageCalculator("Subtract create", "tmpl_k", "tmpl_b");
				rename("tmpl_dim");
				// a bright spot surrounded by the nucleus belongs to it: attached nuclei are on its edge
				// (the opening removes the thin halo around an attached nucleus)
				run("Minimum...", "radius=10");
				run("Maximum...", "radius=10");
				run("Fill Holes");
				run("Minimum...", "radius=32");
				run("Maximum...", "radius=32");
				getStatistics(area, mean);
				ok = mean / 255 * getWidth() * getHeight() >= 9600;
			}
			if (ok) imageCalculator("Copy", "tmpl_k", "tmpl_dim");
			close("tmpl_b");
			close("tmpl_dim");
			if (!ok) pass = 2;
		}
		// cluster pasted back in loc_out
		selectImage("tmpl_k");
		setThreshold(255, 255);
		run("Create Selection");
		getSelectionBounds(cx, cy, cw, ch);
		Roi.copy;
		selectImage("loc_out");
		Roi.paste;
		setSelectionLocation(bx - margin + cx, by - margin + cy);
		setColor(255);
		fill();
		run("Select None");
		close("tmpl_*");
	}
	selectImage(dapi_mask);
	run("Select None");
	resetThreshold();
	imageCalculator("Copy", dapi_mask, "loc_out");
	selectImage(dapi_mask);
	run("Fill Holes");
	run("Minimum...", "radius=32");
	run("Maximum...", "radius=32");
	close("loc_*");
	selectImage(dapi_mask);
}

// Nucleolin (sum projection) / DAPI (max projection), smoothed at 1/4 resolution, in image "ratio"
function makeRatio() {
	names = newArray("nucleolin_sum", "dapi_max");
	for (s = 0; s < 2; s++) {
		selectImage(names[s]);
		run("Select None");
		run("Scale...", "x=- y=- width="+round(width/4)+" height="+round(height/4)+" interpolation=None create title=small_"+s);
		run("32-bit");
		run("Median...", "radius=4");
	}
	// nucleolin minus its background (5th percentile), DAPI plus an offset (its median) so that dark DAPI does not blow up the ratio
	selectImage("small_0");
	background = percentile(0.05);
	run("Subtract...", "value="+background);
	run("Min...", "value=0");
	selectImage("small_1");
	offset = percentile(0.5);
	run("Add...", "value="+offset);
	imageCalculator("Divide create 32-bit", "small_0", "small_1");
	rename("small_ratio");
	run("Scale...", "x=- y=- width="+width+" height="+height+" interpolation=Bilinear create title=ratio");
	close("small_*");
}

// Removes from nucleus r the parts poor in nucleolin for their DAPI (attached nuclei), keeps the largest piece.
// Returns the percentage of the area removed (100: nothing left, ROI unchanged)
function cutNucleus(r) {
	margin = 40;
	// part of the nucleus whose ratio is above cut_ratio x its 75th percentile, opened (radius 32), largest piece (cut_kept)
	selectImage("ratio");
	roiManager("select", r);
	getRawStatistics(before);
	getSelectionBounds(bx, by, bw, bh);
	limit = cut_ratio * percentile(0.75);
	run("Duplicate...", "title=cut_mask");
	if (selectionType() != -1) run("Clear Outside");
	run("Select None");
	setThreshold(maxOf(limit, 1e-9), 1e30);
	run("Convert to Mask");
	run("Canvas Size...", "width="+(bw+2*margin)+" height="+(bh+2*margin)+" position=Center zero");
	run("Fill Holes");
	run("Minimum...", "radius=32");
	run("Maximum...", "radius=32");
	getStatistics(area, mean, min, max);
	if (max == 0) {
		close("cut_*");
		return 100;
	}
	setThreshold(255, 255);
	run("Analyze Particles...", "size=0-Infinity pixel show=[Count Masks]");
	rename("cut_count");
	getStatistics(area, mean, min, max);
	selectLargest(max);
	rename("cut_kept");
	// Only a thick removed part (a disk of radius 20 pixels fits in it) is an attached nucleus:
	// the rim of the nucleus, removed by the ratio, is given back
	newImage("cut_orig", "8-bit black", bw+2*margin, bh+2*margin, 1);
	selectImage("ratio");
	roiManager("select", r);
	Roi.copy;
	selectImage("cut_orig");
	Roi.paste;
	setSelectionLocation(margin, margin);
	setColor(255);
	fill();
	run("Select None");
	selectImage("cut_kept");
	run("Select None");
	resetThreshold();
	imageCalculator("Subtract create", "cut_orig", "cut_kept");
	rename("cut_piece");
	run("Minimum...", "radius=20");
	getStatistics(area, mean, min, max);
	if (max == 0) {
		close("cut_*");
		return 0;
	}
	// the thick part (dilated a bit more than eroded) is removed from the original outline, which is then opened
	run("Maximum...", "radius=24");
	imageCalculator("Subtract", "cut_orig", "cut_piece");
	selectImage("cut_orig");
	run("Minimum...", "radius=20");
	run("Maximum...", "radius=20");
	getStatistics(area, mean, min, max);
	if (max == 0) {
		close("cut_*");
		return 100;
	}
	// largest piece left replaces the ROI
	setThreshold(255, 255);
	run("Analyze Particles...", "size=0-Infinity pixel show=[Count Masks]");
	rename("cut_count2");
	getStatistics(area, mean, min, max);
	best_size = selectLargest(max);
	getSelectionBounds(cx, cy, cw, ch);
	Roi.copy;
	selectImage("ratio");
	roiManager("select", r);
	Roi.paste;
	setSelectionLocation(bx - margin + cx, by - margin + cy);
	roiManager("update");
	close("cut_*");
	return 100 * (1 - best_size / before);
}

// Completes the outline of nucleus k when it is notched. Its own slices are those where its nucleolin is at least half of the
// maximum; on their projections, the pixels around the nucleus (60 pixels at most) are added when both nucleolin and DAPI are
// at least half of the median of the nucleus, DAPI not above 3 times it, inside the first DAPI mask and outside the other nuclei.
// The outline never shrinks and is changed only if it gains at least 5 % without a lower solidity; only a thick added part
// (a disk of radius 12 pixels fits in it) is kept
function completeNucleus(k, count) {
	selectImage(dapi_mask);
	roiManager("select", k);
	List.setMeasurements;
	solidity = List.getValue("Solidity");
	getRawStatistics(before);
	if (solidity >= min_solidity) return;
	// own slices: z1 to z2 around the slice where the nucleolin mean of the nucleus is the highest
	selectImage(nucleolin_title);
	roiManager("select", k);
	z_mean = newArray(nSlices);
	z_max = 0;
	for (z = 1; z <= nSlices; z++) {
		setSlice(z);
		getRawStatistics(n, m);
		z_mean[z-1] = m;
		if (m > z_max) { z_max = m; z_peak = z; }
	}
	z1 = z_peak;
	z2 = z_peak;
	while (z1 > 1 && z_mean[z1-2] >= 0.5 * z_max) z1--;
	while (z2 < z_mean.length && z_mean[z2] >= 0.5 * z_max) z2++;
	// candidate pixels (own_0): nucleolin and DAPI levels on the max projection of these slices
	names = newArray(nucleolin_title, dapi_title);
	med = newArray(2);
	for (s = 0; s < 2; s++) {
		selectImage(names[s]);
		run("Select None");
		run("Z Project...", "start="+z1+" stop="+z2+" projection=[Max Intensity]");
		run("Median...", "radius=5");
		rename("own_"+s);
		roiManager("select", k);
		med[s] = getValue("Median");
		run("Select None");
		if (s == 0) setThreshold(0.5 * med[s], 65535);
		else setThreshold(0.5 * med[s], minOf(65535, 3 * med[s]));
		run("Convert to Mask");
	}
	imageCalculator("AND", "own_0", "own_1");
	imageCalculator("AND", "own_0", "dapi_first");
	selectImage("own_0");
	for (q = 0; q < count; q++) {
		if (q != k) {
			roiManager("select", q);
			run("Set...", "value=0");
		}
	}
	run("Select None");
	roiManager("select", k);
	run("Set...", "value=255");
	run("Enlarge...", "enlarge=60 pixel");
	run("Clear Outside");
	run("Select None");
	run("Fill Holes");
	// added part alone, opened (thick parts only), then nucleus put back and the outline smoothed
	run("Duplicate...", "title=own_add");
	roiManager("select", k);
	run("Set...", "value=0");
	run("Select None");
	run("Minimum...", "radius=12");
	run("Maximum...", "radius=12");
	roiManager("select", k);
	run("Set...", "value=255");
	run("Select None");
	run("Maximum...", "radius=8");
	run("Minimum...", "radius=8");
	run("Minimum...", "radius=10");
	run("Maximum...", "radius=10");
	roiManager("select", k);
	run("Set...", "value=255");
	getSelectionBounds(bx, by, bw, bh);
	Roi.getContainedPoints(xp, yp);
	run("Select None");
	run("Fill Holes");
	// new outline: the particle containing the nucleus, accepted if larger, not less solid, not touching the image edge
	doWand(xp[0], yp[0], 0, "8-connected");
	getRawStatistics(after);
	List.setMeasurements;
	new_solidity = List.getValue("Solidity");
	getSelectionBounds(cx, cy, cw, ch);
	ok = after >= 1.05 * before && new_solidity >= solidity && cx > 0 && cy > 0 && cx + cw < getWidth() && cy + ch < getHeight();
	if (ok) {
		roiManager("select", k);
		doWand(xp[0], yp[0], 0, "8-connected");
		Roi.copy;
		roiManager("select", k);
		Roi.paste;
		roiManager("update");
		// reselect before renaming: rename right after update stops the macro in batch runs
		roiManager("select", k);
		roiManager("rename", "nucleus_" + (k+1));
		print("  nucleus " + (k+1) + ": notched (solidity " + d2s(solidity, 3) + "), slices " + z1 + "-" + z2 + ", +" + d2s(100 * (after / before - 1), 1) + " %, solidity " + d2s(new_solidity, 3) + ", outline completed");
	}
	close("own_*");
}

// ---------------------------------------------------------------- 2. Focus

// Slices in focus for nucleus k on the filtered stack (Find focused slices): returns newArray(first, last).
// They must be consecutive; they are left open (and active) as tmp_focus
function focusedSlices(k) {
	selectImage(med3d);
	roiManager("select", k);
	run("Find focused slices", "select="+variance+" variance=0.000 select_only");
	rename("tmp_focus");
	nz = nSlices;
	// their numbers in the stack, read in the slice labels (..._<z>)
	first = 1e9;
	last = 0;
	for (z = nz; z >= 1; z--) {
		setSlice(z);
		label = getMetadata("Label");
		z_slice = parseInt(substring(label, lastIndexOf(label, "_") + 1));
		first = minOf(first, z_slice);
		last = maxOf(last, z_slice);
	}
	if (last - first + 1 != nz) exit("Find focused slices: slices not consecutive in " + img_root + ", nucleus " + (k+1));
	return newArray(first, last);
}

// ---------------------------------------------------------------- 3. Nucleoli

// Nucleoli of nucleus k (nz slices in focus, in tmp_focus). Threshold on the max projection of the slices in focus (median 2):
// the largest particle (stricter search when it is too large), and the other particles large and bright enough; outlines
// filled. Adds nucleolus_<k>_<j> (largest first) and nucleolus_hole_<k>_<j> to the ROI Manager.
// Leaves tmp_max, tmp_seg, tmp_gray... open (closed with tmp_*).
// Returns the ROI indices of the nucleoli then of their holes (-1: no hole): length 2 x number of nucleoli
function findNucleoli(k, nz) {
	// tmp_max: max projection of the slices in focus; tmp_gray: its median 2 inside the nucleus; tmp_seg: thresholded
	run("Select None");
	if (nz > 1) {
		run("Z Project...", "projection=[Max Intensity]");
		rename("tmp_max");
	} else {
		run("Duplicate...", "title=tmp_max");
	}
	run("Duplicate...", "title=tmp_seg");
	roiManager("select", k);
	run("Median...", "radius=2");
	run("Clear Outside");
	run("Select None");
	run("Duplicate...", "title=tmp_gray");
	selectImage("tmp_seg");
	roiManager("select", k);
	setAutoThreshold(nucleol_threshold + " dark");
	run("Convert to Mask");
	run("Select None");
	getStatistics(area, mean, min, max);
	if (max != 255) return newArray(0);

	// Largest particle (the first one when several have the same area)
	roiManager("select", k);
	setThreshold(255, 255);
	all_areas = particleAreas();
	close();
	max_area = 0;
	for (r = 0; r < all_areas.length; r++) max_area = maxOf(max_area, all_areas[r]);
	if (max_nucleol > 0) {
		// Too large: the threshold separated the nucleus from its dark rim, not the nucleolus from the nucleoplasm
		selectImage("tmp_seg");
		roiManager("select", k);
		getStatistics(nucleus_area);
		if (max_area > max_nucleol * nucleus_area) {
			fraction = max_area / nucleus_area;
			max_area = strictNucleolus(k, max_area, nucleus_area);
			print("  nucleus " + (k+1) + ": threshold too permissive (" + d2s(100 * fraction, 0) + " % of the nucleus), stricter search: " + d2s(100 * max_area / nucleus_area, 1) + " %");
		}
	}
	if (max_area == 0) return newArray(0);

	// Other nucleoli: particles of at least second_fraction of the largest one and at least min_second_area (tmp_count)...
	min_keep = max_area - 0.0001;
	if (second_fraction > 0) min_keep = minOf(min_keep, maxOf(second_fraction * max_area, min_second_area));
	selectImage("tmp_seg");
	roiManager("select", k);
	setThreshold(255, 255);
	run("Analyze Particles...", "size="+min_keep+"-Infinity show=[Count Masks] clear");
	rename("tmp_count");
	// ...and bright: mean at least min_second_ratio x the nucleus mean (filtered max projection); the others are erased
	selectImage("tmp_gray");
	roiManager("select", k);
	getRawStatistics(n, nuc_mean);
	selectImage("tmp_count");
	run("Select None");
	getStatistics(area, mean, min, n_labels);
	for (c = 1; c <= n_labels; c++) {
		selectImage("tmp_count");
		run("Select None");
		setThreshold(c, c);
		run("Create Selection");
		resetThreshold();
		if (getValue("Area") < max_area - 0.0001) {
			selectImage("tmp_gray");
			run("Restore Selection");
			getRawStatistics(n, particle_mean);
			if (particle_mean < min_second_ratio * nuc_mean) {
				selectImage("tmp_count");
				run("Restore Selection");
				run("Set...", "value=0");
			}
		}
	}
	selectImage("tmp_count");
	run("Select None");
	setThreshold(1, 65535);
	run("Convert to Mask");
	rename("tmp_nucleolus");
	// Filled outlines (tmp_filled): the hole of a ring-shaped nucleolus belongs to it (the hole, tmp_holes, is also
	// measured apart), a particle lying in the hole of another one too
	run("Select None");
	run("Duplicate...", "title=tmp_filled");
	run("Fill Holes");
	imageCalculator("Subtract create", "tmp_filled", "tmp_nucleolus");
	rename("tmp_holes");
	selectImage("tmp_filled");
	run("Select None");
	setThreshold(255, 255);
	areas = particleAreas();
	rename("tmp_labels");
	nb = areas.length;
	order = Array.reverse(Array.rankPositions(areas));

	// ROIs, largest first: the nucleolus, and its hole if any
	nucleoli = newArray(nb);
	holes = newArray(nb);
	for (j = 0; j < nb; j++) {
		selectImage("tmp_labels");
		run("Select None");
		setThreshold(order[j] + 1, order[j] + 1);
		run("Create Selection");
		resetThreshold();
		nucleoli[j] = addRoi("nucleolus_" + (k+1) + "_" + (j+1));
		holes[j] = -1;
		selectImage("tmp_holes");
		roiManager("select", nucleoli[j]);
		getRawStatistics(n, m, h_min, h_max);
		if (h_max == 255) {
			run("Select None");
			run("Duplicate...", "title=tmp_onehole");
			roiManager("select", nucleoli[j]);
			run("Clear Outside");
			run("Select None");
			setThreshold(255, 255);
			run("Create Selection");
			holes[j] = addRoi("nucleolus_hole_" + (k+1) + "_" + (j+1));
			close("tmp_onehole");
		}
	}
	return Array.concat(nucleoli, holes);
}

// Nucleolus of nucleus k when the threshold kept most of the nucleus: in the thresholded area (dark rim left out), the levels
// between the median and the 98th percentile are tried; among the compact particles of plausible size (3 % of the nucleus to
// max_nucleol), keeps the one with the highest circularity x contrast with its surroundings (8 pixels around).
// Writes it in tmp_seg and returns its area (0: no particle contrasted enough)
function strictNucleolus(k, largest, nucleus_area) {
	// strict_core: the largest particle, filled; strict_gray: tmp_gray inside it (both cropped to the nucleus)
	selectImage("tmp_seg");
	roiManager("select", k);
	getSelectionBounds(bx, by, bw, bh);
	setThreshold(255, 255);
	run("Analyze Particles...", "size="+(largest-0.0001)+"-Infinity show=[Count Masks] clear");
	rename("strict_count");
	setThreshold(1, 65535);
	run("Convert to Mask");
	run("Fill Holes");
	rename("strict_full");
	makeRectangle(bx, by, bw, bh);
	run("Duplicate...", "title=strict_core");
	selectImage("tmp_gray");
	makeRectangle(bx, by, bw, bh);
	run("Duplicate...", "title=strict_gray");
	selectImage("strict_core");
	run("Select None");
	setThreshold(255, 255);
	run("Create Selection");
	resetThreshold();
	selectImage("strict_gray");
	run("Restore Selection");
	run("Clear Outside");
	// 25 levels: percentiles 50 to 98
	levels = newArray(25);
	for (v = 0; v < 25; v++) levels[v] = percentile(0.5 + 0.02 * v);
	run("Select None");
	getStatistics(whole);
	pixel_area = whole / (getWidth() * getHeight());
	smallest = floor(0.03 * nucleus_area / pixel_area);
	biggest = floor(max_nucleol * nucleus_area / pixel_area);
	best = 0;
	best_contrast = 0;
	for (v = 0; v < 25; v++) {
		// particles above this level, filled and opened (radius 8), of plausible size, circularity >= 0.5
		selectImage("strict_gray");
		run("Select None");
		run("Duplicate...", "title=level_raw");
		setThreshold(levels[v], 65535);
		run("Convert to Mask");
		run("Duplicate...", "title=level_filled");
		run("Fill Holes");
		run("Minimum...", "radius=8");
		run("Maximum...", "radius=8");
		setThreshold(255, 255);
		run("Analyze Particles...", "size="+smallest+"-"+biggest+" pixel circularity=0.50-1.00 show=[Count Masks] clear");
		rename("level_count");
		getStatistics(area, mean, min, n);
		for (c = 1; c <= n; c++) {
			selectImage("level_count");
			setThreshold(c, c);
			run("Create Selection");
			resetThreshold();
			circ = getValue("Circ.");
			// contrast = particle mean / mean of the 8-pixel ring around it (inside strict_core) - 1
			selectImage("strict_gray");
			run("Restore Selection");
			getRawStatistics(n1, m1);
			run("Enlarge...", "enlarge=8 pixel");
			getRawStatistics(n2, m2);
			selectImage("strict_core");
			run("Restore Selection");
			getRawStatistics(n3, m3);
			run("Select None");
			around = n3 * m3 / 255 - n1;
			if (around > 0) {
				contrast = m1 / ((n2 * m2 - n1 * m1) / around) - 1;
				if (contrast * circ > best) {
					best = contrast * circ;
					best_contrast = contrast;
					close("best_mask");
					selectImage("level_count");
					run("Select None");
					run("Duplicate...", "title=best_mask");
					setThreshold(c, c);
					run("Convert to Mask");
					// the hole of a ring-shaped nucleolus is given back
					imageCalculator("AND", "best_mask", "level_raw");
				}
			}
		}
		close("level_*");
	}
	print("  nucleus " + (k+1) + ": best contrast " + d2s(best_contrast, 2) + ", circularity " + d2s(best / maxOf(best_contrast, 1e-9), 2));
	// tmp_seg emptied, then the best particle written in it
	result = 0;
	selectImage("tmp_seg");
	resetThreshold();
	run("Select None");
	run("Set...", "value=0");
	if (best > 0 && best_contrast >= min_contrast) {
		selectImage("best_mask");
		setThreshold(255, 255);
		run("Create Selection");
		Roi.copy;
		getSelectionBounds(sx, sy, sw, sh);
		selectImage("tmp_seg");
		Roi.paste;
		setSelectionLocation(bx + sx, by + sy);
		run("Set...", "value=255");
		roiManager("select", k);
		setThreshold(255, 255);
		all_areas = particleAreas();
		close();
		for (r = 0; r < all_areas.length; r++) result = maxOf(result, all_areas[r]);
	}
	close("strict_*");
	close("best_mask");
	return result;
}

// ---------------------------------------------------------------- 4. Measures and plots

// Slice of the nucleolus (ROI index roi): among the slices in focus, the one where the nucleolus is the brightest
// on the filtered stack (used to find it); it can differ from the sharpest slice of the nucleus
function nucleolusSlice(roi, z_first, z_last) {
	selectImage(med3d);
	best_slice = z_first;
	best_mean = -1;
	for (z = z_first; z <= z_last; z++) {
		// setSlice again after the ROI: selecting a ROI can move to its own slice
		setSlice(z);
		roiManager("select", roi);
		setSlice(z);
		getRawStatistics(n, m);
		if (m > best_mean) {
			best_mean = m;
			best_slice = z;
		}
	}
	run("Select None");
	return best_slice;
}

// Plot profile of the nucleolus (ROI index roi) from its leftmost to its rightmost pixel (middle of these columns), on the raw
// nucleolin channel, slice z; adds the line as profile_<tag> to the ROI Manager and saves the plot (with the slice number) at path.
// Returns false when the nucleolus is one pixel wide (no profile)
function plotProfile(roi, z, tag, path) {
	selectImage("tmp_avg");
	roiManager("select", roi);
	Roi.getContainedPoints(xp, yp);
	xl = xp[0]; xr = xp[0];
	for (p = 1; p < xp.length; p++) {
		xl = minOf(xl, xp[p]);
		xr = maxOf(xr, xp[p]);
	}
	// several pixels in the same column: the middle of the column
	yl_min = getHeight(); yl_max = -1; yr_min = getHeight(); yr_max = -1;
	for (p = 0; p < xp.length; p++) {
		if (xp[p] == xl) { yl_min = minOf(yl_min, yp[p]); yl_max = maxOf(yl_max, yp[p]); }
		if (xp[p] == xr) { yr_min = minOf(yr_min, yp[p]); yr_max = maxOf(yr_max, yp[p]); }
	}
	yl = floor((yl_min + yl_max) / 2);
	yr = floor((yr_min + yr_max) / 2);
	if (xr <= xl) return false;
	run("Line Width...", "line=1");
	makeLine(xl, yl, xr, yr);
	line_roi = addRoi("profile_" + tag);
	// raw nucleolin channel (no filter, no projection)
	selectImage(nucleolin_title);
	setSlice(z);
	roiManager("select", line_roi);
	setSlice(z);
	values = getProfile();
	step = sqrt((xr - xl) * (xr - xl) + (yr - yl) * (yr - yl)) / (values.length - 1);
	getVoxelSize(pixel_width, pixel_height, pixel_depth, unit);
	distances = newArray(values.length);
	for (p = 0; p < values.length; p++) distances[p] = p * step * pixel_width;
	Plot.create("profile", "Distance (" + unit + ")", "Nucleolin raw", distances, values);
	Plot.addText("slice " + z, 0.02, 0.08);
	Plot.show();
	saveAs("PNG", path);
	close();
	return true;
}

// Radial profile of the nucleolus (ROI index roi, filled outline) on the raw nucleolin channel, slice z:
// mean intensity in rings of ring_width pixels around its centroid, plot saved as <path>.png.
// Returns the dip 1 - center / max: about 0 when the nucleolus is brightest at its center (full), large when its
// center is darker than a ring (donut); center = pixels closer than center_fraction x equivalent radius, max = brightest
// ring of at least 5 pixels. NaN for a nucleolus of less than 5 pixels
function radialProfile(roi, z, path) {
	selectImage(nucleolin_title);
	setSlice(z);
	roiManager("select", roi);
	setSlice(z);
	Roi.getContainedPoints(xp, yp);
	np = xp.length;
	if (np < 5) return NaN;
	// centroid, distance and value of each pixel
	cx = 0; cy = 0;
	for (p = 0; p < np; p++) { cx += xp[p]; cy += yp[p]; }
	cx = cx / np; cy = cy / np;
	dist = newArray(np);
	val = newArray(np);
	rmax = 0;
	for (p = 0; p < np; p++) {
		dist[p] = sqrt((xp[p] - cx) * (xp[p] - cx) + (yp[p] - cy) * (yp[p] - cy));
		val[p] = getPixel(xp[p], yp[p]);
		rmax = maxOf(rmax, dist[p]);
	}
	// sums per ring, and the center
	nring = floor(rmax / ring_width) + 1;
	sums = newArray(nring);
	counts = newArray(nring);
	r_center = maxOf(2, center_fraction * sqrt(np / PI));
	c_sum = 0; c_n = 0;
	for (p = 0; p < np; p++) {
		b = floor(dist[p] / ring_width);
		sums[b] += val[p];
		counts[b]++;
		if (dist[p] <= r_center) { c_sum += val[p]; c_n++; }
	}
	// mean per ring (plotted at the middle of the ring), brightest ring of at least 5 pixels
	getVoxelSize(pixel_width, pixel_height, pixel_depth, unit);
	xs = newArray(0); ys = newArray(0);
	vmax = 0;
	for (b = 0; b < nring; b++) {
		if (counts[b] == 0) continue;
		m = sums[b] / counts[b];
		d = (b + 0.5) * ring_width * pixel_width;
		xs = Array.concat(xs, d);
		ys = Array.concat(ys, m);
		if (counts[b] >= 5) vmax = maxOf(vmax, m);
	}
	run("Select None");
	if (c_n == 0 || vmax <= 0) return NaN;
	dip = maxOf(0, 1 - (c_sum / c_n) / vmax);
	Plot.create("radial", "Distance to center (" + unit + ")", "Nucleolin raw mean", xs, ys);
	Plot.addText("dip " + d2s(dip, 2) + ", slice " + z, 0.02, 0.08);
	Plot.show();
	saveAs("PNG", path + ".png");
	close();
	return dip;
}
