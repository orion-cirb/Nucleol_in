/*
 * Description:
 * 		Nucleolin in the nucleus and in the nucleolus of motoneurons (3D confocal stacks).
 * 		- Nuclei: DAPI channel (max projection) and nucleolin channel (sum projection)
 * 		- Focus: for each nucleus, the slices in focus (Find focused slices)
 * 		- Nucleolus: largest nucleolin particle of the nucleus, on the max projection of these slices
 * 		- Measures on the average projection of these slices: nucleoplasm and nucleolus
 *
 * Developed for: Shannon, Prochiantz's team
 * Author: Thomas Caille @ ORION-CIRB
 * Date: May 2026, revised November 2026
 * Repository: https://github.com/orion-cirb/Orion_Macros.git
 * Dependencies: Find focused slices (update site)
*/

    /* VARIABLES TO CHECK */
////////////////////////////////
extension = ".czi";
// Advanced settings (not in the dialog)
bright_factor = 1.5; // Remove bright DAPI (x Otsu of the DAPI mask, 0 = off)
local_ratio = 1.5; // Keep the palest part of a cluster: bright / pale DAPI above (0 = off)
cut_ratio = 0.45; // Cut attached nuclei: nucleolin/DAPI ratio (x 75th percentile of the nucleus, 0 = off)
nucleolin_coverage = 0.3; // Min nucleolin-positive fraction of the nucleus
split_depth = 8; // Watershed split depth (pixels, larger = fewer splits)
min_mean_ratio = 3.1; // Min nucleolin mean (nucleus / whole image, 0 = no filter)
min_median_ratio = 2.4; // Min nucleolin median (nucleus / whole image mean, 0 = no filter)
min_sd_ratio = 1.0; // Min nucleolin SD (nucleus / whole image, 0 = no filter)
min_nd_ratio = 2.5; // Min nucleolin / DAPI of the nucleus (0 = no filter)
min_solidity = 0.98; // Notched nucleus (solidity below): outline completed on its own slices (0 = off)
variance = 10; // Focus: keep slices with a variance above (% of the max)
max_nucleol = 0.28; // Stricter nucleolus search when it covers more than (fraction of the nucleus, 0 = off)
min_contrast = 0.15; // Stricter nucleolus search: min contrast with the surroundings
donut_dip = 0.4; // Radial profile: nucleolus called "donut" when its center is darker than its brightest ring by more than (1 - center / max)
ring_width = 2; // Radial profile: width of the rings (pixels)
second_fraction = 0.05; // Other nucleoli in the same nucleus: min area (fraction of the largest nucleolus, 0 = only the largest)
min_second_area = 1; // Other nucleoli: min area (um2)
min_second_ratio = 2.0; // Other nucleoli: min mean (x the nucleus mean, filtered max projection)
center_fraction = 0.2; // Radial profile: center = pixels closer than this fraction of the equivalent radius (at least 2 pixels)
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

// Create a file named "results.csv" and write headers in it
fileResults = File.open(resultDir + "results.csv");
print(fileResults, "Image name,Nucleus ID,Nucleolus ID,Nb nucleoli,Area,Mean Intensity,Raw int,int norm,circularity,Aspect Ratio,"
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

	// Parameters, asked once with the first image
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
		Dialog.addNumber("Nucleus min area (pixels, on the projection)", 11000);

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

	if (nucleolin_channel > channels || nucleus_channel > channels) {
		print("  skipped: " + channels + " channels, channel " + maxOf(nucleolin_channel, nucleus_channel) + " asked");
		close("*");
		continue;
	}

	// Nucleolin mask: sum projection, median, threshold
	selectImage(img);
	run("Duplicate...", "title=nucleolin duplicate channels="+nucleolin_channel);
	nucleolin_title = getTitle();
	run("Z Project...", "projection=[Sum Slices]");
	rename("nucleolin_mask");
	nucleolin_mask = getTitle();
	// Sum projection kept unfiltered: mean and SD of each nucleus are compared with those of the whole image
	run("Duplicate...", "title=nucleolin_sum");
	nucleolin_sum = getTitle();
	getStatistics(area, image_mean, min, max, image_sd);
	selectImage(nucleolin_mask);
	run("Median...", "radius=5");
	setAutoThreshold(nucleolin_threshold + " dark");
	run("Convert to Mask");

	// DAPI mask: max projection, median, threshold
	selectImage(img);
	run("Duplicate...", "title=dapi duplicate channels="+nucleus_channel);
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

	// Whole DAPI outline, touching nuclei split; a nucleus is kept when enough of it is nucleolin-positive
	// and its nucleolin is brighter (mean, and median: in the whole nucleus, not only in bright spots) and more contrasted (SD) than the whole image
	selectImage(dapi_mask);
	run("Fill Holes");
	run("Minimum...", "radius=5");
	run("Maximum...", "radius=5");
	run("Duplicate...", "title=dapi_first");
	selectImage(dapi_mask);
	edm_sigma = 2;
	getStatistics(area, mean, min, max);
	dapi_level = 0;
	if (min_nd_ratio > 0 && max == 255) {
		// Reference DAPI level: Otsu inside the DAPI mask
		setThreshold(255, 255);
		run("Create Selection");
		selectImage("dapi_med");
		run("Restore Selection");
		setAutoThreshold("Otsu dark");
		getThreshold(dapi_level, upper);
		resetThreshold();
		run("Select None");
		selectImage(dapi_mask);
		run("Select None");
		resetThreshold();
	}
	if (bright_factor > 0 && max == 255) {
		// The nuclei of interest are pale in DAPI: large bright areas are removed (small bright spots of pale nuclei are kept)
		edm_sigma = 4;
		setThreshold(255, 255);
		run("Create Selection");
		selectImage("dapi_med");
		run("Restore Selection");
		setAutoThreshold("Otsu dark");
		getThreshold(lower, upper);
		resetThreshold();
		run("Select None");
		run("Duplicate...", "title=dapi_bright");
		setThreshold(minOf(65535, lower * bright_factor), 65535);
		run("Convert to Mask");
		run("Minimum...", "radius=20");
		run("Maximum...", "radius=24");
		selectImage(dapi_mask);
		run("Select None");
		resetThreshold();
		imageCalculator("Subtract", dapi_mask, "dapi_bright");
		selectImage(dapi_mask);
		run("Fill Holes");
		run("Minimum...", "radius=32");
		run("Maximum...", "radius=32");
	}
	selectImage(dapi_mask);
	getStatistics(area, mean, min, max);
	if (local_ratio > 0 && max == 255) {
		edm_sigma = 4;
		keepPalest();
	}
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
		nd_ratio = NaN;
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
	for (k = 0; k < count; k++) {
		roiManager("select", k);
		roiManager("rename", "nucleus_" + (k+1));
	}

	// Notched nuclei: the part hidden under a bright nucleus lying at another depth is given back
	if (min_solidity > 0) {
		for (k = 0; k < count; k++) completeNucleus(k, count);
	}

	// Nucleolin stack filtered once for all nuclei
	selectImage(nucleolin_title);
	run("Select None");
	run("Duplicate...", "title=nucleolin_med3d duplicate");
	med3d = getTitle();
	run("Median 3D...", "x=2 y=2 z=2");

	for (k = 0; k < count; k++) {
		// Slices in focus for this nucleus (the sharpest slice comes first)
		selectImage(med3d);
		roiManager("select", k);
		run("Find focused slices", "select="+variance+" variance=0.000 select_only");
		rename("tmp_focus");
		nz = nSlices;
		// Their numbers in the stack (they are consecutive)
		z_first = 1e9;
		z_last = 0;
		for (z = nz; z >= 1; z--) {
			setSlice(z);
			label = getMetadata("Label");
			z_sharp = parseInt(substring(label, lastIndexOf(label, "_") + 1));
			z_first = minOf(z_first, z_sharp);
			z_last = maxOf(z_last, z_sharp);
		}
		if (z_last - z_first + 1 != nz) exit("Find focused slices: slices not consecutive in " + img_root + ", nucleus " + (k+1));

		// Max projection of these slices: nucleolus segmentation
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

		// Nucleoli: the largest particle (the first one when several have the same area), and the other bright particles
		nb_nucleoli = 0;
		if (max == 255) {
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
			if (max_area > 0) {
				// Other nucleoli: particles of at least second_fraction of the largest one and at least min_second_area
				min_keep = max_area - 0.0001;
				if (second_fraction > 0) min_keep = minOf(min_keep, maxOf(second_fraction * max_area, min_second_area));
				selectImage("tmp_seg");
				roiManager("select", k);
				setThreshold(255, 255);
				run("Analyze Particles...", "size="+min_keep+"-Infinity show=[Count Masks] clear");
				rename("tmp_count");
				// the other particles must be bright: mean at least min_second_ratio x the nucleus mean (filtered max projection)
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
				// Filled outlines: the hole of a ring-shaped nucleolus belongs to it (the hole is also measured apart),
				// a particle lying in the hole of another one too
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
				nb_nucleoli = areas.length;
				// largest first
				order = Array.reverse(Array.rankPositions(areas));
			}
		}

		nucleoli = newArray(nb_nucleoli);
		holes = newArray(nb_nucleoli);
		for (j = 0; j < nb_nucleoli; j++) {
			selectImage("tmp_labels");
			run("Select None");
			setThreshold(order[j] + 1, order[j] + 1);
			run("Create Selection");
			resetThreshold();
			roiManager("add");
			nucleoli[j] = roiManager("count") - 1;
			roiManager("select", nucleoli[j]);
			roiManager("rename", "nucleolus_" + (k+1) + "_" + (j+1));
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
				roiManager("add");
				holes[j] = roiManager("count") - 1;
				roiManager("select", holes[j]);
				roiManager("rename", "nucleolus_hole_" + (k+1) + "_" + (j+1));
				close("tmp_onehole");
			}
		}
		if (nb_nucleoli > 1) print("  nucleus " + (k+1) + ": " + nb_nucleoli + " nucleoli");

		// Nucleoplasm = nucleus minus the (filled) nucleoli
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

		// Raw nucleolin (no filter), average projection of the slices in focus: all intensities but the nucleolus-slice columns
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
		selectImage(nucleolin_sum);
		roiManager("select", k);
		getStatistics(area, mean, min, max, std);
		ratio_cols = "," + (mean / image_mean) + "," + (std / image_sd) + "," + (getValue("Median") / image_mean);

		if (nb_nucleoli == 0) {
			print(fileResults, img_root + "," + (k+1) + ",0,0" + nucleoplasm_cols + ",NaN,NaN,NaN,NaN,NaN," + nz + ",NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN" + ratio_cols + ",NaN,none");
			print("  nucleus " + (k+1) + ": no nucleolus found");
		}

		// One row per nucleolus (the nucleus and nucleoplasm columns are repeated)
		for (j = 0; j < nb_nucleoli; j++) {
			nucleolus = nucleoli[j];
			hole = holes[j];
			tag = "" + (k+1) + "_" + (j+1);
			selectImage("tmp_avg");
			roiManager("select", nucleolus);
			List.setMeasurements;
			n_area = List.getValue("Area");
			line = img_root + "," + (k+1) + "," + (j+1) + "," + nb_nucleoli + nucleoplasm_cols;
			line = line + "," + List.getValue("Circ.") + "," + List.getValue("AR") + "," + List.getValue("Mean") + "," + List.getValue("RawIntDen") + "," + List.getValue("IntDen") + "," + nz;
			line = line + "," + n_area + "," + List.getValue("Perim.") + "," + List.getValue("Feret") + "," + (2 * sqrt(n_area / PI));
			line = line + "," + nucleoplasm_mean;
			if (hole >= 0) {
				roiManager("select", hole);
				line = line + "," + getValue("Mean") + "," + getValue("Area");
			} else {
				line = line + ",NaN,0";
			}
			// Slice of the nucleolus: among the slices in focus, the one where the nucleolus is the brightest
			// (filtered stack, used to find it); it can differ from the sharpest slice of the nucleus
			selectImage(med3d);
			profile_slice = z_first;
			profile_max = -1;
			for (z = z_first; z <= z_last; z++) {
				setSlice(z);
				roiManager("select", nucleolus);
				setSlice(z);
				getRawStatistics(n, m);
				if (m > profile_max) {
					profile_max = m;
					profile_slice = z;
				}
			}
			run("Select None");
			selectImage(nucleolin_title);
			setSlice(profile_slice);
			roiManager("select", nucleolus);
			setSlice(profile_slice);
			List.setMeasurements;
			line = line + "," + List.getValue("Mean") + "," + List.getValue("RawIntDen") + "," + List.getValue("IntDen");
			radial_dip = radialProfile(nucleolus, profile_slice, resultDir + img_root + "_nucleolus_" + tag + "_radial");
			if (isNaN(radial_dip)) radial_shape = "NaN";
			else if (radial_dip > donut_dip) radial_shape = "donut";
			else radial_shape = "full";
			line = line + ratio_cols + "," + radial_dip + "," + radial_shape;
			print(fileResults, line);

			// Plot profile of the nucleolus, from its leftmost to its rightmost pixel (raw nucleolin, slice of the nucleolus)
			selectImage("tmp_avg");
			roiManager("select", nucleolus);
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
			if (xr > xl) {
				run("Line Width...", "line=1");
				makeLine(xl, yl, xr, yr);
				roiManager("add");
				roiManager("select", roiManager("count") - 1);
				roiManager("rename", "profile_" + tag);
				// Raw nucleolin channel (no filter, no projection)
				selectImage(nucleolin_title);
				setSlice(profile_slice);
				roiManager("select", roiManager("count") - 1);
				setSlice(profile_slice);
				values = getProfile();
				step = sqrt((xr - xl) * (xr - xl) + (yr - yl) * (yr - yl)) / (values.length - 1);
				getVoxelSize(pixel_width, pixel_height, pixel_depth, unit);
				csv = "Distance (um),Nucleolin raw (slice " + profile_slice + ")\n";
				for (p = 0; p < values.length; p++) csv = csv + d2s(p * step * pixel_width, 4) + "," + d2s(values[p], 3) + "\n";
				File.saveString(csv, resultDir + img_root + "_nucleolus_" + tag + "_profile.csv");
				run("Plot Profile");
				saveAs("Tiff", resultDir + img_root + "_nucleolus_" + tag + "_profile.tif");
				saveAs("PNG", resultDir + img_root + "_nucleolus_" + tag + "_profile.png");
				close();
			} else {
				print("  nucleus " + (k+1) + ", nucleolus " + (j+1) + ": one pixel wide, no profile");
			}
		}
		close("tmp_*");
	}

	roiManager("deselect");
	roiManager("save", resultDir+"_"+img_root+"_ROI.zip");
	clearRois();
	close("*");
}
File.close(fileResults);
setBatchMode(false);
print("Done: " + resultDir);

// Empty the ROI Manager (roiManager("reset") can detach it from Analyze Particles in batch runs)
function clearRois() {
	if (roiManager("count") > 0) {
		roiManager("deselect");
		roiManager("delete");
	}
}

// Radial profile of the nucleolus (ROI index roi, filled outline) on the raw nucleolin channel, slice z:
// mean intensity in rings of ring_width pixels around its centroid, saved as <path>.csv and <path>.png.
// Returns the dip 1 - center / max: about 0 when the nucleolus is brightest at its center (full), large when its
// center is darker than a ring (donut); center = pixels closer than center_fraction x equivalent radius, max = brightest
// ring of at least 5 pixels
function radialProfile(roi, z, path) {
	selectImage(nucleolin_title);
	setSlice(z);
	roiManager("select", roi);
	setSlice(z);
	Roi.getContainedPoints(xp, yp);
	np = xp.length;
	if (np < 5) return NaN;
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
	getVoxelSize(pixel_width, pixel_height, pixel_depth, unit);
	csv = "Distance to center (um),Nucleolin raw mean (slice " + z + "),Pixels\n";
	xs = newArray(0); ys = newArray(0);
	vmax = 0;
	for (b = 0; b < nring; b++) {
		if (counts[b] == 0) continue;
		m = sums[b] / counts[b];
		d = (b + 0.5) * ring_width * pixel_width;
		csv = csv + d2s(d, 4) + "," + d2s(m, 3) + "," + counts[b] + "\n";
		xs = Array.concat(xs, d);
		ys = Array.concat(ys, m);
		if (counts[b] >= 5) vmax = maxOf(vmax, m);
	}
	File.saveString(csv, path + ".csv");
	run("Select None");
	if (c_n == 0 || vmax <= 0) return NaN;
	dip = maxOf(0, 1 - (c_sum / c_n) / vmax);
	Plot.create("radial", "Distance to center (" + unit + ")", "Nucleolin raw mean", xs, ys);
	Plot.addText("dip " + d2s(dip, 2), 0.02, 0.08);
	Plot.show();
	saveAs("PNG", path + ".png");
	close();
	return dip;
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

// In each cluster of the DAPI mask, removes the nuclei brighter than the others and keeps the large pale part:
// bright and pale pixels are separated by Otsu inside the cluster (twice at most)
function keepPalest() {
	margin = 40;
	selectImage(dapi_mask);
	setThreshold(255, 255);
	run("Analyze Particles...", "size=8000-Infinity pixel show=[Count Masks]");
	rename("loc_count");
	getStatistics(area, mean, min, n);
	newImage("loc_out", "8-bit black", width, height, 1);
	for (c = 1; c <= n; c++) {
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
			if (ok) {
				selectImage("tmpl_b");
				run("Minimum...", "radius=20");
				getStatistics(area, mean, min, max);
				ok = max == 255;
			}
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

// Nucleolus of nucleus k when the threshold kept most of the nucleus: in the thresholded area (dark rim left out), the levels
// between the median and the 98th percentile are tried; among the compact particles of plausible size (3 % of the nucleus to
// max_nucleol), keeps the one with the highest circularity x contrast with its surroundings (8 pixels around).
// Writes it in tmp_seg and returns its area (0: no particle contrasted enough)
function strictNucleolus(k, largest, nucleus_area) {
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

// Completes the outline of nucleus k when it is notched. Its own slices are those where its nucleolin is at least half of the
// maximum; on their projections, the pixels around the nucleus (60 pixels at most) are added when both nucleolin and DAPI are
// at least half of the median of the nucleus, DAPI not above 3 times it, inside the first DAPI mask and outside the other nuclei.
// The outline never shrinks and is changed only if it gains at least 5 % without a lower solidity; only a thick added part (a disk of radius 12 pixels fits in it) is kept
function completeNucleus(k, count) {
	selectImage(dapi_mask);
	roiManager("select", k);
	List.setMeasurements;
	solidity = List.getValue("Solidity");
	getRawStatistics(before);
	if (solidity >= min_solidity) return;
	selectImage("nucleolin");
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
	names = newArray("nucleolin", "dapi");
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
	// added part alone, opened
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
		roiManager("select", k);
		roiManager("rename", "nucleus_" + (k+1));
	}
	if (ok) print("  nucleus " + (k+1) + ": notched (solidity " + d2s(solidity, 3) + "), slices " + z1 + "-" + z2 + ", +" + d2s(100 * (after / before - 1), 1) + " %, solidity " + d2s(new_solidity, 3) + ", outline completed");
	close("own_*");
}
