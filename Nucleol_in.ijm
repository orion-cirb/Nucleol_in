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
/////////////////////////////

WATERSHED = "Watershed on DAPI (whole nucleus)";
JUNE = "DAPI x nucleolin masks (June 2026)";

setBatchMode(true);

// Make sure nothing is open
close("*");
run("Clear Results");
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
print(fileResults, "Image name,Nucleus ID,Area,Mean Intensity,Raw int,int norm,circularity,Aspect Ratio,"
	+ "Nucleol Mean Intensity,Nucleol Raw int,Nucleol int norm,nb slices,"
	+ "Nucleol Area,Nucleol Perimeter,Nucleol Feret,Nucleol Equivalent Diameter,"
	+ "Nucleoplasm Mean (outside nucleol outline),Nucleol Hole Mean,Nucleol Hole Area,"
	+ "Nucleol Mean Intensity (sharpest slice),Nucleol Raw int (sharpest slice),Nucleol int norm (sharpest slice)");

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
		Dialog.addMessage("     Channels    ", 22, "red");
		Dialog.addChoice("Nucleolin Channel:", chan, "1");
		Dialog.addChoice("DAPI Channel:", chan, "" + channels);

		Dialog.addMessage("________________________", 22 ,"black");
		Dialog.addMessage("     Threshold Method    ", 22 , "red");
		Dialog.addChoice("Nucleolin Threshold:", items, "Triangle");
		Dialog.addChoice("DAPI Threshold:", items, "Triangle");

		Dialog.addMessage("________________________", 22 ,"black");
		Dialog.addMessage("     Nucleus Segmentation     ", 22 , "red");
		Dialog.addChoice("Method:", newArray(WATERSHED, JUNE), WATERSHED);
		Dialog.addNumber("Nucleus min area (pixels, on the projection)", 10000);
		Dialog.addNumber("Watershed: min nucleolin-positive fraction of the nucleus", 0.3);
		Dialog.addNumber("Watershed: split depth (pixels, larger = fewer splits)", 8);

		Dialog.addMessage("________________________", 22 ,"black");
		Dialog.addMessage("     Find Focused Slices     ", 22 , "red");
		Dialog.addNumber("Keep slices with a variance above (% of the max)", 10);

		Dialog.addMessage("________________________", 22 ,"black");
		Dialog.addMessage("     Nucleol Threshold     ", 22 , "red");
		Dialog.addChoice("Nucleol Threshold:", items, "Moments");

		Dialog.show();
		nucleolin_channel = parseInt(Dialog.getChoice());
		nucleus_channel = parseInt(Dialog.getChoice());
		nucleolin_threshold = Dialog.getChoice();
		nucleus_threshold = Dialog.getChoice();
		segmentation = Dialog.getChoice();
		Nucleus_min_size = Dialog.getNumber();
		nucleolin_coverage = Dialog.getNumber();
		split_depth = Dialog.getNumber();
		variance = Dialog.getNumber();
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
	run("Median...", "radius=5");
	setAutoThreshold(nucleolin_threshold + " dark");
	run("Convert to Mask");

	// DAPI mask: max projection, median, threshold
	selectImage(img);
	run("Duplicate...", "title=dapi duplicate channels="+nucleus_channel);
	run("Z Project...", "projection=[Max Intensity]");
	rename("dapi_mask");
	dapi_mask = getTitle();
	run("Median...", "radius=10");
	setAutoThreshold(nucleus_threshold + " dark");
	run("Convert to Mask");

	if (segmentation == WATERSHED) {
		// Whole DAPI outline, touching nuclei split; a nucleus is kept when enough of it is nucleolin-positive
		selectImage(dapi_mask);
		run("Fill Holes");
		run("Minimum...", "radius=5");
		run("Maximum...", "radius=5");
		run("Duplicate...", "title=dapi_edm");
		run("Distance Map");
		run("32-bit");
		run("Gaussian Blur...", "sigma=2");
		run("Find Maxima...", "prominence="+split_depth+" output=[Segmented Particles]");
		rename("dapi_split_lines");
		imageCalculator("AND create", dapi_mask, "dapi_split_lines");
		rename("dapi_split");
		setThreshold(255, 255);
		run("Analyze Particles...", "size="+Nucleus_min_size+"-Infinity pixel exclude include add");
		for (r = roiManager("count") - 1; r >= 0; r--) {
			selectImage(nucleolin_mask);
			roiManager("select", r);
			getStatistics(area, mean);
			if (mean / 255 < nucleolin_coverage) roiManager("delete");
		}
	} else {
		// As in June 2026: DAPI particles x nucleolin mask, pixel by pixel
		selectImage(dapi_mask);
		setThreshold(255, 255);
		run("Analyze Particles...", "size="+Nucleus_min_size+"-Infinity pixel show=Masks exclude");
		rename("dapi_particles");
		imageCalculator("AND create", nucleolin_mask, "dapi_particles");
		rename("nuclei_mask");
		setThreshold(255, 255);
		run("Analyze Particles...", "size="+Nucleus_min_size+"-Infinity pixel exclude add");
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
		setAutoThreshold(nucleol_threshold + " dark");
		run("Convert to Mask");
		run("Select None");
		getStatistics(area, mean, min, max);

		// Largest particle (the first one when several have the same area)
		nucleolus = -1;
		if (max == 255) {
			roiManager("select", k);
			setThreshold(255, 255);
			run("Analyze Particles...", "size=0-Infinity pixel show=Nothing clear display");
			max_area = 0;
			for (r = 0; r < nResults; r++) max_area = maxOf(max_area, getResult("Area", r));
			if (max_area > 0) {
				selectImage("tmp_seg");
				roiManager("select", k);
				setThreshold(255, 255);
				run("Analyze Particles...", "size="+(max_area-0.0001)+"-Infinity show=[Count Masks] clear");
				rename("tmp_count");
				setThreshold(1, 1);
				run("Convert to Mask");
				rename("tmp_nucleolus");
				setThreshold(255, 255);
				run("Create Selection");
				roiManager("add");
				nucleolus = roiManager("count") - 1;
				roiManager("select", nucleolus);
				roiManager("rename", "nucleolus_" + (k+1));
			}
		}

		// Nucleoplasm = nucleus XOR nucleolus (the hole of a ring-shaped nucleolus counts as nucleoplasm)
		// Nucleolus outline filled: nucleoplasm outside it, and the hole of a ring-shaped nucleolus
		filled = -1; outside = -1; hole = -1;
		if (nucleolus >= 0) {
			roiManager("select", newArray(k, nucleolus));
			roiManager("XOR");
			roiManager("add");
			nucleoplasm = roiManager("count") - 1;

			selectImage("tmp_nucleolus");
			run("Select None");
			setThreshold(255, 255);
			run("Analyze Particles...", "size=0-Infinity pixel add");
			filled = roiManager("count") - 1;

			roiManager("select", newArray(nucleolus, filled));
			roiManager("XOR");
			if (selectionType() != -1) {
				roiManager("add");
				hole = roiManager("count") - 1;
				roiManager("select", hole);
				roiManager("rename", "nucleolus_hole_" + (k+1));
			}
			roiManager("select", newArray(k, filled));
			roiManager("XOR");
			if (selectionType() != -1) {
				roiManager("add");
				outside = roiManager("count") - 1;
			}
		} else {
			roiManager("select", k);
			roiManager("add");
			nucleoplasm = roiManager("count") - 1;
		}
		roiManager("select", nucleoplasm);
		roiManager("rename", "nucleoplasm_" + (k+1));

		// Average projection of the slices in focus: all intensities but the sharpest-slice columns
		selectImage("tmp_focus");
		run("Select None");
		if (nz > 1) {
			run("Z Project...", "projection=[Average Intensity]");
			rename("tmp_avg");
		} else {
			run("Duplicate...", "title=tmp_avg");
		}

		roiManager("select", nucleoplasm);
		List.setMeasurements;
		line = img_root + "," + (k+1) + "," + List.getValue("Area") + "," + List.getValue("Mean") + "," + List.getValue("RawIntDen") + "," + List.getValue("IntDen");

		if (nucleolus >= 0) {
			roiManager("select", nucleolus);
			List.setMeasurements;
			n_area = List.getValue("Area");
			line = line + "," + List.getValue("Circ.") + "," + List.getValue("AR") + "," + List.getValue("Mean") + "," + List.getValue("RawIntDen") + "," + List.getValue("IntDen") + "," + nz;
			line = line + "," + n_area + "," + List.getValue("Perim.") + "," + List.getValue("Feret") + "," + (2 * sqrt(n_area / PI));
			if (outside >= 0) {
				roiManager("select", outside);
				line = line + "," + getValue("Mean");
			} else {
				line = line + ",NaN";
			}
			if (hole >= 0) {
				roiManager("select", hole);
				line = line + "," + getValue("Mean") + "," + getValue("Area");
			} else {
				line = line + ",NaN,0";
			}
			selectImage("tmp_focus");
			setSlice(1);
			roiManager("select", nucleolus);
			List.setMeasurements;
			line = line + "," + List.getValue("Mean") + "," + List.getValue("RawIntDen") + "," + List.getValue("IntDen");
		} else {
			line = line + ",NaN,NaN,NaN,NaN,NaN," + nz + ",NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN";
			print("  nucleus " + (k+1) + ": no nucleolus found");
		}
		print(fileResults, line);

		// Keep nucleus, nucleolus, hole and nucleoplasm ROIs; drop the working ones
		if (outside >= 0) { roiManager("select", outside); roiManager("delete"); }
		if (filled >= 0) { roiManager("select", filled); roiManager("delete"); }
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
