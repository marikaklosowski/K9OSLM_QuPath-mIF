# Canine osteosarcoma lung metastases · multiplex immunofluorescence image analysis in QuPath

These four Groovy scripts quantify immune cell populations and fibroblast activation protein (FAP) in canine osteosarcoma lung metastases. They generate FAP density maps, partition tumor regions into FAP-high and FAP-low areas, compare the neoplastic edge with the core, and combine regional results across images in a QuPath project. RUNX2 was included as a osteosarcoma tumor cell marker based on this publication describing its use for distinguishing osteosarcoma from other canine primary bone tumors (Barger et al. Vet Pathol. 2022. doi: 10.1177/03009858221083035) but should be interpreted with caution as a tumor-specific marker due to its potential for also labeling some T cell subsets and lung epithelium. 

**Tested environment:** QuPath 0.7.0 on macOS with the InstanSeg extension 0.1.7 for automated detection. The repository contains the scripts and this guide. Images, project data, trained classifiers, model weights and analysis results are external inputs or outputs.

## 1. Choose a script

Match the acquisition batch to the phenotype classifier. Use the existing-detections variant when cells have already been segmented by another method.

| Acquisition batch | Run InstanSeg | Use existing cells | Phenotype classifier |
|---|---|---|---|
| Batch 1 | [Detection](Batch1_Detection_FAP_Hotspots.groovy) | [Existing detections](Batch1_ExistingDetections_FAP_Hotspots.groovy) | `All_batch1.json` |
| Batch 2 | [Detection](Batch2_Detection_FAP_Hotspots.groovy) | [Existing detections](Batch2_ExistingDetections_FAP_Hotspots.groovy) | `All_batch2.json` |

Each script is self-contained. Open the chosen file in QuPath’s script editor. For a first run, use one representative project image and inspect the results before running a batch.

## 2. Prepare the project

For a full analysis, use a calibrated, multichannel fluorescence image in a QuPath project. Include a numeric identifier in the image entry name. The first sequence of digits determines the project density map name, such as `FAPmap_12`. Use distinct identifiers to avoid overwriting maps.

| Input | Required setup |
|---|---|
| Detection area | Exactly one nonempty area annotation named `ForDetection`. For InstanSeg, it must have no children. For existing detections, place cells beneath it in the hierarchy. Nested detections count. Nuclear RUNX2 measurements require nucleus ROIs. |
| Spatial regions | At least one nonempty area named `TumorMass`, `Neoplastic` or `Peritumoral`. Names are case-sensitive. Use one merged `Neoplastic` annotation for the later edge/core update. |
| Channels | Whole-cell and nuclear measurements use `DAPI`, `CD3`, `FAP`, `RUNX2`, `GranzymeB`, `Iba1` and `MAC387`. InstanSeg also requires `AF`. Each required channel name must occur exactly once. |
| Classifiers | Install `FAP_ML3` in the project and, for automated detection, `Anuclear`. Set `phenotypeClassifier` to the appropriate batch JSON file. Reproducing the study classifications requires the trained classifiers. |
| Automated segmentation | Install InstanSeg and its inference dependencies. Set `modelPath` to the downloaded `fluorescence_nuclei_and_cells-0.1.1` model directory. The default device is `mps`. Select a supported device for your hardware. |

Replace the `/path/to/` placeholders in the GitHub copies before full analysis. Preview, regional update and export modes bypass the classifier and model setup. Keep the cellular measurement resolution at 1.00 µm per pixel for compatibility with the trained classifiers and saved measurement names.

### Classifiers and batch differences

**Define and validate your own classifiers on images representative of your dataset.** The study classifiers are not included in this repository. Train the machine learning models and select intensity thresholds using your own images. Check each marker’s performance across acquisition batches before applying a shared threshold.

| Classifier | Method used in this study |
|---|---|
| FAP and RUNX2 | A separate trained machine learning classifier for each marker |
| CD3, Iba1, MAC387 and Anuclear | A separate single threshold for each classifier, based on mean intensity across the whole cell |
| GranzymeB | A single threshold based on the maximum pixel intensity within the whole cell |

In this analysis, the **Granzyme B positivity threshold** was the only difference between the Batch 1 and Batch 2 composite phenotype classifiers (`All_batch1.json` and `All_batch2.json`). Granzyme B staining performance differed between batches, so each batch used its own cutoff. All other classifiers and analysis steps were the same across batches.

The automated detection scripts use `Anuclear` separately to remove anuclear detections based on a DAPI intensity threshold cutoff before phenotyping. The existing-detections scripts skip this step since these scripts are intended for instances where InstanSeg cell detection does not perform well and standard watershed nuclear detection that already incorporates a DAPI intensity threshold is used. Both workflows use the project’s FAP classifier (`FAP_ML3` by default) to identify FAP-positive cells (regardless of other marker expression) for the density map.

## 3. Run the analysis

For a new image, use the detection script with these defaults. The existing-detections scripts use the same switches.

```groovy
regionsOnly: false,
previewOnly: false,
neoplasticEdgeMicrons: 200.0,
exportOnly: false,
fapOnly: false,
```

Use **Run > Run** for the current image. For a batch, select **Run > Run for project (without saving)** and choose images from the appropriate acquisition batch. Analysis and regional updates save each successful image before exporting. Check the log for both the analysis result and the export confirmation.

Set only the desired switch to `true`. The table gives the order of precedence if multiple settings are enabled.

| Mode | When to use it | What it writes |
|---|---|---|
| `previewOnly` | Inspect the edge and core on an open image. Orange marks the edge and blue marks the core. Changing the width and rerunning replaces the preview. | Temporary annotations in the open image. No automatic save or export. |
| `regionsOnly` | Add or update edge and core on previously analyzed images using saved hotspot boundaries. | Saves the updated image and refreshes its CSV rows. |
| `exportOnly` | Refresh counts, percentages, overlap and intensity summaries from saved measurements and classifications. | Updates the CSV and cache. No image save or pixel measurement. |
| `fapOnly` | Resume after cellular measurements and cleanup, before hotspot generation. Requires the recorded retained count to match existing detections and the expected FAP measurement. | Runs FAP classification and the subsequent analysis, save and export steps. |
| All false | Run the selected script’s complete workflow. | Saves image data, project density map and regional results. |

Preview annotations can be saved manually like ordinary annotations. Before full analysis, remove them or close without saving if you have no other unsaved edits. Export skips previews. Full analysis checks for existing derived regions and FAP copies to prevent duplicate results.

## 4. How the analysis works

1. **Detect and clean cells.** The automated scripts use 512-pixel InstanSeg tiles with 16-pixel padding. Input order is Iba1, DAPI, CD3, FAP, MAC387 and AF. They measure whole-cell DAPI mean, classify and remove exact Anuclear matches, then remove detections with missing or NaN DAPI mean. Existing-detections scripts start with the supplied objects, clear stale DAPI means, remeasure DAPI and apply the missing/NaN rule. They skip InstanSeg and Anuclear removal.
2. **Measure and classify.** Measure whole-cell mean, standard deviation, minimum and maximum for CD3, FAP, RUNX2 and GranzymeB, means for Iba1 and MAC387, nuclear RUNX2 and shape features. Apply `FAP_ML3`. Detections missing required FAP features are retained and recorded as skipped.
3. **Generate hotspots before final phenotyping.** Use a 50 µm radius and an object-percentage density map. The automatic threshold is the integer part of half the image’s maximum positive density value. A second threshold requires at least 10 local FAP-positive detections. Each spatial region gets an `_FAP` copy with high and low children where those areas exist. The low area is the remainder after subtracting the high area.
4. **Phenotype and measure regions.** Apply the batch-specific classifier, measure native-resolution FAP intensity in area annotations, save the density map and image, then export.

### Neoplastic edge and core

The default edge extends **200 µm inward** from the Neoplastic boundary, including boundaries around holes. Core is the interior that remains. The calculation uses calibrated X and Y distances. Adjoining fragments are merged before each disconnected lesion is assessed. A lesion with no positive-area core stays in the whole Neoplastic analysis only. Eligible lesions are pooled into an edge and a core per plane. The original Neoplastic annotation remains available.

The width is a study setting, chosen as half of the 400 µm interface described by [Ligon et al.](https://jitc.bmj.com/content/9/5/e001772). [Human and canine osteosarcoma lung metastasis observations](https://www.nature.com/articles/s42003-025-07992-2) provide context for studying the margin separately.

For **previously analyzed images**, use `regionsOnly: true`. This mode clips the original Neoplastic FAP-high and FAP-low boundaries to the new regions, preserving the density result obtained before phenotyping. It requires a matching `Neoplastic_FAP` copy with its original hotspot children and threshold measurements when a core exists. Only the new annotations require fresh native-resolution FAP reads. Existing cell detections, classifications and cellular measurements supply the remaining summaries.

An image without Neoplastic is skipped. A repeat update replaces generated edge/core results, including manual edits to those regions, and clears previews. If no lesion qualifies, it removes prior edge/core results and exports the remaining annotations.

## 5. Read the combined export

The project’s `region_exports/` directory contains three related files.

| File | Purpose |
|---|---|
| `combined_regions.csv` | One combined table across batches and script variants in that project. |
| `combined_regions.cache.json` | Stores rows by project-entry ID. Keep it beside the CSV. Each successful export replaces all rows for the same entry, even after renaming. |
| `combined_regions.lock` | Coordinates simultaneous writers. |

The CSV is rebuilt from the cache. Save manual spreadsheet edits in a separate file. Reimporting an image as a new entry creates another set of rows. Skipping or removing an entry leaves its previous results in the cache. To start fresh, move the entire export folder aside while scripts are idle. Use `exportOnly` to rebuild from the desired analyzed entries.

Earlier compatible caches upgrade automatically. Older rows can retain blanks for measurements that require saved cells, including phenotype-specific intensities and the split between Other and Unclassified. Re-export those entries to populate the fields. A CSV without its cache or an incompatible header stops the export.

### Annotation rows

Each area annotation has a row, including `ForDetection`, original regions, FAP copies and hotspot children. These regions can cover the same tissue. Summing their counts would double-count cells. The CSV reports area in mm², total detections and phenotype counts. Each phenotype percentage is 100 × count / all regional detections, including unclassified detections. Percentages are blank when the total is zero.

| Column | Interpretation |
|---|---|
| `Runx2Tumor` | RUNX2 only |
| `FAPonly` | FAP only, previously called FAPstromal |
| `FAP/RUNX2` | Exactly FAP and RUNX2, previously called FAPtumor |
| `FAPsum` | FAPonly + FAP/RUNX2 |
| `FAPall` | Every FAP-positive detection, including additional markers |
| `CD3all`, `Iba1all`, `MAC387all`, `RUNX2all`, `CD3_GranB_all` | Inclusive populations that contain the named marker or markers |
| `Unclassified` | Detections without assigned marker labels |
| `Other` | Classified detections outside all listed exact phenotypes |

The remaining phenotype columns require exact marker combinations as defined in the script’s `groups` map. The classifier label `GranB` corresponds to the GranzymeB marker. Inclusive groups and FAPsum overlap exact categories. They are excluded when calculating Other.

### FAP intensity

- **Native-resolution mean** averages finite FAP pixels inside the annotation. Export-only uses the saved annotation measurement.
- **Average cellular mean** gives equal weight to each detection with a finite saved whole-cell FAP mean at 1.00 µm per pixel, including unclassified and FAP-negative cells.
- **FAP/RUNX2intensity** and **FAPonlyIntensity** multiply the phenotype’s fraction of all detections by the average cellular FAP mean within that exact phenotype. A 20% fraction and a mean of 100 yield 20. Missing or nonfinite means are excluded from the average. All phenotype members count toward the fraction. An absent phenotype contributes zero in a nonempty region. An empty region or a present phenotype with no valid measurements yields a blank.

### Intersection rows

The symbol ∩ means shared area. Open the CSV as UTF-8. Intersection rows report only overlap area and percentage. Each available partner among Peritumoral, Neoplastic, NeoplasticEdge and NeoplasticCore gets two rows when TumorMass_FAP is present.

**Overlap (%) = 100 × shared area / total area of the corresponding TumorMass FAP-high or FAP-low region.**

For example, 8 mm² of TumorMass FAP-high tissue inside Neoplastic out of 10 mm² of total TumorMass FAP-high tissue gives 80%. A missing spatial partner produces no row. A positive denominator and zero overlap give 0%. A zero denominator gives a blank percentage. Edge and core subdivide eligible Neoplastic tissue and should be interpreted separately from whole Neoplastic overlap.

## 6. Check a run

Inspect cell coverage, FAP boundaries and the QuPath log on a representative image. Tile-read errors during segmentation can leave gaps even when processing continues. Check for missing-feature warnings and confirm the expected image appears in an `[Export] Updated` message. A failed run can leave an older result in the combined table. If an image fails to load, check its project file path before re-exporting. Export-only can refresh summaries but cannot recover missing detections.

Synthetic checks with QuPath 0.7.0 covered regional geometry, small and mixed lesions, hotspot clipping, repeat updates, weighted intensities, overlap-only rows and cache migration. Validate segmentation and classifier performance on representative study images for each acquisition batch.
