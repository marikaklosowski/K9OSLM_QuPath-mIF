import static qupath.lib.scripting.QP.*
import qupath.lib.algorithms.IntensityFeaturesPlugin
import qupath.lib.common.GeneralTools
import qupath.lib.gui.QuPathGUI
import qupath.lib.images.servers.ColorTransforms
import qupath.lib.io.GsonTools
import qupath.lib.objects.PathObject
import qupath.lib.objects.PathObjectTools
import qupath.lib.objects.classes.PathClass
import qupath.lib.images.ImageData
import java.awt.image.BufferedImage
import groovy.transform.CompileStatic
import java.util.concurrent.*
import java.util.concurrent.atomic.AtomicInteger
import java.nio.file.Files
import java.nio.file.Path
import qupath.lib.analysis.heatmaps.DensityMaps
import qupath.lib.analysis.heatmaps.ColorModels
import qupath.lib.color.ColorMaps
import qupath.lib.objects.PathObjectFilter
import qupath.lib.objects.PathObjectPredicates
import qupath.lib.objects.PathObjects
import qupath.lib.objects.hierarchy.PathObjectHierarchy
import qupath.lib.roi.RoiTools

// QuPath 0.7.0: use Run > Run to process the open project image. Full analysis saves on success. Preview changes stay in memory.
// For a future batch, use Run > Run for project (without saving).
def config = [
    regionsOnly: false, // Update edge/core, saved-map hotspots, measurements and CSV on an analyzed image.
    previewOnly: false, // Unsaved outlines only. Takes priority over regionsOnly and exportOnly.
    neoplasticEdgeMicrons: 200.0, // Distance inward from the Neoplastic boundary.
    exportOnly: false, // Set true to export saved measurements and calculate regional summaries without reading pixels.
    annotationName: 'ForDetection',
    fapOnly: false, // true resumes at FAP classification on a previously measured entry.
    modelPath: '/path/to/fluorescence_nuclei_and_cells-0.1.1',
    device: 'mps',
    instansegThreads: 4,
    measurementThreads: 2, // Keep the tested worker count; the two whole-cell marker passes are now combined.
    batchSize: 1000,
    pixelSizeMicrons: 1.0,
    anuclearClassifier: 'Anuclear',
    fapClassifier: 'FAP_ML3',
    nuclearRunx2Channel: 'RUNX2',
    // InstanSeg input order is fixed by marker name across acquisition batches.
    inputChannels: ['Iba1', 'DAPI', 'CD3', 'FAP', 'MAC387', 'AF'],
    roiFullFeatures: ['CD3', 'FAP', 'RUNX2', 'GranzymeB'],
    roiMeanOnly: ['Iba1', 'MAC387']
]

Map settings = [
    objectType: 'All detections',
    mainClass: 'FAP',
    secondaryClass: 'Any or none',
    densityType: 'Objects %',
    radius: 50.0, // Calibrated image units
    colormap: 'Red',
    colorAuto: true,
    colorMin: 0.0, // Manual ranges apply only when the corresponding Auto setting is false
    colorMax: 100.0,
    opacityAuto: true,
    opacityMin: 0.0,
    opacityMax: 100.0,
    gamma: 0.6
]
String phenotypeClassifier = '/path/to/All_batch1.json'
Double densityThreshold = null  // null uses the GUI's initial value: integer part of half the map maximum.
int minimumFapCells = 10
def names = ['TumorMass', 'Neoplastic', 'Peritumoral']
def data = getCurrentImageData()
if (config.previewOnly) {
    if (data == null) throw new IllegalStateException('Open an image to preview its Neoplastic regions.')
    previewNeoplasticRegions(data, config.neoplasticEdgeMicrons as double)
    return
}
def project = getProject()
def entry = data == null ? null : project?.getEntry(data)
if (entry == null) throw new IllegalStateException('Open an image from its QuPath project first.')
if (config.regionsOnly) {
    updateNeoplasticRegions(data, project, entry, config.neoplasticEdgeMicrons as double)
    return
}
if (config.exportOnly) {
    exportRegions(data, project, entry)
    return
}
def digits = entry.getImageName() =~ /[0-9]+/
if (!digits.find())
    throw new IllegalArgumentException("Expected a numeric identifier in image entry name '${entry.getImageName()}'.")
String mapName = 'FAPmap_' + digits.group()
def sources = hotspotSources(data.getHierarchy(), names)
def subregions = neoplasticSubregions(data, sources, config.neoplasticEdgeMicrons as double)
def classifier = loadObjectClassifier(phenotypeClassifier)
new CurrentImagePipeline().run(data, project, config)
def candidates = classifier.getCompatibleObjects(data)
int withoutNucleus = candidates.count { it.isCell() && it.getNucleusROI() == null }
println("[Input check] ${candidates.size()} compatible detections, including ${withoutNucleus} cells without a nucleus ROI.")
if (candidates) {
    def missingFeatures = classifier.getMissingFeatures(data, candidates)
    missingFeatures.each { feature, count -> println("  Missing ${feature}: ${count} detections") }
}
def builder = createMapAndRegions(data, mapName, settings, sources, densityThreshold, minimumFapCells, subregions)
if (candidates) {
    println("[3/3] Phenotyping detections with ${new File(phenotypeClassifier).name}.")
    runObjectClassifier(data, phenotypeClassifier)
} else {
    println('[3/3] No compatible detections to phenotype.')
}
RegionalFapIntensity.measure(data)
if (Thread.currentThread().isInterrupted()) throw new InterruptedException()
project.getResources(DensityMaps.PROJECT_LOCATION, DensityMaps.DensityMapBuilder, 'json').put(mapName, builder)
CurrentImagePipeline.saveSuccessfulImage(project, entry, data)
println("[Pipeline] Saved ${entry.getImageName()} and project density map ${mapName}.")

exportRegions(data, project, entry)

void exportRegions(data, project, entry) {
    def calibration = data.server.pixelCalibration
    if (!calibration.hasPixelSizeMicrons())
        throw new IllegalStateException('Region area requires calibrated pixels.')
    def hierarchy = data.hierarchy
    def annotations = hierarchy.annotationObjects.findAll { it.ROI?.isArea() && !isRegionPreview(it) }.sort { it.ID.toString() }
    if (!annotations) throw new IllegalStateException('No area annotations found to export.')
    // Each predicate receives the complete set of labels on one detection.
    def only = { String... labels ->
        def required = labels.toSet()
        return { markers -> markers == required }
    }
    def includes = { String... labels ->
        def required = labels.toSet()
        return { markers -> markers.containsAll(required) }
    }
    def groups = [
        Runx2Tumor: only('RUNX2'),
        FAPonly: only('FAP'),
        'FAP/RUNX2': only('FAP', 'RUNX2'),
        FAPsum: { markers -> markers == ['FAP'].toSet() || markers == ['FAP', 'RUNX2'].toSet() },
        FAPall: includes('FAP'),
        CD3all: includes('CD3'),
        CD3_GranB_all: includes('CD3', 'GranB'),
        Tcell: only('CD3'),
        TcellRUNX2: only('CD3', 'RUNX2'),
        CytotoxicT: only('CD3', 'GranB'),
        CytotoxicT_RUNX2: only('CD3', 'GranB', 'RUNX2'),
        Mac: only('Iba1'),
        MoMac: only('Iba1', 'MAC387'),
        GranBMac: only('Iba1', 'GranB'),
        MyeloidOther: only('Iba1', 'MAC387', 'GranB'),
        MacFAP: only('Iba1', 'FAP'),
        MAC387only: only('MAC387'),
        MAC387_GranB: only('MAC387', 'GranB'),
        GranB_Nkother: only('GranB')
    ]
    // These exact populations are mutually exclusive and partition the regional total with Other and Unclassified.
    def exactPopulationNames = groups.keySet().toList() - ['FAPsum', 'FAPall', 'CD3all', 'CD3_GranB_all']
    groups.putAll([
        Iba1all: includes('Iba1'),
        MAC387all: includes('MAC387'),
        RUNX2all: includes('RUNX2'),
        'T:myeloidComplex1': only('CD3', 'Iba1'),
        'T:myeloidComplex2': only('CD3', 'MAC387'),
        'T:FAPcomplex': only('CD3', 'FAP'),
        'T:myeloidFAPcomplex1': only('CD3', 'Iba1', 'FAP'),
        'T:myeloidFAPcomplex2': only('CD3', 'MAC387', 'FAP'),
        'FAP:MDSCcomplex': only('FAP', 'MAC387')
    ])
    // Include the complex phenotypes in the mutually exclusive partition for Other.
    exactPopulationNames = groups.keySet().toList() -
        ['FAPsum', 'FAPall', 'CD3all', 'CD3_GranB_all', 'Iba1all', 'MAC387all', 'RUNX2all']
    def populationNames = groups.keySet().toList() + ['Other', 'Unclassified']
    def header = ['Image', 'Annotation', 'Annotation class', 'Parent annotation',
                  'Area (mm^2)', 'Overlap (% of TumorMass FAP-high/low area)', 'Total detections'] + populationNames +
                  populationNames.collect { it + ' (% of detections)' } + [RegionalFapIntensity.NAME, 'FAP: Average cellular mean intensity (1.00 µm per pixel)', 'FAP/RUNX2intensity', 'FAPonlyIntensity']
    String cellularFapKey = CurrentImagePipeline.measurementName('ROI', 'FAP', 1.0d, 'Mean')
    def regions = annotations.collect { a ->
        String label = a.name ?: a.displayedName
        String parentName = a.parent?.name
        if (label in ['FAP-high','FAP-low'] && parentName?.endsWith('_FAP'))
            label = parentName.dropRight(4) + '_' + label
        [roi: a.ROI, label: label, classification: a.pathClass?.toString() ?: '(unclassified)',
         parent: parentName, intensity: a.measurementList.get(RegionalFapIntensity.NAME)]
    }
    regions.addAll(intersectionRegions(data, annotations))
    def rows = []
    def classGroups = [:]
    for (region in regions) {
        if (Thread.currentThread().isInterrupted()) throw new InterruptedException()
        def roi = region.roi
        if (region.classification == 'Intersection') {
            double overlapArea = roi.getScaledArea(calibration.pixelWidthMicrons, calibration.pixelHeightMicrons) / 1e6
            def overlapRow = [entry.getImageName(), region.label, region.classification,
                              region.parent, overlapArea, region.overlapPercent]
            rows << (overlapRow + Collections.nCopies(header.size() - overlapRow.size(), null))
            continue
        }
        def detections = roi.isEmpty() ? [] : hierarchy.getObjectsForROI(qupath.lib.objects.PathDetectionObject, roi)
        def counts = groups.collectEntries { k,v -> [(k): 0] }
        int unclassified = 0
        double cellularFapSum = 0d
        int measuredFapCount = 0
        def phenotypeIntensity = ['FAP/RUNX2': [sum: 0d, measured: 0], FAPonly: [sum: 0d, measured: 0]]
        for (d in detections) {
            double cellularFap = d.measurementList.get(cellularFapKey)
            if (Double.isFinite(cellularFap)) {
                cellularFapSum += cellularFap
                measuredFapCount++
            }
            def pc = d.pathClass
            if (pc == null || pc.toSet().isEmpty()) {
                unclassified++
                continue
            }
            def matched = classGroups[pc]
            if (matched == null) {
                def markers = pc.toSet()
                matched = groups.findAll { name, rule -> rule(markers) }.keySet().toList()
                classGroups[pc] = matched
            }
            for (name in matched) {
                counts[name] = counts[name] + 1
                if (phenotypeIntensity.containsKey(name) && Double.isFinite(cellularFap)) {
                    phenotypeIntensity[name].sum += cellularFap
                    phenotypeIntensity[name].measured++
                }
            }
        }
        int total = detections.size()
        def weightedIntensities = phenotypeIntensity.collect { name, stats ->
            if (total == 0) return null
            if (counts[name] == 0) return 0d
            if (stats.measured == 0) return null
            return (counts[name] / (double) total) * (stats.sum / stats.measured)
        }
        int other = total - unclassified
        for (name in exactPopulationNames) other -= counts[name]
        // Other contains classified detections outside the listed exact phenotypes.
        def values = counts.values().toList() + [other, unclassified]
        def percentages = values.collect { total == 0 ? null : 100.0d * it / total }
        double area = roi.getScaledArea(calibration.pixelWidthMicrons, calibration.pixelHeightMicrons) / 1e6
        rows << ([entry.getImageName(), region.label, region.classification, region.parent, area, region.overlapPercent, total] +
                 values + percentages + [region.intensity, measuredFapCount == 0 ? null : cellularFapSum / measuredFapCount] + weightedIntensities)
    }
    CombinedRegionExport.write(project, entry, header, rows)
}

// Export-only virtual regions: union fragments before intersecting to avoid double-counting.
// Use original spatial annotations, not their independently thresholded _FAP copies.
List intersectionRegions(data, annotations) {
    def parents = annotations.findAll { it.name == 'TumorMass_FAP' }
    if (!parents) return []
    def spatial = ['Peritumoral', 'Neoplastic', 'NeoplasticEdge', 'NeoplasticCore'].collectEntries { name ->
        def matches = annotations.findAll { it.name == name }
        [(name): matches.collect { it.ROI }]
    }.findAll { name, rois -> !rois.isEmpty() }
    if (!spatial) return []
    def results = []
    // Explicitly reject mixed planes instead of silently dropping any regions.
    def plane = parents[0].ROI.imagePlane
    def relevant = parents.collect { it.ROI } + spatial.values().flatten()
    if (relevant.any { it.imagePlane != plane })
        throw new IllegalStateException('Intersection source annotations must share an image plane.')
    for (level in ['high', 'low']) {
        def parts = annotations.findAll { a ->
            a.name == "TumorMass_FAP-${level}" ||
                (a.name == "FAP-${level}" && a.parent?.name == 'TumorMass_FAP')
        }.collect { it.ROI }
        if (parts.any { it.imagePlane != plane })
            throw new IllegalStateException('TumorMass FAP regions must share an image plane.')
        // A missing high/low child is valid when the threshold produces an empty population.
        def fapROI = parts ? RoiTools.union(parts) : RoiTools.difference(parents[0].ROI, parents[0].ROI)
        spatial.each { name, rois ->
            def intersection = RoiTools.intersection([fapROI, RoiTools.union(rois)])
            results << [roi: intersection, label: "TumorMass_FAP-${level} ∩ ${name}".toString(),
                        classification: 'Intersection', parent: 'TumorMass_FAP',
                        overlapPercent: fapROI.getArea() > 0 ? 100.0d * intersection.getArea() / fapROI.getArea() : null]
        }
    }
    return results
}

// One CSV per project/export set, shared by both batches. The JSON sidecar retains
// entry IDs internally so rerunning an image replaces its rows even after a rename.
class CombinedRegionExport {
    static void write(project, entry, List header, List rows) {
        def directory = Files.createDirectories(project.getPath().getParent().resolve('region_exports'))
        def output = directory.resolve('combined_regions.csv')
        def cache = directory.resolve('combined_regions.cache.json')
        def lockPath = directory.resolve('combined_regions.lock')
        // intern() shares the monitor across script classloaders; file lock also protects other processes.
        synchronized (lockPath.toAbsolutePath().normalize().toString().intern()) {
            java.nio.channels.FileChannel.open(lockPath, java.nio.file.StandardOpenOption.CREATE,
                java.nio.file.StandardOpenOption.WRITE).withCloseable { channel ->
                channel.lock().withCloseable { lock ->
                    def gson = GsonTools.getInstance()
                    Map state = [header: header, images: new TreeMap()]
                    if (Files.exists(cache)) {
                        Files.newBufferedReader(cache).withCloseable { reader -> state = gson.fromJson(reader, Map) }
                        if (!(state?.images instanceof Map))
                            throw new IllegalStateException('Export cache is missing image results.')
                        if (state.header != header) {
                            def oldHeader = state.header
                            def renameColumn = { String column ->
                                column.replace('FAPstromal', 'FAPonly').replace('FAPtumor', 'FAP/RUNX2')
                            }
                            def removedColumns = ['Tumor', 'Tumor (% of detections)']
                            def newColumns = ['FAPsum', 'FAPsum (% of detections)', 'FAP/RUNX2intensity', 'FAPonlyIntensity']
                            def optionalLegacyColumns = ['Unclassified', 'Unclassified (% of detections)',
                                                         'FAP: Average cellular mean intensity (1.00 µm per pixel)']
                            def mappedHeader = (oldHeader - removedColumns).collect { renameColumn(it) }
                            def missingOptional = optionalLegacyColumns - mappedHeader
                            if (mappedHeader != header - newColumns - missingOptional)
                                throw new IllegalStateException('Export cache schema mismatch. Use a fresh region_exports folder.')
                            boolean needsUnclassified = !oldHeader.contains('Unclassified')
                            def renamedHeader = oldHeader.collect { renameColumn(it) }
                            state.images = state.images.collectEntries { id, imageRows ->
                                [(id): imageRows.collect { oldRow ->
                                    def fapOnly = oldRow[renamedHeader.indexOf('FAPonly')]
                                    def fapRunx2 = oldRow[renamedHeader.indexOf('FAP/RUNX2')]
                                    def fapSum = fapOnly == null || fapRunx2 == null ? null : fapOnly + fapRunx2
                                    def total = oldRow[renamedHeader.indexOf('Total detections')]
                                    header.collect { column ->
                                        if (column == 'FAPsum') return fapSum
                                        if (column == 'FAPsum (% of detections)')
                                            return fapSum == null || total == null || total == 0 ? null : 100.0d * fapSum / total
                                        if (column in ['FAP/RUNX2intensity', 'FAPonlyIntensity']) return null
                                        if (needsUnclassified && column in ['Other', 'Other (% of detections)']) return null
                                        int index = renamedHeader.indexOf(column)
                                        index < 0 ? null : oldRow[index]
                                    }
                                }]
                            }
                            state.header = header
                            println '[Export] Updated phenotype columns and calculated FAPsum from cached counts. Re-export older images to populate phenotype-weighted FAP intensities.'
                            if (needsUnclassified)
                                println '[Export] Re-export older images to populate Unclassified and recalculate Other; those fields are blank until then.'
                        }
                    } else if (Files.exists(output)) {
                        throw new IllegalStateException('CSV exists without its cache; move it aside or restore the cache before exporting.')
                    }
                    state.images[entry.getID().toString()] = rows
                    def csvTemp = Files.createTempFile(directory, 'regions-', '.tmp')
                    def cacheTemp = Files.createTempFile(directory, 'regions-cache-', '.tmp')
                    try {
                        Files.newBufferedWriter(csvTemp).withCloseable { writer ->
                            def row = { values ->
                                writer.write(values.collect { value ->
                                    def clean = value instanceof Number && !Double.isFinite(value.doubleValue()) ? null : value
                                    '"' + (clean == null ? '' : clean.toString()).replace('"', '""') + '"'
                                }.join(','))
                                writer.newLine()
                            }
                            row(header)
                            new TreeMap(state.images).values().each { imageRows -> imageRows.each { row(it) } }
                        }
                        // JSON cannot represent NaN; the CSV uses blank fields for missing intensity.
                        def cleanRows = rows.collect { r -> r.collect { v ->
                            v instanceof Number && !Double.isFinite(v.doubleValue()) ? null : v
                        } }
                        state.images[entry.getID().toString()] = cleanRows
                        Files.newBufferedWriter(cacheTemp).withCloseable { writer -> gson.toJson(state, writer) }
                        if (Thread.currentThread().isInterrupted()) throw new InterruptedException()
                        // Cache is authoritative: a later export rebuilds the CSV if interrupted between moves.
                        Files.move(cacheTemp, cache, java.nio.file.StandardCopyOption.ATOMIC_MOVE,
                                   java.nio.file.StandardCopyOption.REPLACE_EXISTING)
                        Files.move(csvTemp, output, java.nio.file.StandardCopyOption.ATOMIC_MOVE,
                                   java.nio.file.StandardCopyOption.REPLACE_EXISTING)
                    } finally {
                        Files.deleteIfExists(csvTemp)
                        Files.deleteIfExists(cacheTemp)
                    }
                    println "[Export] Updated ${rows.size()} rows for ${entry.getImageName()}; ${state.images.size()} images in ${output}"
                }
            }
        }
    }
}

def hotspotSources(hierarchy, List names) {
    def annotations = hierarchy.getAnnotationObjects()
    if (annotations.any { isRegionPreview(it) })
        throw new IllegalStateException('Close and reopen without saving the preview, or remove the preview annotations before full analysis.')
    def sources = annotations.findAll { it.getName() in names }
    if (!sources)
        throw new IllegalStateException("Expected at least one spatial annotation named ${names.join(', ')}.")
    def derivedNames = ['NeoplasticEdge', 'NeoplasticCore']
    if (annotations.any { it.name in derivedNames })
        throw new IllegalStateException('Existing NeoplasticEdge or NeoplasticCore found. Review these regions before rerunning.')
    def copyNames = (names + derivedNames).collect { it + '_FAP' }
    if (annotations.any { it.getName() in copyNames })
        throw new IllegalStateException("An _FAP copy already exists. Review existing outputs before rerunning.")
    if (sources.any { !it.getROI()?.isArea() || it.getROI().isEmpty() })
        throw new IllegalArgumentException('Each named source must have a nonempty area ROI.')
    return sources
}

// The saved Neoplastic hotspots capture the original density map before phenotyping.
void updateNeoplasticRegions(data, project, entry, double widthMicrons) {
    def hierarchy = data.hierarchy
    def annotations = hierarchy.annotationObjects.toList()
    def sources = annotations.findAll { it.name == 'Neoplastic' }
    if (!sources) {
        println "[Regions] Skipped ${entry.getImageName()}: no Neoplastic annotation."
        return
    }
    if (sources.size() != 1 || !sources[0].ROI?.isArea() || sources[0].ROI.isEmpty())
        throw new IllegalStateException('Expected one merged, nonempty Neoplastic area.')
    def newRegions = neoplasticSubregions(data, sources, widthMicrons)
    def previous = annotations.findAll { isRegionPreview(it) }
    for (name in ['NeoplasticEdge', 'NeoplasticCore']) {
        def existing = annotations.findAll { it.name == name }
        def copies = annotations.findAll { it.name == name + '_FAP' }
        def children = annotations.findAll { it.name in [name + '_FAP-high', name + '_FAP-low'] ||
            (it.parent in copies && it.name in ['FAP-high', 'FAP-low']) }
        if (existing.any { !it.measurementList.containsKey('Neoplastic edge width (µm)') } ||
                copies.any { !it.measurementList.containsKey('FAP density threshold') } ||
                children.any { !(it.parent in copies) })
            throw new IllegalStateException("Review existing ${name} annotations before replacing them.")
        previous.addAll(children + copies + existing)
    }
    def additions = newRegions.toList()
    if (newRegions) {
        def originals = annotations.findAll { it.name == 'Neoplastic_FAP' }
        if (originals.size() != 1 || originals[0].ROI.imagePlane != sources[0].ROI.imagePlane ||
                !originals[0].ROI.geometry.equalsTopo(sources[0].ROI.geometry))
            throw new IllegalStateException('Expected a saved Neoplastic_FAP region matching Neoplastic. Check the original analysis.')
        def original = originals[0]
        def masks = [:]
        for (level in ['high','low']) {
            def parts = original.childObjects.findAll { it.isAnnotation() &&
                it.name in ['Neoplastic_FAP-' + level, 'FAP-' + level] }.collect { it.ROI }
            if (parts) masks[level] = RoiTools.union(parts)
        }
        if (!masks || RoiTools.subtract(original.ROI, masks.values().toList()).getArea() > 0.01)
            throw new IllegalStateException('Saved Neoplastic_FAP hotspots are missing or incomplete. Check the original analysis.')
        for (region in newRegions) {
            def copy = PathObjects.createAnnotationObject(region.ROI, PathClass.fromString('NotUsed'))
            copy.setName(region.name + '_FAP')
            for (key in ['FAP density threshold', 'Minimum local FAP count']) {
                double value = original.measurementList.get(key)
                if (!Double.isFinite(value)) throw new IllegalStateException("Missing saved Neoplastic_FAP measurement: ${key}")
                copy.measurementList.put(key, value)
            }
            copy.measurementList.close()
            masks.each { level, mask ->
                def clipped = RoiTools.intersection([region.ROI, mask])
                if (clipped.isArea() && clipped.getArea() > 0) {
                    def child = PathObjects.createAnnotationObject(clipped, PathClass.fromString('Hotspot'))
                    child.setName(copy.name + '-' + level)
                    copy.addChildObject(child)
                }
            }
            additions << copy
        }
        // Stage the new measurements before replacing any earlier edge/core results.
        RegionalFapIntensity.measure(data, additions + additions.collectMany { it.childObjects.toList() })
    }
    if (Thread.currentThread().isInterrupted()) throw new InterruptedException()
    if (previous) hierarchy.removeObjects(previous, true)
    if (additions) hierarchy.addObjects(additions)
    if (previous || additions) CurrentImagePipeline.saveSuccessfulImage(project, entry, data)
    exportRegions(data, project, entry)
}

// A preview is tagged so repeated tests can replace it without touching analysis annotations.
boolean isRegionPreview(PathObject object) {
    return object.getMetadata().get('NeoplasticRegionPreview') == 'true'
}

void previewNeoplasticRegions(data, double widthMicrons) {
    def hierarchy = data.hierarchy
    def annotations = hierarchy.annotationObjects
    def previous = annotations.findAll { isRegionPreview(it) }
    def sources = annotations.findAll { it.name == 'Neoplastic' }
    if (sources.any { !it.ROI?.isArea() || it.ROI.isEmpty() })
        throw new IllegalArgumentException('Each Neoplastic annotation must have a nonempty area ROI.')
    def previews = neoplasticSubregions(data, sources, widthMicrons)
    for (region in previews) {
        region.getMetadata().put('NeoplasticRegionPreview', 'true')
        region.setColor(region.name == 'NeoplasticEdge' ? 0xFFA500 : 0x00BFFF)
        region.setName(region.name + ' (preview)')
    }
    if (previous) hierarchy.removeObjects(previous, true)
    if (previews) hierarchy.addObjects(previews)
    if (!sources) println '[Preview] No Neoplastic annotation found.'
    else println "[Preview] Created ${previews.size()} preview annotations at ${widthMicrons} µm. No image saved."
}

// Merge adjoining Neoplastic fragments before measuring distance from the boundary.
List neoplasticSubregions(data, Collection sources, double widthMicrons) {
    def neoplastic = sources.findAll { it.name == 'Neoplastic' }
    if (!neoplastic) return []
    if (!Double.isFinite(widthMicrons) || widthMicrons <= 0)
        throw new IllegalArgumentException('Use a positive, finite neoplastic edge width in µm.')
    def calibration = data.server.pixelCalibration
    if (!calibration.hasPixelSizeMicrons())
        throw new IllegalArgumentException('Neoplastic edge width requires micrometer calibration.')
    double sx = calibration.pixelWidthMicrons
    double sy = calibration.pixelHeightMicrons
    def regions = []
    neoplastic.groupBy { it.ROI.imagePlane }.each { plane, parts ->
        def whole = RoiTools.union(parts.collect { it.ROI })
        // Buffer in physical coordinates so unequal X and Y pixel sizes are respected.
        def scale = org.locationtech.jts.geom.util.AffineTransformation.scaleInstance(sx, sy)
        // Test each connected lesion before pooling the eligible edge and core areas.
        def geometry = whole.geometry
        def cores = []
        def eligible = []
        for (int i = 0; i < geometry.numGeometries; i++) {
            def lesion = geometry.getGeometryN(i)
            def inner = scale.transform(lesion).buffer(-widthMicrons)
            if (inner.isEmpty()) continue
            def core = qupath.lib.roi.GeometryTools.geometryToROI(scale.getInverse().transform(inner), plane)
            if (!core.isArea() || core.isEmpty() || core.getArea() <= 0) continue
            eligible << qupath.lib.roi.GeometryTools.geometryToROI(lesion, plane)
            cores << core
        }
        int skipped = geometry.numGeometries - cores.size()
        if (skipped > 0)
            println "[Regions] ${skipped} lesion(s) had no core at ${widthMicrons} µm. Kept in Neoplastic only."
        if (!cores) return
        def pooledCore = RoiTools.union(cores)
        def pieces = [NeoplasticEdge: RoiTools.subtract(RoiTools.union(eligible), [pooledCore]),
                      NeoplasticCore: pooledCore]
        pieces.each { name, roi ->
            def region = PathObjects.createAnnotationObject(roi, parts[0].pathClass)
            region.setName(name)
            region.measurementList.put('Neoplastic edge width (µm)', widthMicrons)
            region.measurementList.close()
            regions << region
        }
    }
    return regions
}

def createMapAndRegions(data, String mapName, Map settings, Collection sources, Double cutoff, int minCount, List subregions = []) {
    def hierarchy = data.getHierarchy()
    if (minCount < 1 || (cutoff != null && (!Double.isFinite(cutoff) || cutoff < 0)))
        throw new IllegalArgumentException('Use a positive minimum count and a finite, nonnegative density threshold.')

    if (!data.getServer().getPixelCalibration().hasPixelSizeMicrons())
        throw new IllegalArgumentException('The 50 µm density map requires micrometer calibration.')
    println("[1/3] Creating '${mapName}' from the existing FAP classifications (radius ${settings.radius} µm).")
    def result = createGuiDensityMap(data, settings, cutoff == null)
    def builder = result.builder
    def server = result.server
    def copies = []
    try {
        int countBand = server.nChannels() - 1
        if (countBand < 1 || server.getChannel(countBand).getName() != DensityMaps.CHANNEL_ALL_OBJECTS)
            throw new IllegalStateException('Expected a density channel and a final object-count channel.')
        double threshold = cutoff == null ? (int)(result.densityMax / 2.0) : cutoff
        def thresholds = [(0): threshold, (countBand): (double) minCount]
        println("[2/3] Creating FAP-high and FAP-low annotations (density threshold ${threshold}, minimum local FAP+ count ${minCount}).")
        for (source in (sources + subregions)) {
            if (Thread.currentThread().isInterrupted()) throw new InterruptedException()
            def roi = source.getROI()
            def copy = PathObjects.createAnnotationObject(roi, PathClass.fromString('NotUsed'))
            copy.setName(source.getName() + '_FAP')
            // Isolate the GUI operation's selection and stage all children before committing.
            def staging = new PathObjectHierarchy()
            staging.addObject(copy)
            staging.getSelectionModel().setSelectedObject(copy)
            DensityMaps.threshold(staging, server, thresholds, 'Hotspot')
            def highs = copy.getChildObjects().toList()
            highs.each { it.setName(source.getName() + '_FAP-high') }
            def lowROI = highs.isEmpty() ? roi : RoiTools.subtract(roi, highs.collect { it.getROI() })
            if (!lowROI.isEmpty()) {
                def low = PathObjects.createAnnotationObject(lowROI, PathClass.fromString('Hotspot'))
                low.setName(source.getName() + '_FAP-low')
                copy.addChildObject(low)
            }
            copy.getMeasurementList().put('FAP density threshold', threshold)
            copy.getMeasurementList().put('Minimum local FAP count', minCount)
            copies << copy
        }
    } finally {
        server.close()
    }
    hierarchy.addObjects(subregions + copies)
    println("Created ${copies.size()} _FAP annotations.")
    return builder
}

// Map-building functions from FAPdensityMap_QuPath070.groovy.
// Derived classes require exact matching, as in the GUI.
def classPredicate(String name) {
    switch (name) {
        case 'Any or none': return null
        case 'Any class (exclude unclassified)':
            return PathObjectPredicates.filter(PathObjectFilter.CLASSIFIED)
        case 'Positive (inc. 1+, 2+, 3+)':
            return PathObjectPredicates.positiveClassification(true)
        case 'Unclassified':
            return PathObjectPredicates.exactClassification((PathClass)null)
        default:
            def pc = PathClass.fromString(name)
            return pc.isDerivedClass() ? PathObjectPredicates.exactClassification(pc) :
                PathObjectPredicates.containsClassification(pc.getName())
    }
}

String classLabel(String name) {
    if (name == 'Unclassified') return PathClass.NULL_CLASS.toString()
    if (name in ['Any or none', 'Any class (exclude unclassified)', 'Positive (inc. 1+, 2+, 3+)']) return name
    return PathClass.fromString(name).toString()
}

def createGuiDensityMap(imageData, Map s, boolean needThreshold) {
    def objectFilters = [
        'All detections': PathObjectPredicates.filter(PathObjectFilter.DETECTIONS_ALL),
        'All cells': PathObjectPredicates.filter(PathObjectFilter.CELLS),
        'Point annotations': PathObjectPredicates.filter(PathObjectFilter.ANNOTATIONS)
            .and(PathObjectPredicates.filter(PathObjectFilter.ROI_POINT))
    ]
    def types = ['By area (raw counts)': DensityMaps.DensityMapType.SUM,
                 'Gaussian-weighted': DensityMaps.DensityMapType.GAUSSIAN,
                 'Objects %': DensityMaps.DensityMapType.PERCENT]
    if (!objectFilters.containsKey(s.objectType) || !types.containsKey(s.densityType))
        throw new IllegalArgumentException('Unknown Object type or Density type.')
    if (s.radius < 0 || s.gamma < 0 || s.gamma > 5)
        throw new IllegalArgumentException('Radius must be nonnegative; Gamma must be between 0 and 5.')

    def mainFilter = objectFilters[s.objectType]
    def mainClassFilter = classPredicate(s.mainClass)
    if (mainClassFilter != null) mainFilter = mainFilter.and(mainClassFilter)
    String secondary = s.secondaryClass == 'Any or none' ? s.mainClass : s.secondaryClass
    def secondaryFilter = classPredicate(secondary)
    boolean isPercent = types[s.densityType] == DensityMaps.DensityMapType.PERCENT
    boolean bothAny = isPercent && secondary == 'Any or none' && s.mainClass == 'Any or none'
    if (secondaryFilter == null && bothAny) secondaryFilter = mainFilter

    def builder = DensityMaps.builder(mainFilter).type(types[s.densityType]).radius(s.radius as double)
    if (secondaryFilter != null) {
        String label = secondary == 'Positive (inc. 1+, 2+, 3+)' ? 'Positive' : classLabel(secondary)
        if (bothAny) label = 'Density'
        if (!(s.mainClass in ['Any or none', 'Any class (exclude unclassified)']) &&
            !(!isPercent && secondary == s.mainClass)) label = classLabel(s.mainClass) + ': ' + label
        builder.addDensities(label, secondaryFilter)
    }

    def colorMap = s.colormap == null ? ColorMaps.getDefaultColorMap() :
        ColorMaps.getColorMaps().values().find { it.getName().equalsIgnoreCase(s.colormap) }
    if (colorMap == null) throw new IllegalArgumentException("Unknown colormap: ${s.colormap}")
    def server = builder.buildServer(imageData)
    try {
        int lastBand = server.nChannels() - 1
        int alphaBand = server.getChannel(lastBand).getName() == DensityMaps.CHANNEL_ALL_OBJECTS ? lastBand : -1
        double colorMin = s.colorMin
        double colorMax = s.colorMax
        double opacityMin = s.opacityMin
        double opacityMax = s.opacityMax
        double densityMax = 0.0
        if (s.colorAuto || s.opacityAuto || needThreshold) {
            // GUI scans every nonempty level-0 tile and considers strictly positive samples.
            double[] maxima = new double[server.nChannels()]
            Arrays.fill(maxima, Double.NEGATIVE_INFINITY)
            for (tile in server.getTileRequestManager().getTileRequestsForLevel(0)) {
                if (Thread.currentThread().isInterrupted()) throw new InterruptedException('Density-map scan interrupted')
                def region = tile.getRegionRequest()
                if (server.isEmptyRegion(region)) continue
                def img = server.readRegion(region)
                if (img == null) continue
                for (int band = 0; band < maxima.length; band++) {
                    float[] pixels = img.getRaster().getSamples(0, 0, img.getWidth(), img.getHeight(), band, (float[])null)
                    for (float value : pixels) {
                        if (!Float.isNaN(value) && value > 0 && value > maxima[band]) maxima[band] = value
                        if (band == 0 && value > densityMax && Float.isFinite(value)) densityMax = value
                    }
                }
            }
            if (s.colorAuto) {
                colorMin = 0.0
                colorMax = maxima[0] <= 0 ? 1.0 : maxima[0]
            }
            if (s.opacityAuto) {
                opacityMin = 1e-6
                opacityMax = Math.max(opacityMin, maxima[Math.max(alphaBand, 0)])
            }
        }
        def colorModel = ColorModels.createColorModelBuilder(
            ColorModels.createBand(colorMap.getName(), 0, colorMin, colorMax),
            ColorModels.createBand(null, alphaBand, opacityMin, opacityMax, s.gamma as double))
        builder.colorModel(colorModel)
        return [builder: builder, server: server, densityMax: densityMax]
    } catch (Exception e) {
        server.close()
        throw e
    }
}

class CurrentImagePipeline {
    private static final org.slf4j.Logger LOG = org.slf4j.LoggerFactory.getLogger(CurrentImagePipeline)

    void run(imageData, project, Map c) {
        if (imageData == null || project == null)
            throw new IllegalStateException('Open the image in its QuPath project first.')
        def entry = project.getEntry(imageData)
        if (entry == null)
            throw new IllegalStateException('The current image is not an entry in the current project.')
        String imageLabel = entry.getImageName()
        def logStep = { String name -> LOG.info("[Pipeline | ${imageLabel}] ${name}") }
        logStep('Checking image, annotation and classifier settings.')
        if (c.batchSize < 1) throw new IllegalArgumentException("Batch size must be positive.")
        if (c.fapOnly) {
            runFapOnly(imageData, project, entry, c, logStep)
            return
        }
        if (!c.nuclearRunx2Channel)
            throw new IllegalArgumentException('Confirm nuclearRunx2Channel in the settings before running.')
        if (c.instansegThreads < 1 || !(c.measurementThreads in 1..4))
            throw new IllegalArgumentException('Use positive batch size and InstanSeg threads, and 1–4 measurement threads.')
        if (c.pixelSizeMicrons != 1.0)
            throw new IllegalArgumentException('The supplied cleanup rule and classifiers require 1.00 micrometers per pixel.')

        def server = imageData.getServer()
        def hierarchy = imageData.getHierarchy()
        if (server.isRGB() || !server.getPixelCalibration().hasPixelSizeMicrons())
            throw new IllegalArgumentException('A multichannel fluorescence image with micrometer calibration is required.')
        def matches = hierarchy.getAnnotationObjects().findAll { it.getName() == c.annotationName }
        if (matches.size() != 1)
            throw new IllegalArgumentException("Expected exactly one annotation named '${c.annotationName}'; found ${matches.size()}.")
        def parent = matches[0]
        if (parent.getROI() == null || !parent.getROI().isArea() || parent.getROI().isEmpty())
            throw new IllegalArgumentException('ForDetection must have a nonempty area ROI.')
        // InstanSeg replaces child objects. Require a clean annotation rather than overwrite an existing analysis.
        if (parent.hasChildObjects())
            throw new IllegalStateException('ForDetection already has child objects. Use a clean annotation before running this pipeline.')
        if (!Files.isDirectory(Path.of(c.modelPath)))
            throw new IllegalArgumentException("InstanSeg model folder not found: ${c.modelPath}")

        List<String> channelNames = server.getMetadata().getChannels().collect { it.getName() }
        def needed = (c.inputChannels + c.roiFullFeatures + c.roiMeanOnly + ['DAPI', c.nuclearRunx2Channel]).unique()
        needed.each { name ->
            if (channelNames.count { it == name } != 1)
                throw new IllegalArgumentException("Expected exactly one channel named '${name}'. Image channels: ${channelNames}")
        }
        def anuclear = project.getObjectClassifiers().get(c.anuclearClassifier)
        def fap = project.getObjectClassifiers().get(c.fapClassifier)
        if (anuclear == null || fap == null)
            throw new IllegalArgumentException("Project must contain classifiers '${c.anuclearClassifier}' and '${c.fapClassifier}'.")
        Class instansegClass = Class.forName('qupath.ext.instanseg.core.InstanSeg')
        String imageName = server.getMetadata().getName()
        String dapiKey = measurementName('ROI', 'DAPI', c.pixelSizeMicrons as double, 'Mean')
        def selection = hierarchy.getSelectionModel()
        String stage = 'InstanSeg'
        List<PathObject> detections = null
        int retainedCount = 0
        long start = System.nanoTime()
        logStep("Detecting cells in ${c.annotationName} with InstanSeg.")
        try {
            clearTiles(server)
            selection.setSelectedObject(parent)
            def segmentation = instansegClass.builder()
                .modelPath(c.modelPath).device(c.device)
                .inputChannels(c.inputChannels.collect { ColorTransforms.createChannelExtractor(it) })
                .outputChannels().tileDims(512).interTilePadding(16)
                .nThreads(c.instansegThreads as int).makeMeasurements(false)
                .randomColors(false).outputType('Default').build()
            def result = segmentation.detectObjects(imageData, [parent])
            segmentation = null
            if (result == null || result.wasInterrupted() || result.nTilesFailed() > 0 || result.nTilesProcessed() == 0)
                throw new IllegalStateException("InstanSeg failed, was interrupted, or processed no tiles: ${result}")
            result = null
            detections = descendants(parent)
            int originalCount = detections.size()
            if (originalCount == 0)
                throw new IllegalStateException('InstanSeg produced no detections in ForDetection.')
            LOG.info("[Pipeline] InstanSeg: ${originalCount} detections.")
            clearTiles(server)

            stage = 'DAPI mean intensity'
            measure(imageData, detections, ['DAPI'], 'ROI', false, c, channelNames)
            stage = 'Anuclear classification'
            logStep('Classifying detections with Anuclear.')
            classify(imageData, detections, anuclear, false, c.batchSize as int)
            anuclear = null
            stage = 'Anuclear removal'
            logStep('Removing exact Anuclear matches.')
            int nAnuclear = removeMatching(hierarchy, detections) {
                it.getPathClass() == PathClass.fromString('Anuclear')
            }
            reportRemoval(imageName, 'Anuclear', nAnuclear, originalCount)

            stage = 'Unmeasurable detection removal'
            logStep('Removing remaining detections with missing or NaN DAPI mean.')
            int nUnmeasurable = removeMatching(hierarchy, detections) {
                Double.isNaN(it.getMeasurementList().get(dapiKey))
            }
            reportRemoval(imageName, 'Missing/NaN DAPI (after Anuclear removal)', nUnmeasurable, originalCount)
            reportRemoval(imageName, 'Total removed', nAnuclear + nUnmeasurable, originalCount)
            LOG.info("[Pipeline] Remaining: ${detections.size()} / ${originalCount}.")
            saveCounts(parent, originalCount, nAnuclear, nUnmeasurable)
            clearTiles(server)
            if (detections.isEmpty()) {
                recordFap(parent, [evaluated: 0, skipped: 0])
                LOG.info('[Pipeline] No remaining detections; marker measurements and FAP classification skipped.')
            } else {
                stage = 'Whole-cell marker intensities'
                def roiChannels = (c.roiFullFeatures + c.roiMeanOnly).unique()
                // Read and mask each cell once. Retain only the requested features for mean-only markers.
                def meanOnly = c.roiMeanOnly - c.roiFullFeatures
                measure(imageData, detections, roiChannels, 'ROI', true, c, channelNames, meanOnly)
                stage = 'Nuclear RUNX2 intensities'
                measure(imageData, detections, [c.nuclearRunx2Channel], 'NUCLEUS', true, c, channelNames)
                stage = 'Shape measurements'
                logStep('Measuring cell and nuclear shape.')
                forEachBatch(detections, c.batchSize as int) { batch ->
                    qupath.lib.scripting.QP.addShapeMeasurements(imageData, batch,
                        'AREA', 'CIRCULARITY', 'MAX_DIAMETER', 'MIN_DIAMETER', 'NUCLEUS_CELL_RATIO')
                }
                stage = 'FAP classification'
                logStep("Applying ${c.fapClassifier} to ${detections.size()} retained detections.")
                recordFap(parent, classify(imageData, detections, fap, true, c.batchSize as int))
                fap = null
            }
            retainedCount = detections.size()
        } catch (Exception e) {
            LOG.error("[Pipeline] STOPPED during ${stage}: ${e.getMessage()}. Partial results remain in the current image.")
            throw e
        } finally {
            selection.clearSelection()
            selection.setSelectedObject(parent)
            clearTiles(server)
            if (detections != null) detections.clear()
            hierarchy.fireHierarchyChangedEvent(this)
        }

        LOG.info(String.format(Locale.US, '[Pipeline] Detection and measurement complete: %d retained detections, %.1f minutes.',
            retainedCount, (System.nanoTime() - start) / 6e10))
    }

    static void saveSuccessfulImage(project, entry, imageData) {
        if (Thread.currentThread().isInterrupted())
            throw new InterruptedException('Save skipped because the pipeline was interrupted')
        if (entry == null || project.getEntry(imageData) != entry)
            throw new IllegalStateException('Image entry association changed; save skipped.')
        entry.saveImageData(imageData)
    }

    static List<PathObject> descendants(parent) {
        List<PathObject> found = new ArrayList<>()
        PathObjectTools.getDescendantObjects(parent, found, qupath.lib.objects.PathDetectionObject)
        return found
    }

    static String measurementName(String region, String channel, double pixelSize, String feature) {
        String prefix = region == 'NUCLEUS' ? 'Nucleus' : 'ROI'
        return String.format('%s: %.2f %s per pixel: %s: %s', prefix, pixelSize,
            GeneralTools.micrometerSymbol(), channel, feature)
    }

    static void forEachBatch(List objects, int batchSize, Closure action) {
        for (int from = 0; from < objects.size(); from += batchSize) {
            if (Thread.currentThread().isInterrupted()) throw new InterruptedException('Pipeline interrupted')
            action(objects.subList(from, Math.min(from + batchSize, objects.size())))
        }
    }

    static void measure(imageData, List objects, List channels, String region, boolean full, Map c, List channelNames, List meanOnly = []) {
        Map params = [pixelSizeMicrons: c.pixelSizeMicrons, region: region, tileSizeMicrons: 25.0,
            doMean: true, doStdDev: full, doMinMax: full, doMedian: false, doHaralick: false,
            haralickDistance: 1, haralickBins: 32]
        channelNames.eachWithIndex { name, i -> params["channel${i + 1}".toString()] = channels.contains(name) }
        String json = GsonTools.getInstance().toJson(params)
        String label = "${region} ${channels}".toString()
        String note = meanOnly ? "; mean only retained for ${meanOnly}" : ''
        LOG.info("[Pipeline] Measuring ${label} (${objects.size()} detections${note}).")
        String[] omit = meanOnly.collectMany { channel ->
            ['Std.dev.', 'Min', 'Max'].collect { measurementName(region, channel, c.pixelSizeMicrons as double, it) }
        } as String[]
        try {
            new StreamingIntensityPass().measure(imageData, objects, json, label, c.measurementThreads as int, omit)
            imageData.getHierarchy().fireObjectMeasurementsChangedEvent(CurrentImagePipeline, objects)
        } finally {
            clearTiles(imageData.getServer())
        }
    }

    static Map classify(imageData, List objects, classifier, boolean requireFeatures, int batchSize) {
        // Respect the classifier's supported object types while limiting it to this pipeline's detections.
        Map<String, Integer> totals = new TreeMap<>()
        int skipped = 0
        Set compatible = new HashSet(classifier.getCompatibleObjects(imageData))
        try {
            int unsupported = objects.count { !compatible.contains(it) }
            if (unsupported > 0)
                throw new IllegalStateException("Classifier does not support ${unsupported} pipeline detections.")
            forEachBatch(objects, batchSize) { batch ->
                def missing = requireFeatures ? classifier.getMissingFeatures(imageData, batch).findAll { k,v -> v > 0 } : [:]
                if (missing.isEmpty()) {
                    classifier.classifyObjects(imageData, batch, true)
                } else {
                    missing.each { k, v -> totals[k] = (totals[k] ?: 0) + v }
                    // Use the classifier's own feature check; a reported feature need not be a raw measurement name.
                    skipped += classifyComplete(imageData, classifier, batch, missing)
                }
            }
            imageData.getHierarchy().fireObjectClassificationsChangedEvent(CurrentImagePipeline, objects)
        } finally {
            compatible.clear()
        }
        if (requireFeatures) {
            LOG.info("[FAP] ${objects.size()-skipped} submitted for classification; ${skipped} retained without a FAP result.")
            if (totals) LOG.warn("[FAP warning] Missing features (affected detections per feature): ${totals}")
        }
        return [evaluated: objects.size()-skipped, skipped: skipped]
    }

    static int classifyComplete(data, classifier, List batch, Map missing) {
        if (Thread.currentThread().isInterrupted()) throw new InterruptedException('FAP classification interrupted')
        if (missing.isEmpty()) {
            classifier.classifyObjects(data, batch, true)
            return 0
        }
        if (batch.size() == 1 || missing.values().any { it == batch.size() }) {
            batch.each { it.setPathClass(null) }
            return batch.size()
        }
        int mid = batch.size().intdiv(2)
        int skipped = 0
        for (def part in [batch.subList(0, mid), batch.subList(mid, batch.size())]) {
            skipped += classifyComplete(data, classifier, part, classifier.getMissingFeatures(data, part).findAll { k,v -> v > 0 })
        }
        return skipped
    }

    static void recordFap(parent, Map counts) {
        def m = parent.getMeasurementList()
        m.put('Pipeline: FAP evaluated', counts.evaluated)
        m.put('Pipeline: FAP skipped missing features', counts.skipped)
        m.close()
    }

    static void runFapOnly(data, project, entry, Map c, Closure logStep) {
        def parents = data.getHierarchy().getAnnotationObjects().findAll { it.getName() == c.annotationName }
        if (parents.size() != 1) throw new IllegalStateException('FAP-only requires exactly one ForDetection annotation.')
        def parent = parents[0]
        def objects = descendants(parent)
        if (objects.isEmpty() || parent.getMeasurementList().get('Pipeline: Retained detections') != objects.size())
            throw new IllegalStateException('Retained detection count does not match saved cleanup statistics. FAP-only stopped.')
        String marker = measurementName('ROI', 'FAP', c.pixelSizeMicrons as double, 'Mean')
        if (!objects.any { it.getMeasurementList().containsKey(marker) })
            throw new IllegalStateException("No retained detection has ${marker}; check that measurements finished.")
        def classifier = project.getObjectClassifiers().get(c.fapClassifier)
        if (!classifier) throw new IllegalStateException("Missing classifier: ${c.fapClassifier}")
        logStep("FAP only: applying ${c.fapClassifier} to ${objects.size()} previously measured detections.")
        recordFap(parent, classify(data, objects, classifier, true, c.batchSize as int))
        data.getHierarchy().fireObjectMeasurementsChangedEvent(CurrentImagePipeline, [parent])
        logStep('FAP-only run complete.')
    }

    static int removeMatching(hierarchy, List objects, Closure predicate) {
        List removed = objects.findAll(predicate)
        int count = removed.size()
        if (count > 0) {
            hierarchy.removeObjects(removed, true)
            Set removedSet = new HashSet(removed)
            objects.removeIf { removedSet.contains(it) }
            removedSet.clear()
        }
        removed.clear()
        return count
    }

    static void reportRemoval(String imageName, String label, int removed, int originalCount) {
        LOG.info(String.format(Locale.US, '[Cleanup] %s | %s: %d / %d (%.2f%% of initial detections)',
            imageName, label, removed, originalCount, originalCount == 0 ? 0.0 : 100.0 * removed / originalCount))
    }

    static void saveCounts(parent, int initial, int anuclear, int unmeasurable) {
        def m = parent.getMeasurementList()
        m.put('Pipeline: Initial detections', initial)
        m.put('Pipeline: Removed Anuclear', anuclear)
        m.put('Pipeline: Removed unmeasurable DAPI', unmeasurable)
        m.put('Pipeline: Removed total', anuclear + unmeasurable)
        m.put('Pipeline: Retained detections', initial - anuclear - unmeasurable)
        m.put('Pipeline: Removed Anuclear %', initial == 0 ? 0.0 : 100.0 * anuclear / initial)
        m.put('Pipeline: Removed unmeasurable DAPI %', initial == 0 ? 0.0 : 100.0 * unmeasurable / initial)
        m.put('Pipeline: Removed total %', initial == 0 ? 0.0 : 100.0 * (anuclear + unmeasurable) / initial)
        m.close()
    }

    static void clearTiles(server) {
        QuPathGUI.getInstance()?.getImageRegionStore()?.clearCacheForServer(server)
    }
}


// Use QuPath's own per-object measurement task, without repeatedly launching its GUI plugin.
@CompileStatic
class StreamingIntensityPass extends IntensityFeaturesPlugin {
    private String[] discard

    void measure(ImageData<BufferedImage> data, List<PathObject> objects, String json, String label, int workers, String[] omit) {
        discard = omit
        if (!parseArgument(data, json)) throw new IllegalArgumentException("Invalid intensity settings: ${label}")
        int total = objects.size()
        if (!total) return
        int n = Math.min(workers, total)
        int chunk = Math.min(128, Math.max(1, total.intdiv(n * 4)))
        AtomicInteger next = new AtomicInteger()
        if (n == 1) {
            work(data, objects, next, chunk, label)
        } else {
            ExecutorService pool = Executors.newFixedThreadPool(n)
            CompletionService<Void> completed = new ExecutorCompletionService<Void>(pool)
            try {
                for (int i = 0; i < n; i++) completed.submit({ ->
                    work(data, objects, next, chunk, label)
                    return null
                } as Callable<Void>)
                for (int i = 0; i < n; i++) completed.take().get()
            } finally {
                pool.shutdownNow()
                // Do not return (or permit a save) while a worker can still modify measurements.
                boolean interrupted = false
                while (!pool.isTerminated()) {
                    try { pool.awaitTermination(1, TimeUnit.SECONDS) }
                    catch (InterruptedException ignored) { interrupted = true }
                }
                if (interrupted) Thread.currentThread().interrupt()
            }
        }
        if (Thread.currentThread().isInterrupted()) throw new InterruptedException("Interrupted: ${label}")
    }

    private void work(ImageData<BufferedImage> data, List<PathObject> objects, AtomicInteger next,
                      int chunk, String label) {
        int total = objects.size()
        List<Runnable> tasks = new ArrayList<>(1)
        for (int from = next.getAndAdd(chunk); from < total; from = next.getAndAdd(chunk)) {
            int end = Math.min(from + chunk, total)
            for (int i = from; i < end; i++) {
                if (Thread.currentThread().isInterrupted()) throw new InterruptedException("Interrupted: ${label}")
                addRunnableTasks(data, objects.get(i), tasks)
                for (Runnable task : tasks) task.run()
                tasks.clear()
                if (discard.length > 0) {
                    def m = objects.get(i).getMeasurementList()
                    for (String key : discard) m.remove(key)
                    m.close()
                }
            }
        }
    }
}

@CompileStatic
class RegionalFapIntensity {
    static final String NAME = 'FAP: Mean pixel intensity (native resolution)'

    static void measure(ImageData<BufferedImage> data, Collection<PathObject> selected = null) {
        def server = data.getServer()
        def channels = server.getMetadata().getChannels()*.getName()
        if (channels.count('FAP') != 1)
            throw new IllegalArgumentException("Expected exactly one FAP image channel, found ${channels}.")
        int band = channels.indexOf('FAP')
        Collection<PathObject> regions = selected != null ? selected : data.getHierarchy().getAnnotationObjects().findAll { it.getROI()?.isArea() }
        if (regions.isEmpty()) throw new IllegalStateException('No area annotations to measure.')
        def logger = org.slf4j.LoggerFactory.getLogger(RegionalFapIntensity)
        logger.info("[Pipeline] Measuring native-resolution FAP pixels in ${regions.size()} area annotations.")
        // Source regions and their _FAP copies share ROIs during a full run.
        Map<qupath.lib.roi.interfaces.ROI, Double> means = new IdentityHashMap<>()
        for (def region : regions) {
            def roi = region.getROI()
            if (!means.containsKey(roi)) means.put(roi, meanForRegion(server, roi, band))
        }
        for (def region : regions) {
            def measurements = region.getMeasurementList()
            measurements.put(NAME, means.get(region.getROI()))
            measurements.close()
        }
        if (selected == null) data.getHierarchy().fireObjectMeasurementsChangedEvent(RegionalFapIntensity, regions)
    }

    static double meanForRegion(qupath.lib.images.servers.ImageServer<BufferedImage> server,
                                        qupath.lib.roi.interfaces.ROI roi, int band) {
        def shape = roi.getShape()
        def bounds = shape.getBounds().intersection(new java.awt.Rectangle(server.getWidth(), server.getHeight()))
        int tileSize = 512
        def mask = new BufferedImage(tileSize, tileSize, BufferedImage.TYPE_BYTE_GRAY)
        double[] samples = new double[tileSize]
        int[] selected = new int[tileSize]
        long count = 0L
        double sum = 0d
        for (int y = bounds.@y; y < bounds.@y + bounds.@height; y += tileSize) {
            int height = Math.min(tileSize, bounds.@y + bounds.@height - y)
            for (int x = bounds.@x; x < bounds.@x + bounds.@width; x += tileSize) {
                if (Thread.currentThread().isInterrupted()) throw new InterruptedException()
                int width = Math.min(tileSize, bounds.@x + bounds.@width - x)
                if (!shape.intersects(x, y, width, height)) continue
                boolean wholeTile = shape.contains(x, y, width, height)
                if (!wholeTile) {
                    def g = mask.createGraphics()
                    try {
                        g.setColor(java.awt.Color.BLACK)
                        g.fillRect(0, 0, width, height)
                        g.translate(-x, -y)
                        g.setColor(java.awt.Color.WHITE)
                        g.fill(shape)
                    } finally {
                        g.dispose()
                    }
                }
                def request = qupath.lib.regions.RegionRequest.createInstance(server.getPath(), 1d,
                    x, y, width, height, roi.getZ(), roi.getT())
                def image = server.readRegion(request)
                if (image == null || image.width != width || image.height != height)
                    throw new IOException("Incomplete FAP pixel read for ${request}")
                def raster = image.getRaster()
                for (int row = 0; row < height; row++) {
                    raster.getSamples(0, row, width, 1, band, samples)
                    if (!wholeTile) mask.raster.getSamples(0, row, width, 1, 0, selected)
                    for (int col = 0; col < width; col++) {
                        if ((wholeTile || selected[col] != 0) && Double.isFinite(samples[col])) {
                            sum += samples[col]
                            count++
                        }
                    }
                }
            }
        }
        return count == 0L ? Double.NaN : sum / count
    }
}

