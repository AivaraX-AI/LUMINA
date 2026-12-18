// QuPath script for an open brightfield image in a project with a TMA grid.
// Edit both labels before running once for each image. Existing cells are optional.
// Adapted from B. Isett's TMA crop and core-relative cell export workflow.
import qupath.lib.regions.RegionRequest
import qupath.lib.objects.PathObjects
import qupath.lib.io.GsonTools

def slide = 'Example'
def stain = 'he'   // he, cd8, ctnnb1, p38, phos_p38
assert slide ==~ /[A-Za-z0-9][A-Za-z0-9 _.-]*/
assert stain in ['he','cd8','ctnnb1','p38','phos_p38']
def server = getCurrentServer()
def dir = new File(buildFilePath(PROJECT_BASE_DIR, 'lumina', slide))
def images = new File(dir, 'core_tiffs')
def shapes = new File(dir, 'core_gjson')
images.mkdirs()
shapes.mkdirs()
def gson = GsonTools.getInstance(false)
for (core in getTMACoreList()) {
    if (Thread.currentThread().isInterrupted()) break
    if (core.isMissing() || core.getROI() == null) continue
    def label = core.getName()
    assert label ==~ /([A-Za-z]+-?[0-9]+|[0-9]+-?[A-Za-z]+)/
    def stem = slide + '_' + stain + '_' + label
    def image = new File(images, stem + '.tiff')
    def geo = new File(shapes, stem + '.geojson')
    if (image.exists() || geo.exists()) throw new IOException('Existing export for ' + stem)
    def request = RegionRequest.createInstance(server.getPath(), 1.0, core.getROI())
    if (request.getX() < 0 || request.getY() < 0 ||
        request.getX()+request.getWidth() > server.getWidth() ||
        request.getY()+request.getHeight() > server.getHeight()) {
        println 'Skipping out-of-bounds core ' + stem
        continue
    }
    // Use the actual integer crop origin, also for cells nested inside annotations.
    def exported = []
    def pending = new ArrayList(core.getChildObjects())
    while (!pending.isEmpty()) {
        def obj = pending.remove(pending.size()-1)
        pending.addAll(obj.getChildObjects())
        if (!obj.isCell() || obj.getROI() == null) continue
        def roi = obj.getROI().translate(-request.getX(), -request.getY())
        exported.add(PathObjects.createCellObject(roi, null, null, null))
    }
    writeImageRegion(server, request, image.getAbsolutePath())
    if (!exported.isEmpty()) {
        geo.withWriter('UTF-8') { writer -> gson.toJson(exported, writer) }
    }
    println stem + ' cells=' + exported.size() + ' origin=' + request.getX() + ',' + request.getY()
}
