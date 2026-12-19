# 1p research (s92, research agent): CloudCompare Compass objects through pycc

Sources: CC = github.com/CloudCompare/CloudCompare tag v2.14.0, `plugins/core/Standard/qCompass/{src,include}`;
PR = github.com/tmontaigu/CloudCompare-PythonRuntime master `wrapper/` (strings checked against the installed
`plugins/PythonRuntime.dll`). Nothing below was run inside CloudCompare (UNVERIFIED at run time).

## 1. Storage in the DB tree
- **Fit plane**: `ccFitPlane : ccPlane, ccMeasurement` (ccFitPlane.h L29-31); metadata `ccCompassType="FitPlane"`
  (ccFitPlane.cpp L27); name `"%02d/%03d"` = (int) dip / dipdir (L38-40); updateAttributes (L91-100) writes FLOAT
  metadata `Cx Cy Cz`, `Nx Ny Nz` (Nz > 0), `Strike` (RHR), `Dip`, `DipDir`, `RMS`, `Radius`.
- **Trace**: `ccTrace : ccPolyline, ccMeasurement` (ccTrace.h L56-58); name "Trace" (ccTraceTool.cpp L63); metadata
  `class_name`, `plugin_name="Compass"`, `ccCompassType="Trace"` (ccTrace.cpp L29-31), `search_r` (float L124),
  `cost_function` (int L125), `waypoints` (QString, comma-separated point indices of the host cloud, L290-302).
  Fitted plane (ccTrace::fitPlane L925-997, rejected below min_planarity or on the surface-effect test): map mode ->
  plane child of the trace; compass mode -> trace hidden child of the plane (ccTraceTool.cpp L212-234).
- **GeoObject**: ccHObject, `ccCompassType="GeoObject"` / `"GeoObjectSS"`, `GID` (ccGeoObject.cpp L72-73); child folders
  "Interior" (GeoInterior), "Upper Boundary" (GeoUpperBoundary), "Lower Boundary" (GeoLowerBoundary) (L313-361).
- **Lineation**: `ccCompassType="Lineation"`, double `Sx..Ez`, float `Trend Plunge Length` (ccLineation.cpp L36, L84-90).
- Saved as plain ccPlane / ccPolyline / ccHObject + metadata; ccCompass::tryLoading (ccCompass.cpp L343, L437-520)
  converts them back when Compass starts.

## 2. Export to CSV (ccCompassExport.cpp SaveCSV L642): `<base>_planes.csv`, `<base>_traces.csv` (L660-661)
- planes: `Name,Strike,Dip,Dip_Dir,Cx,Cy,Cz,Nx,Ny,Nz,Sample_Radius,RMS,Gx,Gy,Gz,Length` (FitPlane rows L78-94,
  Length = max(XWidth, YWidth)); other ccPlane rows: `NA,UNK` radius / RMS, no Length (L117-131); no point cloud in
  the project -> Gx Gy Gz missing (ragged rows). Names = dotted hierarchy path (L46).
- traces: `Name,Trace_id,Point_id,Start_x,Start_y,Start_z,End_x,End_y,End_z,Cost,Cost_Mode`, one row per segment,
  global coordinates (L185-201).
- lineations `Name,Sx,Sy,Sz,Ex,Ey,Ez,Trend,Plunge,Length`; thickness `...,Thickness`.

## 3. pycc bindings
- get/has/set/removeMetaData bound on ccObject (PR qcc_db/ccObject.cpp L145-178; local pycc.pyi is out of date).
- getClassID NOT bound (commented L124); isKindOf not bound.
- ccHObject getChildrenNumber / getChild / getParent / find bound; ccPlane getXWidth / getYWidth / getCenter /
  getEquation, getNormal (ccPlanarEntityInterface), getTransformation (ccGenericPrimitive); ccPolyline isClosed,
  getPoint (size() UNVERIFIED, DSEPy's rockfall_cc already calls it).
- **Blocker A** (inferred from pybind11 type_caster_base.h L1502-1514): Compass classes are not registered in pybind11,
  so while Compass is loaded a ccFitPlane / ccTrace comes back as plain ccHObject (no getNormal / getPoint). In a
  reopened project before Compass starts, they are ordinary ccPlane / ccPolyline.
- **Blocker B**: the QVariant caster (PR casters.h L128-165) has no QMetaType::Float -> getMetaData("Dip"/"Cx"/...)
  raises RuntimeError. Readable: ccCompassType, waypoints, class_name, cost_function, GID, lineation Sx..Ez.

## 4. Ways around
1. Tree walk by `ccCompassType` + name; geometry only when typed as ccPlane / ccPolyline; else dip / dipdir from the
   name (integers).
2. Compass 'Export to CSV' files read by DSEPy (full precision, plane Length, traces in global coordinates;
   parse by header, allow the missing Gx-Gz).
3. Traces: `waypoints` indices into the host cloud (clicked points only, not the least-cost path).
A 5-line pycc probe on a real Compass project would confirm A and B.
