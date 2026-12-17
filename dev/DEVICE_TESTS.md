# Walks (agent walks report here; human-only steps collect in W-release, walked by the user before a PR)

## W-release (human steps, filled by the slices)
- **E1 facet export**
  1. Load a cloud with normals and run Steps 1-3 (cluster analysis).
  2. Tools > "Export Facets (DXF + CSV)..." is enabled (greyed before Step 3).
  3. Pick a folder, keep "Mesh of the facet points", Export: message "N facet(s) exported. CSV: <path>".
  4. Open facets.csv: one row per cluster facet; open one J_x_CL_y.dxf in CloudCompare: a mesh at the facet's place (also try AutoCAD/QGIS if at hand).
  5. Repeat with "Planar facet": flat polygons in the Settings facet shape.
- **E2 persistence facet export**
  1. Run Steps 1-3, Tools > Persistence..., tick "Export facets (DXF + CSV)", Calculate, pick a folder.
  2. The folder has persistence_facets.csv and one J_<family>_P_<plane>.dxf per row of persistence-report.txt.
  3. Open one DXF in CloudCompare or QGIS: the mesh sits on the persistence plane's points.
  4. Repeat with Family = one set: only that set is exported.
  5. Tick both export boxes: one folder prompt; report, histograms and facets all land there.
