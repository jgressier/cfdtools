# Merging duplicated points

Partitioned meshes (`.pvtu`) store each partition in a separate `.vtu` file.
Reading a `.pvtu` concatenates all the pieces, but the points on partition
boundaries are **kept duplicated** — every partition carries its own copy of
the shared nodes.

`vtkMesh.merge_duplicate_points` merges points with identical coordinates,
producing a single grid — the equivalent of ParaView's
*CleanToGrid* "merge points" filter.

## API

```python
from cfdtools import vtk

vtkm = vtk.vtkMesh()
vtkm.read("snap.2000000.pvtu")
vtkm.merge_duplicate_points()
vtkm.write_data("snap.2000000.vtu")
```

`vtkMesh.merge_duplicate_points(tol=0.0)`

- **tol** (float, default `0.0`): merge tolerance. `0` merges only points
  with bitwise-identical coordinates. With `tol > 0`, coordinates are first
  rounded to a grid of spacing `tol`, so near-coincident points are merged
  as well.
- Returns the number of points removed (`0` if the grid has no duplicates).
