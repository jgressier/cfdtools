# Changelog & Release Notes

## Upgrading

To upgrade to the latest version of `cfdtools` use `pip`:

```bash
pip install cfdtools --upgrade
```

You can determine your currently installed version using this command:

```bash
pip show cfdtools
```

## Versions

### Unreleased

#### new

- new `cfdtools.mpi` package: MPI-ready communication and partitioning
  building blocks with a dependency-free serial fallback
- read quadratic (P2) meshes in the CGNS and GMSH readers, with a new
  `exclude_center_points` option and a cross-format consistency test
- extend extrusion to quadratic elements (quad9 -> hexa27), with a
  dedicated documentation page
- new `vtkdiag` command line: detailed diagnostics of a VTK mesh, with
  optional volume-ratio output and data return
- add `vtkMesh.merge_duplicate_points`: merge duplicated points of the
  wrapped pyvista grid (exact or tolerance-based), as in the ParaView
  CleanToGrid filter, to assemble partitioned (pvtu) meshes
- add a multiblock face-connectivity builder, with tabular progress logging
  and a cube benchmark selecting `legacy`, `mono`, or `multi` implementations
  and an explicit list of block counts

#### changes

- share the face-candidate grouping kernel between monoblock and multiblock
  connectivity, preallocate monoblock candidates, and prevent pending faces
  from retaining complete multiblock candidate arrays; progressively release
  final assembly fragments, write them directly in final sorted positions,
  and bound non-manifold validation temporaries; expose block grouping, final
  assembly, and validation phases to `mprof`
- modernize GitHub Actions to `actions/checkout@v5` and
  `actions/setup-python@v6`, removing the Node.js 20 runtime deprecation
- expand the test matrix through Python 3.14 while retaining legacy Python
  versions on compatible runners
- cache pip dependencies, restrict workflow permissions to repository reads,
  and cancel superseded CI runs
- build PyPI distributions with Python 3.11
- migrate Makefile and CI from poetry to plain pip/pyproject metadata

#### fix

- exclude archived `*.nogit` Python 2 sources from CI linting

### [0.6.0](https://pypi.org/project/cfdtools/) (2025-04-14)

#### new

- new IC3 v4 format based on hdf5, additional command line writer
- new `zconvolution`to vtkMesh object able to compute average or fourier modes of an extruded mesh
- add tetra, prism and pyra to GMSH format reader

#### changes

- `vtkList.read` with reorder has a new verbose tolerance

#### fix

- vtk.plot() function

### [0.5.4](https://pypi.org/project/cfdtools/) (2024-02-06)

#### fix

- avoid failure if pyvista missing (when not necessary)
- `probes.data`: handle unexpected multiple lines in coordinate files

### [0.5.3](https://pypi.org/project/cfdtools/) (2024-01-15)

#### new

- new log info
- experimental: new hdf5 based IC3 format

#### fix

- probes.data: propagation of prefix to read data when computing new variable
- ic3probe_plotline: data parameter was only reading one letter

### [0.5.2](https://pypi.org/project/cfdtools/) (2023-08-30)

#### new

- dump dataSet and dataSetList to hdf5, with version number
- option to write XDMF descriptor while dumping vtkMesh, vtkList or DataSetList

#### fix

- some data files were missing when reading vtk files through vtkList
- wrong zero-mode in Fourier decomposation (dataSet_spectrum)

### [0.5.1](https://pypi.org/project/cfdtools/) (2023-08-01)

#### new

- vtkMesh: import from hdf5 file (from dumped dataSet or dataSetList)
- new `vtkpack` command line tool: creates a hdf5 file from a list of vtk/vtu files

### [0.5.0](https://pypi.org/project/cfdtools/) (2023-07-25)

#### new

- Legendre polynomial extrapolation (development)
- DataSet and DataSetList classes
- read list of vtk files to DataSetList
- dump DataSetList as hdf5 file
- new `vtkbrief` command line tool

#### fix

- `ic3brief` no longer needs `--fmt IC3` for any file extension

### [0.4.2](https://pypi.org/project/cfdtools/) (2023-04-05)

#### new

- cgns import (hdf5 direct reader) (validated from icem and autogrid)
- extrusion of 2D mesh
- `cfdwrite_vtk` command line
- new option `--extrude n` to command lines
- new option `--scale x y z` to command lines

### [0.3.3](https://pypi.org/project/cfdtools/) (2023-03-13)

#### new

- internal structured 3D mesh `cfdtools.meshbase.simple.Cube`
- `cfdwritecube` command line
- support GMSH 2.x and 4.x as a reader
- `morph`function for meshbase object
- core: computation of face/node and face/cell connectivities from cell/node
- command `ic3probe_plotline`
- new common option `--outpath`
- export to vtk (not yet available as a command line)

#### changed

- new connectivities, boundary conditions marks

### [0.2.0](https://pypi.org/project/cfdtools/) (2022-03-22)

#### new

- command line `ic3brief` only section headers
- command line writers can remove date with `--remove-[cell/face/node]-data` options

#### changed

- ensure safe new names for writers to avoid deletion of read files

### [0.1.0](https://pypi.org/project/cfdtools/) (2022-03-11)

#### new

- command line `cfdwrite_ic3v2`, `cfdwrite_ic3v3`
- new `v3 IC3` writer

#### changed

- improve IC3 v2 and v3 with parameters and actual partition

### [0.0.2](https://pypi.org/project/cfdtools/) (2022-03-04)

#### new

- command line `cfdinfo`
- new `v2 IC3` writer

#### fixed

- v2 IC3 reader
