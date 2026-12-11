from pathlib import Path

import numpy as np
import pytest
import pyvista as pv

import cfdtools.meshbase.simple as sm
import cfdtools.vtk._vtk as _vtk
from cfdtools.hdf5 import h5File
from cfdtools.vtk import vtkList, vtkMesh


def test_cube_vtk(builddir):
    filename = "cube.vtu"
    filepath = builddir / filename
    cube = sm.Cube(10, 10, 10)
    mesh = cube.export_mesh()
    vtkmesh = vtkMesh(mesh)
    vtkmesh.write_data(filepath)
    Path(filepath).unlink()


def test_vtkread(datadir):
    name = datadir / "cubemixed0000.vtu"
    vtkfile = vtkMesh()
    vtkfile.read(name)
    assert vtkfile.pyvista_grid.n_cells == 1000
    assert vtkfile.volumes().sum() == pytest.approx(1.0)


def test_vtkdump(datadir, builddir):
    vtkname = datadir / "cubemixed0000.vtu"
    hname = builddir / "cubemixed0000.cfdh5"
    vtkfile = vtkMesh()
    vtkfile.read(vtkname)
    name = vtkfile.dumphdf(hname, overwrite=True)
    assert name == str(hname)  # since overwrite
    h5file = h5File(name)
    h5file.open()
    # assert h5file.datatype in ('unsvtk', 'dataset')
    assert h5file.datatype in ('dataset')
    assert "mesh" in h5file["/"].keys()
    vtkfile.importhdfgroup(h5file["mesh"])
    assert vtkfile.pyvista_grid.n_cells == 1000
    assert vtkfile.volumes().sum() == pytest.approx(1.0)


@pytest.mark.parametrize('force_legacy_accessors', [False, True])
def test_vtk_extract_cells_preserves_mixed_cell_order(monkeypatch, force_legacy_accessors):
    points = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
            [2.0, 0.0, 1.0],
            [3.0, 0.0, 1.0],
            [3.0, 1.0, 1.0],
            [2.0, 1.0, 1.0],
        ]
    )
    grid = pv.UnstructuredGrid(
        {
            pv.CellType.TETRA: np.array([[0, 1, 2, 3]]),
            pv.CellType.HEXAHEDRON: np.array([[4, 5, 6, 7, 8, 9, 10, 11]]),
        },
        points,
    )
    vtkmesh = vtkMesh(pvmesh=grid)
    if force_legacy_accessors:
        monkeypatch.setattr(_vtk, '_HAS_CELL_ARRAY_ACCESSORS', False)
    extracted = vtkmesh.vtk_extract_cells([1, 0]).pyvista_grid

    assert extracted.n_cells == 2
    assert np.array_equal(extracted.celltypes, [pv.CellType.HEXAHEDRON, pv.CellType.TETRA])
    assert [extracted.get_cell(i).n_points for i in range(2)] == [8, 4]
    assert np.array_equal(extracted.points, points[[*range(4, 12), *range(4)]])


def test_vtkdiag_generated_cube_returns_uniform_fields():
    mesh = sm.Cube(3, 3, 3).export_mesh()
    vtkmesh = vtkMesh(mesh)
    vtkmesh.pyvista_grid.cell_data['original'] = np.arange(mesh.ncell)

    diagnosed = vtkmesh.diag(data=True)

    assert isinstance(diagnosed, vtkMesh)
    assert 'original' in vtkmesh.pyvista_grid.cell_data
    assert 'original' not in diagnosed.pyvista_grid.cell_data
    assert set(diagnosed.pyvista_grid.cell_data) == {'C_Volume', 'C_FaceVR', 'C_EdgeVR', 'C_NodeVR'}
    assert set(diagnosed.pyvista_grid.point_data) == {'P_FaceVR', 'P_EdgeVR', 'P_NodeVR'}
    assert np.allclose(diagnosed.pyvista_grid.cell_data['C_Volume'], 1.0 / 27.0)
    for name in ('C_FaceVR', 'C_EdgeVR', 'C_NodeVR'):
        assert np.allclose(diagnosed.pyvista_grid.cell_data[name], 1.0)
    for name in ('P_FaceVR', 'P_EdgeVR', 'P_NodeVR'):
        assert np.allclose(diagnosed.pyvista_grid.point_data[name], 1.0)


def test_vtkdiag_morphed_cube_returns_expected_volume_ratios():
    cube = sm.Cube(4, 3, 2)
    mesh = cube.export_mesh()
    mesh.morph(lambda x, y, z: (x**2, y, z))

    diagnosed = vtkMesh(mesh).diag(data=True).pyvista_grid

    expected_volumes = np.repeat(np.array([1.0, 3.0, 5.0, 7.0]) / 96.0, 6)
    expected_ratios = np.repeat(np.array([3.0, 3.0, 5.0 / 3.0, 7.0 / 5.0]), 6)
    assert np.allclose(diagnosed.cell_data['C_Volume'], expected_volumes)
    for name in ('C_FaceVR', 'C_EdgeVR', 'C_NodeVR'):
        assert np.allclose(diagnosed.cell_data[name], expected_ratios)


def test_vtkdiag_rejects_collapsed_cube():
    mesh = sm.Cube(2, 2, 2).export_mesh()
    mesh.morph(lambda x, y, z: (np.zeros_like(x), y, z))

    with pytest.raises(ValueError, match='non-positive or non-finite volumes'):
        vtkMesh(mesh).diag()


class Test_vtk_zconvolution:
    """Test the vtk_zconvolution function."""

    @pytest.fixture(autouse=True)
    def setup(self):
        cube = sm.Cube(10, 10, 10)
        mesh = cube.export_mesh()
        self.vtkmesh = vtkMesh(mesh)

        def var_u(xyz):
            dp = 2 * np.pi
            return 10 + 2 * np.sin(dp * xyz[:, 2]) + np.sin(2 * dp * xyz[:, 0])

        def var_p(xyz):
            dp = 2 * np.pi
            return 100 + np.sin(4 * dp * xyz[:, 2]) * np.sin(2 * dp * xyz[:, 2])

        xyz = self.vtkmesh.pyvista_grid.cell_centers().points
        self.vtkmesh.pyvista_grid.cell_data['U'] = var_u(xyz)
        self.vtkmesh.pyvista_grid.cell_data['P'] = var_p(xyz)

    def test_default(self):
        assert self.vtkmesh.ncell == 1000
        vtkslice = self.vtkmesh.vtk_zconvolution()
        assert vtkslice.ncell == 100
        assert len(vtkslice.pyvista_grid.point_data.keys()) == 0
        assert len(vtkslice.pyvista_grid.cell_data.keys()) == 2
        for name in ('U_avg', 'P_avg'):
            assert name in vtkslice.pyvista_grid.cell_data.keys()

    def test_rms(self):
        assert self.vtkmesh.ncell == 1000
        vtkslice = self.vtkmesh.vtk_zconvolution(rms=True)
        assert vtkslice.ncell == 100
        assert len(vtkslice.pyvista_grid.point_data.keys()) == 0
        assert len(vtkslice.pyvista_grid.cell_data.keys()) == 4
        for name in ('U_avg', 'U_rms', 'P_avg', 'P_rms'):
            assert name in vtkslice.pyvista_grid.cell_data.keys()

    def test_snapshot(self):
        assert self.vtkmesh.ncell == 1000
        vtkslice = self.vtkmesh.vtk_zconvolution(snapshot=True)
        assert vtkslice.ncell == 100
        assert len(vtkslice.pyvista_grid.point_data.keys()) == 0
        assert len(vtkslice.pyvista_grid.cell_data.keys()) == 4
        for name in ('U_avg', 'U', 'P_avg', 'P'):
            assert name in vtkslice.pyvista_grid.cell_data.keys()

    def test_fourier(self):
        assert self.vtkmesh.ncell == 1000
        vtkslice = self.vtkmesh.vtk_zconvolution(nmode=2, phase=True)
        assert vtkslice.ncell == 100
        assert len(vtkslice.pyvista_grid.point_data.keys()) == 0
        assert len(vtkslice.pyvista_grid.cell_data.keys()) == 10
        for name in ('U_avg', 'P_avg'):
            assert name in vtkslice.pyvista_grid.cell_data.keys()
        vtkslice.write_data("test_fourier.vtu")

    def test_select(self):
        assert self.vtkmesh.ncell == 1000
        vtkslice = self.vtkmesh.vtk_zconvolution(
            nmode=1, rms=True, snapshot=True, select={'U': 'no_avg', 'P': [{'nmode': 2}, 'phase']}
        )
        assert vtkslice.ncell == 100
        assert len(vtkslice.pyvista_grid.point_data.keys()) == 0
        assert len(vtkslice.pyvista_grid.cell_data.keys()) == 10
        names = ['U', 'U_k1', 'U_rms', 'P', 'P_avg', 'P_rms', 'P_k1', 'P_k2', 'P_k1_phase', 'P_k2_phase']
        assert sorted(names) == sorted(vtkslice.pyvista_grid.cell_data.keys())


def _concat_grids(*grids):
    """Concatenate grids, keeping duplicated points (as a pvtu reader does)."""
    points = np.concatenate([g.points for g in grids])
    celldict = {}
    offset = 0
    for g in grids:
        for ctype, cellco in g.cells_dict.items():
            celldict.setdefault(int(ctype), []).append(cellco + offset)
        offset += g.n_points
    return pv.UnstructuredGrid({t: np.concatenate(c, axis=0) for t, c in celldict.items()}, points)


def _split_cube():
    """2x2x2 cube grid split in two slabs sharing the x=0.5 face."""
    grid = vtkMesh(mesh=sm.Cube(2, 2, 2).export_mesh()).pyvista_grid
    return (grid, grid.extract_cells(list(range(4))), grid.extract_cells(list(range(4, 8))))


def test_merge_duplicate_points():
    ref, a, b = _split_cube()
    a.cell_data["P"] = np.arange(4)
    b.cell_data["P"] = np.arange(4, 8)
    grid = _concat_grids(a, b)
    grid.cell_data["P"] = np.concatenate([a.cell_data["P"], b.cell_data["P"]])
    vtkm = vtkMesh(pvmesh=grid)
    assert vtkm.merge_duplicate_points() == 9
    merged = vtkm.pyvista_grid
    assert merged.n_points == ref.n_points == 27
    assert merged.n_cells == ref.n_cells == 8
    assert np.allclose(np.sort(merged.points, axis=0), np.sort(ref.points, axis=0))
    assert np.array_equal(merged.cell_data["P"], np.arange(8))


def test_merge_duplicate_points_no_dups():
    grid = vtkMesh(mesh=sm.Cube(2, 2, 2).export_mesh()).pyvista_grid
    grid.point_data["T"] = np.arange(grid.n_points)
    vtkm = vtkMesh(pvmesh=grid)
    assert vtkm.merge_duplicate_points() == 0
    merged = vtkm.pyvista_grid
    assert merged.n_points == grid.n_points
    assert np.array_equal(merged.points, grid.points)
    assert np.array_equal(merged.point_data["T"], grid.point_data["T"])


def test_merge_duplicate_points_tolerance():
    points = np.array([[0.0, 0.0, 0.0], [1e-9, 0.0, 0.0], [1.0, 0.0, 0.0]])
    grid = pv.UnstructuredGrid({pv.CellType.TRIANGLE: np.array([[0, 1, 2]])}, points)
    vtkm = vtkMesh(pvmesh=grid)
    assert vtkm.merge_duplicate_points(tol=1e-8) == 1
    assert vtkm.pyvista_grid.n_points == 2
    vtkm.set_pvmesh(grid)
    assert vtkm.merge_duplicate_points(tol=1e-12) == 0
    assert vtkm.pyvista_grid.n_points == 3


def test_merge_duplicate_points_keep_first():
    grid = pv.UnstructuredGrid(
        {pv.CellType.TRIANGLE: np.array([[0, 1, 2]])},
        np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]),
    )
    grid.point_data["T"] = np.array([5.0, 9.0, 0.0])
    vtkm = vtkMesh(pvmesh=grid)
    assert vtkm.merge_duplicate_points() == 1
    assert vtkm.pyvista_grid.point_data["T"][0] == 5.0


def test_vtkList(datadir):
    namelist = list(datadir.glob("cubemixed00*.vtu"))
    vtklist = vtkList(namelist)
    assert vtklist.nfile == len(namelist)
    assert vtklist.allexist()


def test_vtkList_check(datadir):
    namelist = list(datadir.glob("cubemixed00*.vtu"))
    vtklist = vtkList(namelist, verbose=True)
    assert not vtklist.check_order('cellcenter')  # known to be mixed


def test_vtkList_read(datadir):
    namelist = list(datadir.glob("cubemixed00*.vtu"))
    vtklist = vtkList(namelist, verbose=True)
    vtklist.read()


def test_vtkList_dump(datadir, builddir):
    namelist = list(datadir.glob("cubemixed00*.vtu"))
    vtklist = vtkList(namelist, verbose=True)
    vtklist.read()
    h5filename = builddir / "vtklist.hdf"
    newname = vtklist.dumphdf(h5filename)
    h5file = h5File(newname)
    h5file.open()
    assert h5file.datatype == 'datalist'
    assert len(h5file["/datalist"].keys()) == 10
    Path(newname).unlink()


def test_vtkList_dumpxdmf(datadir, tmpdir):
    """Test the xmf file creation."""
    namelist = sorted(list(datadir.glob("cubemixed000[0-1].vtu")))
    vtklist = vtkList(namelist, verbose=True)
    vtklist.read()
    # vtu files do not contain time values, add them artificially
    for dataset in vtklist._data._datalist:
        dataset['time'] = np.array([3.14])

    h5filename = tmpdir / "vtklist.hdf"
    vtklist.dumphdf(h5filename, xdmf=True)

    xmf_filepath = tmpdir / "vtklist.xmf"
    assert xmf_filepath.exists()

    xdmf_content_formatted = """
        <Xdmf Version="3.0">
            <Domain>
                <Grid Name="IC3" GridType="Collection" CollectionType="Temporal">
        """
    for i in range(2):
        xdmf_content_formatted += f"""
                    <Grid Name="Unstructured Mesh">
                        <Time Value="{i}"/>
                        <Geometry GeometryType="XYZ">
                            <DataItem Dimensions="3993" Format="HDF">vtklist.hdf:/mesh/nodes</DataItem>
                        </Geometry>
                        <Topology NumberOfElements="1000" TopologyType="Hexahedron">
                            <DataItem Dimensions="8000" Format="HDF">vtklist.hdf:/mesh/cells/hexa8</DataItem>
                        </Topology>
                        <Attribute AttributeType="Scalar" Center="Cell" Name="Q">
                            <DataItem Dimensions="1000" Format="HDF">vtklist.hdf:/datalist/i{i:06}/Q</DataItem>
                        </Attribute>
                    </Grid>
        """
    xdmf_content_formatted += """
                </Grid>
            </Domain>
        </Xdmf>
        """
    xdmf_content = ''.join([t.strip() for t in xdmf_content_formatted.split('\n')])

    lines = open(xmf_filepath, 'r').read()
    # remove end of lines
    lines = lines.replace('\n', '')
    # replace temporary path with reference path
    lines = lines.replace(str(h5filename), "vtklist.hdf")
    assert xdmf_content == lines
