cfdtools
-----

[![PyPi Version](https://img.shields.io/pypi/v/cfdtools.svg?style=flat)](https://pypi.org/project/cfdtools)
[![PyPI pyversions](https://img.shields.io/pypi/pyversions/cfdtools.svg?style=flat)](https://pypi.org/pypi/cfdtools/)
[![GitHub stars](https://img.shields.io/github/stars/jgressier/cfdtools.svg?style=flat&logo=github&label=Stars&logoColor=white)](https://github.com/jgressier/cfdtools)
[![PyPi downloads](https://img.shields.io/pypi/dm/cfdtools.svg?style=flat)](https://pypistats.org/packages/cfdtools)
[![codecov](https://img.shields.io/codecov/c/github/jgressier/cfdtools.svg?style=flat)](https://codecov.io/gh/jgressier/cfdtools)

[![Codacy Badge](https://app.codacy.com/project/badge/Grade/d32cf67a5fa242c88bb1568277f1d60e)](https://app.codacy.com/gh/jgressier/cfdtools/dashboard?utm_source=gh&utm_medium=referral&utm_content=&utm_campaign=Badge_grade)[![Doc](https://readthedocs.org/projects/cfdtools/badge/?version=latest)](https://readthedocs.org/projects/cfdtools/)
[![Slack](https://img.shields.io/static/v1?logo=slack&label=slack&message=contact&style=flat)](https://join.slack.com/t/isae-opendev/shared_invite/zt-obqywf6r-UUuHR4_hc5iTzyL5bFCwpw
)

### Features

A sum up of features follows. The documentation including examples is available there 
[master](https://cfdtools.readthedocs.io/en/stable/)
/[develop](https://cfdtools.readthedocs.io/en/develop/)

- readers: IC3, VTK, GMSH, CGNS
- writers: IC3, VTK
- generic options for command line writers: extrusion
- generic format command line: `cfdinfo`
- specific IC3 command line: `ic3brief`
- specific VTK command line: `vtkbrief`, `vtkpack`
- VTK python API: `vtkMesh.merge_duplicate_points` to merge duplicated
  points of a partitioned (pvtu) grid, as in the ParaView CleanToGrid filter

### Installation and usage

```bash
pip install cfdtools
```

### Requirements

see [requirements.txt](https://github.com/jgressier/cfdtools/blob/master/requirements.txt)