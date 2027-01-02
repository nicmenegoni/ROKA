# ROKA - ROck slope Kinematic Analysis

[![MATLAB](https://img.shields.io/badge/MATLAB-R2018b%2B-e16737.svg)](https://www.mathworks.com/products/matlab.html)
[![License](https://img.shields.io/badge/License-GPLv3%2B-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![DOI](https://img.shields.io/badge/DOI-10.3390%2Fapp11041698-orange.svg)](https://doi.org/10.3390/app11041698)

**ROKA** (ROck slope Kinematic Analysis) is a MATLAB-based algorithm designed to perform ad-hoc 3D kinematic stability analyses for rock slopes and cliffs using 3D point clouds and 3D fracture/discontinuity data.

By taking into account the local orientation of the slope alongside the position, dimension, and attitude of 3D mapped discontinuity planes, ROKA evaluates stability locally across all portions of a rock cliff. Additionally, the algorithm calculates real 3D discontinuity plane intersections to test for kinematic feasibility across multiple failure mechanisms.

---

## Key Features

- **Local Slope Orientation Analysis**: Computes kinematic susceptibility per point using local normal vectors from 3D point clouds.
- **Full Discontinuity Evaluation**: Evaluates individual 3D mapped discontinuity discs (Baecher's disc model).
- **Real Intersections Feasibility**: Tests real 3D intersections of mapped fracture planes for kinematic failure modes.
- **Multiple Failure Modes Tested**:
  - Planar Sliding (with or without lateral limits)
  - Flexural Toppling
  - Wedge Sliding
  - Direct Toppling
  - Oblique Toppling
- **Vectorized & Parallelized Execution**: Leverages parallel computing for fast spatial calculation.
- **3D DXF Export**: Automatically generates 3D `.dxf` vector files for critical discontinuity planes and intersections.

---

## Requirements & Dependencies

To run ROKA, you need:

1. **MATLAB**
2. **Computer Vision Toolbox**: Required for plotting and spatial processing routines.
3. **Parallel Computing Toolbox**: Required for multi-core computation speedup.

---

## Input Data Formatting

ROKA requires three input files, selected in the dialog windows that open when the code is run:

### 1. Point Cloud File (`.txt`)
- **Format**: Space-delimited text file without header rows.
- **Column Order**: `x y z Nx Ny Nz`
  - `x, y, z`: Point coordinates.
  - `Nx, Ny, Nz`: Components of the normal vector for each point.
- **Coordinate System Recommendation**: A **local coordinate reference system** is recommended to reduce digit length. Projected coordinates in meters (e.g., WGS84/UTM) can also be used.

### 2. Mapped Discontinuities File (`.xlsx`)
- **Format**: Excel spreadsheet (`.xlsx`).
- **Required Columns** (at least 9 headed columns, order-independent):
  - `Dip`: Discontinuity dip angle (degrees).
  - `DipDirection`: Discontinuity dip direction angle (degrees).
  - `Radius`: Discontinuity radius / Baecher's disc radius (meters).
  - `Xcenter`, `Ycenter`, `Zcenter`: 3D coordinates of the discontinuity center.
  - `Nx`, `Ny`, `Nz`: Components of the normal vector to the discontinuity plane.

#### Options to Generate the Discontinuity `.xlsx` File:

- **Method A (Included MATLAB Script)**:
  Run `dxf_planefit.m` (available in the `ROKA_algorithm` folder). This script fits 3D discs from a `.dxf` file containing discontinuity traces mapped on the 3D model and automatically exports the required Excel file.
  
- **Method B (CloudCompare Workflow)**:
  Map discontinuities in CloudCompare (e.g., via *Trace Polyline* or the *Compass* plugin by Thiele et al., 2017), fit planes (`Fit -> Plane`), and export plane info (`Batch Export -> Export plane info`).
  - *Note on Radius Calculation*: CloudCompare fits rectangular planes rather than discs. To convert rectangular height and length to the required Baecher's disc radius ($r$), apply Pythagoras' theorem:
    $$\text{radius} = \frac{\sqrt{\text{length}^2 + \text{height}^2}}{2}$$

### 3. Discontinuity Sets File (`.xlsx`)
- **Format**: Excel spreadsheet (`.xlsx`), with one row per discontinuity in the same order as the mapped discontinuities file.
- **Required Column**:
  - `Set`: Number of the set to which the discontinuity belongs (e.g., `1`, `2`, `3`). Leave the cell empty for random discontinuities.

---

## Calculation Parameters Definition

Before running the analysis, configure the calculation parameters inside the main code (`ROKAmain.m`):

| Parameter | Type / Unit | Description |
| :--- | :--- | :--- |
| `userSPr` | Meters (`m`) | Scan radius size (e.g., `0.15` for 15 cm). |
| `disccutoff` | Meters (`m`) | Cutoff value for intersection between discontinuity and scan-plane: traces shorter than this value are not considered. Default is 90% of scan-plane diameter (`2*userSPr*0.9`). Change it according to the scan-plane diameter: if it is 10 m, a value of 10% (i.e., 1 m) can be more appropriate. Consider also the size of the slope and of the discontinuities: those with a diameter smaller than `disccutoff` are never considered. |
| `latlimits` | Degrees (`°`) | Lateral limits angle for kinematic tests. |
| `frictionangle` | Degrees (`°`) | Friction angle of discontinuity surfaces. |
| `uselatlimits` | Binary (`1` / `0`) | Enforce lateral limits for planar sliding (`1` = active, `0` = inactive). Flexural and direct toppling always use them. |
| `export_AllIntersection` | Binary (`1` / `0`) | Export all real discontinuity intersection lines (`1` = yes, `0` = no). |

---

## How to Run

1. Open **MATLAB**.
2. Set the `ROKA_algorithm` folder as the MATLAB `Current Folder`.
3. Open `ROKAmain.m` in the Editor.
4. Adjust calculation parameters (`userSPr`, `disccutoff`, `frictionangle`, `latlimits`, etc.).
5. Execute the analysis by typing `ROKAmain` in the Command Window or clicking **Run** in the Editor toolbar.
6. Select the input files in the dialog windows, in this order: mapped discontinuities (`.xlsx`), discontinuity sets (`.xlsx`), point cloud (`.txt`).

---

## Output Data Description

All results are automatically saved in a directory named `KinAnalysis/` created within the input data path.

### 1. Evaluated Point Cloud (`.txt`)
An exported space-delimited, headed text file (`Roka_pointcloud.txt`) reporting the following columns per point:
```
X Y Z DipDir Dip Overhanging AllDisc_inters AllInt_inters PlanarSliding FlexuralToppling WedgeSliding DirectToppling ObliqueToppling
```
- `X Y Z`: Point coordinates.
- `DipDir Dip`: Local slope dip direction and dip angle (negative dip where the slope is overhanging).
- `Overhanging`: `1` where the slope is overhanging, `0` elsewhere. Overhanging points are analyzed as vertical slopes.
- `AllDisc_inters`: Number of discontinuity planes intersecting the scan neighborhood.
- `AllInt_inters`: Number of discontinuity intersections intersecting the scan neighborhood.
- `PlanarSliding`, `FlexuralToppling`, `WedgeSliding`, `DirectToppling`, `ObliqueToppling`: Maximum local critical kinematic value among intersecting discontinuities for each failure mode.

### 2. Critical 3D Files (`.dxf`)
3D vector `.dxf` files representing critical discontinuity planes and intersections are stored in dedicated subfolders by failure mode:

- **Discontinuity Planes Path Example**: `KinAnalysis/Disc/PlanarSlidingLatLimits/`
  - Naming scheme: `{CriticalValue}_CriticDisc_{DiscIndex}.dxf`
  - *Example*: `100_CriticDisc_1.dxf` (Critical value: 100, Discontinuity plane index: 1).

- **Discontinuity Intersections Path Example**: `KinAnalysis/Inters/DirectTopplingLatLimits/`
  - Naming scheme: `{CriticalValue}_Inters_{IntersIndex}_Discs{DiscIndex1}_{DiscIndex2}.dxf`
  - *Example*: `075_Inters_1_Discs1_5.dxf` (Critical value: 75, Intersection index: 1 formed by discontinuity planes 1 and 5).

---

## Citation & Reference

If you use ROKA in your research, please cite the following paper:

> **Menegoni, N., Giordan, D., & Perotti, C. (2021).** An Open-Source Algorithm for 3D ROck Slope Kinematic Analysis (ROKA). *Applied Sciences*, 11(4), 1698.  
> DOI: [10.3390/app11041698](https://doi.org/10.3390/app11041698)

---

## License

ROKA is distributed under the GNU General Public License, version 3 or later (GPL-3.0-or-later). See `LICENSE`.

The `ROKA_algorithm` folder includes third-party code:

- **DXFLib** by Grzegorz Kwiatek, used for the DXF export. License in `DXFLib_v0_license.txt`.
- **geom3d** by David Legland (INRA), used for line, plane and sphere intersections. License in `geom3d_license.txt`.

---

## Contact & Authors

- **Niccolò Menegoni** (Department of Earth and Environmental Sciences, University of Pavia)
  - Emails: `niccolo.menegoni01@universitadipavia.it`, `niccolo.menegoni@unipv.it`, `niccolo.menegoni@live.it`
- **Daniele Giordan** (CNR-IRPI)
  - Email: `daniele.giordan@irpi.cnr.it`
- **Cesare Perotti** (University of Pavia)
  - Email: `cesare.perotti@unipv.it`
