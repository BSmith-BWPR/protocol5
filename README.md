# Protocol 5 Outfall Crediting Toolbox

Python toolbox (`*.pyt`) for ArcGIS Pro that models equilibrium channel geometry and estimates annual prevented sediment volume credits for outfall and gully restoration projects under Protocol 5.

Included in this repository:
- `Protocol5.pyt`: ArcGIS Pro Python Toolbox containing the **Protocol 5 Equilibrium Channel** tool.
- `P5LineTemplate.gdb.zip`: File geodatabase containing an empty polyline template feature class pre-configured with all required Protocol 5 fields.
- Reference guidance PDFs from the Chesapeake Bay Expert Panel and Maryland Department of Transportation State Highway Administration (MDOT SHA).

---

## Background

The Expert Panel report *Recommendations for Crediting Outfall and Gully Stabilization Projects in the Chesapeake Bay Watershed* establishes **Protocol 5 (Alternative Prevented Sediment for Outfalls)** to quantify sediment loss prevented by stabilizing vertically incising outfalls and gullies. Crediting is calculated by comparing the existing channel DEM against a modeled stable equilibrium channel surface. For full methodology details, see the [Chesapeake Bay Expert Panel Guidance](https://www.chesapeakebay.net/channel_files/37043/approval_draft_outfall_restoration_memo_070119.pdf).

This toolbox outputs:
1. A modeled **equilibrium channel elevation raster** (constrained so modeled elevations never exceed the existing reference DEM).
2. An **equilibrium channel extent polygon** containing `Vol_yr`, the annual sediment volume credit (ft³/yr), assuming **50% crediting efficiency over a 30-year window** (`Total Cut Volume / 60`).

---

## Requirements

- **ArcGIS Pro** (3.x recommended; compatible with 2.x)
- **Spatial Analyst** extension
- Python libraries included with default ArcGIS Pro environments (`arcpy`, `numpy`, `scipy`, `matplotlib`)

---

## Usage

1. **Prepare Input Centerlines:** Copy the template polyline feature class from `P5LineTemplate.gdb` and digitize one or more reach centerlines along the channel thalweg.
   - Draw lines **uphill** from the downstream grade control to the upstream extent (or enable **Check for / enforce uphill line direction** to automatically flip downhill features).
   - Use only as many vertices as needed to capture channel planform bends; fewer vertices reduce computation time.
2. **Spatial Reference & Units:** Both the input line feature class and reference DEM must share the **same projected coordinate system in Feet** (vertical DEM units must also be in Feet). Recommended CRS: `NAD 1983 HARN StatePlane Maryland FIPS 1900 US Feet` (`WKID 2893`).
3. **Slope Convention:** Enter all slope attributes in **V:H** format (rise over run, where smaller values represent flatter slopes).

---

## Input Attribute Schema

The template feature class in `P5LineTemplate.gdb` includes all required attribute fields.

### Core Reach Attributes (Required for All Features)

| Field Name | Description | Units / Notes |
| :--- | :--- | :--- |
| `bedType` | Bed material classification | `Custom`, `Cohesive`, `Sand and Gravel`, or `Coarser Than Sand` |
| `exBottomWidth` | Existing channel bottom width | Feet |
| `exBankHeight` | Existing channel bank height | Feet |
| `eqBankSlope` | Equilibrium bank side slope | V:H (default `0.568`) |
| `exBedSlope` | Existing channel bed slope | V:H (optional; auto-calculated from reference DEM if blank or `0`) |
| `fromOID` | Downstream connected reach `OBJECTID` | Required only when using **Continuous** reach connectivity |

### Bed-Material-Specific Attributes

Equilibrium bed slope (`eqBedSlope`) is automatically computed from reach hydraulics and written back to the input feature class based on `bedType`:

1. **`Custom`**
   - `eqBedSlope`: User-defined equilibrium channel bed slope (V:H).

2. **`Cohesive`**
   - `drainageAcres`: Contributing drainage area to the reach (acres).

3. **`Sand and Gravel`**
   - `exBankSlope`: Existing channel bank side slope (V:H).
   - `manningsN`: Manning's roughness coefficient *n* (default `0.025`).
   - `flowRate`: 10-year peak discharge (cfs).
   - `initialValDepth`: Initial depth seed for normal depth solver (feet, default `0.2`).

4. **`Coarser Than Sand`** *(averages the four NRCS TS14B coarse-bed equilibrium slope equations: Manning-Shields, Meyer-Peter & Müller, Schoklitsch, and Henderson)*
   - `manningsN`: Manning's roughness coefficient *n* (default `0.025`).
   - `shieldsParam`: Shields parameter θ<sub>c</sub>.
   - `critBedParam`: Critical bed material size *D*<sub>c</sub>, represented by *D*<sub>90</sub> (**feet**).
   - `medGrainSize`: Median bed grain size *D*<sub>50</sub> (**feet** — *note units per NRCS TS14B*).
   - `meanGrainSize`: Mean bed grain size *D*<sub>m</sub> (**millimeters** — *note units per NRCS TS14B*).
   - `chanFormDischperUnitWidth`: Channel-forming discharge per unit width *q* (ft²/s).
   - `designDisch`: Design discharge *Q*<sub>d</sub> (ft³/s).

*(Refer to the included MDOT SHA document **Alternative Headwater Channel and Outfall Crediting Protocol** for parameter selection guidance.)*

---

## Reach Connectivity Modes

Projects spanning multiple reaches with changing geometry or bed material can be modeled using two connectivity options:

1. **Segmented (use DEM for initial Z):** Each reach initializes its starting bed elevation independently from the minimum reference DEM elevation along that feature.
2. **Continuous (link using fromOID):** Reaches are processed in downstream-to-upstream order. Each reach initializes its starting bed elevation from the final modeled equilibrium elevation of the downstream reach specified in `fromOID`. Leave `fromOID` blank (`NULL`) for the downstream-most reach.

![Reach Connectivity Diagram](https://user-images.githubusercontent.com/103444219/173117388-b73a76e2-83df-45bf-a954-0124318f59a0.png)

In the example above, `fromOID` for Reach 3 is the `OBJECTID` of Reach 2, `fromOID` for Reach 2 is the `OBJECTID` of Reach 1, and `fromOID` for Reach 1 is left blank (`NULL`).

---

- **Symbology Matching (`Match raster symbology to input DEM`):** Intended for use when your reference DEM has a fixed min/max elevation range configured in the map. Enabling this option syncs the output equilibrium raster to that fixed min/max stretch and color ramp so modeled channels can be visually compared directly against the reference DEM right away.

---

## Outputs

- **Equilibrium Raster:** Elevation surface (feet) matching the cell size, snap grid, and spatial reference of the input reference DEM.
- **Equilibrium Polygon:** Dissolved channel boundary containing `Vol_yr` (ft³/yr of prevented sediment credit).

---

## Disclaimer

By acceptance of the GIS material, you agree as follows:
The GIS material (the "material") is made available by Anne Arundel County, Maryland (the "County") as a public service. The material is for reference purposes only, and the County makes no representatives, warranties, or guarantees of the accuracy of the material. THE COUNTY MAKES NO AND DISCLAIMS ALL EXPRESS AND IMPLIED WARRANTIES RELATING TO THE MATERIAL, INCLUDING WARRANTIES OF MERCHANTABILITY, INTEGRATION, TITLE, AND FITNESS FOR A PARTICULAR PURPOSE. You release the County, its agents, servants, and employees, from any and all liability related to the material or any of it, including its accuracy, availability, use, and misuse. In no event shall the County be liable for any direct, indirect, incidental, consequential, or other damages, including savings, profits, fees, costs, loss of data, or business interruption, related in any way to the material or any of it, including its accuracy, availability, use, and misuse.
The material is in the public domain and may be copied without permission. Citation to the source is requested.
Any errors or omissions in the material should be reported to the Anne Arundel County Bureau of Watershed Protection and Restoration, TMDL Support Group.
