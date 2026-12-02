"""
Protocol 5 Equilibrium Channel Tool for ArcGIS Pro

Generates a modeled equilibrium channel DEM and bounding polygon from an input
stream/gully centerline feature class populated with Protocol 5 hydraulic and
geometric parameters, then calculates annual prevented sediment volume credit
(assuming 50% efficiency over a 30-year crediting window).

References:
    - Chesapeake Bay Program (2019): Recommendations for Crediting Outfall and
      Gully Stabilization Projects in the Chesapeake Bay Watershed (Protocol 5)
    - MDOT SHA: Alternative Headwater Channel and Outfall Crediting Protocol
    - USDA NRCS (2007): NEH Part 654, Technical Supplement 14B (TS14B)

Version History:
    4.0 (2026)       - Standardized PEP 8 naming, direct NumPy raster output,
                       TS14B 4-equation coarse bed fix, spatial reference checks,
                       and GitHub public release cleanup
"""

import math
import os
import statistics
import arcpy
import numpy as np
from matplotlib.path import Path
from scipy.spatial import ConvexHull, cKDTree


class Toolbox(object):
    def __init__(self):
        self.label = "Protocol 5 Outfall Crediting"
        self.alias = "protocol5"
        self.tools = [Protocol5ChannelTool]


class Protocol5ChannelTool(object):
    def __init__(self):
        self.label = "Protocol 5 Equilibrium Channel"
        self.description = (
            "Generates a Protocol 5 modeled equilibrium channel DEM and sediment "
            "credit polygon from an input centerline feature class."
        )
        self.canRunInBackground = True

    def getParameterInfo(self):
        in_line = arcpy.Parameter(
            displayName="Input line template",
            name="in_line",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Input",
        )
        in_line.filter.list = ["Polyline"]

        in_raster_ref = arcpy.Parameter(
            displayName="Input reference DEM (ft)",
            name="in_raster_ref",
            datatype=["GPRasterLayer", "DERasterDataset"],
            parameterType="Required",
            direction="Input",
        )

        start_z_method = arcpy.Parameter(
            displayName="Reach connectivity method",
            name="start_z_method",
            datatype="GPString",
            parameterType="Required",
            direction="Input",
        )
        start_z_method.filter.list = [
            "Segmented (use DEM for initial Z)",
            "Continuous (link using fromOID)",
        ]
        start_z_method.value = "Segmented (use DEM for initial Z)"

        out_ras = arcpy.Parameter(
            displayName="Output equilibrium raster",
            name="out_ras",
            datatype="DERasterDataset",
            parameterType="Required",
            direction="Output",
        )
        out_ras.value = arcpy.CreateUniqueName("EQraster", arcpy.env.workspace)

        out_poly = arcpy.Parameter(
            displayName="Output equilibrium polygon",
            name="out_poly",
            datatype="DEFeatureClass",
            parameterType="Required",
            direction="Output",
        )
        out_poly.value = arcpy.CreateUniqueName("EQpoly", arcpy.env.workspace)

        flip_check = arcpy.Parameter(
            displayName="Check for / enforce uphill line direction",
            name="flip_check",
            datatype="GPBoolean",
            parameterType="Required",
            direction="Input",
        )
        flip_check.value = False

        match_sym = arcpy.Parameter(
            displayName="Match raster symbology to input DEM",
            name="match_sym",
            datatype="GPBoolean",
            parameterType="Required",
            direction="Input",
        )
        match_sym.value = True

        return [
            in_line,
            in_raster_ref,
            start_z_method,
            out_ras,
            out_poly,
            flip_check,
            match_sym,
        ]

    def isLicensed(self):
        """Require Spatial Analyst extension for surface sampling and zonal statistics."""
        return arcpy.CheckExtension("Spatial") == "Available"

    def updateParameters(self, parameters):
        return

    def updateMessages(self, parameters):
        p = {param.name: param for param in parameters}

        try:
            # 1. Validate matching projected coordinate systems in Feet
            if p["in_line"].value and p["in_raster_ref"].value:
                if not p["in_line"].hasBeenValidated or not p["in_raster_ref"].hasBeenValidated:
                    line_sr = arcpy.Describe(p["in_line"].value).spatialReference
                    ras_sr = arcpy.Describe(p["in_raster_ref"].value).spatialReference

                    if line_sr.factoryCode != ras_sr.factoryCode and line_sr.name != ras_sr.name:
                        p["in_raster_ref"].setErrorMessage(
                            f"Spatial reference mismatch: Input line ({line_sr.name}) does not match "
                            f"reference DEM ({ras_sr.name}). Both datasets must use the same projection."
                        )
                    elif ras_sr.type != "Projected" or "Foot" not in ras_sr.linearUnitName:
                        p["in_raster_ref"].setErrorMessage(
                            f"Invalid linear units ({ras_sr.linearUnitName}): Protocol 5 equations require "
                            "a projected coordinate system in Feet."
                        )

            # 2. Validate required Protocol 5 attribute fields in a single cursor pass
            if p["in_line"].value and (
                not p["in_line"].hasBeenValidated or not p["start_z_method"].hasBeenValidated
            ):
                in_line = p["in_line"].value
                desc = arcpy.Describe(in_line)
                oid_field = desc.OIDFieldName
                existing_fields = {f.name for f in desc.fields}

                all_expected_fields = [
                    "bedType",
                    "eqBankSlope",
                    "exBottomWidth",
                    "exBankHeight",
                    "exBedSlope",
                    "eqBedSlope",
                    "drainageAcres",
                    "manningsN",
                    "flowRate",
                    "initialValDepth",
                    "exBankSlope",
                    "shieldsParam",
                    "critBedParam",
                    "chanFormDischperUnitWidth",
                    "designDisch",
                    "meanGrainSize",
                    "medGrainSize",
                ]
                missing_schema = [f for f in all_expected_fields if f not in existing_fields]
                if missing_schema:
                    p["in_line"].setErrorMessage(
                        f"Input feature class is missing required template fields: {', '.join(missing_schema)}"
                    )
                    return

                has_from_oid = "fromOID" in existing_fields
                cursor_fields = [oid_field] + all_expected_fields + (["fromOID"] if has_from_oid else [])
                idx = {name: i for i, name in enumerate(cursor_fields)}

                base_req = ["eqBankSlope", "exBottomWidth", "exBankHeight"]
                bed_req_map = {
                    "Custom": ["eqBedSlope"],
                    "Cohesive": ["drainageAcres"],
                    "Sand and Gravel": ["manningsN", "flowRate", "initialValDepth", "exBankSlope"],
                    "Coarser Than Sand": [
                        "manningsN",
                        "shieldsParam",
                        "critBedParam",
                        "chanFormDischperUnitWidth",
                        "designDisch",
                        "meanGrainSize",
                        "medGrainSize",
                    ],
                }

                error_messages = []
                warnings = []
                missing_ex_slope = False
                unit_warning_triggered = False
                links = {}

                with arcpy.da.SearchCursor(in_line, cursor_fields) as cursor:
                    for row in cursor:
                        oid = row[idx[oid_field]]
                        bed_type = row[idx["bedType"]]
                        ex_slope = row[idx["exBedSlope"]]

                        if ex_slope is None or ex_slope <= 0:
                            missing_ex_slope = True

                        if has_from_oid:
                            links[oid] = row[idx["fromOID"]]

                        if bed_type not in bed_req_map:
                            error_messages.append(
                                f"Feature {oid} has an invalid or missing bedType ('{bed_type}'). "
                                f"Valid options: {', '.join(bed_req_map.keys())}."
                            )
                            continue

                        req_fields = base_req + bed_req_map[bed_type]
                        missing_vals = [
                            f for f in req_fields if row[idx[f]] is None or row[idx[f]] <= 0
                        ]
                        if missing_vals:
                            error_messages.append(
                                f"Feature {oid} ({bed_type}) has missing or non-positive values for: "
                                f"{', '.join(missing_vals)}"
                            )
                        elif bed_type == "Coarser Than Sand" and not unit_warning_triggered:
                            d50_ft = row[idx["medGrainSize"]]
                            dc_ft = row[idx["critBedParam"]]
                            if d50_ft > 2.0 or d50_ft > dc_ft:
                                unit_warning_triggered = True
                                warnings.append(
                                    f"Check grain size units on Feature {oid}: medGrainSize (D50 = {d50_ft}) "
                                    f"and critBedParam (Dc/D90 = {dc_ft}) must be in FEET, whereas "
                                    "meanGrainSize (Dm) must be in MILLIMETERS (per NRCS TS14B)."
                                )

                if missing_ex_slope:
                    warnings.append(
                        "Missing or zero existing bed slope (exBedSlope) values will be computed from the DEM."
                    )

                if error_messages:
                    p["in_line"].setErrorMessage("\n".join(error_messages))
                elif warnings:
                    p["in_line"].setWarningMessage("\n".join(warnings))

                # 3. Validate Continuous connectivity (fromOID)
                if p["start_z_method"].value == "Continuous (link using fromOID)":
                    if not has_from_oid:
                        p["start_z_method"].setErrorMessage(
                            "Field 'fromOID' is missing from the input line feature class."
                        )
                    elif links:
                        valid_oids = set(links.keys())
                        if not any(v is not None for v in links.values()):
                            p["start_z_method"].setWarningMessage(
                                "No values found in 'fromOID'. All reaches will initialize elevation from the DEM."
                            )
                        else:
                            for oid, parent in links.items():
                                if parent is not None and parent != oid and parent not in valid_oids:
                                    p["start_z_method"].setErrorMessage(
                                        f"Feature {oid} references fromOID {parent}, which is not in the active selection."
                                    )
                                    break
                                visited = {oid}
                                curr = parent
                                while curr is not None and curr != oid and curr in links:
                                    if curr in visited:
                                        p["start_z_method"].setErrorMessage(
                                            f"Circular fromOID dependency detected involving feature {oid}."
                                        )
                                        break
                                    visited.add(curr)
                                    curr = links[curr]

        except RuntimeError:
            # Handle transient geodatabase lock collisions during post-execution refreshes or active edits
            pass

        return
    
    def execute(self, parameters, messages):
        arcpy.env.addOutputsToMap = False
        arcpy.env.overwriteOutput = True

        p = {param.name: param for param in parameters}
        in_line = p["in_line"].valueAsText
        in_raster_ref = p["in_raster_ref"].valueAsText
        start_z_method = p["start_z_method"].valueAsText
        out_ras = p["out_ras"].valueAsText
        out_poly = p["out_poly"].valueAsText
        flip_check = p["flip_check"].value

        oid_field = arcpy.Describe(in_line).OIDFieldName
        selected_oids = [row[0] for row in arcpy.da.SearchCursor(in_line, oid_field)]
        if not selected_oids:
            raise arcpy.ExecuteError("No input line features found to process.")

        # Isolate active/selected features in a dedicated feature layer
        line_layer = "p5_active_lines"
        where_oids = f"{oid_field} IN ({','.join(str(oid) for oid in selected_oids)})"
        arcpy.management.MakeFeatureLayer(in_line, line_layer, where_clause=where_oids)

        # ---------------------------------------------------------------------
        # Hydraulic & Geometric Helper Functions
        # ---------------------------------------------------------------------

        def compute_channel_geometry(flow_depth, bottom_width, side_slope_vh):
            """
            Compute trapezoidal channel hydraulic properties (adapted from R 'rivr' package).
            Input side_slope_vh is V:H; converted internally to H:V (z = 1 / V:H).
            """
            side_slope_hv = 1.0 / side_slope_vh
            area = flow_depth * bottom_width + side_slope_hv * (flow_depth ** 2)
            wetted_perim = bottom_width + 2.0 * flow_depth * math.sqrt(side_slope_hv ** 2 + 1.0)
            da_dy = bottom_width + 2.0 * flow_depth * side_slope_hv
            dp_dy = 2.0 * math.sqrt(side_slope_hv ** 2 + 1.0)
            return {
                "area": area,
                "wetted_perim": wetted_perim,
                "da_dy": da_dy,
                "dp_dy": dp_dy,
            }

        def compute_normal_depth(bed_slope, mannings_n, flow_rate, initial_depth, bottom_width, side_slope_vh):
            """Solve Manning's equation for normal depth (ft) via Newton-Raphson iteration."""
            tolerance = 1e-5
            max_iterations = 1000
            depth = max(initial_depth, 1e-4)
            delta_y = float("inf")
            iteration = 0

            while abs(delta_y) > tolerance and iteration < max_iterations:
                geom = compute_channel_geometry(depth, bottom_width, side_slope_vh)
                area = geom["area"]
                perim = geom["wetted_perim"]
                da_dy = geom["da_dy"]
                dp_dy = geom["dp_dy"]

                numerator = (area ** (5.0 / 3.0)) / (perim ** (2.0 / 3.0)) - (
                    mannings_n * flow_rate / (1.486 * math.sqrt(bed_slope))
                )
                denominator = (
                    da_dy * (5.0 / 3.0) * ((area / perim) ** (2.0 / 3.0))
                    - (2.0 / 3.0) * dp_dy * ((area / perim) ** (5.0 / 3.0))
                )
                delta_y = numerator / denominator
                depth = max(depth - delta_y, 1e-4)
                iteration += 1

            return depth

        def eq_slope_cohesive(drainage_acres):
            """Equilibrium bed slope (ft/ft) for cohesive beds (converts acres to hectares)."""
            return 0.0028 * ((drainage_acres / 247.105) ** -0.33)

        def eq_slope_sand_gravel(normal_depth):
            """Equilibrium bed slope (ft/ft) for sand/gravel beds from critical shear stress (0.06 lb/ft^2)."""
            return 0.06 / (normal_depth * 62.43)

        def eq_slope_coarser_than_sand(
            shields_param,
            crit_bed_param_ft,
            unit_discharge,
            mannings_n,
            mean_grain_size_mm,
            design_discharge,
            med_grain_size_ft,
        ):
            """
            Mean equilibrium bed slope (ft/ft) across the four NRCS TS14B equations
            (Eq. TS14B-14 through TS14B-17; MDOT SHA Section 2.1.3) for coarse beds
            with negligible upstream sediment supply:
                1. Simultaneous Manning and Shields (Dc in ft)
                2. Meyer-Peter and Muller (D50 in ft, D90 approximated by Dc in ft)
                3. Schoklitsch (Dm in mm)
                4. Henderson (D50 in ft, Qd in cfs)
            """
            # Eq. TS14B-14: Manning and Shields (K = 1.486, delta_Sg = 1.65)
            eq_manning_shields = ((shields_param * crit_bed_param_ft * 1.65) ** (10.0 / 7.0)) * (
                (1.486 / (unit_discharge * mannings_n)) ** (6.0 / 7.0)
            )
            # Eq. TS14B-15: Meyer-Peter and Muller (K = 60.1)
            eq_mpm = (
                60.1
                * ((med_grain_size_ft ** (10.0 / 7.0)) * (mannings_n ** (9.0 / 7.0)))
                / ((crit_bed_param_ft ** (5.0 / 14.0)) * (unit_discharge ** (6.0 / 7.0)))
            )
            # Eq. TS14B-16: Schoklitsch (K = 0.00174, Dm in mm)
            eq_schoklitsch = 0.00174 * ((mean_grain_size_mm / unit_discharge) ** 0.75)
            # Eq. TS14B-17: Henderson (K = 0.44, D50 in ft)
            eq_henderson = 0.44 * (design_discharge ** -0.46) * (med_grain_size_ft ** 1.15)

            return statistics.mean([eq_manning_shields, eq_mpm, eq_schoklitsch, eq_henderson])

        def get_bearing(x1, y1, x2, y2):
            """Calculate azimuth bearing (0-360 degrees clockwise from North)."""
            return math.degrees(math.atan2(x2 - x1, y2 - y1)) % 360.0

        def angle_difference(a1, a2):
            """Signed shortest angular difference (a1 - a2) within [-180, 180] degrees."""
            diff = math.atan2(math.sin(math.radians(a1 - a2)), math.cos(math.radians(a1 - a2)))
            return math.degrees(diff)

        def rotate_xy(xy_points, origin=(0.0, 0.0), degrees=0.0):
            """Rotate an (N, 2) array of XY coordinates counter-clockwise around origin."""
            rad = np.deg2rad(degrees)
            rot_matrix = np.array([
                [np.cos(rad), -np.sin(rad)],
                [np.sin(rad),  np.cos(rad)],
            ])
            origin_arr = np.asarray(origin, dtype=np.float64)
            return (xy_points - origin_arr) @ rot_matrix.T + origin_arr

        def sample_dem_elevation(raster_path, x, y):
            """Sample elevation at a single (x, y) point from a raster."""
            res = arcpy.management.GetCellValue(raster_path, f"{x} {y}")
            val_str = res.getOutput(0)
            return None if val_str.lower() == "nodata" else float(val_str)

        def generate_segment_point_cloud(
            eq_bed_slope,
            eq_bank_slope,
            ex_bottom_width,
            ex_bank_height,
            start_x,
            start_y,
            end_x,
            end_y,
            start_z,
            ex_z_offset,
            slope_diff,
            bearing,
            prev_bearing,
        ):
            """
            Construct a 3D trapezoidal equilibrium channel point cloud (~1-ft spacing)
            for a single line segment, adding radial fan cross-sections on outside bends.
            """
            eq_bank_angle_deg = math.degrees(math.atan(eq_bank_slope))
            cot_bank_angle = math.tan(math.radians(90.0 - eq_bank_angle_deg))
            seg_length = math.hypot(end_x - start_x, end_y - start_y)

            x_coords = []
            y_coords = []
            z_coords = []

            # Longitudinal centerline stations (1-ft intervals + exact endpoint)
            lp_y = list(range(0, math.ceil(seg_length))) + [seg_length]
            lp_z = list(np.interp(lp_y, [0.0, seg_length], [0.0, seg_length * eq_bed_slope]))

            x_coords.extend([0.0] * len(lp_y))
            y_coords.extend(lp_y)
            z_coords.extend(lp_z)

            # Channel bottom X offsets (constant across all cross-sections)
            half_bot = ex_bottom_width / 2.0
            bot_pos = list(range(1, math.ceil(half_bot)))
            bottom_x = sorted([-x for x in bot_pos] + bot_pos + [-half_bot, 0.0, half_bot])

            for y_val, z_val in zip(lp_y, lp_z):
                # Clamp bank height > 0 so steeper equilibrium slopes never invert trapezoid walls
                bank_height = max(0.01, ex_bank_height + ex_z_offset + (y_val * slope_diff))
                top_width = (bank_height * cot_bank_angle * 2.0) + ex_bottom_width
                half_top = top_width / 2.0

                bank_pos = list(range(math.ceil(half_bot), math.ceil(half_top)))
                bank_x = sorted([-x for x in bank_pos] + bank_pos + [-half_top, half_top])
                bank_z = list(
                    np.interp(
                        bank_x,
                        [-half_top, -half_bot, half_bot, half_top],
                        [bank_height + z_val, z_val, z_val, bank_height + z_val],
                    )
                )

                x_coords.extend(bottom_x)
                y_coords.extend([y_val] * len(bottom_x))
                z_coords.extend([z_val] * len(bottom_x))

                x_coords.extend(bank_x)
                y_coords.extend([y_val] * len(bank_x))
                z_coords.extend(bank_z)

            # Add radial half-cross-sections on the outside bend when vertex deflection >= 5 deg
            bend_diff = angle_difference(bearing, prev_bearing)
            angle_step = 5
            if abs(bend_diff) >= angle_step:
                bend_sign = np.sign(bend_diff)
                bank_height_0 = max(0.01, ex_bank_height + ex_z_offset)
                top_width_0 = (bank_height_0 * cot_bank_angle * 2.0) + ex_bottom_width
                half_top_0 = top_width_0 / 2.0

                fan_bot_x = sorted([(x * -bend_sign) for x in (bot_pos + [half_bot, 0.0])])
                fan_bank_x = sorted(
                    [(x * -bend_sign) for x in (list(range(math.ceil(half_bot), math.ceil(half_top_0))) + [half_top_0])]
                )

                if bend_sign < 0:
                    interp_x = [half_bot * -bend_sign, half_top_0 * -bend_sign]
                    interp_z = [0.0, bank_height_0]
                else:
                    interp_x = [half_top_0 * -bend_sign, half_bot * -bend_sign]
                    interp_z = [bank_height_0, 0.0]

                fan_bank_z = list(np.interp(fan_bank_x, interp_x, interp_z))
                fan_x = np.array(fan_bot_x + fan_bank_x, dtype=np.float64)
                fan_y = np.zeros_like(fan_x)
                fan_z = [0.0] * len(fan_bot_x) + fan_bank_z
                fan_xy = np.column_stack((fan_x, fan_y))

                step_signed = int(angle_step * bend_sign)
                end_signed = int(math.ceil(abs(bend_diff)) * bend_sign)
                for extra_deg in range(step_signed, end_signed, step_signed):
                    rot_fan = rotate_xy(fan_xy, origin=(0.0, 0.0), degrees=extra_deg)
                    x_coords.extend(rot_fan[:, 0])
                    y_coords.extend(rot_fan[:, 1])
                    z_coords.extend(fan_z)

            # Rotate to segment bearing and translate to project coordinates
            local_xy = np.column_stack((x_coords, y_coords))
            world_xy = rotate_xy(local_xy, origin=(0.0, 0.0), degrees=-bearing)
            world_xy[:, 0] += start_x
            world_xy[:, 1] += start_y
            world_z = np.asarray(z_coords, dtype=np.float64) + start_z

            return np.column_stack((world_xy, world_z))

        def idw_interpolate(xy_points, z_values, target_x, target_y, power=2, k_neighbors=12):
            """Inverse Distance Weighting interpolation using a SciPy cKDTree."""
            tree = cKDTree(xy_points)
            target_coords = np.column_stack((target_x, target_y))
            k = min(k_neighbors, len(xy_points))
            distances, indices = tree.query(target_coords, k=k)

            if k == 1:
                return z_values[indices]

            distances = np.where(distances == 0, 1e-10, distances)
            weights = 1.0 / (distances ** power)
            weights /= np.sum(weights, axis=1, keepdims=True)
            return np.sum(weights * z_values[indices], axis=1)

        def snap_and_interpolate_segment(xyz_array, dem_xmin, dem_ymin, dx, dy):
            """Snap segment point cloud onto exact reference DEM cell centers via IDW."""
            xy_points = xyz_array[:, :2]
            hull = ConvexHull(xy_points)
            hull_vertices = xy_points[hull.vertices]
            min_x, min_y = np.min(hull_vertices, axis=0)
            max_x, max_y = np.max(hull_vertices, axis=0)

            min_x_snap = dem_xmin + math.floor((min_x - dem_xmin) / dx) * dx + dx / 2.0
            min_y_snap = dem_ymin + math.floor((min_y - dem_ymin) / dy) * dy + dy / 2.0
            max_x_snap = dem_xmin + math.floor((max_x - dem_xmin) / dx) * dx + dx / 2.0
            max_y_snap = dem_ymin + math.floor((max_y - dem_ymin) / dy) * dy + dy / 2.0

            x_grid_1d = np.arange(min_x_snap, max_x_snap + dx * 0.5, dx)
            y_grid_1d = np.arange(min_y_snap, max_y_snap + dy * 0.5, dy)
            grid_x, grid_y = np.meshgrid(x_grid_1d, y_grid_1d)

            flat_grid = np.column_stack((grid_x.ravel(), grid_y.ravel()))
            # Include small negative radius so points lying directly on hull edges are kept
            inside_mask = Path(hull_vertices).contains_points(flat_grid, radius=-1e-9)
            if not np.any(inside_mask):
                return np.empty((0, 3), dtype=np.float64), hull_vertices

            x_inside = flat_grid[inside_mask, 0]
            y_inside = flat_grid[inside_mask, 1]
            z_inside = idw_interpolate(xy_points, xyz_array[:, 2], x_inside, y_inside)

            return np.column_stack((x_inside, y_inside, z_inside)), hull_vertices
        
        # ---------------------------------------------------------------------
        # Main Execution Workflow
        # ---------------------------------------------------------------------

        messages.addMessage("Reading reference DEM metadata...")
        in_raster = arcpy.Raster(in_raster_ref)
        dem_xmin, dem_ymin = in_raster.extent.XMin, in_raster.extent.YMin
        cell_dx = in_raster.meanCellWidth
        cell_dy = in_raster.meanCellHeight
        spatial_ref = arcpy.Describe(in_raster_ref).spatialReference

        features = [row[0] for row in arcpy.da.SearchCursor(line_layer, "SHAPE@")]
        total_segments = sum(geom.pointCount - 1 for geom in features)
        messages.addMessage(
            f"Processing {len(selected_oids)} reach feature(s) containing {total_segments} total segments."
        )

        # Optional: Verify uphill line direction directly from start/end vertex elevations
        if flip_check:
            messages.addMessage("Checking line orientation against reference DEM...")
            flip_oids = []
            with arcpy.da.SearchCursor(line_layer, [oid_field, "SHAPE@"]) as cursor:
                for oid, geom in cursor:
                    z_start = sample_dem_elevation(in_raster_ref, geom.firstPoint.X, geom.firstPoint.Y)
                    z_end = sample_dem_elevation(in_raster_ref, geom.lastPoint.X, geom.lastPoint.Y)
                    if z_start is not None and z_end is not None and z_start > z_end:
                        flip_oids.append(oid)
                        messages.addMessage(
                            f"  OID {oid} is drawn downhill ({z_start:.2f} ft -> {z_end:.2f} ft) and will be flipped."
                        )

            if flip_oids:
                flip_layer = "p5_flip_lines"
                flip_where = f"{oid_field} IN ({','.join(str(oid) for oid in flip_oids)})"
                arcpy.management.MakeFeatureLayer(line_layer, flip_layer, where_clause=flip_where)
                arcpy.edit.FlipLine(flip_layer)
                arcpy.management.Delete(flip_layer)
            else:
                messages.addMessage("  All lines are oriented uphill.")

        # Populate Z_MIN and Z_MAX on the active line features
        arcpy.sa.AddSurfaceInformation(line_layer, in_raster_ref, "Z_MIN;Z_MAX", "BILINEAR")

        arr_fields = [
            "OID@",
            "SHAPE@XY",
            "Z_Min",
            "Z_Max",
            "bedType",
            "drainageAcres",
            "exBedSlope",
            "manningsN",
            "flowRate",
            "initialValDepth",
            "exBottomWidth",
            "exBankSlope",
            "shieldsParam",
            "critBedParam",
            "chanFormDischperUnitWidth",
            "meanGrainSize",
            "designDisch",
            "medGrainSize",
            "eqBedSlope",
            "eqBankSlope",
            "exBankHeight",
        ]
        line_arr = arcpy.da.FeatureClassToNumPyArray(line_layer, arr_fields, explode_to_points=True)

        dem_min_z_by_oid = {
            row[0]: row[1] for row in arcpy.da.SearchCursor(line_layer, [oid_field, "Z_MIN"])
        }
        final_eq_z_by_oid = dem_min_z_by_oid.copy()
        final_ex_z_by_oid = dem_min_z_by_oid.copy()

        # Determine reach processing order (Kahn's topological sort for Continuous mode)
        is_continuous = start_z_method == "Continuous (link using fromOID)"
        if is_continuous:
            valid_oid_set = set(selected_oids)
            parent_by_oid = {}
            dependencies = []

            for oid, from_oid in arcpy.da.SearchCursor(line_layer, [oid_field, "fromOID"]):
                parent = None if (from_oid is None or from_oid == oid or from_oid not in valid_oid_set) else from_oid
                parent_by_oid[oid] = oid if parent is None else parent
                dependencies.append((oid, parent))

            oid_order = []
            queue = [oid for oid, parent in dependencies if parent is None]
            while queue:
                current = queue.pop(0)
                oid_order.append(current)
                for child, parent in dependencies:
                    if parent == current:
                        queue.append(child)

            if len(oid_order) != len(selected_oids):
                raise arcpy.ExecuteError(
                    "Unable to resolve reach processing order due to circular 'fromOID' references."
                )
        else:
            oid_order = selected_oids

        poly_list = []
        snapped_point_arrays = []

        for oid in oid_order:
            feat_arr = line_arr[line_arr["OID@"] == oid]
            num_segments = len(feat_arr) - 1
            where_oid = f"{oid_field} = {oid}"

            # Compute existing bed slope from DEM if missing or non-positive
            ex_bed_slope = feat_arr["exBedSlope"][0]
            if np.isnan(ex_bed_slope) or ex_bed_slope <= 0:
                feat_length = next(arcpy.da.SearchCursor(line_layer, "SHAPE@LENGTH", where_clause=where_oid))[0]
                ex_bed_slope = max(1e-5, (feat_arr["Z_Max"][0] - feat_arr["Z_Min"][0]) / feat_length)
                with arcpy.da.UpdateCursor(line_layer, ["exBedSlope"], where_clause=where_oid) as cursor:
                    for row in cursor:
                        row[0] = float(ex_bed_slope)
                        cursor.updateRow(row)

            # Calculate equilibrium bed slope from bedType parameters (unless Custom)
            bed_type = feat_arr["bedType"][0]
            if bed_type == "Cohesive":
                eq_bed_slope = eq_slope_cohesive(feat_arr["drainageAcres"][0])
            elif bed_type == "Sand and Gravel":
                norm_depth = compute_normal_depth(
                    ex_bed_slope,
                    feat_arr["manningsN"][0],
                    feat_arr["flowRate"][0],
                    feat_arr["initialValDepth"][0],
                    feat_arr["exBottomWidth"][0],
                    feat_arr["exBankSlope"][0],
                )
                eq_bed_slope = eq_slope_sand_gravel(norm_depth)
            elif bed_type == "Coarser Than Sand":
                eq_bed_slope = eq_slope_coarser_than_sand(
                    feat_arr["shieldsParam"][0],
                    feat_arr["critBedParam"][0],
                    feat_arr["chanFormDischperUnitWidth"][0],
                    feat_arr["manningsN"][0],
                    feat_arr["meanGrainSize"][0],
                    feat_arr["designDisch"][0],
                    feat_arr["medGrainSize"][0],
                )
            else:  # "Custom"
                eq_bed_slope = feat_arr["eqBedSlope"][0]

            if bed_type != "Custom":
                with arcpy.da.UpdateCursor(line_layer, ["eqBedSlope"], where_clause=where_oid) as cursor:
                    for row in cursor:
                        row[0] = float(eq_bed_slope)
                        cursor.updateRow(row)

            slope_diff = ex_bed_slope - eq_bed_slope
            eq_bank_slope = feat_arr["eqBankSlope"][0]
            ex_bottom_width = feat_arr["exBottomWidth"][0]
            ex_bank_height = feat_arr["exBankHeight"][0]

            if is_continuous:
                upstream_of = parent_by_oid[oid]
                start_z = final_eq_z_by_oid[upstream_of]
                ex_z = final_ex_z_by_oid[upstream_of]
            else:
                start_z = dem_min_z_by_oid[oid]
                ex_z = dem_min_z_by_oid[oid]

            ex_z_offset = ex_z - start_z
            messages.addMessage(
                f"OID {oid} ({bed_type}): {num_segments} segments | Start Z: {start_z:.3f} ft | Eq Slope: {eq_bed_slope:.5f}"
            )

            coords_xy = feat_arr["SHAPE@XY"]
            prev_bearing = get_bearing(coords_xy[0][0], coords_xy[0][1], coords_xy[1][0], coords_xy[1][1])
            end_z = start_z

            for seg_idx in range(num_segments):
                sx, sy = coords_xy[seg_idx]
                ex, ey = coords_xy[seg_idx + 1]
                seg_dist = math.hypot(ex - sx, ey - sy)

                # Skip duplicate / zero-length vertices
                if seg_dist < 1e-4:
                    continue

                bearing = get_bearing(sx, sy, ex, ey)

                raw_seg_xyz = generate_segment_point_cloud(
                    eq_bed_slope,
                    eq_bank_slope,
                    ex_bottom_width,
                    ex_bank_height,
                    sx,
                    sy,
                    ex,
                    ey,
                    start_z,
                    ex_z_offset,
                    slope_diff,
                    bearing,
                    prev_bearing,
                )
                prev_bearing = bearing

                end_z = start_z + (seg_dist * eq_bed_slope)
                ex_z = ex_z + (seg_dist * ex_bed_slope)
                start_z = end_z
                ex_z_offset = ex_z - end_z

                snapped_xyz, raw_hull_verts = snap_and_interpolate_segment(
                    raw_seg_xyz, dem_xmin, dem_ymin, cell_dx, cell_dy
                )
                if len(snapped_xyz) > 0:
                    snapped_point_arrays.append(snapped_xyz)

                # Prefer snapped cell-center hull for the tighter outline; fall back safely if < 3 points
                hull_verts = None
                if len(snapped_xyz) >= 3:
                    try:
                        snapped_xy = snapped_xyz[:, :2]
                        snapped_hull = ConvexHull(snapped_xy)
                        hull_verts = snapped_xy[snapped_hull.vertices]
                    except Exception:
                        hull_verts = None

                if hull_verts is None:
                    hull_verts = raw_hull_verts

                ring = arcpy.Array([arcpy.Point(pt[0], pt[1]) for pt in hull_verts])
                poly_list.append(arcpy.Polygon(ring, spatial_reference=spatial_ref))

            final_eq_z_by_oid[oid] = end_z
            final_ex_z_by_oid[oid] = ex_z
            messages.addMessage(f"  Final equilibrium bed elevation: {end_z:.3f} ft")

        # Union segment hulls and smooth minor notches with a +/- 5 ft buffer
        messages.addMessage("Building equilibrium channel extent polygon...")
        bound_poly = poly_list[0]
        for poly in poly_list[1:]:
            bound_poly = bound_poly.union(poly)
        bound_poly = bound_poly.buffer(5).buffer(-5)
        arcpy.management.CopyFeatures(bound_poly, out_poly)

        # Deduplicate snapped cell-center points, retaining minimum Z where segments overlap
        messages.addMessage("Deduplicating snapped points and running IDW in NumPy...")
        all_points = np.vstack(snapped_point_arrays)
        unique_xy, inverse_idx = np.unique(all_points[:, :2], axis=0, return_inverse=True)
        min_z_per_cell = np.full(len(unique_xy), np.inf, dtype=np.float64)
        np.minimum.at(min_z_per_cell, inverse_idx, all_points[:, 2])

        # Build full snapped cell-center grid across the output polygon extent
        poly_ext = bound_poly.extent
        min_x_snap = dem_xmin + math.floor((poly_ext.XMin - dem_xmin) / cell_dx) * cell_dx + cell_dx / 2.0
        min_y_snap = dem_ymin + math.floor((poly_ext.YMin - dem_ymin) / cell_dy) * cell_dy + cell_dy / 2.0
        max_x_snap = dem_xmin + math.floor((poly_ext.XMax - dem_xmin) / cell_dx) * cell_dx + cell_dx / 2.0
        max_y_snap = dem_ymin + math.floor((poly_ext.YMax - dem_ymin) / cell_dy) * cell_dy + cell_dy / 2.0

        x_grid_1d = np.arange(min_x_snap, max_x_snap + cell_dx * 0.5, cell_dx)
        y_grid_1d = np.arange(min_y_snap, max_y_snap + cell_dy * 0.5, cell_dy)
        grid_x, grid_y = np.meshgrid(x_grid_1d, y_grid_1d)

        # Restrict IDW evaluation to snapped cell centers inside the buffered boundary polygon
        inside_poly_mask = np.zeros(grid_x.size, dtype=bool)
        flat_gx = grid_x.ravel()
        flat_gy = grid_y.ravel()
        for part_idx in range(bound_poly.partCount):
            part = bound_poly.getPart(part_idx)
            ring_coords = np.array([(pt.X, pt.Y) for pt in part if pt is not None])
            if len(ring_coords) >= 3:
                inside_poly_mask |= Path(ring_coords).contains_points(
                    np.column_stack((flat_gx, flat_gy)), radius=-1e-9
                )

        interp_z_flat = np.full(grid_x.size, np.nan, dtype=np.float64)
        if np.any(inside_poly_mask):
            interp_z_flat[inside_poly_mask] = idw_interpolate(
                unique_xy,
                min_z_per_cell,
                flat_gx[inside_poly_mask],
                flat_gy[inside_poly_mask],
            )

        # Convert 2D grid to raster (row 0 at top / North)
        nodata_val = -9999.0
        grid_2d = interp_z_flat.reshape(grid_x.shape)
        grid_array = np.flipud(grid_2d).astype(np.float32)
        grid_array = np.where(np.isnan(grid_array), nodata_val, grid_array)

        lower_left_corner = arcpy.Point(
            min_x_snap - cell_dx / 2.0,
            min_y_snap - cell_dy / 2.0,
        )

        with arcpy.EnvManager(
            snapRaster=in_raster_ref,
            mask=out_poly,
            cellSize=in_raster_ref,
            outputCoordinateSystem=spatial_ref,
            extent=out_poly,
        ):
            eq_surface_ras = arcpy.NumPyArrayToRaster(
                grid_array,
                lower_left_corner=lower_left_corner,
                x_cell_size=cell_dx,
                y_cell_size=cell_dy,
                value_to_nodata=nodata_val,
            )
            # Modeled equilibrium elevation cannot exceed the existing reference DEM
            min_raster = arcpy.sa.CellStatistics([eq_surface_ras, in_raster], "MINIMUM", "DATA")
            min_raster.save(out_ras)

            diff_ras = in_raster - min_raster

        # Calculate 30-year annual sediment volume credit (50% efficiency -> divide cut volume by 60)
        messages.addMessage("Calculating annual sediment credit volume (Vol_yr)...")
        poly_oid_field = arcpy.Describe(out_poly).OIDFieldName
        zs_table = r"memory\p5_zs_table"
        arcpy.sa.ZonalStatisticsAsTable(out_poly, poly_oid_field, diff_ras, zs_table, "DATA", "SUM")

        arcpy.management.AddField(out_poly, "Vol_yr", "DOUBLE")
        zs_by_oid = {row[0]: row[1] for row in arcpy.da.SearchCursor(zs_table, [poly_oid_field, "SUM"])}

        cell_area = cell_dx * cell_dy
        total_credit_vol_yr = 0.0
        with arcpy.da.UpdateCursor(out_poly, [poly_oid_field, "Vol_yr"]) as cursor:
            for row in cursor:
                vol_sum = zs_by_oid.get(row[0], 0.0) or 0.0
                vol_yr = (vol_sum * cell_area) / 60.0
                row[1] = vol_yr
                total_credit_vol_yr += vol_yr
                cursor.updateRow(row)

        arcpy.management.Delete([line_layer, zs_table])
        messages.addMessage(
            f"Estimated Annual Prevented Sediment Credit (Vol_yr): {total_credit_vol_yr:,.2f} cu ft/yr"
        )
        messages.addMessage("Protocol 5 Equilibrium Channel processing complete.")
        return

    def postExecute(self, parameters):
        p = {param.name: param for param in parameters}
        in_ref_text = p["in_raster_ref"].valueAsText
        out_ras_path = p["out_ras"].valueAsText
        out_poly_path = p["out_poly"].valueAsText
        match_sym = p["match_sym"].value

        try:
            aprx = arcpy.mp.ArcGISProject("CURRENT")
            active_map = aprx.activeMap
            if active_map is None:
                return

            # Remove any stale layers pointing to the same output paths before re-adding
            for lyr in active_map.listLayers():
                if lyr.supports("DATASOURCE"):
                    ds = os.path.normcase(lyr.dataSource)
                    if ds in (os.path.normcase(out_ras_path), os.path.normcase(out_poly_path)):
                        active_map.removeLayer(lyr)

            active_map.addDataFromPath(out_poly_path)
            out_ras_lyr = active_map.addDataFromPath(out_ras_path)

            if not match_sym or out_ras_lyr is None:
                return

            cim_ver = "V3" if int(arcpy.GetInstallInfo()["Version"].split(".")[0]) >= 3 else "V2"

            # Locate the reference DEM layer in the active map if available
            ref_lyr = None
            for lyr in active_map.listLayers():
                if lyr.name == in_ref_text or (
                    lyr.supports("DATASOURCE")
                    and os.path.normcase(lyr.dataSource) == os.path.normcase(in_ref_text)
                ):
                    ref_lyr = lyr
                    break

            if ref_lyr is not None:
                ref_cim = ref_lyr.getDefinition(cim_ver)
                if hasattr(ref_cim, "colorizer") and type(ref_cim.colorizer).__name__ == "CIMRasterStretchColorizer":
                    import copy
                    out_cim = out_ras_lyr.getDefinition(cim_ver)
                    new_col = copy.deepcopy(ref_cim.colorizer)

                    # Pull custom/displayed min & max from stretchClasses or stretchStats if present
                    stretch_classes = getattr(new_col, "stretchClasses", None) or []
                    if len(stretch_classes) >= 2:
                        c_min = float(stretch_classes[0].value)
                        c_max = float(stretch_classes[-1].value)
                        new_col.stretchStats.min = c_min
                        new_col.stretchStats.max = c_max
                        if len(stretch_classes) == 3:
                            stretch_classes[1].value = (c_min + c_max) / 2.0
                    elif getattr(new_col, "stretchStats", None) is not None:
                        if new_col.stretchStats.min is not None and new_col.stretchStats.max is not None:
                            c_min = float(new_col.stretchStats.min)
                            c_max = float(new_col.stretchStats.max)

                    new_col.stretchType = "MinimumMaximum"
                    new_col.statsType = "GlobalStats"
                    out_cim.colorizer = new_col
                    out_ras_lyr.setDefinition(out_cim)
                    return

            # Fallback if reference DEM was browsed from disk rather than selected from the map
            ref_ras = arcpy.Raster(in_ref_text)
            if ref_ras.minimum is None or ref_ras.maximum is None:
                arcpy.management.CalculateStatistics(in_ref_text)
                ref_ras = arcpy.Raster(in_ref_text)
            dem_min = float(ref_ras.minimum)
            dem_max = float(ref_ras.maximum)

            out_cim = out_ras_lyr.getDefinition(cim_ver)
            if hasattr(out_cim, "colorizer") and type(out_cim.colorizer).__name__ == "CIMRasterStretchColorizer":
                out_cim.colorizer.stretchType = "MinimumMaximum"
                out_cim.colorizer.statsType = "GlobalStats"
                out_cim.colorizer.stretchStats.min = dem_min
                out_cim.colorizer.stretchStats.max = dem_max
                stretch_classes = getattr(out_cim.colorizer, "stretchClasses", None) or []
                if len(stretch_classes) >= 2:
                    stretch_classes[0].value = dem_min
                    stretch_classes[0].label = f"{dem_min:.2f}"
                    if len(stretch_classes) == 3:
                        stretch_classes[1].value = (dem_min + dem_max) / 2.0
                    stretch_classes[-1].value = dem_max
                    stretch_classes[-1].label = f"{dem_max:.2f}"
                out_ras_lyr.setDefinition(out_cim)

        except Exception as e:
            arcpy.AddWarning(f"Could not match raster symbology automatically: {e}")
        return
