"""Validate core products, calibrate causal associations, and render the sequence."""
from collections import Counter
from dataclasses import replace
from datetime import datetime
import json
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from rasterio.features import geometry_mask
from rasterio.transform import from_bounds
from shapely.geometry import Point, Polygon, mapping, shape

from src.products import write_json
from src.storm_detection import StormDetection
from src.core_tracking import CoreTracker, GEOD, displacement, motion_from_history, trend_geometry

ROOT = Path(__file__).resolve().parents[1]
COLORS = ["#5df4ff", "#ffcf5a", "#ff7b7b", "#66f2a3", "#8ba7ff", "#f48fff"]


def load_sequence(output_root):
    output_root = Path(output_root)
    summary = json.loads((output_root / "sequence_summary.json").read_text(encoding="utf-8"))
    return summary, [(output_root / datetime.fromisoformat(entry["frame"]["timestamp"]).strftime("%Y%m%d_%H%M"),
                      entry) for entry in summary["frames"]]


def validate_outputs(output_root):
    from dataclasses import fields
    from config import TrackingConfig

    output_root = Path(output_root)
    summary, frames = load_sequence(output_root)
    allowed = {item.name for item in fields(TrackingConfig)}
    config_data = {key: value for key, value in summary["config"].items() if key in allowed}
    config = TrackingConfig(**{**config_data, "output_root": output_root})
    region = Polygon(config.coverage_polygon)
    if not region.is_valid or region.is_empty:
        raise ValueError("Configured coverage polygon is invalid")
    tolerance_region = region.buffer(1e-9)
    errors, counts, published_uids = [], Counter(), set()
    max_display = 0
    previous_time = None

    def check_inside(geometry, label):
        if geometry.is_empty or not tolerance_region.covers(geometry):
            errors.append(f"{label}: geometry escapes coverage polygon")

    for folder, entry in frames:
        metadata = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
        manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
        timestamp = datetime.fromisoformat(metadata["timestamp"])
        if previous_time and timestamp <= previous_time:
            errors.append(f"{folder.name}: non-increasing timestamp")
        previous_time = timestamp

        if metadata.get("crs") != "EPSG:4326" or manifest.get("crs") != "EPSG:4326":
            errors.append(f"{folder.name}: publication CRS is not EPSG:4326")
        if manifest.get("timestamp") != metadata.get("timestamp") or manifest.get("frame_name") != metadata.get("frame_name"):
            errors.append(f"{folder.name}: manifest and metadata frame identity differ")
        if metadata.get("coverage_type") != "polygon" or manifest.get("coverage_type") != "polygon":
            errors.append(f"{folder.name}: missing polygon coverage declaration")
        try:
            metadata_region = shape(metadata["coverage_polygon"])
            manifest_region = shape(manifest["coverage_polygon"])
            if not metadata_region.equals(region) or not manifest_region.equals(region):
                errors.append(f"{folder.name}: published coverage differs from configured polygon")
        except (KeyError, TypeError, ValueError):
            errors.append(f"{folder.name}: invalid or missing coverage polygon")

        cores = metadata.get("cores", [])
        supports = metadata.get("support_areas", [])
        ids = [core["core_id"] for core in cores]
        uids = [core["track_uid"] for core in cores]
        cells = [core["cell_id"] for core in cores]
        if any(len(values) != len(set(values)) for values in (ids, uids, cells)):
            errors.append(f"{folder.name}: duplicate IDs")
        core_by_cell = {core["cell_id"]: core for core in cores}
        support_by_id = {item["detection_id"]: item for item in supports}

        for core in cores:
            published_uids.add(core["track_uid"])
            max_display = max(max_display, core["core_id"])
            label = f"{folder.name}/core {core['track_uid']}"
            geometry = shape(core["geometry"])
            if not geometry.is_valid or geometry.is_empty or geometry.area <= 0:
                errors.append(f"{label}: invalid clipped core footprint")
            check_inside(geometry, label)
            center = core.get("centroid_lonlat", {})
            if not center or not tolerance_region.covers(Point(center["lon"], center["lat"])):
                errors.append(f"{label}: published centroid is outside coverage")
            if core.get("centroid_source") not in ("observed", "clipped_geometry"):
                errors.append(f"{label}: missing published centroid provenance")
            history = core.get("history_lonlat", [])
            times = [datetime.fromisoformat(point["timestamp"]) for point in history]
            if any(a >= b for a, b in zip(times, times[1:])) or any(time > timestamp for time in times):
                errors.append(f"{label}: invalid published causal history")
            if any(not tolerance_region.covers(Point(point["lon"], point["lat"])) for point in history):
                errors.append(f"{label}: history contains coordinates outside coverage")
            support_id = core.get("support_detection_id")
            owner = support_by_id.get(support_id)
            if support_id is not None and (owner is None or core["cell_id"] not in owner["cell_ids"] or
                                           not shape(owner["geometry"]).covers(geometry)):
                errors.append(f"{label}: invalid clipped displacement support")
            motion = core.get("motion")
            if motion and (motion.get("uses_future_data") or motion.get("observed_intervals") != 2 or
                           len(motion.get("source_timestamps", [])) != 3 or
                           any(datetime.fromisoformat(value) > timestamp for value in motion["source_timestamps"])):
                errors.append(f"{label}: invalid causal motion metadata")
            trend = core.get("trend")
            if trend:
                trend_geometry = shape(trend["geometry"])
                if not trend_geometry.is_valid or trend_geometry.is_empty:
                    errors.append(f"{label}: invalid clipped trend geometry")
                check_inside(trend_geometry, label + "/trend")
                if trend.get("axis"):
                    check_inside(shape(trend["axis"]), label + "/trend axis")
                for key in ("length_km", "near_width_km", "far_width_km"):
                    if not math.isclose(trend[key], getattr(config, "corridor_" + key), abs_tol=1e-9):
                        errors.append(f"{label}: non-fixed corridor dimension")

        for support in supports:
            geometry = shape(support["geometry"])
            if not geometry.is_valid or geometry.is_empty or geometry.area <= 0:
                errors.append(f"{folder.name}/support {support['detection_id']}: invalid clipped geometry")
            check_inside(geometry, f"{folder.name}/support {support['detection_id']}")
            center = support.get("centroid_lonlat", {})
            if not center or not tolerance_region.covers(Point(center["lon"], center["lat"])):
                errors.append(f"{folder.name}/support {support['detection_id']}: centroid outside coverage")
            if support.get("centroid_source") not in ("observed", "clipped_geometry"):
                errors.append(f"{folder.name}/support {support['detection_id']}: missing centroid provenance")
            if any(cell_id not in core_by_cell for cell_id in support["cell_ids"]):
                errors.append(f"{folder.name}/support {support['detection_id']}: references unpublished core")

        expected_counts = {
            "cells": len(cores), "support": len(supports),
            "trends": sum(core.get("trend") is not None for core in cores),
        }
        for filename, layer_key in (("cells.geojson", "cells"), ("support.geojson", "support"),
                                    ("trends.geojson", "trends"), ("tracks.geojson", "tracks")):
            payload = json.loads((folder / filename).read_text(encoding="utf-8"))
            features = payload.get("features", [])
            for feature in features:
                geometry = shape(feature["geometry"])
                if not geometry.is_valid or geometry.is_empty:
                    errors.append(f"{folder.name}: invalid geometry in {filename}")
                check_inside(geometry, f"{folder.name}/{filename}")
            layer = manifest.get("layers", {}).get(layer_key, {})
            if layer.get("feature_count") != len(features):
                errors.append(f"{folder.name}: {filename} feature count differs from manifest")
            if layer_key in expected_counts and expected_counts[layer_key] != len(features):
                errors.append(f"{folder.name}: {filename} count differs from metadata")
            counts[layer_key] += len(features)

        support_payload = json.loads((folder / "support.geojson").read_text(encoding="utf-8"))
        support_features = {feature["properties"]["detection_id"]: feature
                            for feature in support_payload["features"]}
        for support in supports:
            feature = support_features.get(support["detection_id"])
            if feature is None or not shape(feature["geometry"]).equals(shape(support["geometry"])):
                errors.append(f"{folder.name}: support GeoJSON differs from metadata geometry")
        trend_payload = json.loads((folder / "trends.geojson").read_text(encoding="utf-8"))
        trend_features = {feature["properties"]["track_uid"]: feature
                          for feature in trend_payload["features"]}
        for core in cores:
            if core.get("trend"):
                feature = trend_features.get(core["track_uid"])
                if feature is None or not shape(feature["geometry"]).equals(shape(core["trend"]["geometry"])):
                    errors.append(f"{folder.name}: trends GeoJSON differs from metadata geometry")
        cells_payload = json.loads((folder / "cells.geojson").read_text(encoding="utf-8"))
        cell_features = {feature["properties"]["cell_id"]: feature for feature in cells_payload["features"]}
        for core in cores:
            feature = cell_features.get(core["cell_id"])
            if feature is None or not shape(feature["geometry"]).equals(shape(core["geometry"])):
                errors.append(f"{folder.name}: cells GeoJSON differs from metadata geometry")

        reported = metadata.get("summary", {})
        if (reported.get("total_cores") != len(cores) or
                reported.get("total_support_areas") != len(supports) or
                reported.get("published_trends") != expected_counts["trends"]):
            errors.append(f"{folder.name}: metadata summary counts are inconsistent")
        sequence_counts = (
            entry.get("segmentation", {}).get("total_cores"),
            entry.get("segmentation", {}).get("total_storms"),
            entry.get("tracking", {}).get("total_cores"),
            entry.get("tracking", {}).get("total_support_areas"),
        )
        if sequence_counts != (len(cores), len(supports), len(cores), len(supports)):
            errors.append(f"{folder.name}: sequence summary counts differ from published metadata")
        frame_bounds = entry.get("frame", {}).get("bounds", {})
        if frame_bounds and not all(math.isclose(frame_bounds[key], value, abs_tol=1e-9)
                                     for key, value in zip(("bottom", "left", "top", "right"),
                                                           (manifest["bounds"][0][0], manifest["bounds"][0][1],
                                                            manifest["bounds"][1][0], manifest["bounds"][1][1]))):
            errors.append(f"{folder.name}: sequence summary bounds differ from manifest")
        if entry.get("frame", {}).get("width") != manifest.get("raster", {}).get("width") or \
                entry.get("frame", {}).get("height") != manifest.get("raster", {}).get("height"):
            errors.append(f"{folder.name}: sequence summary raster dimensions differ from manifest")
        counts["cores"] += len(cores)
        counts["support_observations"] += len(supports)

        raster = manifest.get("raster", {})
        try:
            with Image.open(folder / manifest["layers"]["radar"]["path"]) as image:
                rgba = np.asarray(image.convert("RGBA"))
                if image.size != (raster["width"], raster["height"]):
                    errors.append(f"{folder.name}: radar dimensions differ from manifest")
                (south, west), (north, east) = manifest["bounds"]
                if manifest["bounds"] != raster["bounds"]:
                    errors.append(f"{folder.name}: manifest and raster bounds differ")
                affine = from_bounds(west, south, east, north, raster["width"], raster["height"])
                inside = geometry_mask([mapping(region)], out_shape=(raster["height"], raster["width"]),
                                       transform=affine, invert=True, all_touched=False)
                alpha = rgba[..., 3] > 0
                if np.any(alpha & ~inside):
                    errors.append(f"{folder.name}: radar has visible pixels outside coverage polygon")
                if int(alpha.sum()) != raster.get("rendered_pixels"):
                    errors.append(f"{folder.name}: radar visible-pixel count differs from manifest")
        except (KeyError, OSError, ValueError) as error:
            errors.append(f"{folder.name}: radar validation failed ({error})")

        if any(not (folder / layer["path"]).is_file() for layer in manifest.get("layers", {}).values()):
            errors.append(f"{folder.name}: missing manifest layer")

    report = {"passed": not errors, "total_frames": len(frames), "counts": dict(counts),
              "distinct_track_uids": len(published_uids), "max_display_core_id": max_display,
              "errors": errors,
              "scope": "Published geometry, raster mask, metadata consistency and causal metadata; "
                       "tracking associations use uncropped cache geometries."}
    write_json(output_root / "validation_report.json", report)
    print(f"Validation: {len(frames)} frames, {len(errors)} errors", flush=True)
    if errors:
        raise ValueError("\n".join(errors[:20]))
    return report


def distribution(values):
    return {"n": len(values), "median": float(np.median(values)) if values else None,
            "p90": float(np.percentile(values, 90)) if values else None}


def evaluate(cache, config, registrations):
    tracker = CoreTracker(config, registrations)
    counts, lengths, observed = Counter(), Counter(), {}
    angle_errors, innovations, translated_innovations = [], [], []
    max_display = 0
    snapshots = []
    for item in cache:
        timestamp = datetime.fromisoformat(item["timestamp"])
        result = tracker.update(StormDetection(item["cores"], item["storms"]), timestamp)
        snapshots.append(result.cores)
        for c in result.cores:
            uid = c["track_uid"]
            lengths[uid] += 1
            counts[c["association"]["method"]] += 1
            max_display = max(max_display, c["core_id"])
            prior = observed.get(uid)
            # Only evaluation reads the next observation; tracker has already emitted its prediction.
            if prior and not (c["lineage"]["split"] or c["lineage"]["merge"]) and prior["motion"]:
                minutes = (timestamp - datetime.fromisoformat(prior["history_lonlat"][-1]["timestamp"])).total_seconds() / 60
                east, north, distance = displacement(prior["centroid_lonlat"], c["centroid_lonlat"])
                if distance >= config.motion_min_displacement_km * 1000:
                    bearing = math.degrees(math.atan2(east, north)) % 360
                    angle_errors.append(abs((bearing - prior["motion"]["bearing_deg"] + 180) % 360 - 180))
                    lon, lat, _ = GEOD.fwd(prior["centroid_lonlat"]["lon"], prior["centroid_lonlat"]["lat"],
                                          prior["motion"]["bearing_deg"], prior["motion"]["speed_kmh"] * minutes / .06)
                    innovations.append(displacement({"lon": lon, "lat": lat}, c["centroid_lonlat"])[2] / 1000)
            if prior and c["association"]["translation"]:
                from src.storm_detection import AREA_TRANSFORM
                x0, y0 = AREA_TRANSFORM(prior["centroid_lonlat"]["lon"], prior["centroid_lonlat"]["lat"])
                x1, y1 = AREA_TRANSFORM(c["centroid_lonlat"]["lon"], c["centroid_lonlat"]["lat"])
                translation = c["association"]["translation"]
                translated_innovations.append(math.hypot(x1-x0-translation["xoff_m"],
                                                        y1-y0-translation["yoff_m"]) / 1000)
            observed[uid] = c
            counts["corridors"] += c["trend"] is not None
        for event in result.events:
            counts[event["type"]] += event.get("candidate_count", 1)
    row = {"overlap_threshold": config.overlap_threshold, "motion_min_coherence": config.motion_min_coherence,
           "use_support_motion": config.use_support_motion,
           "use_history_fallback": config.use_history_fallback, "distinct_track_uids": len(lengths),
           "max_display_core_id": max_display, **dict(counts),
           "single_observation_tracks": sum(v == 1 for v in lengths.values()),
           "tracks_ge_3_observations": sum(v >= 3 for v in lengths.values()),
           "track_observation_count": distribution(list(lengths.values())),
           "next_direction_error_deg": distribution(angle_errors),
           "next_centroid_error_km": distribution(innovations),
           "translation_centroid_residual_km": distribution(translated_innovations)}
    return row, snapshots


def compare_overlaps(cache_dir, output_root, config):
    summary, _ = load_sequence(output_root)
    cache = []
    for entry in summary["frames"]:
        path = Path(cache_dir) / (entry["frame"]["frame_name"] + ".json")
        item = json.loads(path.read_text(encoding="utf-8"))
        if (item["signature"]["version"] != 3 or
            item["signature"]["thresholds"] != [config.core_threshold, config.storm_threshold] or
            item["signature"]["areas"] != [config.core_min_area_km2, config.storm_min_area_km2]):
            raise ValueError(f"Detection cache configuration mismatch: {path}")
        cache.append(item)
    experiments = [
        ("direct_10", replace(config, overlap_threshold=.10, use_support_motion=False, use_history_fallback=False)),
        ("history_10", replace(config, overlap_threshold=.10, use_support_motion=False, use_history_fallback=True)),
        ("support_10", replace(config, overlap_threshold=.10)),
        ("support_20", replace(config, overlap_threshold=.20)),
        ("support_30", replace(config, overlap_threshold=.30)),
    ]
    registrations, rows, selected = {}, [], None
    for name, candidate in experiments:
        row, snapshots = evaluate(cache, candidate, registrations)
        rows.append({"experiment": name, **row})
        if candidate.overlap_threshold == config.overlap_threshold and candidate.use_support_motion:
            selected = snapshots
        print(f"{name}: {row['distinct_track_uids']} tracks, {row['single_observation_tracks']} single observations",
              flush=True)
    if selected is None:
        _, selected = evaluate(cache, config, registrations)
    # Heading weights evaluated on the SAME associations to avoid candidate-population confounding.
    headings = []
    for weight in (1.0, 2.0, 3.0):
        for coherence in (.70, .85):
            cfg = replace(config, motion_recent_weight=weight, motion_min_coherence=coherence)
            observed, angles, next_errors = {}, [], []
            for cores in selected:
                for c in cores:
                    before = observed.get(c["track_uid"])
                    if before and not(c["lineage"]["split"] or c["lineage"]["merge"]):
                        motion = motion_from_history(before["history_lonlat"], cfg, before.get("motion_steps"))
                        if motion and motion["direction_coherence"] >= coherence:
                            east, north, distance = displacement(before["centroid_lonlat"], c["centroid_lonlat"])
                            if distance >= cfg.motion_min_displacement_km * 1000:
                                bearing = math.degrees(math.atan2(east, north)) % 360
                                angles.append(abs((bearing - motion["bearing_deg"] + 180) % 360 - 180))
                                minutes = (datetime.fromisoformat(c["history_lonlat"][-1]["timestamp"]) -
                                           datetime.fromisoformat(before["history_lonlat"][-1]["timestamp"])).total_seconds()/60
                                lon, lat, _ = GEOD.fwd(before["centroid_lonlat"]["lon"], before["centroid_lonlat"]["lat"],
                                                      motion["bearing_deg"], motion["speed_kmh"] * minutes / .06)
                                next_errors.append(displacement({"lon": lon, "lat": lat}, c["centroid_lonlat"])[2]/1000)
                    observed[c["track_uid"]] = c
            headings.append({"recent_weight": weight, "min_coherence": coherence,
                             "next_direction_error_deg": distribution(angles),
                             "next_centroid_error_km": distribution(next_errors)})
    sizes = []
    # Dimensions are display settings; quantify past-step distance coverage, not forecast skill.
    steps = [displacement(c["history_lonlat"][-2], c["history_lonlat"][-1])[2]/1000
             for cores in selected for c in cores if len(c["history_lonlat"]) >= 2]
    for length in (10, 20, 30):
        sizes.append({"length_km": length, "near_width_km": 10, "far_width_km": 20,
                      "fraction_observed_steps_le_length": float(np.mean(np.array(steps) <= length)) if steps else None})
    payload = {
        "frames": len(cache), "definition": "Core intersection / smaller core area in EPSG:6933",
        "association_results": rows, "heading_results_same_associations": headings,
        "corridor_display_sizes": sizes, "observed_step_km": distribution(steps),
        "selected_config": config.to_dict(),
        "limits": ["Unlabeled sequence: fewer births is not proof of identity accuracy.",
                   "Direction errors use subsequent associated centroids only during evaluation.",
                   "Same sequence used for tuning and evaluation; no independent validation set.",
                   "Heading comparisons share associations; coherence filters change evaluation sample sizes.",
                   "Growth, splitting and shape changes can move centroids without equivalent transport.",
                   "Corridor dimensions are fixed display settings, not calibrated forecast horizons."],
    }
    write_json(Path(output_root) / "calibration_report.json", payload)
    return payload


def rings(geometry):
    polygons = [geometry["coordinates"]] if geometry["type"] == "Polygon" else geometry["coordinates"]
    return [ring for polygon in polygons for ring in polygon]


def line_parts(geometry):
    if geometry["type"] == "LineString":
        return [geometry["coordinates"]]
    if geometry["type"] == "MultiLineString":
        return geometry["coordinates"]
    return []


def generate_gif(output_root):
    """Render a regional validation GIF with only the most significant convective cores."""
    summary, frames = load_sequence(output_root)
    basemap = json.loads((ROOT / "preview" / "assets" / "brazil-states.geojson").read_text(encoding="utf-8"))

    # Validation view: São Paulo state and southern Minas Gerais.
    west, east = -51.0, -42.5
    south, north = -26.0, -19.5
    width, height = 1200, 1000
    map_box = (70, 105, 1150, 930)
    map_width, map_height = map_box[2] - map_box[0], map_box[3] - map_box[1]

    try:
        title_font = ImageFont.truetype("C:/Windows/Fonts/segoeui.ttf", 25)
        label_font = ImageFont.truetype("C:/Windows/Fonts/segoeuib.ttf", 17)
        small_font = ImageFont.truetype("C:/Windows/Fonts/segoeui.ttf", 15)
    except OSError:
        title_font = label_font = small_font = ImageFont.load_default()

    def project(point):
        lon, lat = point[0], point[1]
        return (map_box[0] + (lon - west) / (east - west) * map_width,
                map_box[1] + (north - lat) / (north - south) * map_height)

    def geometry_rings(geometry):
        if geometry.geom_type == "Polygon":
            polygons = [geometry]
        elif geometry.geom_type == "MultiPolygon":
            polygons = list(geometry.geoms)
        else:
            polygons = []
        return [ring.coords for polygon in polygons for ring in polygon.exterior.coords and [polygon.exterior]]

    images = []
    for folder, _ in frames:
        manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
        metadata = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
        (raster_south, raster_west), (raster_north, raster_east) = manifest["bounds"]

        canvas = Image.new("RGBA", (width, height), "#f5f7fa")
        draw = ImageDraw.Draw(canvas)

        # Light geographic grid and labels.
        for lon in np.arange(math.ceil(west), east + 0.01, 1):
            x = project((lon, south))[0]
            draw.line((x, map_box[1], x, map_box[3]), fill="#d8dee7", width=1)
            draw.text((x + 3, map_box[3] + 5), f"{abs(lon):g}°W", fill="#596579", font=small_font)
        for lat in np.arange(math.ceil(south), north + 0.01, 1):
            y = project((west, lat))[1]
            draw.line((map_box[0], y, map_box[2], y), fill="#d8dee7", width=1)
            draw.text((8, y - 9), f"{lat:g}°S", fill="#596579", font=small_font)

        # Draw state boundaries in the regional extent.
        for feature in basemap["features"]:
            geometry = shape(feature["geometry"])
            if not geometry.intersects(Polygon([(west, south), (east, south),
                                                (east, north), (west, north)])):
                continue
            polygons = [geometry] if geometry.geom_type == "Polygon" else (
                list(geometry.geoms) if geometry.geom_type == "MultiPolygon" else [])
            for polygon in polygons:
                coords = [(x, y) for x, y, *_ in polygon.exterior.coords
                          if west - 1 <= x <= east + 1 and south - 1 <= y <= north + 1]
                if len(coords) >= 2:
                    draw.line([project(point) for point in coords], fill="#aab4c2", width=2)

        # Crop the stored radar raster to the same regional view.
        with Image.open(folder / "radar.png") as source:
            x0 = max(0, int((west - raster_west) / (raster_east - raster_west) * source.width))
            x1 = min(source.width, int((east - raster_west) / (raster_east - raster_west) * source.width))
            y0 = max(0, int((raster_north - north) / (raster_north - raster_south) * source.height))
            y1 = min(source.height, int((raster_north - south) / (raster_north - raster_south) * source.height))
            if x1 > x0 and y1 > y0:
                radar = source.crop((x0, y0, x1, y1)).convert("RGBA").resize(
                    (map_width, map_height), Image.Resampling.BILINEAR)
                canvas.alpha_composite(radar, (map_box[0], map_box[1]))
                radar.close()

        draw = ImageDraw.Draw(canvas, "RGBA")
        region_polygon = Polygon([(west, south), (east, south), (east, north), (west, north)])

        # Visual filtering only: all detections remain untouched in GeoJSON and tracking.
        candidates = []
        for core in metadata.get("cores", []):
            geometry = shape(core["geometry"])
            if not geometry.intersects(region_polygon):
                continue
            area = float(core.get("area_km2", 0))
            intensity = float(core.get("intensity_max", 0))
            if area >= 60 and intensity >= 40:
                candidates.append((core, geometry, area, intensity))
        candidates.sort(key=lambda item: (item[2], item[3]), reverse=True)
        if candidates:
            area_cutoff = max(80.0, float(np.percentile([item[2] for item in candidates], 40)))
            selected = [item for item in candidates if item[2] >= area_cutoff][:8]
            if not selected:
                selected = candidates[:4]
        else:
            selected = []

        for index, (core, geometry, area, intensity) in enumerate(selected, 1):
            color = COLORS[(index - 1) % len(COLORS)]
            minx, miny, maxx, maxy = geometry.bounds
            # Bounding box follows the visual language of the reference product.
            upper_left, lower_right = project((minx, maxy)), project((maxx, miny))
            draw.rectangle((upper_left[0], upper_left[1], lower_right[0], lower_right[1]),
                           outline=color, width=4)
            polygons = [geometry] if geometry.geom_type == "Polygon" else (
                list(geometry.geoms) if geometry.geom_type == "MultiPolygon" else [])
            for polygon in polygons:
                draw.line([project(point) for point in polygon.exterior.coords],
                          fill=color, width=3)
            trend = core.get("trend")
            if trend:
                trend_geometry = shape(trend["geometry"])
                trend_parts = [trend_geometry] if trend_geometry.geom_type == "Polygon" else (
                    list(trend_geometry.geoms) if trend_geometry.geom_type == "MultiPolygon" else [])
                for part in trend_parts:
                    draw.line([project(point) for point in part.exterior.coords],
                              fill=color, width=2)
                if trend.get("axis"):
                    axis = shape(trend["axis"])
                    lines = [axis] if axis.geom_type == "LineString" else (
                        list(axis.geoms) if axis.geom_type == "MultiLineString" else [])
                    for line in lines:
                        draw.line([project(point) for point in line.coords], fill=color, width=4)

            # Label is anchored to the selected core; no raw numeric IDs or speed clutter.
            label = f"Núcleo {index:02d}"
            text_box = draw.textbbox((0, 0), label, font=label_font)
            label_w, label_h = text_box[2] - text_box[0], text_box[3] - text_box[1]
            lx = max(map_box[0], min(upper_left[0], map_box[2] - label_w - 14))
            ly = max(map_box[1], upper_left[1] - label_h - 14)
            draw.rectangle((lx, ly, lx + label_w + 14, ly + label_h + 10),
                           fill=color, outline="#263344", width=1)
            draw.text((lx + 7, ly + 4), label, fill="#17212d", font=label_font)

        # Header and footer frame the map without covering radar echoes.
        draw.rectangle((0, 0, width, 78), fill="#ffffff")
        draw.text((28, 18), "Núcleos convectivos significativos", fill="#17212d", font=title_font)
        timestamp = metadata["timestamp"].replace("T", " ")[:16]
        timestamp_box = draw.textbbox((0, 0), timestamp, font=small_font)
        draw.text((width - (timestamp_box[2] - timestamp_box[0]) - 28, 30),
                  timestamp, fill="#455468", font=small_font)
        draw.rectangle((0, 960, width, height), fill="#ffffff")
        draw.text((28, 968),
                  f"Visualização regional | Núcleos selecionados: {len(selected)} | "
                  f"Detecção operacional preservada",
                  fill="#455468", font=small_font)

        images.append(canvas.convert("P", palette=Image.Palette.ADAPTIVE, colors=256))
        canvas.close()

    path = Path(output_root) / "core_tracking_preview.gif"
    images[0].save(path, save_all=True, append_images=images[1:],
                   duration=summary["config"]["gif_frame_duration_ms"], loop=0, disposal=2)
    for image in images:
        image.close()
    print(path, flush=True)
    return path
