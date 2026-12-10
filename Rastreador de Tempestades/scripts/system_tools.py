"""Validate core products, calibrate causal associations, and render the sequence."""
from collections import Counter
from dataclasses import replace
from datetime import datetime
import json
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageColor, ImageDraw, ImageFont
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
        metadata_path = folder / "metadata.json"
        manifest_path = folder / "manifest.json"
        if not metadata_path.is_file():
            errors.append(f"{folder.name}: missing metadata.json; frame is referenced by sequence_summary.json but was not published completely")
            continue
        if not manifest_path.is_file():
            errors.append(f"{folder.name}: missing manifest.json; frame is referenced by sequence_summary.json but was not published completely")
            continue
        try:
            metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            errors.append(f"{folder.name}: could not read metadata/manifest ({error})")
            continue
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
    """Renderiza GIF regional com seleção de até 15 núcleos e cones de projeção."""
    summary, frames = load_sequence(output_root)
    basemap = json.loads((ROOT / "preview" / "assets" / "brazil-states.geojson").read_text(encoding="utf-8"))

    # Janela regional fixa do Sudeste para este GIF de validação/teste.
    # A cobertura operacional não determina o recorte deste produto visual.
    west, east, south, north = -51.0, -42.5, -26.0, -19.5
    viewport_polygon = Polygon([(west, south), (east, south), (east, north),
                                (west, north), (west, south)])
    region_polygon = viewport_polygon

    # sequence_summary.json pode conter referências antigas ou frames cuja
    # publicação foi interrompida. Para o GIF, usar somente frames completos;
    # nunca deixar um arquivo ausente derrubar a geração inteira.
    complete_frames = []
    skipped_frames = []
    for folder, entry in frames:
        required = [folder / "metadata.json", folder / "manifest.json", folder / "radar.png"]
        missing = [path.name for path in required if not path.is_file()]
        if missing:
            skipped_frames.append(f"{folder.name} (ausente: {', '.join(missing)})")
            continue
        try:
            manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
            metadata = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
            bounds = manifest["bounds"]
            if len(bounds) != 2 or len(bounds[0]) != 2 or len(bounds[1]) != 2:
                raise ValueError("bounds inválido")
            (raster_south, raster_west), (raster_north, raster_east) = bounds
            if raster_east <= raster_west or raster_north <= raster_south:
                raise ValueError("bounds sem extensão")
            if not metadata.get("timestamp"):
                raise ValueError("timestamp ausente em metadata")
            complete_frames.append((folder, entry))
        except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError) as error:
            skipped_frames.append(f"{folder.name} (manifest/metadata inválido: {error})")

    if skipped_frames:
        print("[warning] Frames ignorados na geração do GIF:", flush=True)
        for item in skipped_frames:
            print(f"  - {item}", flush=True)
    frames = complete_frames
    if not frames:
        raise ValueError("Nenhum frame completo disponível: são necessários metadata.json, manifest.json e radar.png.")
    if not all(math.isfinite(v) for v in (west, south, east, north)) or east <= west or north <= south:
        raise ValueError("Extensão geográfica regional inválida.")

    width, height = 1600, 1100
    map_box = (95, 110, 1505, 1000)
    map_width, map_height = map_box[2] - map_box[0], map_box[3] - map_box[1]
    mid_lat = (south + north) / 2.0
    x_span = (east - west) * math.cos(math.radians(mid_lat))
    y_span = north - south
    scale = min(map_width / x_span, map_height / y_span)
    drawn_width, drawn_height = x_span * scale, y_span * scale
    map_left = map_box[0] + (map_width - drawn_width) / 2
    map_top = map_box[1] + (map_height - drawn_height) / 2
    actual_box = (map_left, map_top, map_left + drawn_width, map_top + drawn_height)

    def project(point):
        lon, lat = float(point[0]), float(point[1])
        return (map_left + (lon - west) * math.cos(math.radians(mid_lat)) * scale,
                map_top + (north - lat) * scale)

    def clipped_polygon_parts(geometry):
        if geometry.geom_type == "Polygon":
            return [geometry]
        if geometry.geom_type == "MultiPolygon":
            return list(geometry.geoms)
        return []

    try:
        title_font = ImageFont.truetype("C:/Windows/Fonts/segoeuib.ttf", 29)
        label_font = ImageFont.truetype("C:/Windows/Fonts/segoeuib.ttf", 15)
        small_font = ImageFont.truetype("C:/Windows/Fonts/segoeui.ttf", 16)
    except OSError:
        title_font = label_font = small_font = ImageFont.load_default()

    # Seleção estável ao longo do GIF. Núcleo grande OU excepcionalmente intenso
    # entra na lista; o limite de 15 é apenas visual e não altera as detecções.
    track_stats, frame_cores = {}, []
    for folder, _ in frames:
        metadata = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
        visible = []
        for core in metadata.get("cores", []):
            geometry = shape(core["geometry"])
            area = float(core.get("area_km2", 0) or 0)
            intensity = float(core.get("intensity_max", 0) or 0)
            if not geometry.intersects(viewport_polygon) or not (area >= 60.0 or intensity >= 50.0):
                continue
            uid = core.get("track_uid")
            if uid is None:
                continue
            visible.append((core, geometry, area, intensity))
            stats = track_stats.setdefault(uid, {"max_area": 0.0, "max_intensity": 0.0, "observations": 0})
            stats["max_area"] = max(stats["max_area"], area)
            stats["max_intensity"] = max(stats["max_intensity"], intensity)
            stats["observations"] += 1
        frame_cores.append(visible)

    def significance(uid):
        stats = track_stats[uid]
        # Log(area) evita que a área domine completamente; intensidade acima de
        # 40 dBZ recebe peso quadrático para destacar núcleos muito intensos.
        area_term = math.log1p(stats["max_area"])
        intensity_term = 1.0 + max(0.0, stats["max_intensity"] - 40.0) / 10.0
        return area_term * intensity_term ** 2, stats["observations"]

    ranked = sorted(track_stats, key=significance, reverse=True)
    selected_tracks = ranked[:15]
    stable_labels = {uid: f"Núcleo {index}" for index, uid in enumerate(selected_tracks, 1)}
    stable_colors = {uid: COLORS[(index - 1) % len(COLORS)] for index, uid in enumerate(selected_tracks)}

    def draw_cone(draw, core, color):
        """Desenha envelope esquemático a partir do motion causal de três posições."""
        motion = core.get("motion") or {}
        center = core.get("centroid_lonlat") or {}
        try:
            lon0, lat0 = float(center["lon"]), float(center["lat"])
            speed = float(motion["speed_kmh"]) if motion.get("speed_kmh") is not None else None
            bearing = float(motion["bearing_deg"]) if motion.get("bearing_deg") is not None else None
            coherence = float(motion.get("direction_coherence", 0.5) or 0.5)
        except (KeyError, TypeError, ValueError):
            return False

        # Fallback causal: se o campo motion não foi publicado, estima direção
        # e velocidade somente com as duas últimas posições já observadas.
        if speed is None or bearing is None:
            history = core.get("history_lonlat") or []
            if len(history) < 2:
                return False
            try:
                previous, latest = history[-2], history[-1]
                t0 = datetime.fromisoformat(previous["timestamp"])
                t1 = datetime.fromisoformat(latest["timestamp"])
                minutes = (t1 - t0).total_seconds() / 60.0
                if minutes <= 0:
                    return False
                _, bearing, distance_m = GEOD.inv(
                    float(previous["lon"]), float(previous["lat"]),
                    float(latest["lon"]), float(latest["lat"]))
                speed = distance_m / 1000.0 / (minutes / 60.0)
            except (KeyError, TypeError, ValueError):
                return False

        if not all(math.isfinite(v) for v in (speed, bearing, coherence, lon0, lat0)) or speed <= 0:
            return False

        # Cones mais largos e contrastantes para leitura no recorte regional.
        # A largura é ilustrativa, não representa intervalo probabilístico.
        left, right, axis = [], [], []
        for lead, base_half_width in ((20, 8.0), (40, 16.0), (60, 24.0)):
            travel_m = speed * lead / 60.0 * 1000.0
            lon, lat, _ = GEOD.fwd(lon0, lat0, bearing, travel_m)
            axis.append(project((lon, lat)))
            half_width = (base_half_width + lead * max(0.0, 1.0 - coherence) * 0.18) * 1000.0
            lon_l, lat_l, _ = GEOD.fwd(lon, lat, bearing - 90.0, half_width)
            lon_r, lat_r, _ = GEOD.fwd(lon, lat, bearing + 90.0, half_width)
            left.append(project((lon_l, lat_l)))
            right.append(project((lon_r, lat_r)))
        polygon = [project((lon0, lat0))] + left + list(reversed(right))
        if len(polygon) < 4:
            return False
        rgba = (*ImageColor.getrgb(color), 78)
        outline = (*ImageColor.getrgb(color), 245)
        draw.polygon(polygon, fill=rgba)
        draw.line(polygon + [polygon[0]], fill=outline, width=4)
        draw.line([project((lon0, lat0))] + axis, fill=outline, width=3)
        return True

    def place_labels(draw, items):
        """Posiciona etiquetas sem sair do quadro e reduz colisões."""
        placed = []
        offsets = [(0, -1), (1, 0), (-1, 0), (0, 1), (1, -1), (-1, -1),
                   (1, 1), (-1, 1), (2, 0), (-2, 0), (0, -2), (2, 1), (-2, 1)]
        left, top, right, bottom = actual_box
        for core, geometry, uid, color in items:
            center = core.get("centroid_lonlat") or {"lon": geometry.centroid.x, "lat": geometry.centroid.y}
            anchor = project((center["lon"], center["lat"]))
            area = float(core.get("area_km2", 0) or 0)
            intensity = float(core.get("intensity_max", 0) or 0)
            label = stable_labels[uid]
            font = label_font
            bbox = draw.textbbox((0, 0), label, font=font)
            label_w, label_h = bbox[2] - bbox[0] + 16, bbox[3] - bbox[1] + 12
            max_w = min(270, width - 24)
            if label_w > max_w:
                try:
                    font = ImageFont.truetype("C:/Windows/Fonts/segoeuib.ttf", 12)
                except OSError:
                    font = ImageFont.load_default()
                bbox = draw.textbbox((0, 0), label, font=font)
                label_w, label_h = bbox[2] - bbox[0] + 16, bbox[3] - bbox[1] + 12
            candidates = []
            for ox, oy in offsets:
                cx = anchor[0] + ox * (label_w + 10) - label_w / 2
                cy = anchor[1] + oy * (label_h + 8) - label_h / 2
                cx = min(max(12, cx), width - label_w - 12)
                cy = min(max(90, cy), height - label_h - 82)
                rect = (cx, cy, cx + label_w, cy + label_h)
                overlap_area = sum(
                    max(0, min(rect[2], p[2]) - max(rect[0], p[0])) *
                    max(0, min(rect[3], p[3]) - max(rect[1], p[1])) for p in placed
                )
                distance = math.hypot(cx + label_w / 2 - anchor[0], cy + label_h / 2 - anchor[1])
                # Penaliza também etiquetas que invadem a moldura do mapa.
                outside = max(0, left - cx) + max(0, cy - bottom) + max(0, top - cy)
                candidates.append((overlap_area * 1000 + distance + outside * 100, rect))
            _, rect = min(candidates, key=lambda value: value[0])
            placed.append(rect)
            lx, ly, rx, ry = rect
            target = (min(max(anchor[0], lx), rx), min(max(anchor[1], ly), ry))
            draw.line((anchor[0], anchor[1], target[0], target[1]), fill="#263344", width=2)
            draw.rounded_rectangle(rect, radius=6, fill=color, outline="#17212d", width=2)
            draw.text((lx + 8, ly + 5), label, fill="#17212d", font=font)

    images = []
    for frame_index, (folder, _) in enumerate(frames):
        manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
        metadata = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
        (raster_south, raster_west), (raster_north, raster_east) = manifest["bounds"]
        canvas = Image.new("RGBA", (width, height), "#f5f7fa")
        draw = ImageDraw.Draw(canvas, "RGBA")

        # Grade e contorno da cobertura oficial, sem substituir o polígono por
        # um retângulo de recorte.
        for lon in np.arange(math.ceil(west), east + 0.01, 2):
            x = project((lon, south))[0]
            draw.line((x, actual_box[1], x, actual_box[3]), fill=(216, 222, 231, 150), width=1)
        for lat in np.arange(math.ceil(south), north + 0.01, 2):
            y = project((west, lat))[1]
            draw.line((actual_box[0], y, actual_box[2], y), fill=(216, 222, 231, 150), width=1)

        for feature in basemap.get("features", []):
            geometry = shape(feature["geometry"])
            if not geometry.intersects(viewport_polygon):
                continue
            clipped = geometry.intersection(region_polygon)
            for polygon in clipped_polygon_parts(clipped):
                draw.line([project(point) for point in polygon.exterior.coords],
                          fill=(145, 157, 174, 220), width=2)

        # O raster é recortado para a extensão integral monitorada e ajustado
        # preservando a proporção espacial (sem deformar longitude/latitude).
        with Image.open(folder / "radar.png") as source:
            x0 = max(0, int((west - raster_west) / (raster_east - raster_west) * source.width))
            x1 = min(source.width, int((east - raster_west) / (raster_east - raster_west) * source.width))
            y0 = max(0, int((raster_north - north) / (raster_north - raster_south) * source.height))
            y1 = min(source.height, int((raster_north - south) / (raster_north - raster_south) * source.height))
            if x1 > x0 and y1 > y0:
                radar = source.crop((x0, y0, x1, y1)).convert("RGBA")
                radar_w = max(1, int((east - west) * math.cos(math.radians(mid_lat)) * scale))
                radar_h = max(1, int((north - south) * scale))
                radar = radar.resize((radar_w, radar_h), Image.Resampling.BILINEAR)
                canvas.alpha_composite(radar, (int(map_left), int(map_top)))
                radar.close()

        draw = ImageDraw.Draw(canvas, "RGBA")
        visible_items, cone_count = [], 0
        for core, geometry, area, intensity in frame_cores[frame_index]:
            uid = core.get("track_uid")
            if uid not in stable_labels:
                continue
            color = stable_colors[uid]
            if draw_cone(draw, core, color):
                cone_count += 1
            visible_items.append((core, geometry, uid, color))

        visible_items.sort(key=lambda item: (
            float(item[0].get("area_km2", 0) or 0),
            float(item[0].get("intensity_max", 0) or 0)), reverse=True)
        for core, geometry, uid, color in visible_items:
            polygons = clipped_polygon_parts(geometry)
            for polygon in polygons:
                draw.line([project(point) for point in polygon.exterior.coords], fill=color, width=4)
            center = core.get("centroid_lonlat") or {"lon": geometry.centroid.x, "lat": geometry.centroid.y}
            px, py = project((center["lon"], center["lat"]))
            draw.ellipse((px - 5, py - 5, px + 5, py + 5), fill=color, outline="#17212d", width=2)

        place_labels(draw, visible_items)
        draw.rectangle((0, 0, width, 82), fill="#ffffff")
        draw.text((28, 19), "RADAR STORM TRACKER | Núcleos convectivos significativos",
                  fill="#17212d", font=title_font)
        timestamp = metadata["timestamp"].replace("T", " ")[:16]
        timestamp_box = draw.textbbox((0, 0), timestamp, font=small_font)
        draw.text((width - (timestamp_box[2] - timestamp_box[0]) - 28, 32),
                  timestamp, fill="#455468", font=small_font)
        draw.rectangle((0, 1020, width, height), fill="#ffffff")
        draw.text((28, 1034),
                  f"Cobertura monitorada | Núcleos destacados: {len(visible_items)}/15 | "
                  f"Cones de projeção: {cone_count} | Envelope ilustrativo, não probabilístico",
                  fill="#455468", font=small_font)
        images.append(canvas.convert("P", palette=Image.Palette.ADAPTIVE, colors=256))
        canvas.close()

    if not images:
        raise ValueError("Nenhum frame disponível para gerar o GIF.")
    path = Path(output_root) / "core_tracking_preview.gif"
    images[0].save(path, save_all=True, append_images=images[1:],
                   duration=summary["config"]["gif_frame_duration_ms"], loop=0, disposal=2)
    for image in images:
        image.close()
    print(path, flush=True)
    return path
