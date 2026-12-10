#!/usr/bin/env python3
"""Avalia previsões por associação espacial independente de track_uid.

Cada previsão causal é projetada para o horário-alvo e associada globalmente,
uma a uma, aos núcleos observados por distância geodésica. UIDs são apenas
metadados diagnósticos e nunca participam da decisão de correspondência.
"""
from __future__ import annotations
import argparse, csv, json, math
from collections import defaultdict
from datetime import datetime, timedelta
from pathlib import Path
from statistics import mean, median
from scipy.optimize import linear_sum_assignment
from pyproj import Geod, Transformer
from shapely.geometry import shape
from shapely.affinity import translate
from shapely.ops import transform as transform_geometry

GEOD = Geod(ellps="WGS84")
TO_M = Transformer.from_crs("EPSG:4326", "EPSG:6933", always_xy=True)
PROJECT_ROOT = Path(__file__).resolve().parents[1]

def center(core):
    point = core.get("centroid_lonlat")
    if point:
        return {"lon": float(point["lon"]), "lat": float(point["lat"])}
    centroid = shape(core["geometry"]).centroid
    return {"lon": centroid.x, "lat": centroid.y}

def distance_bearing(a, b):
    azimuth, _, meters = GEOD.inv(a["lon"], a["lat"], b["lon"], b["lat"])
    return meters / 1000.0, azimuth % 360.0

def angle_diff(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)

def stats(values):
    values = [float(value) for value in values if value is not None and math.isfinite(float(value))]
    if not values:
        return {"n": 0, "mean": None, "median": None, "p90": None}
    ordered = sorted(values)
    return {"n": len(ordered), "mean": mean(ordered), "median": median(ordered),
            "p90": ordered[min(len(ordered)-1, math.ceil(.9*len(ordered))-1)]}

def load(root):
    if not root.exists():
        raise SystemExit(f"Diretório de saídas não encontrado: {root}")
    frames = []
    for metadata_path in sorted(root.rglob("metadata.json")):
        folder = metadata_path.parent
        try:
            metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
            value = metadata.get("timestamp")
            try:
                timestamp = datetime.fromisoformat(str(value).replace("Z", "+00:00")) if value else datetime.strptime(folder.name, "%Y%m%d_%H%M")
            except ValueError:
                timestamp = datetime.strptime(folder.name, "%Y%m%d_%H%M")
            frames.append((timestamp, folder, metadata))
        except Exception as exc:
            print(f"[AVISO] Ignorando {metadata_path}: {exc}")
    frames.sort(key=lambda item: (item[0], str(item[1])))
    seen = {}
    for timestamp, folder, _ in frames:
        if timestamp in seen:
            raise SystemExit(f"Timestamp duplicado ({timestamp.isoformat()}) em {seen[timestamp]} e {folder}.")
        seen[timestamp] = folder
    print(f"[INFO] Frames encontrados: {len(frames)}")
    return frames

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", default=str(PROJECT_ROOT / "outputs"))
    parser.add_argument("--report-dir", default=str(PROJECT_ROOT / "outputs" / "validation" / "forecast"))
    parser.add_argument("--horizons", default="20,40,60")
    parser.add_argument("--time-tolerance-min", type=float, default=5)
    parser.add_argument("--max-association-distance-km", type=float, default=80,
                        help="Raio máximo para associar previsão e núcleo observado.")
    parser.add_argument("--hit-position-km", type=float, default=20)
    parser.add_argument("--hit-iou", type=float, default=0.10)
    parser.add_argument("--hit-direction-deg", type=float, default=45)
    args = parser.parse_args()
    horizons = [int(value) for value in args.horizons.split(",")]
    root = Path(args.output_root)
    if not root.is_absolute():
        root = PROJECT_ROOT / root
    frames = load(root)
    if len(frames) < 2:
        raise SystemExit("São necessários ao menos dois frames.")
    rows = []
    target_counts = defaultdict(int)
    unmatched_observed = defaultdict(int)

    for origin_time, origin_folder, origin_meta in frames:
        source_cores = []
        for core in origin_meta.get("cores", []):
            motion = core.get("motion") or {}
            if motion.get("uses_future_data") is not False:
                continue
            if motion.get("speed_kmh") is None or motion.get("bearing_deg") is None:
                continue
            source_cores.append((core, center(core), shape(core["geometry"]), motion))

        for horizon in horizons:
            target_time = origin_time + timedelta(minutes=horizon)
            available = [(abs((timestamp-target_time).total_seconds()/60), timestamp, folder, meta)
                         for timestamp, folder, meta in frames
                         if abs((timestamp-target_time).total_seconds()/60) <= args.time_tolerance_min]
            if not available or not source_cores:
                continue
            _, valid_time, target_folder, target_meta = min(available, key=lambda item: item[0])
            elapsed = (valid_time-origin_time).total_seconds()/60.0
            if elapsed <= 0:
                continue
            targets = target_meta.get("cores", [])
            target_centers = [center(core) for core in targets]
            target_counts[horizon] += len(targets)

            predictions = []
            for core, origin, geometry, motion in source_cores:
                speed = float(motion["speed_kmh"])
                bearing = float(motion["bearing_deg"])
                predicted_lon, predicted_lat, _ = GEOD.fwd(
                    origin["lon"], origin["lat"], bearing, speed * 1000.0 * elapsed / 60.0)
                predictions.append({
                    "core": core, "origin": origin, "geometry": geometry,
                    "speed": speed, "bearing": bearing,
                    "predicted": {"lon": predicted_lon, "lat": predicted_lat}
                })

            # Matching global um-a-um. A distância entre posição prevista e
            # centro observado é independente da identidade interna do tracker.
            assignments = {}
            if predictions and targets:
                costs = [[distance_bearing(pred["predicted"], observed)[0]
                          for observed in target_centers] for pred in predictions]
                matrix = [[value if value <= args.max_association_distance_km else 1e9
                           for value in row] for row in costs]
                row_indices, col_indices = linear_sum_assignment(matrix)
                assignments = {int(i): int(j) for i, j in zip(row_indices, col_indices)
                               if matrix[i][j] < 1e8}
            matched_targets = set(assignments.values())
            unmatched_observed[horizon] += len(targets) - len(matched_targets)

            for index, pred in enumerate(predictions):
                target_index = assignments.get(index)
                base = {
                    "origin_time": origin_time.isoformat(), "valid_time": valid_time.isoformat(),
                    "origin_frame": origin_folder.name, "target_frame": target_folder.name,
                    "track_uid_diagnostic_only": pred["core"].get("track_uid"),
                    "horizon_min": horizon, "lead_actual_min": elapsed,
                    "pred_lon": pred["predicted"]["lon"], "pred_lat": pred["predicted"]["lat"],
                    "pred_speed_kmh": pred["speed"], "pred_direction_deg": pred["bearing"],
                    "matched": target_index is not None,
                    "trajectory_hit": False,
                    "observed_core_index": target_index
                }
                if target_index is None:
                    base.update({
                        "obs_lon": None, "obs_lat": None, "position_error_km": None,
                        "obs_net_speed_kmh": None, "speed_error_kmh": None,
                        "obs_net_direction_deg": None, "direction_error_deg": None,
                        "spatial_iou": None, "miss_reason": "no_spatial_match_within_gate"
                    })
                    rows.append(base)
                    continue

                target = targets[target_index]
                observed = target_centers[target_index]
                position_error, _ = distance_bearing(pred["predicted"], observed)
                net_distance, net_bearing = distance_bearing(pred["origin"], observed)
                observed_speed = net_distance / (elapsed / 60.0)
                speed_error = abs(pred["speed"] - observed_speed)
                direction_error = angle_diff(pred["bearing"], net_bearing) if net_distance >= .5 else None

                x0, y0 = TO_M.transform(pred["origin"]["lon"], pred["origin"]["lat"])
                x1, y1 = TO_M.transform(pred["predicted"]["lon"], pred["predicted"]["lat"])
                origin_metric = transform_geometry(TO_M.transform, pred["geometry"])
                observed_metric = transform_geometry(TO_M.transform, shape(target["geometry"]))
                predicted_metric = translate(origin_metric, xoff=x1-x0, yoff=y1-y0)
                union_area = predicted_metric.union(observed_metric).area
                iou = predicted_metric.intersection(observed_metric).area / union_area if union_area > 0 else None
                hit = (position_error <= args.hit_position_km and iou is not None and
                       iou >= args.hit_iou and direction_error is not None and
                       direction_error <= args.hit_direction_deg)
                base.update({
                    "obs_lon": observed["lon"], "obs_lat": observed["lat"],
                    "position_error_km": position_error,
                    "obs_net_speed_kmh": observed_speed, "speed_error_kmh": speed_error,
                    "obs_net_direction_deg": net_bearing, "direction_error_deg": direction_error,
                    "spatial_iou": iou, "trajectory_hit": bool(hit), "miss_reason": None,
                    "matched_track_uid_diagnostic_only": target.get("track_uid")
                })
                rows.append(base)

    out = Path(args.report_dir)
    if not out.is_absolute():
        out = PROJECT_ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    if rows:
        with (out / "forecast_validation_cases.csv").open("w", newline="", encoding="utf-8-sig") as file:
            writer = csv.DictWriter(file, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

    summary = {}
    for horizon in horizons:
        subset = [row for row in rows if row["horizon_min"] == horizon]
        matched = [row for row in subset if row["matched"]]
        total = len(subset)
        summary[str(horizon)] = {
            "forecasts": total,
            "matched_forecasts": len(matched),
            "unmatched_forecasts": total-len(matched),
            "observed_cores_in_target_frames": target_counts[horizon],
            "unmatched_observed_cores": unmatched_observed[horizon],
            "match_coverage_pct": 100*len(matched)/total if total else None,
            "position_error_km": stats([row["position_error_km"] for row in matched]),
            "speed_error_kmh": stats([row["speed_error_kmh"] for row in matched]),
            "direction_error_deg": stats([row["direction_error_deg"] for row in matched]),
            "spatial_iou": stats([row["spatial_iou"] for row in matched]),
            # Denominador inclui previsões sem correspondência: toda previsão
            # não associada é contabilizada como falha, não desaparece da taxa.
            "trajectory_hit_rate_pct": 100*sum(bool(row["trajectory_hit"]) for row in subset)/total if total else None
        }
    report = {
        "horizons_minutes": horizons, "summary": summary,
        "association": {
            "method": "Hungarian one-to-one assignment using geodesic distance from predicted position to observed core centroid",
            "max_association_distance_km": args.max_association_distance_km,
            "track_uid_used_for_matching": False
        },
        "hit_definition": {"position_error_km_max": args.hit_position_km,
                           "iou_min": args.hit_iou, "direction_error_deg_max": args.hit_direction_deg},
        "time_tolerance_minutes": args.time_tolerance_min, "cases_total": len(rows),
        "method": "Causal motion at origin time; independent spatial matching at target time. Unmatched forecasts count as misses.",
        "limitations": [
            "A associação espacial reduz o viés de sobrevivência do UID, mas o raio de associação e os critérios de acerto ainda são escolhas metodológicas.",
            "O matching um-a-um não representa explicitamente eventos de split/merge; estes devem ser estratificados em avaliação posterior.",
            "IoU compara o footprint de origem transladado rigidamente com o footprint observado; crescimento, dissipação e deformação afetam a métrica.",
            "Sem verdade-terreno independente, esta é uma avaliação interna dos produtos e não uma validação meteorológica externa."
        ]
    }
    (out / "forecast_validation_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
