#!/usr/bin/env python3
"""Diagnóstico independente do rastreamento publicado pelo Radar Storm Tracker.

Lê outputs/<evento>/<timestamp>/metadata.json e gera relatórios CSV/JSON.
Não altera os produtos operacionais.
"""
from __future__ import annotations
import argparse, csv, json, math
from collections import defaultdict, Counter
from datetime import datetime
from pathlib import Path
from statistics import mean, median
from pyproj import Geod
from shapely.geometry import shape

GEOD = Geod(ellps="WGS84")
PROJECT_ROOT = Path(__file__).resolve().parents[1]

def parse_frame_time(data, folder):
    value = data.get("timestamp")
    if value:
        try:
            return datetime.fromisoformat(str(value).replace("Z", "+00:00"))
        except ValueError:
            pass
    try:
        return datetime.strptime(folder.name, "%Y%m%d_%H%M")
    except ValueError as exc:
        raise ValueError(f"Timestamp inválido em {folder}: {value!r}") from exc

def read_frames(root: Path):
    if not root.exists():
        raise SystemExit(f"Diretório de saídas não encontrado: {root}")
    frames = []
    for path in sorted(root.rglob("metadata.json")):
        folder = path.parent
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            frames.append((parse_frame_time(data, folder), folder, data))
        except Exception as exc:
            print(f"[AVISO] Ignorando {path}: {exc}")
    frames.sort(key=lambda x: (x[0], str(x[1])))
    seen = {}
    for ts, folder, _ in frames:
        if ts in seen:
            raise SystemExit(
                f"Timestamp duplicado ({ts.isoformat()}) em {seen[ts]} e {folder}. "
                "Informe --output-root apontando para uma única sequência/evento."
            )
        seen[ts] = folder
    print(f"[INFO] Frames encontrados: {len(frames)}")
    return frames

def dist_bearing(a, b):
    az, _, meters = GEOD.inv(float(a["lon"]), float(a["lat"]),
                             float(b["lon"]), float(b["lat"]))
    return meters / 1000, az % 360

def angle_error(a, b):
    return abs((a - b + 180) % 360 - 180)

def core_center(core):
    c = core.get("centroid_lonlat")
    if c and "lon" in c and "lat" in c:
        return c
    p = shape(core["geometry"]).centroid
    return {"lon": p.x, "lat": p.y}

def summarize(values):
    values = [float(v) for v in values if v is not None and math.isfinite(float(v))]
    if not values:
        return {"n": 0, "mean": None, "median": None, "p90": None, "max": None}
    s = sorted(values)
    return {"n": len(s), "mean": mean(s), "median": median(s),
            "p90": s[min(len(s)-1, math.ceil(.9*len(s))-1)], "max": max(s)}

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-root", default=str(PROJECT_ROOT / "outputs"))
    ap.add_argument("--report-dir", default=str(PROJECT_ROOT / "outputs" / "validation" / "tracking"))
    ap.add_argument("--max-position-error-km", type=float, default=20.0)
    ap.add_argument("--max-speed-error-kmh", type=float, default=40.0)
    ap.add_argument("--max-direction-error-deg", type=float, default=45.0)
    args = ap.parse_args()
    root = Path(args.output_root)
    if not root.is_absolute():
        root = PROJECT_ROOT / root
    report_dir = Path(args.report_dir)
    if not report_dir.is_absolute():
        report_dir = PROJECT_ROOT / report_dir
    frames = read_frames(root)
    if len(frames) < 2:
        raise SystemExit(f"São necessários pelo menos 2 frames com metadata.json; encontrados: {len(frames)}")
    report_dir.mkdir(parents=True, exist_ok=True)

    by_uid = defaultdict(list)
    frame_rows, assoc_rows = [], []
    previous_uids = set()
    global_events = Counter()
    duplicate_uid_frames = 0
    previous_time = None

    for ts, folder, meta in frames:
        cores = meta.get("cores", [])
        uids = [str(c.get("track_uid")) for c in cores]
        duplicate = len(uids) - len(set(uids))
        if duplicate:
            duplicate_uid_frames += 1
            global_events["duplicate_track_uid_in_frame"] += duplicate
        current_uids = set(uids)
        births = current_uids - previous_uids
        disappearances = previous_uids - current_uids
        global_events["new_uid_observations"] += len(births)
        global_events["uids_absent_from_next_frame"] += len(disappearances)
        dt = ((ts - previous_time).total_seconds()/60) if previous_time else None
        frame_rows.append({
            "timestamp": ts.isoformat(), "frame": folder.name, "cores": len(cores),
            "unique_track_uids": len(current_uids), "duplicate_uid_count": duplicate,
            "new_uids_vs_previous_frame": len(births),
            "uids_missing_vs_previous_frame": len(disappearances),
            "interval_minutes": dt
        })
        for core in cores:
            uid = str(core.get("track_uid"))
            item = {"timestamp": ts, "folder": folder.name, "core": core,
                    "center": core_center(core)}
            by_uid[uid].append(item)
            assoc = core.get("association") or {}
            lineage = core.get("lineage") or {}
            assoc_rows.append({
                "timestamp": ts.isoformat(), "frame": folder.name, "track_uid": uid,
                "cell_id": core.get("cell_id"), "core_id": core.get("core_id"),
                "association_method": assoc.get("method"),
                "parent_uids": json.dumps(lineage.get("parent_uids", []), ensure_ascii=False),
                "split": bool(lineage.get("split")), "merge": bool(lineage.get("merge")),
                "association_translation": bool(assoc.get("translation")),
                "centroid_lon": item["center"]["lon"], "centroid_lat": item["center"]["lat"]
            })
        previous_uids, previous_time = current_uids, ts

    step_distances, observed_speeds, predicted_speeds = [], [], []
    position_errors, speed_errors, direction_errors = [], [], []
    continuity_steps, evaluated_steps, association_methods = 0, 0, Counter()
    for uid, observations in by_uid.items():
        observations.sort(key=lambda x: x["timestamp"])
        for before, after in zip(observations, observations[1:]):
            minutes = (after["timestamp"] - before["timestamp"]).total_seconds()/60
            if minutes <= 0:
                continue
            km, bearing = dist_bearing(before["center"], after["center"])
            speed = km / (minutes/60)
            step_distances.append(km)
            observed_speeds.append(speed)
            continuity_steps += 1
            assoc = after["core"].get("association") or {}
            association_methods[str(assoc.get("method", "unknown"))] += 1
            motion = before["core"].get("motion") or {}
            if motion and motion.get("uses_future_data") is False and motion.get("speed_kmh") is not None:
                pred_speed = float(motion["speed_kmh"])
                pred_bearing = float(motion.get("bearing_deg", 0))
                predicted_speeds.append(pred_speed)
                speed_errors.append(abs(pred_speed-speed))
                direction_errors.append(angle_error(pred_bearing, bearing))
                lon, lat, _ = GEOD.fwd(before["center"]["lon"], before["center"]["lat"],
                                       pred_bearing, pred_speed*1000*minutes/60)
                err_km, _ = dist_bearing({"lon":lon,"lat":lat}, after["center"])
                position_errors.append(err_km)
                evaluated_steps += 1
                assoc_rows.append({
                    "timestamp": after["timestamp"].isoformat(), "frame": after["folder"],
                    "track_uid": uid, "cell_id": after["core"].get("cell_id"),
                    "core_id": after["core"].get("core_id"), "association_method": assoc.get("method"),
                    "parent_uids": "", "split": bool((after["core"].get("lineage") or {}).get("split")),
                    "merge": bool((after["core"].get("lineage") or {}).get("merge")),
                    "association_translation": bool(assoc.get("translation")),
                    "centroid_lon": after["center"]["lon"], "centroid_lat": after["center"]["lat"],
                    "validation_position_error_km": err_km,
                    "observed_speed_kmh": speed, "predicted_speed_kmh": pred_speed,
                    "speed_error_kmh": abs(pred_speed-speed),
                    "observed_bearing_deg": bearing, "predicted_bearing_deg": pred_bearing,
                    "direction_error_deg": angle_error(pred_bearing,bearing)
                })

    multi_parent_candidates = 0
    for _, _, meta in frames:
        parents = Counter()
        for c in meta.get("cores", []):
            assoc = c.get("association") or {}
            parent = assoc.get("parent_track_uid") or assoc.get("previous_track_uid")
            if parent is not None:
                parents[str(parent)] += 1
        multi_parent_candidates += sum(n-1 for n in parents.values() if n > 1)

    report = {
        "frames": len(frames), "track_uids": len(by_uid),
        "observations": sum(len(v) for v in by_uid.values()),
        "continuity": {
            "consecutive_same_uid_steps": continuity_steps,
            "steps_with_causal_motion_forecast": evaluated_steps,
            "uid_duplicate_frames": duplicate_uid_frames,
            "potential_many_to_one_association_conflicts": multi_parent_candidates,
            "association_methods": dict(association_methods),
        },
        "metrics": {
            "observed_step_distance_km": summarize(step_distances),
            "observed_speed_kmh": summarize(observed_speeds),
            "predicted_speed_kmh": summarize(predicted_speeds),
            "position_forecast_error_km": summarize(position_errors),
            "speed_error_kmh": summarize(speed_errors),
            "direction_error_deg": summarize(direction_errors),
        },
        "thresholds": {"position_error_km": args.max_position_error_km,
                       "speed_error_kmh": args.max_speed_error_kmh,
                       "direction_error_deg": args.max_direction_error_deg},
        "skill": {
            "position_within_threshold_pct": 100*sum(x <= args.max_position_error_km for x in position_errors)/len(position_errors) if position_errors else None,
            "speed_within_threshold_pct": 100*sum(x <= args.max_speed_error_kmh for x in speed_errors)/len(speed_errors) if speed_errors else None,
            "direction_within_threshold_pct": 100*sum(x <= args.max_direction_error_deg for x in direction_errors)/len(direction_errors) if direction_errors else None,
        },
        "limitations": [
            "A UID ausente em um frame não é automaticamente uma quebra: o tracker permite lacunas de até 40 min.",
            "Sem verdade-terreno externa, continuidade e associação são diagnósticos internos, não prova de identidade física.",
            "A avaliação de posição usa motion emitido no frame anterior e o próximo centro observado; não usa informação futura para gerar a previsão.",
            "Associações de split/merge devem ser interpretadas pela linhagem, não como troca simples de identidade."
        ]
    }
    for name, rows in [("tracking_validation_frames.csv", frame_rows),
                       ("tracking_validation_associations.csv", assoc_rows)]:
        if rows:
            keys = list(dict.fromkeys(k for row in rows for k in row))
            with (report_dir/name).open("w", newline="", encoding="utf-8-sig") as f:
                w = csv.DictWriter(f, fieldnames=keys)
                w.writeheader()
                w.writerows(rows)
    (report_dir/"tracking_validation_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
