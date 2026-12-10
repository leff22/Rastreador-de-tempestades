#!/usr/bin/env python3
"""Avalia previsões de deslocamento para +20, +40 e +60 min.

Usa motion causal publicado no frame de origem. A verificação futura é feita
somente depois, contra o núcleo observado no horário-alvo.
"""
from __future__ import annotations
import argparse, csv, json, math
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from statistics import mean, median
from pyproj import Geod, Transformer
from shapely.geometry import shape
from shapely.affinity import translate
from shapely.ops import transform as transform_geometry

GEOD = Geod(ellps="WGS84")
TO_M = Transformer.from_crs("EPSG:4326", "EPSG:6933", always_xy=True)
TO_LL = Transformer.from_crs("EPSG:6933", "EPSG:4326", always_xy=True)
PROJECT_ROOT = Path(__file__).resolve().parents[1]

def center(c):
    p = c.get("centroid_lonlat")
    if p:
        return {"lon":float(p["lon"]), "lat":float(p["lat"])}
    q=shape(c["geometry"]).centroid
    return {"lon":q.x,"lat":q.y}

def distance_bearing(a,b):
    az,_,d=GEOD.inv(a["lon"],a["lat"],b["lon"],b["lat"])
    return d/1000, az%360

def angle_diff(a,b):
    return abs((a-b+180)%360-180)

def stats(xs):
    xs=[float(x) for x in xs if x is not None and math.isfinite(float(x))]
    if not xs:
        return {"n":0,"mean":None,"median":None,"p90":None}
    z=sorted(xs)
    return {"n":len(z),"mean":mean(z),"median":median(z),
            "p90":z[min(len(z)-1,math.ceil(.9*len(z))-1)]}

def load(root):
    if not root.exists():
        raise SystemExit(f"Diretório de saídas não encontrado: {root}")
    frames=[]
    for p in sorted(root.rglob("metadata.json")):
        folder=p.parent
        try:
            d=json.loads(p.read_text(encoding="utf-8"))
            value=d.get("timestamp")
            try:
                ts=datetime.fromisoformat(str(value).replace("Z","+00:00")) if value else datetime.strptime(folder.name,"%Y%m%d_%H%M")
            except ValueError:
                ts=datetime.strptime(folder.name,"%Y%m%d_%H%M")
            frames.append((ts,folder,d))
        except Exception as exc:
            print(f"[AVISO] Ignorando {p}: {exc}")
    frames.sort(key=lambda x:(x[0],str(x[1])))
    seen={}
    for ts,folder,_ in frames:
        if ts in seen:
            raise SystemExit(
                f"Timestamp duplicado ({ts.isoformat()}) em {seen[ts]} e {folder}. "
                "Informe --output-root apontando para uma única sequência/evento."
            )
        seen[ts]=folder
    print(f"[INFO] Frames encontrados: {len(frames)}")
    return frames

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-root",default=str(PROJECT_ROOT / "outputs"))
    ap.add_argument("--report-dir",default=str(PROJECT_ROOT / "outputs" / "validation" / "forecast"))
    ap.add_argument("--horizons",default="20,40,60")
    ap.add_argument("--time-tolerance-min",type=float,default=5)
    ap.add_argument("--hit-position-km",type=float,default=20)
    ap.add_argument("--hit-iou",type=float,default=0.10)
    ap.add_argument("--hit-direction-deg",type=float,default=45)
    args=ap.parse_args()
    horizons=[int(x) for x in args.horizons.split(",")]
    root=Path(args.output_root)
    if not root.is_absolute():
        root=PROJECT_ROOT/root
    frames=load(root)
    if len(frames)<2:
        raise SystemExit("São necessários ao menos dois frames.")
    by_time={ts:(folder,meta) for ts,folder,meta in frames}
    rows=[]
    for ts,folder,meta in frames:
        for core in meta.get("cores",[]):
            motion=core.get("motion") or {}
            if motion.get("uses_future_data") is not False:
                continue
            if motion.get("speed_kmh") is None or motion.get("bearing_deg") is None:
                continue
            uid=str(core.get("track_uid"))
            origin=center(core)
            origin_geom=shape(core["geometry"])
            for horizon in horizons:
                target_time=ts.replace() + __import__("datetime").timedelta(minutes=horizon)
                candidates=[(abs((t-target_time).total_seconds()/60),t,v)
                            for t,v in by_time.items()
                            if abs((t-target_time).total_seconds()/60)<=args.time_tolerance_min]
                if not candidates:
                    continue
                _,valid_time,(target_folder,target_meta)=min(candidates,key=lambda x:x[0])
                target=next((c for c in target_meta.get("cores",[]) if str(c.get("track_uid"))==uid),None)
                if target is None:
                    continue
                elapsed=(valid_time-ts).total_seconds()/60
                if elapsed<=0:
                    continue
                speed=float(motion["speed_kmh"])
                bearing=float(motion["bearing_deg"])
                pred_lon,pred_lat,_=GEOD.fwd(origin["lon"],origin["lat"],bearing,speed*1000*elapsed/60)
                observed=center(target)
                pos_error,_=distance_bearing({"lon":pred_lon,"lat":pred_lat},observed)
                net_distance,net_bearing=distance_bearing(origin,observed)
                observed_speed=net_distance/(elapsed/60)
                speed_error=abs(speed-observed_speed)
                direction_error=angle_diff(bearing,net_bearing) if net_distance>=0.5 else None

                x0,y0=TO_M.transform(origin["lon"],origin["lat"])
                x1,y1=TO_M.transform(pred_lon,pred_lat)
                origin_metric=transform_geometry(TO_M.transform,origin_geom)
                observed_geom=transform_geometry(TO_M.transform,shape(target["geometry"]))
                predicted_geom=translate(origin_metric,xoff=x1-x0,yoff=y1-y0)
                union=predicted_geom.union(observed_geom).area
                iou=predicted_geom.intersection(observed_geom).area/union if union>0 else None
                hit=(pos_error<=args.hit_position_km and iou is not None and iou>=args.hit_iou
                     and direction_error is not None and direction_error<=args.hit_direction_deg)
                rows.append({
                    "origin_time":ts.isoformat(),"valid_time":valid_time.isoformat(),
                    "target_frame":target_folder.name,"track_uid":uid,"horizon_min":horizon,
                    "lead_actual_min":elapsed,"pred_lon":pred_lon,"pred_lat":pred_lat,
                    "obs_lon":observed["lon"],"obs_lat":observed["lat"],
                    "position_error_km":pos_error,"pred_speed_kmh":speed,
                    "obs_net_speed_kmh":observed_speed,"speed_error_kmh":speed_error,
                    "pred_direction_deg":bearing,"obs_net_direction_deg":net_bearing,
                    "direction_error_deg":direction_error,"spatial_iou":iou,
                    "trajectory_hit":bool(hit)
                })
    out=Path(args.report_dir)
    if not out.is_absolute():
        out=PROJECT_ROOT/out
    out.mkdir(parents=True,exist_ok=True)
    if rows:
        with (out/"forecast_validation_cases.csv").open("w",newline="",encoding="utf-8-sig") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    summary={}
    for h in horizons:
        subset=[r for r in rows if r["horizon_min"]==h]
        summary[str(h)]={"cases":len(subset),
            "position_error_km":stats([r["position_error_km"] for r in subset]),
            "speed_error_kmh":stats([r["speed_error_kmh"] for r in subset]),
            "direction_error_deg":stats([r["direction_error_deg"] for r in subset]),
            "spatial_iou":stats([r["spatial_iou"] for r in subset]),
            "trajectory_hit_rate_pct":100*sum(r["trajectory_hit"] for r in subset)/len(subset) if subset else None}
    report={"horizons_minutes":horizons,"summary":summary,
        "hit_definition":{"position_error_km_max":args.hit_position_km,"iou_min":args.hit_iou,
                          "direction_error_deg_max":args.hit_direction_deg},
        "time_tolerance_minutes":args.time_tolerance_min,
        "cases_total":len(rows),
        "method":"Forecast is emitted at origin time using only its causal motion metadata; same track_uid at target time is used as the identity match.",
        "limitations":[
            "A avaliação exige que o track_uid sobreviva até o frame-alvo; perdas de identidade reduzem a amostra e não são contadas como acerto.",
            "IoU compara o footprint do núcleo de origem transladado rigidamente com o footprint observado; crescimento, dissipação e deformação afetam a métrica.",
            "A taxa de acerto usa simultaneamente limites de posição, IoU e direção definidos na linha de comando.",
            "Sem associação independente/verdade-terreno, métricas por UID podem sofrer viés de identidade."
        ]}
    (out/"forecast_validation_report.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
