#!/usr/bin/env python3
"""Gera PNGs por frame e GIF com núcleos, IDs, trilhas, cones de projeção e corredores.

Usa radar.png como fundo, além de cells.geojson, tracks.geojson e trends.geojson.
Não modifica os produtos-base.
"""
from __future__ import annotations
import argparse, json, math
from datetime import datetime
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
from pyproj import Geod
from shapely.geometry import shape

GEOD=Geod(ellps="WGS84")
PROJECT_ROOT=Path(__file__).resolve().parents[1]

def load_geo(path):
    if not path.exists():
        return []
    return json.loads(path.read_text(encoding="utf-8")).get("features",[])

def get_font(size,bold=False):
    candidates=(["C:/Windows/Fonts/segoeuib.ttf","/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"]
                if bold else ["C:/Windows/Fonts/segoeui.ttf","/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"])
    for p in candidates:
        try:
            return ImageFont.truetype(p,size)
        except OSError:
            pass
    return ImageFont.load_default()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-root",default=str(PROJECT_ROOT / "outputs"))
    ap.add_argument("--visual-dir",default=str(PROJECT_ROOT / "outputs" / "visual"))
    ap.add_argument("--west",type=float,default=-51.0)
    ap.add_argument("--east",type=float,default=-42.5)
    ap.add_argument("--south",type=float,default=-26.0)
    ap.add_argument("--north",type=float,default=-19.5)
    ap.add_argument("--max-labels",type=int,default=12)
    ap.add_argument("--duration",type=int,default=650)
    args=ap.parse_args()
    root,out=Path(args.output_root),Path(args.visual_dir)
    if not root.is_absolute():
        root=PROJECT_ROOT/root
    if not out.is_absolute():
        out=PROJECT_ROOT/out
    out.mkdir(parents=True,exist_ok=True)
    if not root.exists():
        raise SystemExit(f"Diretório de saídas não encontrado: {root}")
    folders=[p.parent for p in sorted(root.rglob("metadata.json"))]
    if not folders:
        raise SystemExit(f"Nenhum frame encontrado em {root}")

    timed=[]
    for folder in folders:
        try:
            m=json.loads((folder/"metadata.json").read_text(encoding="utf-8"))
            stamp=m.get("timestamp") or folder.name
            try:
                dt=datetime.fromisoformat(str(stamp).replace("Z","+00:00"))
            except ValueError:
                dt=datetime.strptime(folder.name,"%Y%m%d_%H%M")
            timed.append((dt,folder))
        except Exception as exc:
            print(f"[AVISO] Ignorando frame {folder}: {exc}")
    timed.sort(key=lambda x:(x[0],str(x[1])))
    seen={}
    for dt,folder in timed:
        if dt in seen:
            raise SystemExit(
                f"Timestamp duplicado ({dt.isoformat()}) em {seen[dt]} e {folder}. "
                "Use --output-root para selecionar uma única sequência/evento."
            )
        seen[dt]=folder
    folders=[folder for _,folder in timed]
    if not folders:
        raise SystemExit("Nenhum metadata.json válido foi encontrado.")

    frames=[]
    west,east,south,north=args.west,args.east,args.south,args.north
    W,H=1400,1050
    box=(75,100,1325,950)
    mw,mh=box[2]-box[0],box[3]-box[1]
    def xy(lon,lat):
        return (box[0]+(lon-west)/(east-west)*mw,
                box[1]+(north-lat)/(north-south)*mh)
    title_font=get_font(27,True)
    label_font=get_font(17,True)
    small=get_font(15)

    for folder in folders:
        meta=json.loads((folder/"metadata.json").read_text(encoding="utf-8"))
        manifest_path=folder/"manifest.json"
        radar_path=folder/"radar.png"
        if not manifest_path.exists() or not radar_path.exists():
            print(f"[AVISO] Frame ignorado (faltam manifest.json ou radar.png): {folder}")
            continue
        manifest=json.loads(manifest_path.read_text(encoding="utf-8"))
        bg=Image.open(radar_path).convert("RGBA")
        (rs,rw),(rn,re)=manifest["bounds"]
        crop=bg.crop((max(0,int((west-rw)/(re-rw)*bg.width)),
                      max(0,int((rn-north)/(rn-rs)*bg.height)),
                      min(bg.width,int((east-rw)/(re-rw)*bg.width)),
                      min(bg.height,int((rn-south)/(rn-rs)*bg.height))))
        canvas=Image.new("RGBA",(W,H),"#f5f7fa")
        if crop.width and crop.height:
            crop=crop.resize((mw,mh),Image.Resampling.BILINEAR)
            canvas.alpha_composite(crop,(box[0],box[1]))
        d=ImageDraw.Draw(canvas,"RGBA")
        for lon in range(math.ceil(west),math.floor(east)+1):
            x=xy(lon,south)[0]
            d.line((x,box[1],x,box[3]),fill=(210,218,228,180),width=1)
            d.text((x+3,box[3]+7),f"{abs(lon)}°W",font=small,fill="#455468")
        for lat in range(math.ceil(south),math.floor(north)+1):
            y=xy(west,lat)[1]
            d.line((box[0],y,box[2],y),fill=(210,218,228,180),width=1)
            d.text((8,y-8),f"{lat}°S",font=small,fill="#455468")

        cells=load_geo(folder/"cells.geojson")
        tracks=load_geo(folder/"tracks.geojson")
        trends=load_geo(folder/"trends.geojson")
        cells=sorted(cells,key=lambda f:(
            float(f["properties"].get("area_km2",0)),
            float(f["properties"].get("intensity_max",0))),reverse=True)
        cells=cells[:args.max_labels]
        colors=["#00e5ff","#ffd166","#ff6b6b","#8cff98","#b69cff","#ff9ff3",
                "#f7a35c","#7bdff2","#caffbf","#fdffb6","#a0c4ff","#ffc6ff"]
        selected={str(f["properties"].get("track_uid")):colors[i%len(colors)]
                  for i,f in enumerate(cells)}

        for f in tracks:
            uid=str(f["properties"].get("track_uid"))
            if uid not in selected:
                continue
            g=shape(f["geometry"])
            parts=list(g.geoms) if g.geom_type=="MultiLineString" else [g]
            for part in parts:
                coords=[xy(x,y) for x,y in part.coords]
                if len(coords)>1:
                    d.line(coords,fill=selected[uid],width=3)

        trend_by_uid={str(f["properties"].get("track_uid")):f for f in trends}
        for uid,f in trend_by_uid.items():
            if uid not in selected:
                continue
            g=shape(f["geometry"])
            parts=list(g.geoms) if g.geom_type=="MultiPolygon" else [g]
            for part in parts:
                pts=[xy(x,y) for x,y in part.exterior.coords]
                d.polygon(pts,fill=(90,170,255,35),outline=selected[uid],width=2)

        for f in cells:
            p=f["properties"]
            uid=str(p.get("track_uid"))
            color=selected[uid]
            g=shape(f["geometry"])
            parts=list(g.geoms) if g.geom_type=="MultiPolygon" else [g]
            for part in parts:
                d.line([xy(x,y) for x,y in part.exterior.coords],fill=color,width=4)
            c=p.get("centroid_lonlat")
            if c:
                lon,lat=float(c["lon"]),float(c["lat"])
            else:
                lon,lat=g.centroid.x,g.centroid.y
            px,py=xy(lon,lat)
            d.ellipse((px-5,py-5,px+5,py+5),fill=color,outline="#14202e",width=2)
            motion=p.get("motion") or {}
            speed=float(motion["speed_kmh"]) if motion.get("speed_kmh") is not None else None
            if motion.get("bearing_deg") is not None and speed is not None:
                bearing=float(motion["bearing_deg"])
                left,right,axis=[],[],[]
                for lead,half_width in ((20,4.0),(40,8.0),(60,12.0)):
                    travel=speed*lead/60.0*1000.0
                    lon2,lat2,_=GEOD.fwd(lon,lat,bearing,travel)
                    axis.append(xy(lon2,lat2))
                    llon,llat,_=GEOD.fwd(lon2,lat2,bearing-90.0,half_width*1000.0)
                    rlon,rlat,_=GEOD.fwd(lon2,lat2,bearing+90.0,half_width*1000.0)
                    left.append(xy(llon,llat))
                    right.append(xy(rlon,rlat))
                cone=left+list(reversed(right))
                d.polygon(cone,fill=(90,170,255,35))
                d.line(cone+[cone[0]],fill=color,width=3)
                d.line([(px,py)]+axis,fill=color,width=2)
            label=(f"Núcleo {int(p.get('core_id',0)):02d} | {speed:.0f} km/h"
                   if speed is not None else f"Núcleo {int(p.get('core_id',0)):02d}")
            bb=d.textbbox((0,0),label,font=label_font)
            lw=bb[2]-bb[0]+14
            lh=bb[3]-bb[1]+10
            lx=min(max(box[0]+4,px+12),box[2]-lw-4)
            ly=min(max(box[1]+4,py-30),box[3]-lh-4)
            d.rounded_rectangle((lx,ly,lx+lw,ly+lh),radius=5,
                                fill=(255,255,255,225),outline=color,width=2)
            d.text((lx+7,ly+4),label,font=label_font,fill="#17212d")

        d.rectangle((0,0,W,76),fill="#ffffff")
        stamp=str(meta.get("timestamp",folder.name)).replace("T"," ")[:16]
        d.text((28,20),"RADAR STORM TRACKER | Rastreamento de núcleos",
               font=title_font,fill="#17212d")
        d.text((W-245,28),stamp,font=small,fill="#455468")
        d.rectangle((0,970,W,H),fill="#ffffff")
        d.text((28,984),
               f"Núcleos exibidos: {len(cells)} | Trilhas: histórico | Setas: vetor observado | Corredor: tendência direcional fixa",
               font=small,fill="#455468")
        png=out/f"{folder.name}_visual.png"
        canvas.convert("RGB").save(png,quality=95)
        frames.append(canvas.convert("P",palette=Image.Palette.ADAPTIVE,colors=256))
        bg.close()
        crop.close()
        canvas.close()

    if not frames:
        raise SystemExit("Nenhum frame visual pôde ser gerado; confira manifest.json e radar.png.")
    gif=out/"radar_tracking_visual.gif"
    frames[0].save(gif,save_all=True,append_images=frames[1:],
                   duration=args.duration,loop=0,disposal=2)
    for im in frames:
        im.close()
    print(f"PNG por frame e GIF gerados em: {out}")

if __name__=="__main__":
    main()
