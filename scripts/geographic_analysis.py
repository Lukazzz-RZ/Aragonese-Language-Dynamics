"""Map the numerical trajectories to verified comarca boundaries.

Supply a local GeoJSON/GeoParquet or retrieve the official IGEAR WFS layer.
All 33 region names must match uniquely before plotting.
"""
import argparse
import csv
import json
import re
import unicodedata
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
import geopandas as gpd

ROOT=Path(__file__).resolve().parents[1]
SERVICE="https://icearagon.aragon.es/Visor2D"
CATALOG="https://opendata.aragon.es/datos/catalogo/dataset/limites"


def normalize(name):
    s=unicodedata.normalize("NFKD",str(name).split("/")[0].lower())
    s="".join(c for c in s if not unicodedata.combining(c))
    s=re.sub(r"[^a-z0-9]+"," ",s).strip()
    s=re.sub(r"^comarca (de |del )?","",s)
    aliases={"delimitacion comarcal de zaragoza":"central",
             "delimitacion comarcal de central":"central",
             "zaragoza":"central","comarca central":"central",
             "litera":"la litera","jacetania":"la jacetania",
             "monegros":"los monegros"}
    return aliases.get(s,s)


def request(params):
    url=SERVICE+"?"+urllib.parse.urlencode(params)
    req=urllib.request.Request(url,headers={"User-Agent":"Aragonese-Language-Dynamics/1.1 research"})
    with urllib.request.urlopen(req,timeout=60) as response:
        return response.read()


def fetch_geometry(path):
    cap=ET.fromstring(request({"service":"WFS","request":"GetCapabilities","version":"2.0.0"}))
    names=[]
    for feature in cap.iter():
        if feature.tag.rsplit("}",1)[-1]=="FeatureType":
            names.extend(c.text for c in feature if c.tag.rsplit("}",1)[-1]=="Name" and c.text)
    exact=[n for n in names if n.split(":")[-1].lower()=="v101d_comarcas"]
    candidates=exact or [n for n in names if re.search(r"(^|[_:])comarcas$",n.lower())]
    if not candidates:
        raise RuntimeError("No matching comarca feature type in official WFS: "+str([n for n in names if "comarc" in n.lower()]))
    layer=candidates[0]
    payload=request({"service":"WFS","request":"GetFeature","version":"2.0.0",
                     "typeNames":layer,"outputFormat":"application/json","srsName":"EPSG:4326"})
    obj=json.loads(payload)
    if obj.get("type")!="FeatureCollection":
        raise RuntimeError("Expected official GeoJSON feature collection")
    path.write_bytes(payload)
    print("Official WFS layer:",layer)


def match_regions(geometry,names):
    expected=[normalize(n) for n in names]
    if len(set(expected))!=33:
        raise ValueError("Expected 33 unique region names")
    for col in geometry.columns:
        if col==geometry.geometry.name:
            continue
        keys=geometry[col].map(normalize)
        if set(expected).issubset(set(keys)):
            frame=geometry.assign(region_key=keys)
            frame=frame[frame.region_key.isin(expected)][["region_key",geometry.geometry.name]]
            frame=frame.dissolve(by="region_key").loc[expected].reset_index()
            frame["region_id"]=np.arange(1,34)
            frame["region"]=names
            if len(frame)!=33 or frame.geometry.is_empty.any() or frame.geometry.isna().any():
                raise ValueError("Invalid matched boundaries")
            print("Matched all 33 comarcas using",col)
            return frame[["region_id","region",frame.geometry.name]]
    raise ValueError("Could not match all 33 comarca names. Available fields: "+str(list(geometry.columns)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry",type=Path,help="Local GeoJSON, shapefile or GeoParquet")
    parser.add_argument("--fetch-official",action="store_true")
    parser.add_argument("--output",type=Path,default=Path("runs/maps"))
    args=parser.parse_args()
    out=args.output
    out.mkdir(parents=True,exist_ok=True)
    path=args.geometry
    if args.fetch_official:
        path=out/"official_raw.geojson"
        fetch_geometry(path)
    if path is None:
        parser.error("Provide --geometry or --fetch-official")
    rows=list(csv.DictReader((ROOT/"results/spatial_trajectories.csv").open(encoding="utf-8")))
    times=sorted({float(r["year"]) for r in rows})
    names=[r["region"] for r in rows if float(r["year"])==times[0]]
    assert len(names)==33
    values=np.array([[float(r["bilingual_percent"]) for r in rows if float(r["year"])==t] for t in times])
    assert values.shape==(len(times),33)
    for t in times:
        assert [int(r["region_id"]) for r in rows if float(r["year"])==t]==list(range(1,34))
    geometry=gpd.read_parquet(path) if path.suffix==".parquet" else gpd.read_file(path)
    frame=match_regions(geometry,names).to_crs(25830)
    frame.geometry=frame.geometry.make_valid().simplify(250,preserve_topology=True)
    assert frame.geometry.is_valid.all()
    frame.to_crs(4326).to_file(out/"comarcas.geojson",driver="GeoJSON")
    fig,axes=plt.subplots(1,3,figsize=(11,6),layout="constrained")
    norm=plt.Normalize(0,100)
    for ax,t in zip(axes,[0,50,100]):
        frame.assign(percent=values[times.index(t)]).plot(column="percent",ax=ax,cmap="viridis",vmin=0,vmax=100,edgecolor="#f4f4f4",linewidth=.45)
        ax.set_title(f"Year {t}");ax.set_axis_off()
    fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap="viridis"),ax=axes,label="Bilingual population (%)",shrink=.65)
    fig.suptitle("Age-structured language dynamics across Aragón",fontsize=16,fontweight="bold")
    fig.text(.5,.015,"Youth acquisition ρ = 0.03 yr⁻¹ · adult migration · conditional simulation",ha="center",fontsize=10)
    if args.fetch_official:
        fig.text(.5,.001,"Boundaries: Instituto Geográfico de Aragón (CC BY 4.0), simplified",ha="center",fontsize=8)
    fig.savefig(out/"geographic_evolution.svg",bbox_inches="tight")
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(6,7),layout="constrained")
    fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap="viridis"),ax=ax,label="Bilingual population (%)",shrink=.65)
    def draw(i):
        ax.clear()
        frame.assign(percent=values[i]).plot(column="percent",ax=ax,cmap="viridis",vmin=0,vmax=100,edgecolor="white",linewidth=.4)
        ax.set_title(f"Aragón · simulation year {times[i]:g}")
        ax.set_axis_off()
    if args.fetch_official:
        fig.text(.5,.005,"IGEAR boundaries (CC BY 4.0), simplified",ha="center",fontsize=8)
    animation=FuncAnimation(fig,draw,frames=len(times),interval=400)
    animation.save(out/"geographic_evolution.gif",writer=PillowWriter(fps=2.5),dpi=110)
    plt.close(fig)
    print("Geographic outputs verified for",len(names),"regions and",len(times),"frames")

if __name__=="__main__":
    main()
