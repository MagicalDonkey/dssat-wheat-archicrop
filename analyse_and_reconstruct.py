"""Audit transferred inputs; use native CERES outputs with shared ArchiCrop parameters."""
from pathlib import Path
import sys,io,json,random,datetime as dt
import numpy as np
import pandas as pd
import os
B=Path(os.environ["DSSAT_RUN_DIR"]).resolve()
RUN=B/"run"
sys.path.insert(0,str(Path(__file__).resolve().parent))
from leaf_area_adapter import install
from openalea.archicrop.archicrop import ArchiCrop
from openalea.archicrop.display import build_scene
from openalea.plantgl.all import Tesselator

def read_output(name):
    text=(RUN/name).read_text(errors='replace')
    text=text[text.index('@YEAR'):]
    df=pd.read_csv(io.StringIO(text),sep=r'\s+')
    df['Date']=[(dt.date(int(y),1,1)+dt.timedelta(days=int(d)-1)).isoformat() for y,d in zip(df['@YEAR'],df.DOY)]
    assert df.Date.is_unique
    return df

# 按日期把株高、叶面积和每天的发育进度 DU 放到同一行。
pg=read_output('PlantGr2.OUT');pf=read_output('PlantGrf.OUT');weather=read_output('Weather.OUT')
df=pg.merge(pf[['Date','DU']],on='Date',validate='one_to_one')
df.to_csv(B/'DSSAT_native_daily.csv',index=False)
w=pd.read_csv(B/'weather_transferred.csv').merge(weather,on='Date',validate='one_to_one')
checks={f'{a}_max_error':float(abs(w[a]-w[b]).max()) for a,b in [('TMIN','TMND'),('TMAX','TMXD'),('SRAD_x','SRAD_y'),('RAIN','PRED'),('CO2','CO2D')]}
assert max(checks.values())<1e-8
# 核对本次试验的施氮量和灌溉量。换试验时要同步修改这两个数值。
no=read_output('SoilNi.OUT');wat=read_output('SoilWat.OUT')
checks['N_fertilizer_kg_ha']=float(no.NAPC.max());checks['irrigation_mm']=float(wat.IRRC.max())
assert checks['N_fertilizer_kg_ha']==300
assert abs(checks['irrigation_mm']-109.2)<.51  # DSSAT 把灌溉量四舍五入到整数毫米。
checks['soil_initial_water_warning']=(RUN/'WARNING.OUT').read_text(errors='replace').strip()
checks['weather_days_verified']=len(w)
checks['raw_vs_actual_initial_water_mm']={'raw_converted':float(sum(pd.read_csv(B/'soil_transfer.csv').eval('SW_input * thickness_cm * 10'))),'actual_DSSAT':float(wat.SWTD.iloc[0])}

# 用出苗后的株数换算单株面积。这里的 262.8 株/m² 来自示例模拟。
active=df[(df.LAIPD>0)&(df.CHTD>0)].copy().reset_index(drop=True)
density=262.8
# LAIPD 是累计长出的叶面积指数，LAISD 是其中已衰老的部分。两者相减得到绿色 LAI。
# 每平方米的叶面积除以每平方米的株数，就得到单株叶面积。乘 10000 把 m² 换成 cm²。
gross=active.LAIPD.to_numpy()*10000/density
sen=active.LAISD.to_numpy()*10000/density
assert np.min(np.diff(gross))>=0 and np.min(np.diff(sen))>=0
# ArchiCrop 用累加的 DU 判断哪些叶片和茎节还在生长。出叶间隔需要与这个时间尺度匹配。
tt=active.DU.cumsum().to_numpy()
# 这个版本的 DSSAT 已经用厘米输出株高，直接使用即可。
height=active.CHTD.to_numpy()
dyn={}
# 今天的累计值减去昨天的累计值，就是今天要分配的生长量。第一天从零算起。
for i,r in enumerate(active.itertuples()):
    dyn[i+1]={'Date':r.Date,'Thermal time':float(tt[i]),'Thermal time increment':float(r.DU),
       'Phenology':'juvenile' if r.RSTD<1.2 else 'exponential' if r.RSTD<3 else 'repro',
       'Plant leaf area':float(gross[i]),'Leaf area increment':float(gross[i]-(gross[i-1] if i else 0)),
       'Plant senescent leaf area':float(sen[i]),'Senescent leaf area increment':float(sen[i]-(sen[i-1] if i else 0)),
       'Plant height':float(height[i]),'Height increment':float(height[i]-(height[i-1] if i else 0))}
checks['DSSAT_LAI_output_rounding_max']=float(abs(active.LAIPD-active.LAISD-active.LAID).max())
# 沿用示例的株型参数，还没有按 DSSAT 的生长进度重新校准。
params=json.loads(Path(os.environ["WHEAT_ARCH_PARAMS"]).read_text(encoding="utf-8"))
install()
def reconstruct(name,dynamic,den):
    out=B/name;out.mkdir(exist_ok=True);(out/'daily_meshes').mkdir(exist_ok=True)
    (out/'parameters.json').write_text(json.dumps(params,indent=2),encoding='utf-8')
    (out/'daily_dynamics.json').write_text(json.dumps(dynamic,indent=2),encoding='utf-8')
    random.seed(42);np.random.seed(42)
    # ArchiCrop 先确定有哪些叶片和茎节，再把每天的生长量分给还在生长的器官。
    # 如果茎节都已停止伸长，DSSAT 要求增加的高度就分不下去，三维植株会偏矮。
    plant=ArchiCrop(daily_dynamics=dynamic,**params);plant.generate_potential_plant();plants=plant.grow_plant()
    rows=[]
    for rec in dynamic.values():
        g=plants[rec['Date']];scene,_=build_scene(g,senescence=True)
        vertices=[];faces=[];materials=[];offset=0;mesh_area=0.;stem_top=0.
        for shape in scene:
            # 把每个器官拆成三角形，顶点坐标从厘米换成 Blender 使用的米。
            tess=Tesselator()
            if not shape.geometry.apply(tess):continue
            v=np.asarray(tess.triangulation.pointList,dtype=float).reshape(-1,3)/100
            f=np.asarray(tess.triangulation.indexList,dtype=int).reshape(-1,3)
            if not len(f):continue
            vid=int(shape.id)%10000000;dead=int(shape.id)>=10000000
            leaf=g.property('label').get(vid,'').startswith('Leaf')
            # 材质编号和 Blender 中的顺序一致。0 是绿叶，1 是茎，2 是衰老叶。
            mi=2 if dead else 0 if leaf else 1
            if mi==0:
                q=v[f];mesh_area+=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2
            # 用茎顶到地面的距离核对株高，避免把高出茎顶的叶尖算进去。
            if not leaf:stem_top=max(stem_top,float(v[:,2].max())*100)
            vertices.extend(v);faces.extend(f+offset);materials.extend([mi]*len(f));offset+=len(v)
        np.savez_compressed(out/'daily_meshes'/f"{rec['Date']}.npz",vertices=np.array(vertices,dtype=np.float32).reshape(-1,3),triangles=np.array(faces,dtype=np.int32).reshape(-1,3),materials=np.array(materials,dtype=np.int8))
        # 三种 LAI 分别看 DSSAT 的目标（target）、长出的绿叶（organ）和画出的绿叶（mesh）。
        organ=sum(a-g.property('senescent_area').get(v,0) for v,a in g.property('visible_leaf_area').items())*den/10000
        rows.append(dict(Date=rec['Date'],target_LAI=(rec['Plant leaf area']-rec['Plant senescent leaf area'])*den/10000,
             organ_LAI=organ,mesh_LAI=mesh_area*den,target_height_cm=rec['Plant height'],mesh_stem_top_cm=stem_top))
    daily=pd.DataFrame(rows);daily.to_csv(out/'constraints.csv',index=False)
    # 这一步只检查画出的面积和长出的面积是否一致。还要看 constraints.csv 中两者与目标差多少。
    assert np.max(abs(daily.mesh_LAI-daily.organ_LAI))<1e-7
    return dict(days=len(daily),density=den,peak_target_LAI=float(daily.target_LAI.max()),peak_target_date=str(daily.loc[daily.target_LAI.idxmax(),'Date']),peak_mesh_LAI=float(daily.mesh_LAI.max()),
      max_mesh_target_LAI_error=float(abs(daily.mesh_LAI-daily.target_LAI).max()),LAI_MAE=float(abs(daily.mesh_LAI-daily.target_LAI).mean()),
      final_target_height_cm=float(daily.target_height_cm.iloc[-1]),final_mesh_stem_top_cm=float(daily.mesh_stem_top_cm.iloc[-1]),
      max_height_deficit_cm=float((daily.target_height_cm-daily.mesh_stem_top_cm).max()))
metrics=reconstruct("DSSAT_matched",dyn,density)
summary=dict(inputs=checks,results=metrics,calibrated=False,
    notes=["CERES development units are used as the architecture clock without recalibration.",
           "CERES PlantGr2 CHTD is written in cm in this build. Standard height is 100 cm.",
           "The geometry adapter conserves realized organ area, not unallocated growth.",
           "NEWTON is a proxy cultivar. No independent field validation."])
(B/"dssat_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(metrics)
print('AUDIT AND RECONSTRUCTION COMPLETE',flush=True)
